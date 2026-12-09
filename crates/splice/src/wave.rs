//! The base-level kernel of the DNA mapper: alignment with the fewest edits by wavefronts,
//! on sequences packed two bits a base.
//!
//! A read lies on one diagonal of the genome for almost all of its length, so nearly all of
//! the work of an extension is finding how far two sequences agree from a given point. Packed
//! two bits a base, 32 bases are compared with one exclusive-or, straight from the index's
//! packed genome and from the read packed once in each orientation: nothing is decoded per
//! piece, and an extension to the left reads the same words backward.
//!
//! Where read and genome differ, the search costs the square of the edits, a cell per
//! diagonal and edit count. Three things keep a cell cheap and the cells few:
//!
//! - a wave is made from the one before a register of cells at a time (`step`), and on
//!   x86-64 the runs of matches of a wave are counted a register at a time too, with the
//!   words of every cell's position gathered at once (`x86::runs_avx512`, `x86::runs_avx2`);
//! - positions are kept in 16 bits, so the table the alignment is traced back through is a
//!   quarter of the cells of a square table of the edits, two bytes each;
//! - between two fixed ends only the diagonals that can still come back to the last one are
//!   computed, and a bit-vector pass (`distance`) says how many edits that takes, or that
//!   it takes too many, at a cost that does not grow with the answer.
//!
//! [`extend`] gives the same alignment, operation for operation, and charges the same cells
//! as the byte-wise search it replaces (`dna::extend`, kept for reads with symbols other
//! than A, C, G, T and as the reference of the tests).

/// CIGAR operation codes (BAM numbering; `X` is a mismatch).
const M: u32 = 0;
const I: u32 = 1;
const D: u32 = 2;
const X: u32 = 8;

/// A diagonal that no alignment has reached. Far enough below zero that a few hundred added
/// ones leave it negative: every negative value means "not reached".
const NONE: i16 = i16::MIN / 2;

/// The longest sequence the kernel takes (positions are kept in 16 bits).
pub const LONGEST: usize = 8000;

/// How an extension ends.
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum End {
    /// Wherever the read piece is used up, or where the score was best if it fell by `drop`.
    Free { edit_cost: i32, drop: i32 },
    /// At the end of both sequences.
    Both,
}

/// Bases of padding before a [`Packed`] sequence (one word), so that a comparison that runs
/// backward from its first bases reads inside the vector.
const LEAD: usize = 32;

/// A sequence packed two bits a base, the first base lowest in each word.
#[derive(Default, Clone)]
pub struct Packed {
    words: Vec<u64>,
    len: usize,
}

impl Packed {
    /// Packs base codes. Returns whether every code was one of the four bases: a code above
    /// 3 is packed as 0, and such a sequence must not be given to [`extend`] (there the code
    /// has to match nothing).
    pub fn set(&mut self, codes: &[u8]) -> bool {
        self.len = codes.len();
        self.words.clear();
        self.words.reserve(codes.len() / 32 + 3);
        self.words.push(0);
        // Eight codes at a time: the two low bits of each byte are brought together in
        // three steps (pairs of bytes, then fours, then the eight).
        let mut other = 0u64;
        let mut eight = |c: &[u8; 8]| {
            let x = u64::from_le_bytes(*c);
            other |= x;
            let t = x & 0x0303_0303_0303_0303;
            let t = (t | t >> 6) & 0x000F_000F_000F_000F;
            let t = (t | t >> 12) & 0x0000_00FF_0000_00FF;
            (t | t >> 24) & 0xFFFF
        };
        let (chunks, rest) = codes.as_chunks::<8>();
        let (words, tail) = chunks.as_chunks::<4>();
        for w in words {
            self.words
                .push(eight(&w[0]) | eight(&w[1]) << 16 | eight(&w[2]) << 32 | eight(&w[3]) << 48);
        }
        let mut w = 0u64;
        for (k, c) in tail.iter().enumerate() {
            w |= eight(c) << (16 * k);
        }
        let mut last = [0u8; 8];
        last[..rest.len()].copy_from_slice(rest);
        w |= eight(&last) << (16 * tail.len());
        // (a word past the end, so that a comparison that starts in the last word reads no
        // further than the vector)
        self.words.push(w);
        self.words.push(0);
        other & 0xFCFC_FCFC_FCFC_FCFC == 0
    }

    pub fn len(&self) -> usize {
        self.len
    }

    pub fn is_empty(&self) -> bool {
        self.len == 0
    }

    /// Bases `[start, end)` as one side of an alignment that runs forward from `start`.
    pub fn forward(&self, start: usize, end: usize) -> Side<'_> {
        debug_assert!(start <= end && end <= self.len);
        Side {
            words: &self.words,
            at: LEAD + start,
            len: end - start,
        }
    }

    /// Bases `[start, end)` as one side of an alignment that runs backward from `end`.
    pub fn backward(&self, start: usize, end: usize) -> Side<'_> {
        debug_assert!(start <= end && end <= self.len);
        Side {
            words: &self.words,
            at: LEAD + end,
            len: end - start,
        }
    }
}

/// One of the two sequences of an alignment: `len` bases of a packed sequence, from position
/// `at` on, or (for an alignment that runs backward) the `len` bases before `at`, last first.
#[derive(Clone, Copy)]
pub struct Side<'a> {
    pub words: &'a [u64],
    pub at: usize,
    pub len: usize,
}

/// Working memory of the kernel, and what the last alignment cost.
#[derive(Default)]
pub struct Scratch {
    /// The wavefronts: wave `s` (after `s` edits) holds diagonals `-s..=s` with two cells of
    /// [`NONE`] on either side, so that a cell's three neighbours in the wave before are
    /// always there to read. Wave `s` starts at `s * (s + 4)`.
    waves: Vec<i16>,
    /// Per base code, the positions of the read that hold it (for [`distance`]).
    peq: Vec<u64>,
    cols: Vec<(u64, u64)>,
    /// The cells the last alignment is charged: the square of the waves it took. This is
    /// the size of the triangle of diagonals up to its last wave, whether or not every cell
    /// of it was computed.
    pub cells: u64,
    /// Development counters, as `dna::STATS` (added to it when the scratch is dropped).
    stats: [u64; 16],
}

impl Scratch {
    /// The counters gathered since the last call, which are set to zero.
    pub fn take_stats(&mut self) -> [u64; 16] {
        std::mem::take(&mut self.stats)
    }
}

impl Drop for Scratch {
    fn drop(&mut self) {
        use std::sync::atomic::Ordering::Relaxed;
        for (k, &v) in self.stats.iter().enumerate() {
            if v != 0 {
                crate::dna::STATS[k].fetch_add(v, Relaxed);
            }
        }
    }
}

/// The 32 bases from position `p` on, the first lowest (zeros past the end of `w`).
#[inline(always)]
fn word(w: &[u64], p: usize) -> u64 {
    let (i, sh) = (p >> 5, (p & 31) * 2);
    let lo = w.get(i).copied().unwrap_or(0) >> sh;
    let hi = w.get(i + 1).copied().unwrap_or(0);
    // (in two steps: a shift by 64 is not defined)
    lo | ((hi << 1) << (63 - sh))
}

/// The 32 bases before position `p`, the last highest (zeros before the start).
#[inline(always)]
fn word_back(w: &[u64], p: usize) -> u64 {
    if p >= 32 {
        word(w, p - 32)
    } else {
        (word(w, 0) << 1) << (63 - 2 * p)
    }
}

/// Whether the comparisons of an alignment of `s` may read it eight bytes at a time at any
/// byte (see [`near`] and [`near_back`]): every such read must lie inside the words.
fn roomy(s: &Side, back: bool) -> bool {
    let bytes = 8 * s.words.len();
    if !cfg!(target_endian = "little") {
        false
    } else if back {
        s.at >= s.len + 32 && s.at.div_ceil(4) <= bytes
    } else {
        (s.at + s.len) / 4 + 8 <= bytes
    }
}

/// The bases a read of eight bytes holds whole wherever it starts in a base's byte.
const NEAR: u32 = 29;

/// At least [`NEAR`] bases from position `p` on, the first lowest, in one read of eight
/// bytes from the byte that holds base `p`.
///
/// # Safety
/// Bytes `p / 4 .. p / 4 + 8` must lie inside `w` (and the target be little-endian: the
/// packed words are read as bytes).
#[inline(always)]
unsafe fn near(w: *const u64, p: usize) -> u64 {
    // SAFETY: the caller's.
    unsafe { w.cast::<u8>().add(p >> 2).cast::<u64>().read_unaligned() >> ((p & 3) * 2) }
}

/// At least [`NEAR`] bases before position `p`, the last highest.
///
/// # Safety
/// The eight bytes that end with the byte of base `p - 1` must lie inside `w`.
#[inline(always)]
unsafe fn near_back(w: *const u64, p: usize) -> u64 {
    let e = (p + 3) >> 2;
    // SAFETY: the caller's.
    unsafe { w.cast::<u8>().add(e - 8).cast::<u64>().read_unaligned() << (8 * e - 2 * p) }
}

/// How many bases agree from element `i` of `a` and element `j` of `g` on, `max` at most
/// (`i` and `j` at most the sides' lengths, `max` at most what is left of either).
///
/// `FAST`: both sides are [`roomy`], which the caller has checked.
#[inline(always)]
fn common<const BACK: bool, const FAST: bool>(a: &Side, g: &Side, i: usize, j: usize, max: usize) -> usize {
    let mut l = 0;
    if FAST {
        let (wa, wg) = (a.words.as_ptr(), g.words.as_ptr());
        if BACK {
            let (pa, pg) = (a.at - i, g.at - j);
            loop {
                // SAFETY: the sides are roomy, and the positions read are inside them: at
                // most `max` bases from the two starts (`l < max` after the first round).
                let x = unsafe { near_back(wa, pa - l) ^ near_back(wg, pg - l) };
                // (a bit set below the bases compared stops the count there)
                let t = ((x | 1 << (63 - 2 * NEAR)).leading_zeros() / 2) as usize;
                l += t;
                if t < NEAR as usize || l >= max {
                    break;
                }
            }
        } else {
            let (pa, pg) = (a.at + i, g.at + j);
            loop {
                // SAFETY: as above.
                let x = unsafe { near(wa, pa + l) ^ near(wg, pg + l) };
                let t = ((x | 1 << (2 * NEAR)).trailing_zeros() / 2) as usize;
                l += t;
                if t < NEAR as usize || l >= max {
                    break;
                }
            }
        }
        return l.min(max);
    }
    if BACK {
        let (pa, pg) = (a.at - i, g.at - j);
        while l < max {
            let x = word_back(a.words, pa - l) ^ word_back(g.words, pg - l);
            if x != 0 {
                return (l + (x.leading_zeros() / 2) as usize).min(max);
            }
            l += 32;
        }
    } else {
        let (pa, pg) = (a.at + i, g.at + j);
        while l < max {
            let x = word(a.words, pa + l) ^ word(g.words, pg + l);
            if x != 0 {
                return (l + (x.trailing_zeros() / 2) as usize).min(max);
            }
            l += 32;
        }
    }
    max
}

/// The runs of matches of one wave: every diagonal reached in `cur` (`cur[x]` is diagonal
/// `k0 + x`) is run on while read and genome agree. Returns the furthest read position of
/// the wave (-1 if no diagonal is reached).
#[inline(never)]
fn runs<const BACK: bool, const FAST: bool>(cur: &mut [i16], k0: i32, a: &Side, g: &Side) -> i32 {
    let m = a.len as isize;
    // (the genome bases a diagonal has beyond the read's: the read position on diagonal `k`
    // is at most `min(m, n - k)`, which is the limit `step` keeps too)
    let mut top = g.len as isize - k0 as isize;
    let mut far = -1isize;
    if FAST {
        let (wa, wg) = (a.words.as_ptr(), g.words.as_ptr());
        // Read position `e` on the diagonal of cell `x` is at `pa + e` of the read's words and
        // `pg + e` of the genome's (backward: `pa - e` and `pg - e`), with `pg` moving one
        // base a cell.
        let pa = a.at as isize;
        let mut pg = if BACK {
            g.at as isize - k0 as isize
        } else {
            g.at as isize + k0 as isize
        };
        for c in cur.iter_mut() {
            let v = *c as isize;
            if v >= 0 {
                let lim = m.min(top);
                let mut e = v;
                loop {
                    // SAFETY: the sides are roomy, and the positions read are inside them:
                    // `e` is at most `lim`, which is inside both (after the first round,
                    // `e < lim`).
                    let t = unsafe {
                        if BACK {
                            let x = near_back(wa, (pa - e) as usize) ^ near_back(wg, (pg - e) as usize);
                            // (a bit set below the bases compared stops the count there)
                            (x | 1 << (63 - 2 * NEAR)).leading_zeros() / 2
                        } else {
                            let x = near(wa, (pa + e) as usize) ^ near(wg, (pg + e) as usize);
                            (x | 1 << (2 * NEAR)).trailing_zeros() / 2
                        }
                    };
                    e += t as isize;
                    if t < NEAR || e >= lim {
                        break;
                    }
                }
                let e = e.min(lim);
                *c = e as i16;
                far = far.max(e);
            }
            top -= 1;
            pg += if BACK { -1 } else { 1 };
        }
    } else {
        for (x, c) in cur.iter_mut().enumerate() {
            let v = *c as isize;
            if v >= 0 {
                let lim = m.min(top - x as isize);
                let j = v + k0 as isize + x as isize;
                let e = v + common::<BACK, false>(a, g, v as usize, j as usize, (lim - v) as usize) as isize;
                *c = e as i16;
                far = far.max(e);
            }
        }
    }
    far as i32
}

/// One more than the furthest position a side's words are read at, as a 32-bit number, if
/// it is one: the vector kernels keep positions in 32 bits.
fn narrow(s: &Side) -> bool {
    s.at + s.len < u32::MAX as usize - 64
}

/// The run of matches of one diagonal carried on from read position `e`, where a group of
/// the vector kernels (or the first look of [`runs_neon`]) left it (all the bases it compared
/// agreed).
///
/// # Safety
/// As the loop of [`runs`]: roomy sides, `e < lim`, `lim` inside both sides.
#[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
#[inline(always)]
unsafe fn carry_on<const BACK: bool>(a: &Side, g: &Side, pg: isize, mut e: isize, lim: isize) -> isize {
    let (wa, wg) = (a.words.as_ptr(), g.words.as_ptr());
    let pa = a.at as isize;
    loop {
        // SAFETY: the caller's.
        let t = unsafe {
            if BACK {
                let x = near_back(wa, (pa - e) as usize) ^ near_back(wg, (pg - e) as usize);
                (x | 1 << (63 - 2 * NEAR)).leading_zeros() / 2
            } else {
                let x = near(wa, (pa + e) as usize) ^ near(wg, (pg + e) as usize);
                (x | 1 << (2 * NEAR)).trailing_zeros() / 2
            }
        };
        e += t as isize;
        if t < NEAR || e >= lim {
            return e.min(lim);
        }
    }
}

/// [`runs`] for aarch64, where no instruction loads from many addresses at once and the words
/// of each cell are read as [`runs`] reads them. What is taken out of the loop over the cells
/// is everything but that: a run nearly always ends inside the first word looked at, so the
/// loop takes one look per cell and keeps no limit and no maximum, a run that fills the word
/// is carried on apart, and one pass with NEON then cuts every cell at its limit and finds the
/// furthest. The cells and the value returned are those of [`runs`].
///
/// # Safety
/// Both sides must be `roomy`; `cur` as in [`runs`].
#[cfg(target_arch = "aarch64")]
#[inline(never)]
unsafe fn runs_neon<const BACK: bool>(cur: &mut [i16], k0: i32, a: &Side, g: &Side) -> i32 {
    use std::arch::aarch64::*;
    let m = a.len as isize;
    let top = g.len as isize - k0 as isize;
    let (wa, wg) = (a.words.as_ptr(), g.words.as_ptr());
    let pa = a.at as isize;
    let mut pg = if BACK {
        g.at as isize - k0 as isize
    } else {
        g.at as isize + k0 as isize
    };
    for (x, c) in cur.iter_mut().enumerate() {
        let v = *c as isize;
        if v >= 0 {
            // SAFETY: the sides are roomy, and a cell that is reached is at most its limit,
            // which is inside both.
            let t = unsafe {
                if BACK {
                    let x = near_back(wa, (pa - v) as usize) ^ near_back(wg, (pg - v) as usize);
                    (x | 1 << (63 - 2 * NEAR)).leading_zeros() / 2
                } else {
                    let x = near(wa, (pa + v) as usize) ^ near(wg, (pg + v) as usize);
                    (x | 1 << (2 * NEAR)).trailing_zeros() / 2
                }
            };
            let mut e = v + t as isize;
            if t == NEAR {
                let lim = m.min(top - x as isize);
                if e < lim {
                    // SAFETY: roomy sides, `e < lim`, and `lim` is inside both.
                    e = unsafe { carry_on::<BACK>(a, g, pg, e, lim) };
                }
            }
            // (past its limit by less than a word's bases, perhaps: cut below)
            *c = e as i16;
        }
        pg += if BACK { -1 } else { 1 };
    }
    // Every cell that is reached is cut at its limit, `min(m, top - x)` (the numbers fit 16
    // bits, as in `step`), and the furthest is kept.
    let n = cur.len();
    let (m, top) = (m as i16, top as i16);
    if n < 8 {
        let mut far = -1i16;
        for (x, c) in cur.iter_mut().enumerate() {
            if *c >= 0 {
                *c = (*c).min(m.min(top.wrapping_sub(x as i16)));
                far = far.max(*c);
            }
        }
        return far as i32;
    }
    const IOTA: [i16; 8] = [0, 1, 2, 3, 4, 5, 6, 7];
    // SAFETY: NEON is part of the aarch64 baseline. Every round reads and writes
    // `cur[x0..x0 + 8]` with `x0 + 8 <= n`. (The last round ends with the wave: cells done
    // twice are cut already, and a second cut changes nothing.)
    unsafe {
        let iota = vld1q_s16(IOTA.as_ptr());
        let most = vdupq_n_s16(m);
        let mut farv = vdupq_n_s16(-1);
        let mut x0 = 0;
        loop {
            let lim = vminq_s16(most, vsubq_s16(vdupq_n_s16(top.wrapping_sub(x0 as i16)), iota));
            let p = cur.as_mut_ptr().add(x0);
            let c = vld1q_s16(p);
            let c = vbslq_s16(vcgezq_s16(c), vminq_s16(c, lim), c);
            vst1q_s16(p, c);
            farv = vmaxq_s16(farv, c);
            if x0 + 8 >= n {
                break;
            }
            x0 = (x0 + 8).min(n - 8);
        }
        vmaxvq_s16(farv) as i32
    }
}

/// [`runs`] for x86-64 processors that can load from many addresses at once: the cells of a
/// wave are taken a register at a time, the words of read and genome at each cell's position
/// are gathered (four bytes each, which hold 13 bases whole wherever they start), and the
/// agreeing bases are counted in every cell together. A diagonal on which all 13 agree is
/// carried on alone; in a wave there are one or two.
#[cfg(target_arch = "x86_64")]
mod x86 {
    use super::{Side, carry_on};
    use std::arch::x86_64::*;

    /// Bases compared per cell in a gathered word.
    const FEW: i32 = 13;

    /// Sixteen cells at a time.
    ///
    /// # Safety
    /// The processor must have AVX-512 F, BW, VL and CD; both sides must be `roomy` and
    /// `narrow`; `cur` as in `runs`.
    #[target_feature(enable = "avx512f,avx512bw,avx512vl,avx512cd")]
    pub(super) unsafe fn runs_avx512<const BACK: bool>(cur: &mut [i16], k0: i32, a: &Side, g: &Side) -> i32 {
        let m = a.len as i32;
        let top = g.len as i32 - k0;
        let (ba, bg) = (a.words.as_ptr().cast::<u8>(), g.words.as_ptr().cast::<u8>());
        // (positions as 32-bit numbers that wrap; the sides are narrow)
        let pa = _mm512_set1_epi32(a.at as u32 as i32);
        let pg0 = if BACK {
            (g.at as u32).wrapping_sub(k0 as u32)
        } else {
            (g.at as u32).wrapping_add(k0 as u32)
        };
        let iota = _mm512_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15);
        let three = _mm512_set1_epi32(3);
        let mut farv = _mm512_set1_epi32(-1);
        let n = cur.len();
        let mut x0 = 0;
        while x0 < n {
            let lanes = (n - x0).min(16);
            let kload: __mmask16 = ((1u32 << lanes) - 1) as __mmask16;
            // SAFETY: the cells loaded and stored are those of `cur` the mask names; the
            // gathers read four bytes inside roomy sides at positions of cells that are
            // reached, which are at most their limit.
            unsafe {
                let p = cur.as_mut_ptr().add(x0);
                let v16 = _mm256_mask_loadu_epi16(_mm256_set1_epi16(-1), kload, p);
                let v = _mm512_cvtepi16_epi32(v16);
                let valid = _mm512_cmpge_epi32_mask(v, _mm512_setzero_si512());
                if valid != 0 {
                    let xs = _mm512_add_epi32(_mm512_set1_epi32(x0 as i32), iota);
                    let lim =
                        _mm512_min_epi32(_mm512_set1_epi32(m), _mm512_sub_epi32(_mm512_set1_epi32(top), xs));
                    let l = if BACK {
                        let qa = _mm512_sub_epi32(pa, v);
                        let qg = _mm512_sub_epi32(_mm512_sub_epi32(_mm512_set1_epi32(pg0 as i32), xs), v);
                        // (the four bytes that end with the byte of the base before the
                        // position, moved up so that this base is highest)
                        let word = |q: __m512i, base: *const u8| {
                            let e = _mm512_srli_epi32(_mm512_add_epi32(q, three), 2);
                            let sh = _mm512_slli_epi32(
                                _mm512_and_si512(_mm512_sub_epi32(_mm512_setzero_si512(), q), three),
                                1,
                            );
                            let w = _mm512_mask_i32gather_epi32(
                                _mm512_setzero_si512(),
                                valid,
                                _mm512_sub_epi32(e, _mm512_set1_epi32(4)),
                                base.cast(),
                                1,
                            );
                            _mm512_sllv_epi32(w, sh)
                        };
                        let x = _mm512_xor_si512(word(qa, ba), word(qg, bg));
                        let x = _mm512_or_si512(x, _mm512_set1_epi32(1 << (31 - 2 * FEW)));
                        _mm512_srli_epi32(_mm512_lzcnt_epi32(x), 1)
                    } else {
                        let qa = _mm512_add_epi32(pa, v);
                        let qg = _mm512_add_epi32(_mm512_add_epi32(_mm512_set1_epi32(pg0 as i32), xs), v);
                        let word = |q: __m512i, base: *const u8| {
                            let sh = _mm512_slli_epi32(_mm512_and_si512(q, three), 1);
                            let w = _mm512_mask_i32gather_epi32(
                                _mm512_setzero_si512(),
                                valid,
                                _mm512_srli_epi32(q, 2),
                                base.cast(),
                                1,
                            );
                            _mm512_srlv_epi32(w, sh)
                        };
                        let x = _mm512_xor_si512(word(qa, ba), word(qg, bg));
                        let x = _mm512_or_si512(x, _mm512_set1_epi32(1 << (2 * FEW)));
                        // (the lowest set bit alone, and its place from the zeros above it)
                        let low = _mm512_and_si512(x, _mm512_sub_epi32(_mm512_setzero_si512(), x));
                        _mm512_srli_epi32(
                            _mm512_sub_epi32(_mm512_set1_epi32(31), _mm512_lzcnt_epi32(low)),
                            1,
                        )
                    };
                    let e = _mm512_add_epi32(v, l);
                    let more = valid
                        & _mm512_cmpeq_epi32_mask(l, _mm512_set1_epi32(FEW))
                        & _mm512_cmplt_epi32_mask(e, lim);
                    let mut e = _mm512_min_epi32(e, lim);
                    if more != 0 {
                        let (mut es, mut ls) = ([0i32; 16], [0i32; 16]);
                        _mm512_storeu_si512(es.as_mut_ptr().cast(), e);
                        _mm512_storeu_si512(ls.as_mut_ptr().cast(), lim);
                        let mut bits = more as u32;
                        while bits != 0 {
                            let k = bits.trailing_zeros() as usize;
                            bits &= bits - 1;
                            let x = (x0 + k) as isize;
                            let pg = if BACK {
                                g.at as isize - k0 as isize - x
                            } else {
                                g.at as isize + k0 as isize + x
                            };
                            es[k] = carry_on::<BACK>(a, g, pg, es[k] as isize, ls[k] as isize) as i32;
                        }
                        e = _mm512_loadu_si512(es.as_ptr().cast());
                    }
                    _mm256_mask_storeu_epi16(p, valid, _mm512_cvtepi32_epi16(e));
                    farv = _mm512_mask_max_epi32(farv, valid, farv, e);
                }
            }
            x0 += 16;
        }
        _mm512_reduce_max_epi32(farv)
    }

    /// Eight cells at a time.
    ///
    /// # Safety
    /// The processor must have AVX2; both sides must be `roomy` and `narrow`; `cur` as in
    /// `runs`, and at least eight cells.
    #[target_feature(enable = "avx2")]
    pub(super) unsafe fn runs_avx2<const BACK: bool>(cur: &mut [i16], k0: i32, a: &Side, g: &Side) -> i32 {
        let m = a.len as i32;
        let top = g.len as i32 - k0;
        let (ba, bg) = (a.words.as_ptr().cast::<i32>(), g.words.as_ptr().cast::<i32>());
        let pa = _mm256_set1_epi32(a.at as u32 as i32);
        let pg0 = if BACK {
            (g.at as u32).wrapping_sub(k0 as u32)
        } else {
            (g.at as u32).wrapping_add(k0 as u32)
        };
        let iota = _mm256_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7);
        let zero = _mm256_setzero_si256();
        let three = _mm256_set1_epi32(3);
        let mut farv = _mm256_set1_epi32(-1);
        let n = cur.len();
        debug_assert!(n >= 8);
        let mut x0 = 0;
        loop {
            // SAFETY: eight cells of `cur` from `x0` on are loaded and stored (the last
            // group ends with the wave); the gathers as in `runs_avx512`, and only for the
            // cells that are reached.
            unsafe {
                let p = cur.as_mut_ptr().add(x0);
                let v16 = _mm_loadu_si128(p.cast());
                let v = _mm256_cvtepi16_epi32(v16);
                // (all ones in the cells that are reached)
                let valid = _mm256_cmpgt_epi32(v, _mm256_set1_epi32(-1));
                if _mm256_movemask_epi8(valid) != 0 {
                    let xs = _mm256_add_epi32(_mm256_set1_epi32(x0 as i32), iota);
                    let lim =
                        _mm256_min_epi32(_mm256_set1_epi32(m), _mm256_sub_epi32(_mm256_set1_epi32(top), xs));
                    // (the place of a lone bit, or of the highest bit of a number with no two
                    // bits side by side: the exponent of the number as a float)
                    let place = |x: __m256i| {
                        _mm256_sub_epi32(
                            _mm256_srli_epi32(_mm256_castps_si256(_mm256_cvtepi32_ps(x)), 23),
                            _mm256_set1_epi32(127),
                        )
                    };
                    let l = if BACK {
                        let qa = _mm256_sub_epi32(pa, v);
                        let qg = _mm256_sub_epi32(_mm256_sub_epi32(_mm256_set1_epi32(pg0 as i32), xs), v);
                        let word = |q: __m256i, base: *const i32| {
                            let e = _mm256_srli_epi32(_mm256_add_epi32(q, three), 2);
                            let sh = _mm256_slli_epi32(_mm256_and_si256(_mm256_sub_epi32(zero, q), three), 1);
                            let w = _mm256_mask_i32gather_epi32(
                                zero,
                                base,
                                _mm256_sub_epi32(e, _mm256_set1_epi32(4)),
                                valid,
                                1,
                            );
                            _mm256_sllv_epi32(w, sh)
                        };
                        let x = _mm256_xor_si256(word(qa, ba), word(qg, bg));
                        // (the 13 bases above a bit that stops the count, as a number of 27
                        // bits; then its highest bit alone)
                        let y = _mm256_srli_epi32(
                            _mm256_or_si256(x, _mm256_set1_epi32(1 << (31 - 2 * FEW))),
                            31 - 2 * FEW,
                        );
                        let y = _mm256_andnot_si256(_mm256_srli_epi32(y, 1), y);
                        _mm256_srli_epi32(_mm256_sub_epi32(_mm256_set1_epi32(2 * FEW), place(y)), 1)
                    } else {
                        let qa = _mm256_add_epi32(pa, v);
                        let qg = _mm256_add_epi32(_mm256_add_epi32(_mm256_set1_epi32(pg0 as i32), xs), v);
                        let word = |q: __m256i, base: *const i32| {
                            let sh = _mm256_slli_epi32(_mm256_and_si256(q, three), 1);
                            let w =
                                _mm256_mask_i32gather_epi32(zero, base, _mm256_srli_epi32(q, 2), valid, 1);
                            _mm256_srlv_epi32(w, sh)
                        };
                        let x = _mm256_xor_si256(word(qa, ba), word(qg, bg));
                        let x = _mm256_and_si256(
                            _mm256_or_si256(x, _mm256_set1_epi32(1 << (2 * FEW))),
                            _mm256_set1_epi32((2 << (2 * FEW)) - 1),
                        );
                        let low = _mm256_and_si256(x, _mm256_sub_epi32(zero, x));
                        _mm256_srli_epi32(place(low), 1)
                    };
                    let e = _mm256_add_epi32(v, l);
                    let more = _mm256_and_si256(
                        valid,
                        _mm256_and_si256(
                            _mm256_cmpeq_epi32(l, _mm256_set1_epi32(FEW)),
                            _mm256_cmpgt_epi32(lim, e),
                        ),
                    );
                    let mut e = _mm256_min_epi32(e, lim);
                    let mut bits = _mm256_movemask_ps(_mm256_castsi256_ps(more)) as u32;
                    if bits != 0 {
                        let (mut es, mut ls) = ([0i32; 8], [0i32; 8]);
                        _mm256_storeu_si256(es.as_mut_ptr().cast(), e);
                        _mm256_storeu_si256(ls.as_mut_ptr().cast(), lim);
                        while bits != 0 {
                            let k = bits.trailing_zeros() as usize;
                            bits &= bits - 1;
                            let x = (x0 + k) as isize;
                            let pg = if BACK {
                                g.at as isize - k0 as isize - x
                            } else {
                                g.at as isize + k0 as isize + x
                            };
                            es[k] = carry_on::<BACK>(a, g, pg, es[k] as isize, ls[k] as isize) as i32;
                        }
                        e = _mm256_loadu_si256(es.as_ptr().cast());
                    }
                    // (cells not reached stay as they are)
                    let e = _mm256_blendv_epi8(v, e, valid);
                    farv = _mm256_max_epi32(farv, e);
                    let e16 = _mm_packs_epi32(_mm256_castsi256_si128(e), _mm256_extracti128_si256(e, 1));
                    _mm_storeu_si128(p.cast(), e16);
                }
            }
            if x0 + 8 >= n {
                break;
            }
            // (the last group ends with the wave: cells done twice have their run already,
            // and a second look adds nothing to it)
            x0 = (x0 + 8).min(n - 8);
        }
        let mut f = [0i32; 8];
        // SAFETY: eight numbers are stored into eight.
        unsafe { _mm256_storeu_si256(f.as_mut_ptr().cast(), farv) };
        f.into_iter().max().unwrap().max(-1)
    }
}

/// The vector kernel the runs of matches are counted with.
#[derive(Clone, Copy, PartialEq)]
enum Wide {
    No,
    #[cfg_attr(not(target_arch = "x86_64"), allow(dead_code))]
    Avx2,
    #[cfg_attr(not(target_arch = "x86_64"), allow(dead_code))]
    Avx512,
    #[cfg(target_arch = "aarch64")]
    Neon,
}

impl Wide {
    /// What the processor has (and `SPEARFISH_SIMD` allows).
    #[inline]
    fn now() -> Wide {
        #[cfg(target_arch = "x86_64")]
        match crate::simd_level() {
            lcp_core::simd::Level::Avx512 if std::is_x86_feature_detected!("avx512cd") => {
                return Wide::Avx512;
            }
            lcp_core::simd::Level::Avx512 | lcp_core::simd::Level::Avx2 => return Wide::Avx2,
            _ => {}
        }
        #[cfg(target_arch = "aarch64")]
        if crate::simd_level() == lcp_core::simd::Level::Neon {
            return Wide::Neon;
        }
        Wide::No
    }
}

/// Element `i` of a side (a base code).
#[inline(always)]
fn element<const BACK: bool>(s: &Side, i: usize) -> usize {
    let p = if BACK { s.at - 1 - i } else { s.at + i };
    ((s.words[p >> 5] >> ((p & 31) * 2)) & 3) as usize
}

/// One wave from the one before, without the runs of matches: on each diagonal the furthest
/// of a mismatch on it, a genome base skipped (from the diagonal below) and a read base left
/// over (from the diagonal above). `cur[x]` is made from `prev[x..x + 3]`; a step is taken
/// only if it stays inside both sequences, which is the limit `min(m, top - x)` on the read
/// position after it.
#[inline(always)]
fn step_cell(prev: &[i16], x: usize, m: i16, top: i16) -> i16 {
    let lim = m.min(top.wrapping_sub(x as i16));
    let a = prev[x + 1] + 1;
    let b = prev[x];
    let c = prev[x + 2] + 1;
    let a = if a > lim { NONE } else { a };
    let b = if b > lim { NONE } else { b };
    let c = if c > lim { NONE } else { c };
    a.max(b).max(c)
}

/// Cells of a wave stepped as one group: a loop of this many cells with nothing left over
/// is what the compiler turns into whole registers.
const GROUP: usize = 32;

/// [`step_cell`] over a wave, in groups of [`GROUP`] cells. The cells that do not fill a
/// group are covered by one more group that ends with the wave (cells done twice get the
/// same value), so no cell of a long wave is stepped alone.
#[inline(always)]
fn step_plain(prev: &[i16], cur: &mut [i16], m: i16, top: i16) {
    let n = cur.len();
    let prev = &prev[..n + 2];
    if n < GROUP {
        for (x, c) in cur.iter_mut().enumerate() {
            *c = step_cell(prev, x, m, top);
        }
        return;
    }
    let mut group = |x0: usize| {
        let p: &[i16; GROUP + 2] = prev[x0..x0 + GROUP + 2].try_into().unwrap();
        let c: &mut [i16; GROUP] = (&mut cur[x0..x0 + GROUP]).try_into().unwrap();
        let top = top.wrapping_sub(x0 as i16);
        for (x, c) in c.iter_mut().enumerate() {
            *c = step_cell(p, x, m, top);
        }
    };
    let mut x0 = 0;
    while x0 + GROUP <= n {
        group(x0);
        x0 += GROUP;
    }
    if x0 < n {
        group(n - GROUP);
    }
}

avx2_variant! {
    /// [`step_plain`], built again for AVX2 and for AVX-512: the loop is plain and the
    /// compiler vectorizes it for each.
    fn step_auto = step_plain, step_x86(prev: &[i16], cur: &mut [i16], m: i16, top: i16) -> ()
}

/// [`step_plain`] eight cells at a time with NEON (the compiler leaves the plain loop cell
/// by cell on aarch64). At least eight cells; the cells that do not fill a register are
/// covered by one more that ends with the wave.
#[cfg(target_arch = "aarch64")]
fn step_neon(prev: &[i16], cur: &mut [i16], m: i16, top: i16) {
    use std::arch::aarch64::*;
    let n = cur.len();
    assert!(n >= 8 && prev.len() >= n + 2);
    const IOTA: [i16; 8] = [0, 1, 2, 3, 4, 5, 6, 7];
    // SAFETY: NEON is part of the aarch64 baseline. Every round reads `prev[x0..x0 + 10]`
    // and writes `cur[x0..x0 + 8]` with `x0 + 8 <= n`, inside the two slices as asserted.
    unsafe {
        let iota = vld1q_s16(IOTA.as_ptr());
        let (one, none, most) = (vdupq_n_s16(1), vdupq_n_s16(NONE), vdupq_n_s16(m));
        let mut x0 = 0;
        loop {
            let lim = vminq_s16(most, vsubq_s16(vdupq_n_s16(top.wrapping_sub(x0 as i16)), iota));
            let p = prev.as_ptr().add(x0);
            let a = vaddq_s16(vld1q_s16(p.add(1)), one);
            let b = vld1q_s16(p);
            let c = vaddq_s16(vld1q_s16(p.add(2)), one);
            let a = vbslq_s16(vcgtq_s16(a, lim), none, a);
            let b = vbslq_s16(vcgtq_s16(b, lim), none, b);
            let c = vbslq_s16(vcgtq_s16(c, lim), none, c);
            vst1q_s16(cur.as_mut_ptr().add(x0), vmaxq_s16(vmaxq_s16(a, b), c));
            if x0 + 8 >= n {
                break;
            }
            x0 = (x0 + 8).min(n - 8);
        }
    }
}

/// A wave stepped with the widest registers the processor has (and `SPEARFISH_SIMD` allows).
#[inline]
fn step_wide(prev: &[i16], cur: &mut [i16], m: i16, top: i16) {
    #[cfg(target_arch = "aarch64")]
    if cur.len() >= 8 && crate::simd_level() == lcp_core::simd::Level::Neon {
        return step_neon(prev, cur, m, top);
    }
    step_auto(prev, cur, m, top)
}

#[inline(always)]
fn step(prev: &[i16], cur: &mut [i16], m: i16, top: i16) {
    // (a short wave is not worth the call)
    if cur.len() < 8 {
        step_plain(prev, cur, m, top)
    } else {
        step_wide(prev, cur, m, top)
    }
}

/// [`step`] at SIMD level `level` whatever the length (for the tests).
#[cfg(test)]
fn step_at(level: lcp_core::simd::Level, prev: &[i16], cur: &mut [i16], m: i16, top: i16) {
    crate::at_level(level, || step_wide(prev, cur, m, top))
}

/// Where wave `s` starts in the table.
#[inline(always)]
fn off(s: usize) -> usize {
    s * (s + 4)
}

/// The fewest edits that turn all of `a` into all of `g`, by the bit-vector recurrence of
/// Myers in blocks of 64 read bases: a column of the edit-distance table is kept as the bits
/// "one more than the cell above" and "one less", and a genome base updates 64 cells with a
/// few word operations. It costs the product of the lengths over 64 whatever the answer,
/// where the wavefront search costs the square of the answer.
fn distance<const BACK: bool>(a: &Side, g: &Side, sc: &mut Scratch) -> usize {
    let (m, n) = (a.len, g.len);
    let blocks = m.div_ceil(64);
    sc.peq.clear();
    sc.peq.resize(4 * blocks, 0);
    for i in 0..m {
        sc.peq[4 * (i / 64) + element::<BACK>(a, i)] |= 1 << (i % 64);
    }
    sc.cols.clear();
    sc.cols.resize(blocks, (!0, 0));
    for j in 0..n {
        let c = element::<BACK>(g, j);
        // (the top row of the table grows by one a column)
        let mut hin = 1i32;
        for (b, col) in sc.cols.iter_mut().enumerate() {
            let (pv, mv) = *col;
            let eq = sc.peq[4 * b + c];
            let neg = (hin < 0) as u64;
            let xv = eq | mv;
            let eq = eq | neg;
            let xh = (((eq & pv).wrapping_add(pv)) ^ pv) | eq;
            let ph = mv | !(xh | pv);
            let mh = pv & xh;
            let out = (ph >> 63) as i32 - (mh >> 63) as i32;
            let ph = ph << 1 | (hin > 0) as u64;
            let mh = mh << 1 | neg;
            *col = (mh | !(xv | ph), ph & xv);
            hin = out;
        }
    }
    // the last column's cell of the last row: the top row's, and the steps down to it
    let mut d = n as i64;
    for (b, &(pv, mv)) in sc.cols.iter().enumerate() {
        let rows = (m - 64 * b).min(64);
        let mask = if rows == 64 { !0 } else { (1u64 << rows) - 1 };
        d += (pv & mask).count_ones() as i64 - (mv & mask).count_ones() as i64;
    }
    d as usize
}

/// Waves of a both-ends alignment computed before its distance is asked for: most such
/// alignments close a short gap with few edits and are done before this.
const ASK: usize = 24;

/// Align `a` (read) from its start against `g` (genome) from its start with the fewest edits,
/// by wavefronts: per edit count, the furthest read position reached on each diagonal.
/// `back`: both sides run backward (see [`Side`]). Appends the operations to `ops` (in the
/// order of the alignment) and returns the read bases used, the genome bases used, the edits,
/// and whether the end asked for was reached. With [`End::Both`], `None` when more than `cap`
/// edits are needed. `sc.cells` is set to what the alignment is charged (left alone if a
/// side is empty).
pub fn extend(
    a: Side,
    g: Side,
    back: bool,
    end: End,
    cap: usize,
    sc: &mut Scratch,
    ops: &mut Vec<u32>,
) -> Option<(usize, usize, u32, bool)> {
    let fast = roomy(&a, back) && roomy(&g, back);
    match (back, fast) {
        (false, false) => run::<false, false>(&a, &g, end, cap, sc, ops),
        (false, true) => run::<false, true>(&a, &g, end, cap, sc, ops),
        (true, false) => run::<true, false>(&a, &g, end, cap, sc, ops),
        (true, true) => run::<true, true>(&a, &g, end, cap, sc, ops),
    }
}

fn push(ops: &mut Vec<u32>, len: u32, op: u32) {
    if len == 0 {
        return;
    }
    match ops.last_mut() {
        Some(last) if *last & 15 == op => *last += len << 4,
        _ => ops.push(len << 4 | op),
    }
}

/// [`push`] that joins runs only from `start` on (what is before is in the other order).
fn put(ops: &mut Vec<u32>, start: usize, len: u32, op: u32) {
    if len == 0 {
        return;
    }
    if ops.len() > start && ops[ops.len() - 1] & 15 == op {
        let n = ops.len() - 1;
        ops[n] += len << 4;
    } else {
        ops.push(len << 4 | op);
    }
}

fn run<const BACK: bool, const FAST: bool>(
    a: &Side,
    g: &Side,
    end: End,
    cap: usize,
    sc: &mut Scratch,
    ops: &mut Vec<u32>,
) -> Option<(usize, usize, u32, bool)> {
    assert!(a.len <= LONGEST && g.len <= LONGEST && cap <= LONGEST);
    let (m, n) = (a.len as i32, g.len as i32);
    if m == 0 || n == 0 {
        return match end {
            End::Free { .. } => Some((0, 0, 0, m == 0)),
            End::Both => {
                push(ops, m as u32, I);
                push(ops, n as u32, D);
                Some((m as usize, n as usize, (m + n) as u32, true))
            }
        };
    }
    let both = end == End::Both;
    let kf = n - m;
    let wide = if FAST && narrow(a) && narrow(g) {
        Wide::now()
    } else {
        Wide::No
    };
    let charge = |sc: &mut Scratch, s: usize, failed: bool| {
        sc.cells = ((s + 1) * (s + 1)) as u64;
        let b = both as usize * 3;
        sc.stats[b] += 1;
        sc.stats[b + 1] += (s * s) as u64;
        sc.stats[b + 2] += failed as u64;
        if !both {
            let k = 6
                + 2 * (if s < 16 {
                    0
                } else if s < 48 {
                    1
                } else if s < 96 {
                    2
                } else {
                    3
                })
                + failed as usize;
            sc.stats[k] += (s * s) as u64;
        }
    };
    // Between two ends, an alignment that needs more than `cap` edits is not wanted, and the
    // difference of the lengths alone may say so.
    if both && kf.unsigned_abs() as usize > cap {
        charge(sc, cap, true);
        return None;
    }
    let mut waves = std::mem::take(&mut sc.waves);
    waves.clear();
    waves.resize(off(1), NONE);
    let first = common::<BACK, FAST>(a, g, 0, 0, m.min(n) as usize) as i32;
    waves[2] = first as i16;
    let mut s = 0usize;
    // The end of the alignment: edits, diagonal (genome position - read position), read position.
    let fin: (usize, i32, i32);
    let mut complete = true;
    // (the best point so far, for an extension that is given up: its score, wave and read
    // position. Its diagonal is looked for only if the extension is given up: the waves
    // are all kept, and most extensions reach the end of the read)
    let mut best = (first, 0usize, first);
    // (the furthest read position of the wave at hand)
    let mut far = first;
    // (between two ends: the most edits the alignment may take; only diagonals that can
    // still come back to the last one within them are computed)
    let mut bound = cap;
    loop {
        match end {
            End::Free { edit_cost, drop } => {
                if far >= m {
                    // the diagonal nearest the main one among those that used up the read
                    let w = &waves[off(s) + 2..off(s) + 2 * s + 3];
                    let x = (0..w.len())
                        .filter(|&x| w[x] as i32 >= m)
                        .min_by_key(|&x| x.abs_diff(s))
                        .unwrap();
                    fin = (s, x as i32 - s as i32, m);
                    break;
                }
                let sc_ = far - edit_cost * s as i32;
                if sc_ > best.0 {
                    best = (sc_, s, far);
                }
                if sc_ < best.0 - drop || s >= cap {
                    // (the last diagonal of the best wave that is that far)
                    let (s, far) = (best.1, best.2);
                    let w = &waves[off(s) + 2..off(s) + 2 * s + 3];
                    let x = w.iter().rposition(|&v| v as i32 == far).unwrap();
                    fin = (s, x as i32 - s as i32, far);
                    complete = false;
                    break;
                }
            }
            End::Both => {
                if kf.unsigned_abs() as usize <= s && waves[off(s) + 2 + (kf + s as i32) as usize] as i32 >= m
                {
                    fin = (s, kf, m);
                    break;
                }
                if s >= cap {
                    sc.waves = waves;
                    charge(sc, s, true);
                    return None;
                }
                if s == ASK.min(cap) && bound == cap {
                    let d = distance::<BACK>(a, g, sc);
                    if d > cap {
                        sc.waves = waves;
                        charge(sc, cap, true);
                        return None;
                    }
                    bound = d;
                }
            }
        }
        s += 1;
        let base = off(s);
        waves.resize(off(s + 1), NONE);
        let (prev, cur) = waves.split_at_mut(base);
        let prev = &prev[off(s - 1)..];
        let cur = &mut cur[2..2 * s + 3];
        // (cur[x] is diagonal x - s)
        let (x0, x1) = if both {
            let r = (bound - s) as i32;
            (
                (kf - r + s as i32).max(0) as usize,
                (kf + r + s as i32).min(2 * s as i32) as usize,
            )
        } else {
            (0, 2 * s)
        };
        step(
            &prev[x0..],
            &mut cur[x0..=x1],
            m as i16,
            (n + s as i32 - x0 as i32) as i16,
        );
        let (cells, k0) = (&mut cur[x0..=x1], x0 as i32 - s as i32);
        far = match wide {
            // SAFETY: `wide` names an instruction set the processor has, and is set only for
            // sides that are roomy and narrow.
            #[cfg(target_arch = "x86_64")]
            Wide::Avx512 if cells.len() >= 8 => unsafe { x86::runs_avx512::<BACK>(cells, k0, a, g) },
            #[cfg(target_arch = "x86_64")]
            Wide::Avx2 | Wide::Avx512 if cells.len() >= 8 => unsafe {
                x86::runs_avx2::<BACK>(cells, k0, a, g)
            },
            // SAFETY: `wide` is set only for sides that are roomy.
            #[cfg(target_arch = "aarch64")]
            Wide::Neon => unsafe { runs_neon::<BACK>(cells, k0, a, g) },
            _ => runs::<BACK, FAST>(cells, k0, a, g),
        };
    }
    charge(sc, s, !complete);
    // Walk back from the end, an edit at a time; the matches before each edit are what the
    // diagonal ran on after it was entered.
    let start = ops.len();
    let (mut s, mut k, mut at) = fin;
    let edits = s as u32;
    loop {
        if s == 0 {
            if at > 0 {
                ops.push((at as u32) << 4 | M);
            }
            break;
        }
        // (the wave before, with its cells of padding: diagonal k is at k + s + 1)
        let prev = &waves[off(s - 1)..off(s)];
        let get = |k: i32| prev[(k + s as i32 + 1) as usize] as i32;
        let lim = m.min(n - k);
        let ok = |c: i32| c >= 0 && c <= lim;
        let (x, d, i) = (get(k) + 1, get(k - 1), get(k + 1) + 1);
        let mut v = -1;
        for c in [x, d, i] {
            if ok(c) {
                v = v.max(c);
            }
        }
        debug_assert!(v >= 0 && v <= at);
        put(ops, start, (at - v) as u32, M);
        if ok(x) && x == v {
            put(ops, start, 1, X);
            at = v - 1;
        } else if ok(d) && d == v {
            put(ops, start, 1, D);
            at = v;
            k -= 1;
        } else {
            put(ops, start, 1, I);
            at = v - 1;
            k += 1;
        }
        s -= 1;
    }
    sc.waves = waves;
    ops[start..].reverse();
    if start > 0 && ops.len() > start && ops[start - 1] & 15 == ops[start] & 15 {
        ops[start - 1] += ops[start] & !15;
        ops.remove(start);
    }
    Some((fin.2 as usize, (fin.2 + fin.1) as usize, edits, complete))
}

/// The byte-wise search this kernel replaces, for comparing the two (development and tests).
pub fn reference(
    a: &[u8],
    g: &[u8],
    end: End,
    cap: usize,
    waves: &mut Vec<i32>,
    ops: &mut Vec<u32>,
) -> Option<(usize, usize, u32, bool)> {
    crate::dna::extend(a, g, end, cap, waves, ops)
}

/// A sample of the alignments asked for while reads are mapped, written to a file for the
/// kernel benchmark (`DNA_DUMP=<file>`, one call in `DNA_DUMP_EVERY`, 16 if not set).
#[cfg(feature = "dev-bins")]
pub mod dump {
    use super::End;
    use std::io::{Read, Write};
    use std::sync::atomic::{AtomicU64, Ordering::Relaxed};
    use std::sync::{Mutex, OnceLock};

    type Sink = (Mutex<std::io::BufWriter<std::fs::File>>, u64);
    static SINK: OnceLock<Option<Sink>> = OnceLock::new();
    static CALLS: AtomicU64 = AtomicU64::new(0);

    /// One alignment asked for: the read piece and the genome piece as base codes, in the
    /// order they are aligned.
    pub struct Call {
        pub a: Vec<u8>,
        pub g: Vec<u8>,
        pub end: End,
        pub cap: usize,
        /// Set for a stretch recorded by [`record_polish`]: the longest gap it had (`cap` is
        /// then the band).
        pub polish: Option<u32>,
    }

    fn sink() -> &'static Option<Sink> {
        SINK.get_or_init(|| {
            let path = std::env::var_os("DNA_DUMP")?;
            let every = std::env::var("DNA_DUMP_EVERY")
                .ok()
                .and_then(|v| v.parse().ok())
                .unwrap_or(16);
            let f = std::fs::File::create(path).expect("DNA_DUMP: cannot create the file");
            Some((Mutex::new(std::io::BufWriter::with_capacity(1 << 20, f)), every))
        })
    }

    /// Whether calls are being recorded.
    pub fn active() -> bool {
        sink().is_some()
    }

    pub fn record(a: &[u8], g: &[u8], end: End, cap: usize) {
        let Some((out, every)) = sink() else { return };
        if !CALLS.fetch_add(1, Relaxed).is_multiple_of(*every) {
            return;
        }
        let (mode, edit_cost, drop) = match end {
            End::Free { edit_cost, drop } => (0u8, edit_cost, drop),
            End::Both => (1, 0, 0),
        };
        let mut rec = Vec::with_capacity(21 + a.len() + g.len());
        rec.push(mode);
        rec.extend_from_slice(&edit_cost.to_le_bytes());
        rec.extend_from_slice(&drop.to_le_bytes());
        rec.extend_from_slice(&(cap as u32).to_le_bytes());
        rec.extend_from_slice(&(a.len() as u32).to_le_bytes());
        rec.extend_from_slice(&(g.len() as u32).to_le_bytes());
        rec.extend_from_slice(a);
        rec.extend_from_slice(g);
        out.lock().unwrap().write_all(&rec).unwrap();
    }

    static POLISH: OnceLock<Option<Sink>> = OnceLock::new();
    static POLISHED: AtomicU64 = AtomicU64::new(0);

    /// A sample of the stretches aligned again with affine gap costs, for the same benchmark
    /// (`DNA_DUMP_POLISH=<file>`, one in `DNA_DUMP_EVERY`): read and genome codes, the band,
    /// and the longest gap the edit alignment had there.
    pub fn record_polish(a: &[u8], g: &[u8], band: usize, longest: u32) {
        let sink = POLISH.get_or_init(|| {
            let path = std::env::var_os("DNA_DUMP_POLISH")?;
            let every = std::env::var("DNA_DUMP_EVERY")
                .ok()
                .and_then(|v| v.parse().ok())
                .unwrap_or(16);
            let f = std::fs::File::create(path).expect("DNA_DUMP_POLISH: cannot create the file");
            Some((Mutex::new(std::io::BufWriter::with_capacity(1 << 20, f)), every))
        });
        let Some((out, every)) = sink else { return };
        if !POLISHED.fetch_add(1, Relaxed).is_multiple_of(*every) {
            return;
        }
        let mut rec = Vec::with_capacity(21 + a.len() + g.len());
        rec.push(2u8);
        rec.extend_from_slice(&(longest as i32).to_le_bytes());
        rec.extend_from_slice(&0i32.to_le_bytes());
        rec.extend_from_slice(&(band as u32).to_le_bytes());
        rec.extend_from_slice(&(a.len() as u32).to_le_bytes());
        rec.extend_from_slice(&(g.len() as u32).to_le_bytes());
        rec.extend_from_slice(a);
        rec.extend_from_slice(g);
        out.lock().unwrap().write_all(&rec).unwrap();
    }

    /// Working memory of [`polish`].
    #[derive(Default)]
    pub struct PolishScratch {
        ksw: ksw2rs::Aligner,
        small: crate::base::Small,
    }

    /// A recorded stretch (a [`Call`] of [`read`] whose `polish` is set) aligned as the
    /// mapper does: `own` with the plain banded table of this crate alone, otherwise that
    /// table with two gap costs for a stretch with a long gap and the vector kernel of
    /// `ksw2rs` for the rest. Returns whether an alignment was made.
    pub fn polish(c: &Call, own: bool, sc: &mut PolishScratch, ops: &mut Vec<u32>) -> bool {
        let longest = c.polish.unwrap();
        if own {
            return crate::base::window(&mut sc.small, &c.a, &c.g, c.cap, longest >= 10, ops);
        }
        (longest >= 10 && crate::base::window(&mut sc.small, &c.a, &c.g, 8, true, ops))
            || crate::base::affine(&mut sc.ksw, &c.a, &c.g, c.cap as i32, ops)
    }

    /// Writes out what is buffered (the program's end does not).
    pub fn flush() {
        for sink in [&SINK, &POLISH] {
            if let Some(Some((out, _))) = sink.get() {
                out.lock().unwrap().flush().unwrap();
            }
        }
    }

    /// The calls of a file written by [`record`].
    pub fn read(path: &std::path::Path) -> std::io::Result<Vec<Call>> {
        let mut f = std::io::BufReader::with_capacity(1 << 24, std::fs::File::open(path)?);
        let mut calls = Vec::new();
        let mut head = [0u8; 21];
        loop {
            match f.read_exact(&mut head) {
                Ok(()) => {}
                Err(e) if e.kind() == std::io::ErrorKind::UnexpectedEof => break,
                Err(e) => return Err(e),
            }
            let num = |k: usize| u32::from_le_bytes(head[k..k + 4].try_into().unwrap());
            let end = if head[0] == 0 {
                End::Free {
                    edit_cost: num(1) as i32,
                    drop: num(5) as i32,
                }
            } else {
                End::Both
            };
            let mut a = vec![0u8; num(13) as usize];
            let mut g = vec![0u8; num(17) as usize];
            f.read_exact(&mut a)?;
            f.read_exact(&mut g)?;
            calls.push(Call {
                a,
                g,
                end,
                cap: num(9) as usize,
                polish: (head[0] == 2).then(|| num(1)),
            });
        }
        Ok(calls)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A sequence of `n` base codes, and a copy with about one edit in `rate` (0: none).
    fn pair(n: usize, rate: u64, seed: u64) -> (Vec<u8>, Vec<u8>) {
        let mut x = seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1;
        let mut next = move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        let a: Vec<u8> = (0..n).map(|_| ((next() >> 20) & 3) as u8).collect();
        let mut g = Vec::with_capacity(n + n / 4);
        for &b in &a {
            if rate > 0 && (next() >> 16) % rate == 0 {
                match (next() >> 30) & 3 {
                    0 => g.push((b + 1) & 3),
                    1 => {}
                    _ => {
                        g.push(b);
                        g.push(((next() >> 9) & 3) as u8);
                    }
                }
            } else {
                g.push(b);
            }
        }
        (a, g)
    }

    fn packed(codes: &[u8]) -> Packed {
        let mut p = Packed::default();
        assert!(p.set(codes));
        p
    }

    type Outcome = (Option<(usize, usize, u32, bool)>, Vec<u32>, u64);

    fn old(a: &[u8], g: &[u8], end: End, cap: usize) -> Outcome {
        let (mut waves, mut ops) = (Vec::new(), vec![3 << 4 | M]);
        let r = reference(a, g, end, cap, &mut waves, &mut ops);
        (r, ops, waves.len() as u64)
    }

    /// The kernel on `a` and `g` set inside longer packed sequences, forward or backward.
    fn new(a: &[u8], g: &[u8], end: End, cap: usize, back: bool, sc: &mut Scratch) -> Outcome {
        let pad = |s: &[u8], before: usize| {
            let mut v: Vec<u8> = (0..before).map(|k| (k * 7 % 4) as u8).collect();
            if back {
                v.extend(s.iter().rev());
            } else {
                v.extend_from_slice(s);
            }
            v.extend((0..41).map(|k| (k * 5 % 4) as u8));
            v
        };
        let (ba, bg) = (a.len() % 37, g.len() % 71 + 3);
        let (pa, pg) = (packed(&pad(a, ba)), packed(&pad(g, bg)));
        fn side(p: &Packed, back: bool, before: usize, len: usize) -> Side<'_> {
            if back {
                p.backward(before, before + len)
            } else {
                p.forward(before, before + len)
            }
        }
        let mut ops = vec![3 << 4 | M];
        let r = extend(
            side(&pa, back, ba, a.len()),
            side(&pg, back, bg, g.len()),
            back,
            end,
            cap,
            sc,
            &mut ops,
        );
        // Every SIMD level the processor has gives the same, and so do sides with no room
        // to read past their bases (the last words of a genome).
        let cells = sc.cells;
        for level in lcp_core::simd::Level::ALL {
            if !lcp_core::simd::detected().includes(level) {
                continue;
            }
            let mut ops2 = vec![3 << 4 | M];
            let r2 = crate::at_level(level, || {
                extend(
                    side(&pa, back, ba, a.len()),
                    side(&pg, back, bg, g.len()),
                    back,
                    end,
                    cap,
                    sc,
                    &mut ops2,
                )
            });
            assert_eq!((r2, &ops2), (r, &ops), "{level:?}");
            assert!(a.is_empty() || g.is_empty() || sc.cells == cells);
        }
        {
            let tight = |codes: &[u8]| {
                let mut v: Vec<u8> = codes.to_vec();
                if back {
                    v.reverse();
                }
                let mut words = vec![0u64; v.len().div_ceil(32)];
                for (k, &b) in v.iter().enumerate() {
                    words[k / 32] |= (b as u64) << (2 * (k % 32));
                }
                words
            };
            let (wa, wg) = (tight(a), tight(g));
            fn side(w: &[u64], back: bool, len: usize) -> Side<'_> {
                Side {
                    words: w,
                    at: if back { len } else { 0 },
                    len,
                }
            }
            let mut ops2 = vec![3 << 4 | M];
            let r2 = extend(
                side(&wa, back, a.len()),
                side(&wg, back, g.len()),
                back,
                end,
                cap,
                sc,
                &mut ops2,
            );
            assert_eq!((r2, &ops2), (r, &ops), "tight");
        }
        sc.cells = cells;
        // (an empty side leaves the charge as it was)
        let cells = if a.is_empty() || g.is_empty() { 0 } else { sc.cells };
        (r, ops, cells)
    }

    #[test]
    fn packing_keeps_every_base_and_tells_other_symbols() {
        for n in [0usize, 1, 7, 8, 9, 31, 32, 33, 63, 64, 65, 200] {
            let codes = pair(n, 0, n as u64 + 3).0;
            let p = packed(&codes);
            let s = p.forward(0, n);
            for (i, &c) in codes.iter().enumerate() {
                assert_eq!(element::<false>(&s, i), c as usize);
                assert_eq!(element::<true>(&p.backward(0, n), n - 1 - i), c as usize);
            }
            for i in 0..n {
                let mut other = codes.clone();
                other[i] = 4;
                assert!(!Packed::default().set(&other));
            }
        }
    }

    #[test]
    fn packed_words_compare_as_bytes_do() {
        let (a, g) = pair(700, 9, 5);
        let (pa, pg) = (packed(&a), packed(&g));
        let naive = |i: usize, j: usize, max: usize| (0..max).take_while(|&l| a[i + l] == g[j + l]).count();
        let naive_back =
            |i: usize, j: usize, max: usize| (0..max).take_while(|&l| a[i - 1 - l] == g[j - 1 - l]).count();
        for i in (0..a.len()).step_by(3) {
            for j in (i.saturating_sub(40)..(i + 40).min(g.len())).step_by(7) {
                let max = (a.len() - i).min(g.len() - j);
                let (sa, sg) = (pa.forward(0, a.len()), pg.forward(0, g.len()));
                assert_eq!(common::<false, false>(&sa, &sg, i, j, max), naive(i, j, max));
                if roomy(&sa, false) && roomy(&sg, false) {
                    assert_eq!(common::<false, true>(&sa, &sg, i, j, max), naive(i, j, max));
                }
                let max = i.min(j);
                let (sa, sg) = (pa.backward(0, i), pg.backward(0, j));
                assert_eq!(common::<true, false>(&sa, &sg, 0, 0, max), naive_back(i, j, max));
                assert!(roomy(&sa, true) && roomy(&sg, true));
                assert_eq!(common::<true, true>(&sa, &sg, 0, 0, max), naive_back(i, j, max));
            }
        }
    }

    #[test]
    fn the_kernel_gives_the_alignment_of_the_byte_search() {
        let mut sc = Scratch::default();
        let mut seed = 0;
        for &n in &[1usize, 2, 31, 32, 33, 64, 100, 257, 512, 700] {
            for &rate in &[0u64, 3, 5, 8, 12, 20, 50, 200] {
                for rep in 0..6 {
                    seed += 1;
                    let (a, mut g) = pair(n, rate, seed);
                    // (the genome piece is longer than the read's, as an extension's is, or
                    // cut short, as at the end of a sequence)
                    match rep % 3 {
                        0 => g.extend(pair(n / 4 + 32, 0, seed + 1000).0),
                        1 => g.truncate(g.len() * 3 / 4 + 1),
                        _ => {}
                    }
                    for (edit_cost, drop) in [(8, 100), (3, 100), (4, 30)] {
                        let end = End::Free { edit_cost, drop };
                        let cap = n / edit_cost as usize + 16;
                        let want = old(&a, &g, end, cap);
                        for back in [false, true] {
                            assert_eq!(
                                new(&a, &g, end, cap, back, &mut sc),
                                want,
                                "free {n} {rate} {rep} {back}"
                            );
                        }
                    }
                    for cap in [0usize, 3, 10, 30, 115, 300] {
                        let want = old(&a, &g, End::Both, cap);
                        for back in [false, true] {
                            assert_eq!(
                                new(&a, &g, End::Both, cap, back, &mut sc),
                                want,
                                "both {n} {rate} {rep} {cap} {back}"
                            );
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn unrelated_and_lopsided_pieces_align_as_in_the_byte_search() {
        let mut sc = Scratch::default();
        for seed in 0..40u64 {
            let a = pair(50 + (seed as usize * 37) % 600, 0, seed + 1).0;
            let g = pair(30 + (seed as usize * 91) % 900, 0, seed + 77).0;
            for cap in [20usize, 115, 300] {
                let want = old(&a, &g, End::Both, cap);
                assert_eq!(new(&a, &g, End::Both, cap, seed % 2 == 0, &mut sc), want);
            }
            let end = End::Free {
                edit_cost: 6,
                drop: 100,
            };
            let want = old(&a, &g, end, a.len() / 6 + 16);
            assert_eq!(new(&a, &g, end, a.len() / 6 + 16, seed % 2 == 1, &mut sc), want);
        }
    }

    #[test]
    fn the_bit_vector_distance_is_the_fewest_edits() {
        let mut sc = Scratch::default();
        for seed in 0..60u64 {
            let n = 1 + (seed as usize * 53) % 400;
            let (a, g) = pair(n, [3, 6, 15, 60][seed as usize % 4], seed + 9);
            let (r, _, _) = old(&a, &g, End::Both, 2000);
            let (pa, pg) = (packed(&a), packed(&g));
            let d = distance::<false>(&pa.forward(0, a.len()), &pg.forward(0, g.len()), &mut sc);
            assert_eq!(d as u32, r.unwrap().2);
            let d = distance::<true>(&pa.backward(0, a.len()), &pg.backward(0, g.len()), &mut sc);
            assert_eq!(d as u32, r.unwrap().2);
        }
    }

    /// The runs of a wave counted by the NEON kernel are those of the plain loop: cells that
    /// are not reached, cells anywhere up to their limit, runs that end at once, at the
    /// limit, and after several words, forward and backward.
    #[cfg(target_arch = "aarch64")]
    #[test]
    fn the_neon_runs_are_those_of_the_plain_loop() {
        let mut x = 0x2545_f491_4f6c_dd1du64;
        let mut next = move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x >> 11
        };
        for round in 0..400u64 {
            // (few edits: long runs; a genome piece longer or shorter than the read's)
            let n = 20 + (next() % 400) as usize;
            let (ca, mut cg) = pair(n, [0, 4, 30, 200][(round % 4) as usize], round + 1);
            match round % 3 {
                0 => cg.extend(pair(60, 0, round + 500).0),
                1 => cg.truncate(cg.len() * 3 / 4 + 1),
                _ => {}
            }
            for back in [false, true] {
                let lay = |c: &[u8]| {
                    let mut v: Vec<u8> = (0..35).map(|k| (k * 7 % 4) as u8).collect();
                    if back {
                        v.extend(c.iter().rev());
                    } else {
                        v.extend_from_slice(c);
                    }
                    v.extend((0..41).map(|k| (k * 5 % 4) as u8));
                    packed(&v)
                };
                let (pa, pg) = (lay(&ca), lay(&cg));
                let (a, g) = if back {
                    (pa.backward(35, 35 + ca.len()), pg.backward(35, 35 + cg.len()))
                } else {
                    (pa.forward(35, 35 + ca.len()), pg.forward(35, 35 + cg.len()))
                };
                assert!(roomy(&a, back) && roomy(&g, back));
                let (m, top) = (ca.len() as i64, cg.len() as i64);
                for len in [1usize, 3, 7, 8, 9, 16, 21, 40] {
                    let k0 = (next() % 30) as i64 - 15;
                    let mut cur: Vec<i16> = (0..len as i64)
                        .map(|x| {
                            // (a cell that is reached: inside both sequences on its diagonal)
                            let k = k0 + x;
                            let (lo, lim) = ((-k).max(0), m.min(top - k));
                            match next() % 8 {
                                0 => NONE + (next() % 300) as i16,
                                _ if lo > lim => NONE,
                                1 => lim as i16,
                                2 => lo as i16,
                                _ => (lo + (next() % (lim - lo + 1) as u64) as i64) as i16,
                            }
                        })
                        .collect();
                    let mut want = cur.clone();
                    let (far, far_neon) = if back {
                        // SAFETY: the sides are roomy (asserted above).
                        (runs::<true, true>(&mut want, k0 as i32, &a, &g), unsafe {
                            runs_neon::<true>(&mut cur, k0 as i32, &a, &g)
                        })
                    } else {
                        (runs::<false, true>(&mut want, k0 as i32, &a, &g), unsafe {
                            runs_neon::<false>(&mut cur, k0 as i32, &a, &g)
                        })
                    };
                    assert_eq!(
                        (cur, far_neon),
                        (want, far),
                        "round {round} back {back} len {len}"
                    );
                }
            }
        }
    }

    /// Every SIMD level the processor has gives the wave of the plain loop. On aarch64 the
    /// one build of the loop is the NEON one, and this test compares it with a loop written
    /// cell by cell.
    #[test]
    fn every_simd_level_steps_a_wave_alike() {
        use lcp_core::simd::Level;
        let mut x = 88172645463325252u64;
        let mut next = move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        for len in [1usize, 2, 7, 15, 16, 17, 31, 32, 33, 63, 64, 65, 100, 255, 601] {
            for _ in 0..20 {
                let prev: Vec<i16> = (0..len + 2)
                    .map(|_| match next() % 8 {
                        0 => NONE,
                        1 => NONE + (next() % 300) as i16,
                        _ => (next() % 1000) as i16,
                    })
                    .collect();
                let m = (next() % 1000) as i16;
                let top = (next() % 1400) as i16;
                let want: Vec<i16> = (0..len)
                    .map(|x| {
                        let lim = m.min(top - x as i16);
                        let ok = |c: i16| if c > lim { NONE } else { c };
                        ok(prev[x + 1] + 1).max(ok(prev[x])).max(ok(prev[x + 2] + 1))
                    })
                    .collect();
                let mut got = vec![0i16; len];
                step_plain(&prev, &mut got, m, top);
                assert_eq!(got, want);
                for level in Level::ALL {
                    if lcp_core::simd::detected().includes(level) {
                        got.fill(0);
                        step_at(level, &prev, &mut got, m, top);
                        assert_eq!(got, want, "{level:?} {len}");
                    }
                }
            }
        }
    }
}
