//! LCP in the lcptools style: level-1 cores from local rules on the 2-bit alphabet, then
//! repeated deterministic coin tossing (DCT) and the same rules on the reduced alphabet.
//!
//! Core *boundaries* reproduce lcptools (BilkentCompGen/lcptools, `lps.c`) exactly; this is
//! checked by the differential test against `lcp-oracle-sys`. Labels differ by design:
//! lcptools labels are lossy summaries, ours are 64-bit hashes of the full content
//! (level 1: the bases; level k: the child labels and their relative offsets). Short level-1
//! cores (< 32 bases) are labelled by an invertible mix of their packed 2-bit codes, so they
//! never collide with each other; level-k labels fold child labels and offsets with a
//! multiply-rotate mix and a final avalanche.

use xxhash_rust::xxh3::xxh3_64_with_seed;

use crate::bits::{BitArena, dct_value_words, value_width};
use crate::encode::acgt_segments;
use crate::simd::{self, Level as SimdLevel};
use crate::{Core, Hierarchy, Level, Parser, ParserMeta};

/// Bumped whenever a change alters any parse or label.
pub const LCP_PARSER_VERSION: u32 = 3;

/// murmur3 fmix64: an invertible avalanche.
#[inline(always)]
fn fmix64(mut x: u64) -> u64 {
    x ^= x >> 33;
    x = x.wrapping_mul(0xff51_afd7_ed55_8ccd);
    x ^= x >> 33;
    x = x.wrapping_mul(0xc4ce_b9fe_1a85_ec53);
    x ^ (x >> 33)
}

/// A level-1 core with 2-bit codes `c`: its label, and its DCT bit string (2 bits per base,
/// last base lowest) appended to `bits` as one item.
#[inline(always)]
fn level1(c: &[u8], seed: u64, bits: &mut BitArena) -> u64 {
    level1_in(c, 0, c.len(), seed, bits)
}

/// Eight 2-bit codes, a byte each with the first in the highest byte, as 16 bits with the
/// first code highest.
#[inline(always)]
fn pack8(w: u64) -> u64 {
    let w = w & 0x0303_0303_0303_0303;
    let w = (w | (w >> 6)) & 0x000f_000f_000f_000f;
    let w = (w | (w >> 12)) & 0x0000_00ff_0000_00ff;
    (w | (w >> 24)) & 0xffff
}

/// [`level1`] of `codes[lo..hi]`. A core is a few bases long, so its codes are packed eight
/// at a time from one word of the sequence where the sequence has that many bytes left
/// (those past the core are read and dropped): a loop over a few bases ends at a different
/// count for every core, which a processor cannot foresee.
#[inline(always)]
fn level1_in(codes: &[u8], lo: usize, hi: usize, seed: u64, bits: &mut BitArena) -> u64 {
    let c = &codes[lo..hi];
    if c.len() < 32 {
        let mut x = 0u64;
        if c.len() <= 8 && lo + 8 <= codes.len() {
            let w = u64::from_be_bytes(codes[lo..lo + 8].try_into().unwrap());
            x = pack8(w) >> (16 - 2 * c.len());
        } else {
            for &b in c {
                x = (x << 2) | b as u64;
            }
        }
        bits.push_item(x, 2 * c.len() as u32);
        // A leading 1 marks the length: injective, and fmix64 is a bijection.
        fmix64((x | (1u64 << (2 * c.len()))) ^ seed)
    } else {
        for &b in c.iter().rev() {
            bits.push_bits(b as u64, 2);
        }
        bits.finish_item();
        xxh3_64_with_seed(c, seed)
    }
}

/// How many slots past the last item a vector kernel may write: it stores whole registers.
const SLACK: usize = 8;

/// The level-1 cores `spans` of `codes`: their labels, starts and (`ends`) ends appended to
/// `lv`, and (`strings`) their DCT bit strings to `bits`, all as [`level1_in`] gives them core
/// by core. Nearly every core is at most eight bases long, and those take one path with no
/// branch on their length or on where they lie: the word that holds the core is read from the
/// core's first base, or, for a core within eight bases of the end of the sequence, from the
/// last eight bases and shifted. Everything is written through pointers into space reserved
/// once; the rare longer cores are done again one by one afterwards.
#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn level1_all(
    simd: SimdLevel,
    codes: &[u8],
    spans: &[[u32; 2]],
    seed: u64,
    strings: bool,
    ends: bool,
    lv: &mut (Vec<u64>, Vec<u32>, Vec<u32>),
    bits: &mut BitArena,
) {
    let m = spans.len();
    let at = lv.0.len();
    debug_assert!(lv.1.len() == at && (!ends || lv.2.len() == at));
    lv.0.reserve(m + SLACK);
    lv.1.reserve(m + SLACK);
    if ends {
        lv.2.reserve(m + SLACK);
    }
    let first = bits.len();
    let (heads, lens) = if strings {
        bits.reserve_items(m + SLACK)
    } else {
        (std::ptr::null_mut(), std::ptr::null_mut())
    };
    // SAFETY: `at` is within each allocation (`lv.2` is not written unless `ends`).
    let out = unsafe {
        Level1Out {
            labels: lv.0.as_mut_ptr().add(at),
            starts: lv.1.as_mut_ptr().add(at),
            stops: if ends {
                lv.2.as_mut_ptr().add(at)
            } else {
                std::ptr::null_mut()
            },
            heads,
            lens,
        }
    };
    let long = match simd {
        // SAFETY: the CPU has the level's features (the caller's entry point is compiled for
        // them), the sequence has eight bases, and each output has room for `m + SLACK` items.
        #[cfg(target_arch = "x86_64")]
        SimdLevel::Avx512 if codes.len() >= 8 => unsafe { level1_avx512(codes, spans, seed, &out) },
        // SAFETY: each output has room for `m` items.
        _ => unsafe { level1_short(codes, spans, seed, &out) },
    };
    // SAFETY: `m` items were written to each.
    unsafe {
        if strings {
            bits.set_items(first + m);
        }
        lv.0.set_len(at + m);
        lv.1.set_len(at + m);
        if ends {
            lv.2.set_len(at + m);
        }
    }
    if long {
        level1_long(
            codes,
            spans,
            seed,
            &mut lv.0[at..],
            strings.then_some((bits, first)),
        );
    }
}

/// Where [`level1_all`] writes the cores (a null pointer: not wanted).
struct Level1Out {
    labels: *mut u64,
    starts: *mut u32,
    stops: *mut u32,
    /// Low word and length of each bit string.
    heads: *mut u64,
    lens: *mut u32,
}

/// [`level1_all`] of the cores of at most eight bases in a sequence of at least eight; says
/// whether there were others, for which it wrote a label and a bit string that mean nothing.
///
/// # Safety
/// Each output of `out` that is not null has room for `spans.len()` items.
#[inline(always)]
unsafe fn level1_short(codes: &[u8], spans: &[[u32; 2]], seed: u64, out: &Level1Out) -> bool {
    let n = codes.len();
    // The last place a whole word can be read from (unused if the sequence is shorter).
    let last = n.saturating_sub(8);
    let mut long = false;
    for (i, &[lo, hi]) in spans.iter().enumerate() {
        let (lo, hi) = (lo as usize, hi as usize);
        assert!(lo < hi && hi <= n);
        let len = hi - lo;
        let (mut x, mut label) = (0, 0);
        if len <= 8 && n >= 8 {
            let from = lo.min(last);
            // SAFETY: `from + 8 <= n`.
            let w =
                u64::from_be_bytes(unsafe { codes.as_ptr().add(from).cast::<[u8; 8]>().read_unaligned() });
            // (`lo - from < 8`: the core's first base goes to the highest byte)
            x = pack8(w << (8 * (lo - from))) >> (16 - 2 * len);
            // A leading 1 marks the length: injective, and fmix64 is a bijection.
            label = fmix64((x | (1u64 << (2 * len))) ^ seed);
        } else {
            long = true;
        }
        // SAFETY: as the caller guarantees.
        unsafe {
            if !out.heads.is_null() {
                out.heads.add(i).write(x);
                out.lens.add(i).write(2 * len as u32);
            }
            out.labels.add(i).write(label);
            out.starts.add(i).write(lo as u32);
            if !out.stops.is_null() {
                out.stops.add(i).write(hi as u32);
            }
        }
    }
    long
}

/// The cores [`level1_short`] and the vector kernels leave: each longer core's label into its
/// place in `labels`, and its bit string into its place among the items of `bits` that follow
/// the first `.1` (items are replaced in order, as the arena needs for its long ones).
#[cold]
#[inline(never)]
fn level1_long(
    codes: &[u8],
    spans: &[[u32; 2]],
    seed: u64,
    labels: &mut [u64],
    mut strings: Option<(&mut BitArena, usize)>,
) {
    let mut none = BitArena::default();
    for (i, &[lo, hi]) in spans.iter().enumerate() {
        if hi - lo <= 8 && codes.len() >= 8 {
            continue;
        }
        labels[i] = match &mut strings {
            Some((bits, first)) => {
                let all = bits.len();
                // SAFETY: fewer items than the arena holds; the push below writes item
                // `first + i` anew in its place, and the arena again holds `all` whole items.
                unsafe {
                    bits.set_items(*first + i);
                    let label = level1_in(codes, lo as usize, hi as usize, seed, bits);
                    bits.set_items(all);
                    label
                }
            }
            None => {
                none.clear();
                level1_in(codes, lo as usize, hi as usize, seed, &mut none)
            }
        };
    }
}

/// A 64-bit product of each lane with `c` (AVX-512 F has no such multiply).
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx512f")]
#[inline]
fn mul64_avx512(x: std::arch::x86_64::__m512i, c: u64) -> std::arch::x86_64::__m512i {
    use std::arch::x86_64::*;
    let (cl, ch) = (
        _mm512_set1_epi64((c & 0xffff_ffff) as i64),
        _mm512_set1_epi64((c >> 32) as i64),
    );
    // Low half times low half in full, and the two cross products' low halves on top.
    let ll = _mm512_mul_epu32(x, cl);
    let cross = _mm512_add_epi64(
        _mm512_mul_epu32(_mm512_srli_epi64::<32>(x), cl),
        _mm512_mul_epu32(x, ch),
    );
    _mm512_add_epi64(ll, _mm512_slli_epi64::<32>(cross))
}

/// [`fmix64`] of each lane.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx512f")]
#[inline]
fn fmix64_avx512(x: std::arch::x86_64::__m512i) -> std::arch::x86_64::__m512i {
    use std::arch::x86_64::*;
    let x = _mm512_xor_si512(x, _mm512_srli_epi64::<33>(x));
    let x = mul64_avx512(x, 0xff51_afd7_ed55_8ccd);
    let x = _mm512_xor_si512(x, _mm512_srli_epi64::<33>(x));
    let x = mul64_avx512(x, 0xc4ce_b9fe_1a85_ec53);
    _mm512_xor_si512(x, _mm512_srli_epi64::<33>(x))
}

/// [`level1_short`] eight cores a step: the eight words are gathered, each word's eight codes
/// are packed by two multiply-and-add steps (pairs, then fours) and a shift, and the labels
/// are mixed in 64-bit lanes.
///
/// # Safety
/// The CPU has AVX-512 F/BW/VL, `codes` has at least eight bases, every span lies in it, and
/// each output of `out` that is not null has room for `spans.len() + SLACK` items.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx512f,avx512bw,avx512vl")]
#[inline]
unsafe fn level1_avx512(codes: &[u8], spans: &[[u32; 2]], seed: u64, out: &Level1Out) -> bool {
    use std::arch::x86_64::*;
    let m = spans.len();
    let last = _mm512_set1_epi64((codes.len() - 8) as i64);
    let seed = _mm512_set1_epi64(seed as i64);
    let mut long = 0u8;
    let mut i = 0;
    while i < m {
        let k = if m - i >= 8 { 0xff } else { (1u8 << (m - i)) - 1 };
        // SAFETY: the lanes of `k` are spans; the others are not read.
        let v = unsafe { _mm512_maskz_loadu_epi64(k, spans.as_ptr().add(i).cast()) };
        let lo = _mm512_and_si512(v, _mm512_set1_epi64(0xffff_ffff));
        let hi = _mm512_srli_epi64::<32>(v);
        let len = _mm512_sub_epi64(hi, lo);
        let from = _mm512_min_epu64(lo, last);
        // SAFETY: `from + 8 <= codes.len()` in every lane.
        let w = unsafe {
            _mm512_mask_i64gather_epi64::<1>(_mm512_setzero_si512(), k, from, codes.as_ptr().cast())
        };
        // The core's first code to the lowest byte (`lo - from < 8`), two bits of each byte.
        let w = _mm512_srlv_epi64(w, _mm512_slli_epi64::<3>(_mm512_sub_epi64(lo, from)));
        let w = _mm512_and_si512(w, _mm512_set1_epi8(3));
        // Pairs of codes (the first times 4), fours (the first pair times 16), all eight (the
        // first four times 256): the first code highest.
        let pairs = _mm512_maddubs_epi16(w, _mm512_set1_epi16(0x0104));
        let fours = _mm512_madd_epi16(pairs, _mm512_set1_epi32(0x0001_0010));
        let all = _mm512_or_si512(_mm512_slli_epi64::<8>(fours), _mm512_srli_epi64::<32>(fours));
        let all = _mm512_and_si512(all, _mm512_set1_epi64(0xffff));
        // (a longer core shifts by more than a lane holds, which gives 0)
        let len2 = _mm512_add_epi64(len, len);
        let x = _mm512_srlv_epi64(all, _mm512_sub_epi64(_mm512_set1_epi64(16), len2));
        let marked = _mm512_or_si512(x, _mm512_sllv_epi64(_mm512_set1_epi64(1), len2));
        let label = fmix64_avx512(_mm512_xor_si512(marked, seed));
        // SAFETY: slots `i..i + 8` are within the `m + SLACK` of each output.
        unsafe {
            if !out.heads.is_null() {
                _mm512_storeu_si512(out.heads.add(i).cast(), x);
                _mm256_storeu_si256(out.lens.add(i).cast(), _mm512_cvtepi64_epi32(len2));
            }
            _mm512_storeu_si512(out.labels.add(i).cast(), label);
            _mm256_storeu_si256(out.starts.add(i).cast(), _mm512_cvtepi64_epi32(lo));
            if !out.stops.is_null() {
                _mm256_storeu_si256(out.stops.add(i).cast(), _mm512_cvtepi64_epi32(hi));
            }
        }
        long |= k & _mm512_cmpgt_epu64_mask(len, _mm512_set1_epi64(8));
        i += 8;
    }
    long != 0
}

/// Label of a level-k core from its children's (label, offset from the first child).
#[inline(always)]
fn label_k(children: impl Iterator<Item = (u64, u32)>, seed: u64) -> u64 {
    let mut h = seed;
    for (l, off) in children {
        h = (h ^ l).wrapping_mul(0x9e37_79b9_7f4a_7c15).rotate_left(29)
            ^ (off as u64).wrapping_mul(0xc2b2_ae3d_27d4_eb4f);
    }
    fmix64(h)
}

/// The cores `spans` of a level above the first, whose children are the cores `prev` (labels,
/// starts, ends) with the DCT values `vals.0` (cut to a byte each in `vals.1`, if they all fit
/// one): their labels, starts and (`ends`) ends into `next`, and (`strings`) their DCT bit
/// strings into `bits`, as [`label_k`] and [`BitArena::push_values`] give them core by core.
/// `next` and `bits` are empty; `odd` is scratch.
#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn levelk_all(
    simd: SimdLevel,
    prev: &(Vec<u64>, Vec<u32>, Vec<u32>),
    vals: (&[u64], Option<&[u8]>),
    spans: &[[u32; 2]],
    seed: u64,
    strings: bool,
    ends: bool,
    next: &mut (Vec<u64>, Vec<u32>, Vec<u32>),
    bits: &mut BitArena,
    odd: &mut Vec<u8>,
) {
    debug_assert!(next.0.is_empty() && next.1.is_empty() && next.2.is_empty() && bits.len() == 0);
    // Which batch kernel the level has for these cores, if any.
    // (every level has one: the vector kernel where the values fit a byte each, else the one
    // in plain registers)
    let batch = !spans.is_empty();
    #[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
    if batch {
        let m = spans.len();
        assert!(prev.1.len() == prev.0.len() && vals.0.len() >= prev.0.len());
        assert!(!ends || prev.2.len() == prev.0.len());
        next.0.reserve(m + SLACK);
        next.1.reserve(m + SLACK);
        if ends {
            next.2.reserve(m + SLACK);
        }
        let (heads, lens) = if strings {
            bits.reserve_items(m + SLACK)
        } else {
            (std::ptr::null_mut(), std::ptr::null_mut())
        };
        let out = Level1Out {
            labels: next.0.as_mut_ptr(),
            starts: next.1.as_mut_ptr(),
            stops: if ends {
                next.2.as_mut_ptr()
            } else {
                std::ptr::null_mut()
            },
            heads,
            lens,
        };
        odd.clear();
        odd.resize(m.div_ceil(8), 0);
        // SAFETY: the CPU has the level's features (the caller's entry point is compiled for
        // them); the level below has a core (it has the children of `m > 0` cores) and as
        // many starts, ends (if `ends`) and bytes as labels, with `SLACK` bytes more; each
        // output has room for `m + SLACK` items and `odd` a bit a core.
        #[cfg(target_arch = "x86_64")]
        let any = unsafe {
            match (simd, vals.1) {
                (SimdLevel::Avx512, Some(small)) => {
                    assert!(small.len() >= prev.0.len() + SLACK);
                    levelk_avx512(prev, small, spans, seed, &out, odd.as_mut_ptr())
                }
                _ => levelk_threes(prev, vals.0, spans, seed, &out, odd.as_mut_ptr()),
            }
        };
        // SAFETY: the level below has a core and as many starts, ends (if `ends`) and values
        // as labels; each output has room for `m` items and `odd` a bit a core.
        #[cfg(target_arch = "aarch64")]
        let any = unsafe { levelk_threes(prev, vals.0, spans, seed, &out, odd.as_mut_ptr()) };
        // SAFETY: `m` items were written to each.
        unsafe {
            if strings {
                bits.set_items(m);
            }
            next.0.set_len(m);
            next.1.set_len(m);
            if ends {
                next.2.set_len(m);
            }
        }
        if any {
            levelk_odd(
                prev,
                vals.0,
                spans,
                seed,
                &mut next.0,
                strings.then_some(bits),
                odd,
            );
        }
        return;
    }
    let _ = (simd, batch, &odd);
    next.0.extend(spans.iter().map(|&[lo, hi]| {
        let s0 = prev.1[lo as usize];
        label_k(
            (lo as usize..hi as usize).map(|j| (prev.0[j], prev.1[j] - s0)),
            seed,
        )
    }));
    next.1.extend(spans.iter().map(|&[lo, _]| prev.1[lo as usize]));
    if ends {
        // Core ends strictly increase at every level (each rule's core ends past the
        // previous core's end), so a core ends where its last child does (the caller checks
        // the order).
        next.2
            .extend(spans.iter().map(|&[_, hi]| prev.2[hi as usize - 1]));
    }
    if strings {
        for &[lo, hi] in spans {
            bits.push_values(&vals.0[lo as usize..hi as usize]);
        }
    }
}

/// The cores a vector kernel leaves (those with a bit in `odd`): each one's label into its
/// place in `labels`, and its bit string into its place among the items of `bits` (items are
/// replaced in order, as the arena needs for its long ones).
#[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
#[cold]
#[inline(never)]
fn levelk_odd(
    prev: &(Vec<u64>, Vec<u32>, Vec<u32>),
    vals: &[u64],
    spans: &[[u32; 2]],
    seed: u64,
    labels: &mut [u64],
    mut bits: Option<&mut BitArena>,
    odd: &[u8],
) {
    for (b, &set) in odd.iter().enumerate() {
        let mut set = set;
        while set != 0 {
            let i = 8 * b + set.trailing_zeros() as usize;
            set &= set - 1;
            let (lo, hi) = (spans[i][0] as usize, spans[i][1] as usize);
            let s0 = prev.1[lo];
            labels[i] = label_k((lo..hi).map(|j| (prev.0[j], prev.1[j] - s0)), seed);
            if let Some(bits) = &mut bits {
                let all = bits.len();
                // SAFETY: fewer items than the arena holds; the push below writes item `i`
                // anew in its place, and the arena again holds `all` whole items.
                unsafe {
                    bits.set_items(i);
                    bits.push_values(&vals[lo..hi]);
                    bits.set_items(all);
                }
            }
        }
    }
}

/// [`levelk_all`] eight cores a step, for cores of three children, which nearly all are (the
/// others get a bit in `odd`, a byte a step, and a label and a bit string that mean nothing;
/// returns whether there were any). The children's labels and starts are gathered and the
/// label is folded in 64-bit lanes. One gather of eight bytes holds a core's values: their
/// widths come from two table lookups on the half bytes, and the bit string is the three
/// values shifted together.
///
/// # Safety
/// The CPU has AVX-512 F/BW/VL. `prev` has a core, and as many starts and (if `out.stops` is
/// not null) ends as labels; `small` has as many bytes and `SLACK` more. Each output of `out`
/// that is not null has room for `spans.len() + SLACK` items, `odd` for a bit a span.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx512f,avx512bw,avx512vl")]
#[inline]
unsafe fn levelk_avx512(
    prev: &(Vec<u64>, Vec<u32>, Vec<u32>),
    small: &[u8],
    spans: &[[u32; 2]],
    seed: u64,
    out: &Level1Out,
    odd: *mut u8,
) -> bool {
    use std::arch::x86_64::*;
    const M: u64 = 0x9e37_79b9_7f4a_7c15;
    const C: u64 = 0xc2b2_ae3d_27d4_eb4f;
    let m = spans.len();
    // (no index leaves the level, whatever the spans are)
    let top = _mm512_set1_epi64(prev.0.len() as i64 - 1);
    let seed = _mm512_set1_epi64(seed as i64);
    let (cl, ch) = (
        _mm512_set1_epi64((C & 0xffff_ffff) as i64),
        _mm512_set1_epi64((C >> 32) as i64),
    );
    // Width of a value by its low half byte (at least 2) and by its high one (if not 0).
    let low_width = _mm512_broadcast_i32x4(_mm_setr_epi8(2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 4, 4, 4, 4));
    let high_width = _mm512_broadcast_i32x4(_mm_setr_epi8(0, 5, 6, 6, 7, 7, 7, 7, 8, 8, 8, 8, 8, 8, 8, 8));
    let nibble = _mm512_set1_epi8(0x0f);
    let byte = _mm512_set1_epi64(0xff);
    let mut any = 0u8;
    let mut i = 0;
    while i < m {
        let k = if m - i >= 8 { 0xff } else { (1u8 << (m - i)) - 1 };
        // SAFETY: the lanes of `k` are spans; the others are not read.
        let v = unsafe { _mm512_maskz_loadu_epi64(k, spans.as_ptr().add(i).cast()) };
        let lo = _mm512_and_si512(v, _mm512_set1_epi64(0xffff_ffff));
        let hi = _mm512_srli_epi64::<32>(v);
        let c0 = _mm512_min_epu64(lo, top);
        let c1 = _mm512_min_epu64(_mm512_add_epi64(lo, _mm512_set1_epi64(1)), top);
        let c2 = _mm512_min_epu64(_mm512_add_epi64(lo, _mm512_set1_epi64(2)), top);
        let zero = _mm512_setzero_si512();
        // SAFETY: every index is at most `top`, within the labels and the starts.
        let (l0, l1, l2, s0, s1, s2) = unsafe {
            let (labels, starts) = (prev.0.as_ptr().cast(), prev.1.as_ptr().cast());
            let z = _mm256_setzero_si256();
            (
                _mm512_mask_i64gather_epi64::<8>(zero, k, c0, labels),
                _mm512_mask_i64gather_epi64::<8>(zero, k, c1, labels),
                _mm512_mask_i64gather_epi64::<8>(zero, k, c2, labels),
                _mm512_mask_i64gather_epi32::<4>(z, k, c0, starts),
                _mm512_mask_i64gather_epi32::<4>(z, k, c1, starts),
                _mm512_mask_i64gather_epi32::<4>(z, k, c2, starts),
            )
        };
        // A child's offset from the first (below 2^32) times C.
        let first = _mm512_cvtepu32_epi64(s0);
        let offset = |s| {
            let o = _mm512_sub_epi64(_mm512_cvtepu32_epi64(s), first);
            _mm512_add_epi64(
                _mm512_mul_epu32(o, cl),
                _mm512_slli_epi64::<32>(_mm512_mul_epu32(o, ch)),
            )
        };
        let fold = |h, l| _mm512_rol_epi64::<29>(mul64_avx512(_mm512_xor_si512(h, l), M));
        // (the first child's offset is 0)
        let h = fold(seed, l0);
        let h = _mm512_xor_si512(fold(h, l1), offset(s1));
        let h = _mm512_xor_si512(fold(h, l2), offset(s2));
        let label = fmix64_avx512(h);
        // SAFETY: slots `i..i + 8` are within the `m + SLACK` of each output; the indices of
        // the gathers are at most `top`, and eight bytes from there are within `small`.
        unsafe {
            _mm512_storeu_si512(out.labels.add(i).cast(), label);
            _mm256_storeu_si256(out.starts.add(i).cast(), s0);
            if !out.stops.is_null() {
                // (a core ends where its last child does)
                let last = _mm512_min_epu64(_mm512_sub_epi64(hi, _mm512_set1_epi64(1)), top);
                let e =
                    _mm512_mask_i64gather_epi32::<4>(_mm256_setzero_si256(), k, last, prev.2.as_ptr().cast());
                _mm256_storeu_si256(out.stops.add(i).cast(), e);
            }
            if !out.heads.is_null() {
                let b = _mm512_mask_i64gather_epi64::<1>(zero, k, c0, small.as_ptr().cast());
                let w = _mm512_max_epu8(
                    _mm512_shuffle_epi8(low_width, _mm512_and_si512(b, nibble)),
                    _mm512_shuffle_epi8(high_width, _mm512_and_si512(_mm512_srli_epi16::<4>(b), nibble)),
                );
                // The last value lowest, each above the widths of those after it.
                let (v0, v1, v2) = (
                    _mm512_and_si512(b, byte),
                    _mm512_and_si512(_mm512_srli_epi64::<8>(b), byte),
                    _mm512_and_si512(_mm512_srli_epi64::<16>(b), byte),
                );
                let (w0, w1, w2) = (
                    _mm512_and_si512(w, byte),
                    _mm512_and_si512(_mm512_srli_epi64::<8>(w), byte),
                    _mm512_and_si512(_mm512_srli_epi64::<16>(w), byte),
                );
                let w21 = _mm512_add_epi64(w2, w1);
                let item = _mm512_or_si512(
                    v2,
                    _mm512_or_si512(_mm512_sllv_epi64(v1, w2), _mm512_sllv_epi64(v0, w21)),
                );
                _mm512_storeu_si512(out.heads.add(i).cast(), item);
                _mm256_storeu_si256(
                    out.lens.add(i).cast(),
                    _mm512_cvtepi64_epi32(_mm512_add_epi64(w21, w0)),
                );
            }
            let other = k & _mm512_cmpneq_epu64_mask(_mm512_sub_epi64(hi, lo), _mm512_set1_epi64(3));
            odd.add(i / 8).write(other);
            any |= other;
        }
        i += 8;
    }
    any != 0
}

/// [`levelk_all`] for cores of three children, which nearly all are, with no branch on a
/// core's number of children (the others get a bit in `odd`, a byte for every eight cores,
/// and a label and a bit string that mean nothing; returns whether there were any). NEON has
/// no multiply of 64-bit lanes and no load from many addresses, so a label is folded in plain
/// registers; but a core's label waits for nothing of the core before it, and with a loop
/// that ends at the same count for every core the processor works on many cores at once,
/// where a loop over the children ends at a count it cannot foresee. The bit string is the
/// three values shifted together; a core with a value too wide for that to fit a word is
/// left with the others.
///
/// # Safety
/// `prev` has a core, and as many starts and (if `out.stops` is not null) ends as labels;
/// `vals` has as many values. Each output of `out` that is not null has room for
/// `spans.len()` items, `odd` for a bit a span.
#[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
#[inline]
unsafe fn levelk_threes(
    prev: &(Vec<u64>, Vec<u32>, Vec<u32>),
    vals: &[u64],
    spans: &[[u32; 2]],
    seed: u64,
    out: &Level1Out,
    odd: *mut u8,
) -> bool {
    const M: u64 = 0x9e37_79b9_7f4a_7c15;
    const C: u64 = 0xc2b2_ae3d_27d4_eb4f;
    /// Three values below this take at most 63 bits together.
    const WIDE: u64 = 1 << 21;
    let m = spans.len();
    // (no index leaves the level, whatever the spans are)
    let top = prev.0.len() - 1;
    let (labels, starts, stops) = (prev.0.as_ptr(), prev.1.as_ptr(), prev.2.as_ptr());
    let fold = |h: u64, l: u64| (h ^ l).wrapping_mul(M).rotate_left(29);
    let offset = |s: u32, first: u32| (s.wrapping_sub(first) as u64).wrapping_mul(C);
    let mut any = 0u8;
    let mut i = 0;
    while i < m {
        let end = (i + 8).min(m);
        let mut other = 0u8;
        for (b, &[lo, hi]) in spans[i..end].iter().enumerate() {
            let (lo, hi, at) = (lo as usize, hi as usize, i + b);
            let (c0, c1, c2) = (lo.min(top), (lo + 1).min(top), (lo + 2).min(top));
            // SAFETY: every index is at most `top`, within the labels, the starts, the ends
            // (if they are read) and the values; slot `at` is within each output.
            unsafe {
                let (s0, s1, s2) = (*starts.add(c0), *starts.add(c1), *starts.add(c2));
                // (the first child's offset is 0)
                let h = fold(seed, *labels.add(c0));
                let h = fold(h, *labels.add(c1)) ^ offset(s1, s0);
                let h = fold(h, *labels.add(c2)) ^ offset(s2, s0);
                out.labels.add(at).write(fmix64(h));
                out.starts.add(at).write(s0);
                if !out.stops.is_null() {
                    // (a core ends where its last child does)
                    out.stops.add(at).write(*stops.add(hi.wrapping_sub(1).min(top)));
                }
                let mut wide = false;
                if !out.heads.is_null() {
                    let (v0, v1, v2) = (
                        *vals.get_unchecked(c0),
                        *vals.get_unchecked(c1),
                        *vals.get_unchecked(c2),
                    );
                    wide = (v0 | v1 | v2) >= WIDE;
                    // The last value lowest, each above the widths of those after it.
                    let (w0, w1, w2) = (value_width(v0), value_width(v1), value_width(v2));
                    let item = v2 | v1.wrapping_shl(w2) | v0.wrapping_shl(w2 + w1);
                    out.heads.add(at).write(item);
                    out.lens.add(at).write(w0 + w1 + w2);
                }
                other |= ((wide | (hi.wrapping_sub(lo) != 3)) as u8) << b;
            }
        }
        // SAFETY: a bit a span.
        unsafe { odd.add(i / 8).write(other) };
        any |= other;
        i = end;
    }
    any != 0
}

/// Reusable buffers for [`LcpParser::top_cores`], [`LcpParser::top_cores_codes`] and
/// [`LcpParser::top_starts_codes`].
#[derive(Default)]
pub struct ParseScratch {
    codes: Vec<u8>,
    /// Cores of the level being parsed as [first symbol, past the last one].
    spans: Vec<[u32; 2]>,
    vals: Vec<u64>,
    /// The same values a byte each (see [`dct_into`]).
    small: Vec<u8>,
    /// Which cores of a batch are still to be labelled one by one: a bit each.
    odd: Vec<u8>,
    bits: [BitArena; 2],
    /// Two levels (ping-pong): labels, starts, ends.
    lv: [(Vec<u64>, Vec<u32>, Vec<u32>); 2],
    /// A level below the top whose cores are wanted as well (0: none), and where they go
    /// ([`LcpParser::top_and_lower_cores`]).
    lower: u8,
    lower_out: Vec<(u64, u32, u32)>,
}

#[derive(Clone, Debug)]
pub struct LcpConfig {
    /// Global label seed, shared by index and reads.
    pub seed: u64,
    /// DCT iterations between levels (lcptools `DCT`, default 1).
    pub dct_iters: u8,
}

impl Default for LcpConfig {
    fn default() -> Self {
        LcpConfig {
            seed: 0x6c63_706d_6170,
            dct_iters: 1,
        }
    }
}

#[derive(Clone, Debug, Default)]
pub struct LcpParser {
    cfg: LcpConfig,
}

impl LcpParser {
    pub fn new(cfg: LcpConfig) -> Self {
        assert!(cfg.dct_iters >= 1, "at least one DCT iteration is required");
        LcpParser { cfg }
    }

    #[inline]
    fn level_seed(&self, level: u8) -> u64 {
        self.cfg.seed ^ (level as u64).wrapping_mul(0x9e37_79b9_7f4a_7c15)
    }

    /// Parse one run of 2-bit codes. Returns exactly `max_level` levels.
    fn parse_codes(&self, s: &[u8], max_level: u8) -> Vec<Level> {
        let mut levels: Vec<Level> = Vec::with_capacity(max_level as usize);
        if max_level == 0 {
            return levels;
        }

        // Level 1.
        let mut spans = Vec::with_capacity(s.len() / 2);
        parse_rules(s, |lo, hi| spans.push((lo, hi)));
        let seed1 = self.level_seed(1);
        let mut bits = BitArena::with_capacity(spans.len());
        let mut level = Level {
            cores: Vec::with_capacity(spans.len()),
            ctx_start: Vec::with_capacity(spans.len()),
        };
        for &(lo, hi) in &spans {
            level.cores.push(Core {
                label: level1(&s[lo..hi], seed1, &mut bits),
                start: lo as u32,
                end: hi as u32,
                child_lo: lo as u32,
                child_hi: hi as u32,
            });
            level.ctx_start.push(lo as u32);
        }
        levels.push(level);

        let d = self.cfg.dct_iters as usize;
        for k in 2..=max_level {
            let prev = levels.last().unwrap();
            let n = prev.cores.len();
            if n < d + 1 {
                levels.push(Level::default());
                continue;
            }
            let vals = dct(&bits, d);

            spans.clear();
            parse_rules(&vals[d..], |lo, hi| spans.push((lo + d, hi + d)));

            let seed = self.level_seed(k);
            let mut next_bits = BitArena::with_capacity(spans.len());
            let mut level = Level {
                cores: Vec::with_capacity(spans.len()),
                ctx_start: Vec::with_capacity(spans.len()),
            };
            for &(lo, hi) in &spans {
                let children = &prev.cores[lo..hi];
                // Child labels and offsets: the same children can overlap by different amounts
                // in different contexts, so labels alone would not determine the content.
                let label = label_k(
                    children.iter().map(|c| (c.label, c.start - children[0].start)),
                    seed,
                );
                level.cores.push(Core {
                    label,
                    start: children[0].start,
                    end: children.iter().map(|c| c.end).max().unwrap(),
                    child_lo: lo as u32,
                    child_hi: hi as u32,
                });
                // DCT replaced each core's start by that of the core `d` places to its left.
                level.ctx_start.push(prev.ctx_start[lo - d]);
                next_bits.push_values(&vals[lo..hi]);
            }
            levels.push(level);
            bits = next_bits;
        }
        levels
    }
}

/// Where a top-level parse appends its cores: as (label, start, end), or as (label, start),
/// for which the parser skips the ends.
trait TopOut {
    const ENDS: bool;
    /// Append the cores with these labels, starts and ends (empty unless `ENDS`), offset by `o`.
    fn extend_top(&mut self, labels: &[u64], starts: &[u32], ends: &[u32], o: u32);
}

impl TopOut for Vec<(u64, u32, u32)> {
    const ENDS: bool = true;
    #[inline(always)]
    fn extend_top(&mut self, labels: &[u64], starts: &[u32], ends: &[u32], o: u32) {
        self.extend(
            labels
                .iter()
                .zip(starts)
                .zip(ends)
                .map(|((&l, &s), &e)| (l, s + o, e + o)),
        );
    }
}

impl TopOut for Vec<(u64, u32)> {
    const ENDS: bool = false;
    #[inline(always)]
    fn extend_top(&mut self, labels: &[u64], starts: &[u32], _: &[u32], o: u32) {
        self.extend(labels.iter().zip(starts).map(|(&l, &s)| (l, s + o)));
    }
}

impl LcpParser {
    /// The level-`k` cores of `seq` as (label, start, end), appended to `out` in start order;
    /// identical to `parse(seq, k).level(k)` but without building the hierarchy, reusing the
    /// buffers in `sc`.
    pub fn top_cores(&self, seq: &[u8], k: u8, sc: &mut ParseScratch, out: &mut Vec<(u64, u32, u32)>) {
        self.top::<false, _>(seq, k, sc, out)
    }

    /// [`Self::top_cores`] of a sequence given as 2-bit codes (A=0, C=1, G=2, T=3; one run,
    /// no other bases): the same cores as for its ACGT spelling, without encoding it.
    pub fn top_cores_codes(
        &self,
        codes: &[u8],
        k: u8,
        sc: &mut ParseScratch,
        out: &mut Vec<(u64, u32, u32)>,
    ) {
        debug_assert!(codes.iter().all(|&c| c < 4));
        self.top::<true, _>(codes, k, sc, out)
    }

    /// [`Self::top_cores_codes`] as (label, start) only: the cores' ends are not computed.
    pub fn top_starts_codes(&self, codes: &[u8], k: u8, sc: &mut ParseScratch, out: &mut Vec<(u64, u32)>) {
        debug_assert!(codes.iter().all(|&c| c < 4));
        self.top::<true, _>(codes, k, sc, out)
    }

    /// [`Self::top_cores`], and the cores of the level `lower < k` as well, appended to
    /// `lower_out`: the same cores as `top_cores(seq, lower, ..)` gives, from the one parse.
    /// (A parse to level `k` computes every level below it on the way.)
    pub fn top_and_lower_cores(
        &self,
        seq: &[u8],
        k: u8,
        lower: u8,
        sc: &mut ParseScratch,
        out: &mut Vec<(u64, u32, u32)>,
        lower_out: &mut Vec<(u64, u32, u32)>,
    ) {
        assert!(lower >= 1 && lower < k);
        std::mem::swap(&mut sc.lower_out, lower_out);
        sc.lower = lower;
        self.top::<false, _>(seq, k, sc, out);
        sc.lower = 0;
        std::mem::swap(&mut sc.lower_out, lower_out);
    }

    /// `top_cores` (`seq` is ACGT text) or `top_cores_codes` (`CODES`: `seq` is codes), into
    /// either kind of output.
    #[inline(always)]
    fn top<const CODES: bool, O: TopOut>(&self, seq: &[u8], k: u8, sc: &mut ParseScratch, out: &mut O) {
        match simd::active() {
            #[cfg(target_arch = "x86_64")]
            SimdLevel::Avx512 => unsafe { self.top_cores_avx512::<CODES, O>(seq, k, sc, out) },
            #[cfg(target_arch = "x86_64")]
            SimdLevel::Avx2 => unsafe { self.top_cores_avx2::<CODES, O>(seq, k, sc, out) },
            // NEON is part of the aarch64 baseline: no entry point of its own.
            #[cfg(target_arch = "aarch64")]
            SimdLevel::Neon => self.top_cores_at::<CODES, O>(SimdLevel::Neon, seq, k, sc, out),
            _ => self.top_cores_at::<CODES, O>(SimdLevel::Scalar, seq, k, sc, out),
        }
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx512f,avx512bw,avx512vl,avx2,fma,bmi1,bmi2,popcnt,lzcnt")]
    fn top_cores_avx512<const CODES: bool, O: TopOut>(
        &self,
        seq: &[u8],
        k: u8,
        sc: &mut ParseScratch,
        out: &mut O,
    ) {
        self.top_cores_at::<CODES, O>(SimdLevel::Avx512, seq, k, sc, out)
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2,fma,bmi1,bmi2,popcnt,lzcnt")]
    fn top_cores_avx2<const CODES: bool, O: TopOut>(
        &self,
        seq: &[u8],
        k: u8,
        sc: &mut ParseScratch,
        out: &mut O,
    ) {
        self.top_cores_at::<CODES, O>(SimdLevel::Avx2, seq, k, sc, out)
    }

    #[inline(always)]
    fn top_cores_at<const CODES: bool, O: TopOut>(
        &self,
        simd: SimdLevel,
        seq: &[u8],
        k: u8,
        sc: &mut ParseScratch,
        out: &mut O,
    ) {
        if k == 0 {
            return;
        }
        if CODES {
            if !seq.is_empty() {
                self.segment_cores(simd, seq, 0, k, sc, out);
            }
            return;
        }
        let mut i = 0;
        while i < seq.len() {
            // Next maximal ACGT segment.
            while i < seq.len() && crate::encode::CODE[seq[i] as usize] == crate::encode::INVALID {
                i += 1;
            }
            let off = i;
            sc.codes.clear();
            while i < seq.len() {
                let c = crate::encode::CODE[seq[i] as usize];
                if c == crate::encode::INVALID {
                    break;
                }
                sc.codes.push(c);
                i += 1;
            }
            if sc.codes.is_empty() {
                continue;
            }
            let codes = std::mem::take(&mut sc.codes);
            self.segment_cores(simd, &codes, off as u32, k, sc, out);
            sc.codes = codes;
        }
    }

    /// The level-`k` cores (`k >= 1`) of one non-empty run of 2-bit codes that starts at `o` in
    /// the sequence, appended to `out`.
    #[inline(always)]
    fn segment_cores<O: TopOut>(
        &self,
        simd: SimdLevel,
        codes: &[u8],
        o: u32,
        k: u8,
        sc: &mut ParseScratch,
        out: &mut O,
    ) {
        let d = self.cfg.dct_iters as usize;
        // Level 1.
        sc.spans.clear();
        parse_spans(simd, codes, 0, &mut sc.spans);
        let seed1 = self.level_seed(1);
        let cur = &mut sc.lv[0];
        cur.0.clear();
        cur.1.clear();
        cur.2.clear();
        sc.bits[0].clear();
        // Bit strings feed the next level's DCT: none needed for the top level.
        level1_all(
            simd,
            codes,
            &sc.spans,
            seed1,
            k > 1,
            O::ENDS,
            cur,
            &mut sc.bits[0],
        );
        if O::ENDS && sc.lower == 1 {
            sc.lower_out.extend_top(&sc.lv[0].0, &sc.lv[0].1, &sc.lv[0].2, o);
        }
        let mut ci = 0; // index of the current level's buffers
        for level in 2..=k {
            let n = sc.lv[ci].0.len();
            let ni = 1 - ci;
            if n < d + 1 {
                sc.lv[ni].0.clear();
                sc.lv[ni].1.clear();
                sc.lv[ni].2.clear();
                ci = ni;
                break;
            }
            let small = dct_into(simd, &sc.bits[ci], d, &mut sc.vals, &mut sc.small);
            sc.spans.clear();
            // The cores of small values are the same scanned a byte a value, which is many
            // more values a vector compare.
            if small {
                parse_spans(simd, &sc.small[d..n], d, &mut sc.spans);
            } else {
                parse_spans(simd, &sc.vals[d..], d, &mut sc.spans);
            }
            let seed = self.level_seed(level);
            let (a, b) = sc.lv.split_at_mut(1);
            let (prev, next) = if ci == 0 {
                (&a[0], &mut b[0])
            } else {
                (&b[0], &mut a[0])
            };
            next.0.clear();
            next.1.clear();
            next.2.clear();
            let (ba, bb) = sc.bits.split_at_mut(1);
            let nbits = if ci == 0 { &mut bb[0] } else { &mut ba[0] };
            nbits.clear();
            let bytes = small.then_some(&sc.small[..]);
            levelk_all(
                simd,
                prev,
                (&sc.vals, bytes),
                &sc.spans,
                seed,
                level < k,
                O::ENDS,
                next,
                nbits,
                &mut sc.odd,
            );
            debug_assert!(next.2.windows(2).all(|w| w[0] < w[1]));
            ci = ni;
            if O::ENDS && sc.lower == level {
                sc.lower_out
                    .extend_top(&sc.lv[ci].0, &sc.lv[ci].1, &sc.lv[ci].2, o);
            }
        }
        let top = &sc.lv[ci];
        out.extend_top(&top.0, &top.1, &top.2, o);
    }
}

impl Parser for LcpParser {
    fn parse(&self, seq: &[u8], max_level: u8) -> Hierarchy {
        let mut h = Hierarchy {
            len: seq.len() as u32,
            levels: vec![Level::default(); max_level as usize],
        };
        for (off, codes) in acgt_segments(seq) {
            let seg = self.parse_codes(&codes, max_level);
            // Child indices of level k point into level k-1, so offset them by the number of
            // level k-1 cores already present.
            let before: Vec<u32> = h.levels.iter().map(|l| l.cores.len() as u32).collect();
            for (k, level) in seg.into_iter().enumerate() {
                let off = off as u32;
                let child_off = if k == 0 { off } else { before[k - 1] };
                let dst = &mut h.levels[k];
                dst.cores.extend(level.cores.into_iter().map(|c| Core {
                    start: c.start + off,
                    end: c.end + off,
                    child_lo: c.child_lo + child_off,
                    child_hi: c.child_hi + child_off,
                    ..c
                }));
                dst.ctx_start.extend(level.ctx_start.into_iter().map(|s| s + off));
            }
        }
        h
    }

    fn meta(&self) -> ParserMeta {
        ParserMeta {
            name: "lcp",
            version: LCP_PARSER_VERSION,
            seed: self.cfg.seed,
            dct_iters: self.cfg.dct_iters,
        }
    }
}

/// DCT values after `d` iterations. Entries `[d..]` are valid; the first `d` cores have no
/// left neighbour at some iteration and are dropped, as in lcptools.
fn dct(bits: &BitArena, d: usize) -> Vec<u64> {
    let mut vals = Vec::new();
    dct_into(SimdLevel::Scalar, bits, d, &mut vals, &mut Vec::new());
    vals
}

/// [`dct`] into `vals`, and into `small` the same values cut to a byte each (as many, and
/// [`SLACK`] zero bytes after them). Returns whether the bytes are the values: whether every
/// value is below 256, as nearly all are (a value is about twice the length of what two
/// neighbours' bit strings share).
fn dct_into(simd: SimdLevel, bits: &BitArena, d: usize, vals: &mut Vec<u64>, small: &mut Vec<u8>) -> bool {
    let n = bits.len();
    vals.clear();
    vals.reserve(n + SLACK);
    vals.resize(n, 0);
    small.clear();
    small.resize(n + SLACK, 0);
    let mut all = 0;
    if n > 1 {
        all = match simd {
            // SAFETY: the CPU has the level's features (the level is one the CPU supports),
            // and both have room for `n + 7` values.
            #[cfg(target_arch = "x86_64")]
            SimdLevel::Avx512 => unsafe { bits.dct_all_avx512(vals.as_mut_ptr(), small.as_mut_ptr()) },
            // SAFETY: both have room for `n - 1` values from the second on.
            #[cfg(target_arch = "aarch64")]
            SimdLevel::Neon => unsafe {
                bits.dct_all_neon(vals.as_mut_ptr().add(1), small.as_mut_ptr().add(1))
            },
            _ => bits.dct_all(&mut vals[1..], &mut small[1..n]),
        };
    }
    for t in 1..d {
        // Iteration t compresses cores i > t against their left neighbour's previous value.
        for i in (t + 1..n).rev() {
            let (l, r) = (vals[i - 1], vals[i]);
            vals[i] = dct_value_words(l, value_width(l), r, value_width(r));
        }
    }
    // (the bytes are of the first iteration)
    d == 1 && all < 256
}

/// The LCP core rules, shared by all levels (lcptools `parse1`/`parse3`). Calls
/// `emit(lo, hi)` for each core `[lo, hi)` over `s`, in order:
///
/// * RINT: a symbol, a run of length >= 2 of another symbol, and the symbol after the run
///   (skipped if the run reaches the end of `s`);
/// * LMIN: `s[i] > s[i+1] < s[i+2]`;
/// * LMAX: `s[i-1] <= s[i] < s[i+1] > s[i+2] >= s[i+3]`;
/// * SSEQ: fills the gap between consecutive cores, overlapping each by one symbol.
pub(crate) fn parse_rules<T: Ord>(s: &[T], mut emit: impl FnMut(usize, usize)) {
    let n = s.len();
    // End of the previous core; usize::MAX means "none yet" (no SSEQ before the first core).
    let mut prev_end = usize::MAX;
    let mut core = |lo: usize, hi: usize, prev_end: &mut usize| {
        if *prev_end < lo {
            emit(*prev_end - 1, lo + 1);
        }
        emit(lo, hi);
        *prev_end = hi;
    };

    let mut i = 0;
    while i + 2 < n {
        if s[i] == s[i + 1] {
            i += 1;
            continue;
        }
        if s[i + 1] == s[i + 2] {
            let mut t = i + 2;
            while t < n && s[t - 1] == s[t] {
                t += 1;
            }
            if t != n {
                core(i, t + 1, &mut prev_end);
                i += 1;
                continue;
            }
        }
        if s[i] > s[i + 1] && s[i + 1] < s[i + 2] {
            core(i, i + 3, &mut prev_end);
            i += 1;
            continue;
        }
        if i > 0
            && i + 3 < n
            && s[i] < s[i + 1]
            && s[i + 1] > s[i + 2]
            && s[i - 1] <= s[i]
            && s[i + 2] >= s[i + 3]
        {
            core(i, i + 3, &mut prev_end);
        }
        i += 1;
    }
}

/// Symbols [`parse_spans`] scans, with their vector mask kernels: a block of 64 interior
/// positions' LMIN/LMAX and run masks in a few vector compares.
pub(crate) trait Sym: Ord + Copy {
    /// The greatest symbol.
    const MAX: Self;
    /// (core, run, adjacent change) masks of positions `blk..blk + 64`, as the scalar pass computes them.
    ///
    /// # Safety
    /// The CPU has AVX-512 F/BW, and `s[blk - 1..blk + 67]` is in bounds.
    #[cfg(target_arch = "x86_64")]
    unsafe fn masks_avx512(s: &[Self], blk: usize) -> (u64, u64, u64);
    /// [`Sym::masks_avx512`] with AVX2.
    ///
    /// # Safety
    /// The CPU has AVX2, and `s[blk - 1..blk + 67]` is in bounds.
    #[cfg(target_arch = "x86_64")]
    unsafe fn masks_avx2(s: &[Self], blk: usize) -> (u64, u64, u64);
    /// [`Sym::masks_avx512`] with NEON.
    ///
    /// # Safety
    /// `s[blk - 1..blk + 67]` is in bounds.
    #[cfg(target_arch = "aarch64")]
    unsafe fn masks_neon(s: &[Self], blk: usize) -> (u64, u64, u64);
}

impl Sym for u8 {
    const MAX: u8 = u8::MAX;
    #[cfg(target_arch = "x86_64")]
    #[inline(always)]
    unsafe fn masks_avx512(s: &[u8], blk: usize) -> (u64, u64, u64) {
        // SAFETY: as the caller guarantees.
        unsafe { masks_u8(s, blk) }
    }
    #[cfg(target_arch = "x86_64")]
    #[inline(always)]
    unsafe fn masks_avx2(s: &[u8], blk: usize) -> (u64, u64, u64) {
        // SAFETY: as the caller guarantees.
        unsafe { masks_u8_avx2(s, blk) }
    }
    #[cfg(target_arch = "aarch64")]
    #[inline(always)]
    unsafe fn masks_neon(s: &[u8], blk: usize) -> (u64, u64, u64) {
        // SAFETY: as the caller guarantees (NEON is part of the aarch64 baseline).
        unsafe { masks_u8_neon(s, blk) }
    }
}

impl Sym for u64 {
    const MAX: u64 = u64::MAX;
    #[cfg(target_arch = "x86_64")]
    #[inline(always)]
    unsafe fn masks_avx512(s: &[u64], blk: usize) -> (u64, u64, u64) {
        // SAFETY: as the caller guarantees.
        unsafe { masks_u64(s, blk) }
    }
    #[cfg(target_arch = "x86_64")]
    #[inline(always)]
    unsafe fn masks_avx2(s: &[u64], blk: usize) -> (u64, u64, u64) {
        // SAFETY: as the caller guarantees.
        unsafe { masks_u64_avx2(s, blk) }
    }
    #[cfg(target_arch = "aarch64")]
    #[inline(always)]
    unsafe fn masks_neon(s: &[u64], blk: usize) -> (u64, u64, u64) {
        // SAFETY: as the caller guarantees (NEON is part of the aarch64 baseline).
        unsafe { masks_u64_neon(s, blk) }
    }
}

/// How [`spans_core`] computes a whole block's masks: the scalar loop, or a level's kernel.
trait Masks {
    /// Whether the level has a kernel for symbols `T` (a constant per instance).
    fn simd<T: Sym>() -> bool;
    /// # Safety
    /// `Self::simd::<T>()`, the CPU has the level's features, and `s[blk - 1..blk + 67]` is in
    /// bounds.
    unsafe fn masks<T: Sym>(s: &[T], blk: usize) -> (u64, u64, u64);
}

struct ScalarMasks;

#[cfg(target_arch = "x86_64")]
struct Avx2Masks;

#[cfg(target_arch = "x86_64")]
impl Masks for Avx2Masks {
    #[inline(always)]
    fn simd<T: Sym>() -> bool {
        true
    }
    #[inline(always)]
    unsafe fn masks<T: Sym>(s: &[T], blk: usize) -> (u64, u64, u64) {
        // SAFETY: as the caller guarantees.
        unsafe { T::masks_avx2(s, blk) }
    }
}

impl Masks for ScalarMasks {
    #[inline(always)]
    fn simd<T: Sym>() -> bool {
        false
    }
    unsafe fn masks<T: Sym>(_: &[T], _: usize) -> (u64, u64, u64) {
        unreachable!()
    }
}

#[cfg(target_arch = "x86_64")]
struct Avx512Masks;

#[cfg(target_arch = "x86_64")]
impl Masks for Avx512Masks {
    #[inline(always)]
    fn simd<T: Sym>() -> bool {
        true
    }
    #[inline(always)]
    unsafe fn masks<T: Sym>(s: &[T], blk: usize) -> (u64, u64, u64) {
        // SAFETY: as the caller guarantees.
        unsafe { T::masks_avx512(s, blk) }
    }
}

#[cfg(target_arch = "aarch64")]
struct NeonMasks;

#[cfg(target_arch = "aarch64")]
impl Masks for NeonMasks {
    #[inline(always)]
    fn simd<T: Sym>() -> bool {
        true
    }
    #[inline(always)]
    unsafe fn masks<T: Sym>(s: &[T], blk: usize) -> (u64, u64, u64) {
        // SAFETY: as the caller guarantees.
        unsafe { T::masks_neon(s, blk) }
    }
}

// Lanes hold positions i; vectors a..e load s[i - 1], s[i], ..., s[i + 3].
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx512f,avx512bw")]
#[inline]
unsafe fn masks_u8(s: &[u8], blk: usize) -> (u64, u64, u64) {
    use std::arch::x86_64::*;
    // SAFETY: s[blk - 1..blk + 67] is in bounds (caller).
    let ld = |o: usize| unsafe { _mm512_loadu_si512(s.as_ptr().add(blk + o - 1).cast()) };
    let (a, b, c, d, e) = (ld(0), ld(1), ld(2), ld(3), ld(4));
    let lmin = _mm512_cmpgt_epu8_mask(b, c) & _mm512_cmplt_epu8_mask(c, d);
    let lmax = _mm512_cmple_epu8_mask(a, b)
        & _mm512_cmplt_epu8_mask(b, c)
        & _mm512_cmpgt_epu8_mask(c, d)
        & _mm512_cmpge_epu8_mask(d, e);
    let run = _mm512_cmpneq_epu8_mask(b, c) & _mm512_cmpeq_epu8_mask(c, d);
    (lmin | lmax, run, !_mm512_cmpeq_epu8_mask(c, d))
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx512f")]
#[inline]
unsafe fn masks_u64(s: &[u64], blk: usize) -> (u64, u64, u64) {
    use std::arch::x86_64::*;
    let (mut core, mut run, mut changes) = (0u64, 0u64, 0u64);
    for g in 0..8 {
        // SAFETY: s[blk - 1..blk + 67] is in bounds (caller).
        let ld = |o: usize| unsafe { _mm512_loadu_si512(s.as_ptr().add(blk + 8 * g + o - 1).cast()) };
        let (a, b, c, d, e) = (ld(0), ld(1), ld(2), ld(3), ld(4));
        let lmin = _mm512_cmpgt_epu64_mask(b, c) & _mm512_cmplt_epu64_mask(c, d);
        let lmax = _mm512_cmple_epu64_mask(a, b)
            & _mm512_cmplt_epu64_mask(b, c)
            & _mm512_cmpgt_epu64_mask(c, d)
            & _mm512_cmpge_epu64_mask(d, e);
        let r = _mm512_cmpneq_epu64_mask(b, c) & _mm512_cmpeq_epu64_mask(c, d);
        core |= ((lmin | lmax) as u64) << (8 * g);
        run |= (r as u64) << (8 * g);
        changes |= (!_mm512_cmpeq_epu64_mask(c, d) as u64) << (8 * g);
    }
    (core, run, changes)
}

// [`masks_u8`] in two 32-byte halves: unsigned compares are signed ones after flipping the
// sign bits, and `movemask` gathers the lane bits.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[inline]
unsafe fn masks_u8_avx2(s: &[u8], blk: usize) -> (u64, u64, u64) {
    use std::arch::x86_64::*;
    let bias = _mm256_set1_epi8(i8::MIN);
    let half = |h: usize| {
        // SAFETY: s[blk - 1..blk + 67] is in bounds (caller).
        let ld = |o: usize| unsafe {
            _mm256_xor_si256(
                _mm256_loadu_si256(s.as_ptr().add(blk + 32 * h + o - 1).cast()),
                bias,
            )
        };
        let (a, b, c, d, e) = (ld(0), ld(1), ld(2), ld(3), ld(4));
        let gt = |x, y| _mm256_cmpgt_epi8(x, y);
        // LMIN: b > c < d. LMAX: a <= b < c > d >= e. Run: b != c == d.
        let lmin = _mm256_and_si256(gt(b, c), gt(d, c));
        let lmax = _mm256_andnot_si256(
            gt(a, b),
            _mm256_and_si256(gt(c, b), _mm256_andnot_si256(gt(e, d), gt(c, d))),
        );
        let run = _mm256_andnot_si256(_mm256_cmpeq_epi8(b, c), _mm256_cmpeq_epi8(c, d));
        let bits = |v| _mm256_movemask_epi8(v) as u32 as u64;
        (
            bits(_mm256_or_si256(lmin, lmax)),
            bits(run),
            bits(_mm256_cmpeq_epi8(c, d)),
        )
    };
    let ((c0, r0, e0), (c1, r1, e1)) = (half(0), half(1));
    (c0 | (c1 << 32), r0 | (r1 << 32), !(e0 | (e1 << 32)))
}

// [`masks_u64`] in sixteen groups of four 64-bit lanes, unsigned compares as for
// [`masks_u8_avx2`].
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[inline]
unsafe fn masks_u64_avx2(s: &[u64], blk: usize) -> (u64, u64, u64) {
    use std::arch::x86_64::*;
    let bias = _mm256_set1_epi64x(i64::MIN);
    let (mut core, mut run, mut changes) = (0u64, 0u64, 0u64);
    for g in 0..16 {
        // SAFETY: s[blk - 1..blk + 67] is in bounds (caller).
        let ld = |o: usize| unsafe {
            _mm256_xor_si256(
                _mm256_loadu_si256(s.as_ptr().add(blk + 4 * g + o - 1).cast()),
                bias,
            )
        };
        let (a, b, c, d, e) = (ld(0), ld(1), ld(2), ld(3), ld(4));
        let gt = |x, y| _mm256_cmpgt_epi64(x, y);
        let lmin = _mm256_and_si256(gt(b, c), gt(d, c));
        let lmax = _mm256_andnot_si256(
            gt(a, b),
            _mm256_and_si256(gt(c, b), _mm256_andnot_si256(gt(e, d), gt(c, d))),
        );
        let r = _mm256_andnot_si256(_mm256_cmpeq_epi64(b, c), _mm256_cmpeq_epi64(c, d));
        let bits = |v| _mm256_movemask_pd(_mm256_castsi256_pd(v)) as u64;
        core |= bits(_mm256_or_si256(lmin, lmax)) << (4 * g);
        run |= bits(r) << (4 * g);
        changes |= ((!bits(_mm256_cmpeq_epi64(c, d))) & 15) << (4 * g);
    }
    (core, run, changes)
}

/// [`masks_u8`] in four 16-byte NEON blocks. NEON has no movemask: each compare result
/// (0 or 0xff per byte) keeps its lane's bit within the byte's group of eight, and three
/// rounds of pairwise byte sums pack the 64 lanes into one word, lane i at bit i. The mask of
/// adjacent changes is given as on x86-64: with it the end of a run is one count of trailing
/// zeros, where without it every run is walked symbol by symbol.
#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn masks_u8_neon(s: &[u8], blk: usize) -> (u64, u64, u64) {
    use std::arch::aarch64::*;
    let weights: [u8; 16] = [1, 2, 4, 8, 16, 32, 64, 128, 1, 2, 4, 8, 16, 32, 64, 128];
    // SAFETY: 16 bytes.
    let w = unsafe { vld1q_u8(weights.as_ptr()) };
    let pack = |m: [uint8x16_t; 4]| {
        let (a, b) = (vandq_u8(m[0], w), vandq_u8(m[1], w));
        let (c, d) = (vandq_u8(m[2], w), vandq_u8(m[3], w));
        let x = vpaddq_u8(vpaddq_u8(a, b), vpaddq_u8(c, d));
        vgetq_lane_u64::<0>(vreinterpretq_u64_u8(vpaddq_u8(x, x)))
    };
    let (mut core, mut run, mut same) = ([vdupq_n_u8(0); 4], [vdupq_n_u8(0); 4], [vdupq_n_u8(0); 4]);
    for q in 0..4 {
        // SAFETY: s[blk - 1..blk + 67] is in bounds (caller); the last load ends there.
        let ld = |o: usize| unsafe { vld1q_u8(s.as_ptr().add(blk + 16 * q + o - 1)) };
        let (a, b, c, d, e) = (ld(0), ld(1), ld(2), ld(3), ld(4));
        let lmin = vandq_u8(vcgtq_u8(b, c), vcltq_u8(c, d));
        let lmax = vandq_u8(
            vandq_u8(vcleq_u8(a, b), vcltq_u8(b, c)),
            vandq_u8(vcgtq_u8(c, d), vcgeq_u8(d, e)),
        );
        core[q] = vorrq_u8(lmin, lmax);
        // b != c and c == d.
        same[q] = vceqq_u8(c, d);
        run[q] = vbicq_u8(same[q], vceqq_u8(b, c));
    }
    (pack(core), pack(run), !pack(same))
}

/// [`masks_u64`] with NEON, which holds two 64-bit symbols a register: too few to compare
/// each position with its four neighbours as the wider kernels do. Every test of the rules is
/// a comparison of two adjacent symbols, though, and each adjacent pair serves several
/// positions: the 67 pairs of the block are compared once (greater, equal), two pairs a
/// register, each result kept as one bit, and the masks are those bits shifted and combined.
#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn masks_u64_neon(s: &[u64], blk: usize) -> (u64, u64, u64) {
    use std::arch::aarch64::*;
    // Pair t is (s[blk - 1 + t], s[blk + t]): bit t of `gt` says the first is the greater,
    // of `eq` that they are equal.
    let first: [u64; 2] = [1, 2];
    // SAFETY: s[blk - 1..blk + 67] is in bounds (caller): the loads below read pairs 0..64,
    // the symbols s[blk - 1..blk + 64]; `first` holds two words.
    let (gt, eq) = unsafe {
        let p = s.as_ptr().add(blk - 1);
        let mut bit = vld1q_u64(first.as_ptr());
        let (mut gt, mut eq) = (vdupq_n_u64(0), vdupq_n_u64(0));
        for k in 0..32 {
            let (x, y) = (vld1q_u64(p.add(2 * k)), vld1q_u64(p.add(2 * k + 1)));
            gt = vorrq_u64(gt, vandq_u64(vcgtq_u64(x, y), bit));
            eq = vorrq_u64(eq, vandq_u64(vceqq_u64(x, y), bit));
            bit = vshlq_n_u64::<2>(bit);
        }
        (
            vgetq_lane_u64::<0>(gt) | vgetq_lane_u64::<1>(gt),
            vgetq_lane_u64::<0>(eq) | vgetq_lane_u64::<1>(eq),
        )
    };
    let (mut gt, mut eq) = (gt as u128, eq as u128);
    // (the three pairs past the 64th)
    for t in 64..67 {
        let (x, y) = (s[blk - 1 + t], s[blk + t]);
        gt |= ((x > y) as u128) << t;
        eq |= ((x == y) as u128) << t;
    }
    let lt = !(gt | eq);
    // Position j has pairs j..j + 4 around it: (before, it), (it, next), (next, the one
    // after), (the one after, the one after that). LMIN: it > next < the one after. LMAX:
    // before <= it < next > the one after >= the one after that. Run: it != next == the one
    // after.
    let lmin = (gt >> 1) & (lt >> 2);
    let lmax = !gt & (lt >> 1) & (gt >> 2) & !(lt >> 3);
    let run = !(eq >> 1) & (eq >> 2);
    ((lmin | lmax) as u64, run as u64, !(eq >> 2) as u64)
}

/// [`parse_rules`] in two phases per block of 64 positions: a branch-free pass computes which
/// positions start an LMIN/LMAX core or a run (RINT candidate) as bit masks, then a loop over
/// the set bits emits the cores and the SSEQ gap fillers between them. Positions that start
/// nothing cost no branch. Appends `[lo + add, hi + add]` to `spans` in `parse_rules` order.
///
/// Runs at `level` (which the CPU must support): the whole scan is compiled once per level,
/// so the block kernels inline into it.
pub(crate) fn parse_spans<T: Sym>(level: SimdLevel, s: &[T], add: usize, spans: &mut Vec<[u32; 2]>) {
    assert!(
        simd::detected().includes(level),
        "SIMD level {level} not supported"
    );
    match level {
        // SAFETY: the CPU has the level's features (asserted above).
        #[cfg(target_arch = "x86_64")]
        SimdLevel::Avx512 => unsafe { spans_avx512(s, add, spans) },
        #[cfg(target_arch = "x86_64")]
        SimdLevel::Avx2 => unsafe { spans_avx2(s, add, spans) },
        // NEON is part of the aarch64 baseline: no entry point of its own.
        #[cfg(target_arch = "aarch64")]
        SimdLevel::Neon => spans_core::<T, NeonMasks>(s, add, spans),
        _ => spans_core::<T, ScalarMasks>(s, add, spans),
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx512f,avx512bw,avx512vl,avx2,fma,bmi1,bmi2,popcnt,lzcnt")]
fn spans_avx512<T: Sym>(s: &[T], add: usize, spans: &mut Vec<[u32; 2]>) {
    spans_core::<T, Avx512Masks>(s, add, spans)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,fma,bmi1,bmi2,popcnt,lzcnt")]
fn spans_avx2<T: Sym>(s: &[T], add: usize, spans: &mut Vec<[u32; 2]>) {
    spans_core::<T, Avx2Masks>(s, add, spans)
}

/// The scalar pass over positions `blk..end` (at most 64): their (core, run, adjacent change)
/// masks.
#[inline(never)]
fn masks_edge<T: Sym>(s: &[T], blk: usize, end: usize) -> (u64, u64, u64) {
    let n = s.len();
    let (mut core, mut run, mut changes) = (0u64, 0u64, 0u64);
    for i in blk..end {
        let (a, b, c) = (s[i], s[i + 1], s[i + 2]);
        let (l, r) = (s[i.saturating_sub(1)], s[(i + 3).min(n - 1)]);
        // LMIN, or LMAX (needs a symbol on each side); exclusive with each other and RINT.
        let lmin = (a > b) & (b < c);
        let lmax = (i > 0) & (i + 3 < n) & (l <= a) & (a < b) & (b > c) & (c >= r);
        core |= ((lmin | lmax) as u64) << (i - blk);
        run |= (((a != b) & (b == c)) as u64) << (i - blk);
        changes |= ((b != c) as u64) << (i - blk);
    }
    (core, run, changes)
}

/// The masks of the block at `blk` where the sequence does not reach one symbol before it and
/// 67 from it (its first block and its last one, or all of a short sequence): the kernel runs
/// on a copy of the block that is filled up on both sides with the greatest symbol, and the
/// bits of positions past the last one that can start a core are dropped. The filling leaves
/// the masks as the rules give them: an LMAX needs a rise from its first symbol and a fall to
/// its third, and neither can be the greatest symbol if it is to have a neighbour that is not
/// below it there, so no LMAX is found at the first position or at the last.
///
/// # Safety
/// `M::simd::<T>()`, and the CPU has the level's features.
#[inline(always)]
unsafe fn masks_padded<T: Sym, M: Masks>(s: &[T], blk: usize) -> (u64, u64, u64) {
    let n = s.len();
    let mut buf = [T::MAX; 68];
    let (lo, hi) = (blk.saturating_sub(1), (blk + 67).min(n));
    let at = lo + 1 - blk;
    buf[at..at + hi - lo].copy_from_slice(&s[lo..hi]);
    // SAFETY: as the caller guarantees, and buf[0..68] is in bounds.
    let (core, run, changes) = unsafe { M::masks(&buf, 1) };
    let valid = n - 2 - blk;
    let keep = if valid >= 64 {
        u64::MAX
    } else {
        (1u64 << valid) - 1
    };
    (core & keep, run & keep, changes & keep)
}

#[inline(always)]
fn spans_core<T: Sym, M: Masks>(s: &[T], add: usize, spans: &mut Vec<[u32; 2]>) {
    let n = s.len();
    if n < 3 {
        return;
    }
    let m = n - 2;
    // (positions are kept in 32 bits, as the cores' starts and ends are)
    assert!(n <= u32::MAX as usize - add, "sequence too long");
    // At most two spans per position.
    spans.reserve(2 * n);
    let first = spans.spare_capacity_mut().as_mut_ptr().cast::<[u32; 2]>();
    // Where the next span goes. The end of the previous core and the positions written carry
    // `add` already; `usize::MAX` is "no core yet" (it is below no position).
    let mut out = first;
    let mut prev_end = usize::MAX;
    // SAFETY (of both uses): each position of the sequence writes at most two of the `2 * n`
    // reserved slots: the gap filler before its core, kept only if there is a gap, and the
    // core.
    macro_rules! emit {
        ($i:expr, $hi:expr) => {
            unsafe {
                out.write([prev_end.wrapping_sub(1) as u32, ($i + 1) as u32]);
                out = out.add((prev_end < $i) as usize);
                out.write([$i as u32, $hi as u32]);
                out = out.add(1);
            }
            prev_end = $hi;
        };
    }
    // The start of a run's core whose end the blocks so far have not shown (`usize::MAX`:
    // none). No core starts inside a run, so it is still the next core to emit.
    let mut open = usize::MAX;
    let mut blk = 0;
    while blk < m {
        // Whole interior blocks (every position has a symbol before it and three after it
        // in the sequence) straight from the sequence, the others from a copy.
        let (core, run, changes) = if !M::simd::<T>() {
            masks_edge(s, blk, (blk + 64).min(m))
        } else if blk != 0 && blk + 67 <= n {
            // SAFETY: the CPU has the level's features (the caller's entry point is
            // compiled for them), and s[blk - 1..blk + 67] is in bounds.
            unsafe { M::masks(s, blk) }
        } else {
            // SAFETY: as above.
            unsafe { masks_padded::<T, M>(s, blk) }
        };
        let at = blk + add;
        blk += 64;
        if open != usize::MAX {
            if changes == 0 {
                // (the run goes on through this block)
                continue;
            }
            // The run ends at the first change: its core takes the symbol after it.
            let hi = at + changes.trailing_zeros() as usize + 3;
            emit!(open, hi);
            open = usize::MAX;
        }
        // A core's bit is at or below a change (at a local extremum s[i+1] differs from
        // s[i+2], so the first change is at the bit itself; for a run it is at the run's
        // end), except for a run, the last of the block, that ends in a later block or
        // reaches the end of the sequence (such a run has no right flank and is no core).
        let shown = u64::MAX.checked_shr(changes.leading_zeros()).unwrap_or(0);
        let late = (core | run) & !shown;
        let mut bits = (core | run) & shown;
        while bits != 0 {
            let j = bits.trailing_zeros();
            bits &= bits - 1;
            let i = at + j as usize;
            let hi = i + (changes >> j).trailing_zeros() as usize + 3;
            emit!(i, hi);
        }
        if late != 0 {
            debug_assert!(late & (late - 1) == 0 && late & !run == 0);
            open = at + late.trailing_zeros() as usize;
        }
    }
    // SAFETY: the slots from `first` up to `out` were written, all within the reserve.
    unsafe {
        let cnt = out.offset_from(first) as usize;
        spans.set_len(spans.len() + cnt);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_level1_core_packed_by_the_word_is_the_one_packed_by_the_base() {
        // (codes 4 beside the cores: what lies past a core in the word is dropped)
        let mut x = 0x2545_f491_4f6c_dd1du64;
        let codes: Vec<u8> = (0..64)
            .map(|k| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                if k % 11 == 10 { 4 } else { (x >> 40) as u8 & 3 }
            })
            .collect();
        for lo in 0..codes.len() {
            for hi in lo + 1..=codes.len().min(lo + 40) {
                if codes[lo..hi].contains(&4) {
                    continue;
                }
                let (mut a, mut b) = (BitArena::default(), BitArena::default());
                let mut slow = 0u64;
                for &c in &codes[lo..hi] {
                    slow = (slow << 2) | c as u64;
                }
                let got = level1_in(&codes, lo, hi, 7, &mut a);
                let own = level1(&codes[lo..hi], 7, &mut b);
                assert_eq!(got, own, "{lo}..{hi}");
                if hi - lo < 32 {
                    assert_eq!(got, fmix64((slow | (1u64 << (2 * (hi - lo)))) ^ 7), "{lo}..{hi}");
                }
                // (the bit strings too: each against the same second item)
                a.push_item(0x1b, 6);
                b.push_item(0x1b, 6);
                assert_eq!(a.dct(1), b.dct(1), "{lo}..{hi}");
            }
        }
    }

    proptest::proptest! {
        /// Every level labels a batch of level-1 cores as the cores are labelled one by one:
        /// labels, starts, ends and bit strings, for short cores, long ones and those at the
        /// end of the sequence, after items that are there already.
        #[test]
        fn level1_batch_equals_single(
            codes in proptest::collection::vec(0u8..4, 1..200),
            cores in proptest::collection::vec((0usize..200, proptest::sample::select(vec![1usize, 2, 3, 3, 3, 4, 4, 5, 6, 7, 8, 8, 9, 12, 31, 32, 33, 70])), 0..40),
            strings in proptest::prelude::any::<bool>(),
            ends in proptest::prelude::any::<bool>(),
        ) {
            let n = codes.len();
            let spans: Vec<[u32; 2]> = cores
                .iter()
                .map(|&(lo, len)| (lo % n, len))
                .map(|(lo, len)| [lo as u32, (lo + len).min(n) as u32])
                .collect();
            let mut want = (vec![5u64], vec![6u32], if ends { vec![7u32] } else { vec![] });
            let mut want_bits = BitArena::default();
            want_bits.push_item(0x1b, 6);
            for &[lo, hi] in &spans {
                let mut none = BitArena::default();
                let bits = if strings { &mut want_bits } else { &mut none };
                want.0.push(level1_in(&codes, lo as usize, hi as usize, 9, bits));
                want.1.push(lo);
                if ends {
                    want.2.push(hi);
                }
            }
            for level in crate::simd::supported() {
                let mut got = (vec![5u64], vec![6u32], if ends { vec![7u32] } else { vec![] });
                let mut bits = BitArena::default();
                bits.push_item(0x1b, 6);
                level1_at(level, &codes, &spans, 9, strings, ends, &mut got, &mut bits);
                proptest::prop_assert_eq!(&got, &want, "{}", level);
                proptest::prop_assert_eq!(bits.parts(), want_bits.parts(), "{}", level);
            }
        }
    }

    proptest::proptest! {
        /// Every level labels a batch of cores of a higher level as the plain loops do: labels,
        /// starts, ends and bit strings, for cores of three children and of other numbers, for
        /// values of every width (bit strings past a word among them), and for values that
        /// do not fit a byte.
        #[test]
        fn levelk_batch_equals_single(
            below in proptest::collection::vec((proptest::prelude::any::<u64>(), 1u32..50, 1u32..9, proptest::sample::select(vec![0u64, 1, 2, 3, 3, 4, 5, 7, 8, 15, 16, 31, 77, 128, 255])), 3..120),
            cores in proptest::collection::vec((0usize..120, proptest::sample::select(vec![3usize, 3, 3, 3, 3, 3, 4, 4, 5, 2, 1, 9, 30])), 0..50),
            wide in proptest::sample::select(vec![0u64, 0, 0, 256, 1 << 40]),
            strings in proptest::prelude::any::<bool>(),
            ends in proptest::prelude::any::<bool>(),
        ) {
            let np = below.len();
            let mut prev = (Vec::new(), Vec::new(), Vec::new());
            let (mut start, mut vals) = (0, Vec::new());
            for &(label, step, len, v) in &below {
                start += step;
                prev.0.push(label);
                prev.1.push(start);
                prev.2.push(start + len);
                vals.push(v);
            }
            vals[np / 2] += wide;
            let mut small: Vec<u8> = vals.iter().map(|&v| v as u8).collect();
            small.extend([0; SLACK]);
            let bytes = (wide == 0).then_some(&small[..]);
            let spans: Vec<[u32; 2]> = cores
                .iter()
                .map(|&(lo, len)| (lo % np, len))
                .map(|(lo, len)| [lo as u32, (lo + len).min(np) as u32])
                .collect();
            let batch = |level| {
                let mut next = (Vec::new(), Vec::new(), Vec::new());
                let mut bits = BitArena::default();
                let mut odd = vec![0xff; 3];
                assert!(simd::detected().includes(level));
                levelk_all(level, &prev, (&vals, bytes), &spans, 11, strings, ends, &mut next, &mut bits, &mut odd);
                (next, bits)
            };
            let (want, want_bits) = batch(SimdLevel::Scalar);
            // (the plain loops themselves, against the definitions)
            for (i, &[lo, hi]) in spans.iter().enumerate() {
                let (lo, hi) = (lo as usize, hi as usize);
                let label = label_k((lo..hi).map(|j| (prev.0[j], prev.1[j] - prev.1[lo])), 11);
                proptest::prop_assert_eq!((want.0[i], want.1[i]), (label, prev.1[lo]));
                proptest::prop_assert!(!ends || want.2[i] == prev.2[hi - 1]);
            }
            proptest::prop_assert_eq!(want_bits.len(), if strings { spans.len() } else { 0 });
            // (and the bit strings against the values pushed core by core)
            let mut plain = BitArena::default();
            if strings {
                for &[lo, hi] in &spans {
                    plain.push_values(&vals[lo as usize..hi as usize]);
                }
            }
            proptest::prop_assert_eq!(want_bits.parts(), plain.parts());
            for level in crate::simd::supported() {
                let (got, bits) = batch(level);
                proptest::prop_assert_eq!(&got, &want, "{}", level);
                proptest::prop_assert_eq!(bits.parts(), want_bits.parts(), "{}", level);
            }
        }
    }

    /// With two DCT iterations the values of a level are not kept as bytes: the parse
    /// without the hierarchy, which then scans and labels the wide values, still equals the
    /// one with it.
    #[test]
    fn two_dct_iterations_parse_alike() {
        let p = LcpParser::new(LcpConfig {
            dct_iters: 2,
            ..LcpConfig::default()
        });
        let mut x = 0x2545_f491_4f6c_dd1du64;
        let mut sc = ParseScratch::default();
        for n in [0, 5, 40, 300, 3000] {
            let seq: Vec<u8> = (0..n)
                .map(|_| {
                    x ^= x << 13;
                    x ^= x >> 7;
                    x ^= x << 17;
                    b"AACGTTTG"[(x >> 40) as usize % 8]
                })
                .collect();
            for k in 1..=4 {
                let want: Vec<(u64, u32, u32)> = p
                    .parse(&seq, k)
                    .level(k)
                    .iter()
                    .map(|c| (c.label, c.start, c.end))
                    .collect();
                let mut got = Vec::new();
                p.top_cores(&seq, k, &mut sc, &mut got);
                assert_eq!(got, want, "{n} bases, level {k}");
                assert!(n < 3000 || !got.is_empty());
            }
        }
    }

    /// [`level1_all`] at `level`.
    #[allow(clippy::too_many_arguments)]
    fn level1_at(
        level: SimdLevel,
        codes: &[u8],
        spans: &[[u32; 2]],
        seed: u64,
        strings: bool,
        ends: bool,
        lv: &mut (Vec<u64>, Vec<u32>, Vec<u32>),
        bits: &mut BitArena,
    ) {
        // (the kernels are compiled for their features wherever they are called from)
        assert!(simd::detected().includes(level));
        level1_all(level, codes, spans, seed, strings, ends, lv, bits)
    }

    fn spans(s: &[u8]) -> Vec<(usize, usize)> {
        let codes: Vec<u8> = s.iter().map(|&b| crate::encode::CODE[b as usize]).collect();
        let mut v = Vec::new();
        parse_rules(&codes, |lo, hi| v.push((lo, hi)));
        v
    }

    /// The block masks by `level`'s kernel for `T`, called directly (`None` if the level scans
    /// `T` in the scalar loop).
    fn masks_at<T: Sym>(level: SimdLevel, s: &[T], blk: usize) -> Option<(u64, u64, u64)> {
        assert!(simd::detected().includes(level) && blk > 0 && blk + 67 <= s.len());
        match level {
            // SAFETY: the CPU supports the level (asserted above), and s[blk - 1..blk + 67] is
            // in bounds.
            #[cfg(target_arch = "x86_64")]
            SimdLevel::Avx512 => Some(unsafe { T::masks_avx512(s, blk) }),
            #[cfg(target_arch = "x86_64")]
            SimdLevel::Avx2 => Some(unsafe { T::masks_avx2(s, blk) }),
            #[cfg(target_arch = "aarch64")]
            SimdLevel::Neon => Some(unsafe { T::masks_neon(s, blk) }),
            _ => None,
        }
    }

    /// The scalar scan's masks of the whole block `blk..blk + 64`.
    fn masks_scalar<T: Sym>(s: &[T], blk: usize) -> (u64, u64, u64) {
        let (mut core, mut run, mut changes) = (0u64, 0u64, 0u64);
        for i in blk..blk + 64 {
            let (l, a, b, c, r) = (s[i - 1], s[i], s[i + 1], s[i + 2], s[i + 3]);
            core |= ((((a > b) & (b < c)) | ((l <= a) & (a < b) & (b > c) & (c >= r))) as u64) << (i - blk);
            changes |= ((b != c) as u64) << (i - blk);
            run |= (((a != b) & (b == c)) as u64) << (i - blk);
        }
        (core, run, changes)
    }

    /// Every length around the block sizes, on alphabets of two to four symbols (runs,
    /// extrema and ties in every position of the first, the inner and the last block).
    #[test]
    fn every_length_equals_rules() {
        let mut x = 0x2545_f491_4f6c_dd1du64;
        let mut next = move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x >> 33
        };
        for n in 0..420usize {
            for symbols in [2u64, 3, 4] {
                for _ in 0..6 {
                    let b: Vec<u8> = (0..n).map(|_| (next() % symbols) as u8).collect();
                    // (wide values that differ only in their high or their low bits)
                    let w: Vec<u64> = b
                        .iter()
                        .map(|&c| [1, 1 << 63, (1 << 63) + 1, u64::MAX][c as usize])
                        .collect();
                    let (mut want_b, mut want_w) = (Vec::new(), Vec::new());
                    parse_rules(&b, |lo, hi| want_b.push([lo as u32, hi as u32]));
                    parse_rules(&w, |lo, hi| want_w.push([lo as u32 + 2, hi as u32 + 2]));
                    for level in crate::simd::supported() {
                        let (mut got_b, mut got_w) = (Vec::new(), Vec::new());
                        parse_spans(level, &b, 0, &mut got_b);
                        parse_spans(level, &w, 2, &mut got_w);
                        assert_eq!(got_b, want_b, "{n} symbols of {symbols} at {level}");
                        assert_eq!(got_w, want_w, "{n} wide symbols of {symbols} at {level}");
                    }
                }
            }
        }
    }

    #[test]
    fn runs_ending_across_mask_boundaries() {
        for end in [126, 127, 128, 129, 130, 191, 200] {
            let mut bases = vec![1u8; 200];
            bases[70..end].fill(2);
            let mut want = Vec::new();
            parse_rules(&bases, |lo, hi| want.push([lo as u32, hi as u32]));
            for level in crate::simd::supported() {
                let mut got = Vec::new();
                parse_spans(level, &bases, 0, &mut got);
                assert_eq!(got, want);
            }
        }
    }

    /// The masks of the block at `blk` by `level`'s kernel on a filled-up copy, as the scan
    /// takes its edge blocks (`None` if the level scans `T` in the scalar loop).
    fn masks_padded_at<T: Sym>(level: SimdLevel, s: &[T], blk: usize) -> Option<(u64, u64, u64)> {
        assert!(simd::detected().includes(level) && blk + 2 < s.len());
        match level {
            // SAFETY: the CPU supports the level (asserted above).
            #[cfg(target_arch = "x86_64")]
            SimdLevel::Avx512 => Some(unsafe { masks_padded::<T, Avx512Masks>(s, blk) }),
            #[cfg(target_arch = "x86_64")]
            SimdLevel::Avx2 => Some(unsafe { masks_padded::<T, Avx2Masks>(s, blk) }),
            #[cfg(target_arch = "aarch64")]
            SimdLevel::Neon => Some(unsafe { masks_padded::<T, NeonMasks>(s, blk) }),
            _ => None,
        }
    }

    proptest::proptest! {
        /// Every level's vector masks (cores, runs and adjacent changes, each of them) equal
        /// the scalar scan's, on whole blocks and on the filled-up blocks of the edges: over
        /// all byte values and across the u64 range, and over alphabets of two to four
        /// symbols, where runs are common. Every vector level has a kernel for both kinds
        /// of symbol, and the test fails if one is not run.
        #[test]
        fn masks_equal_scalar(
            s in proptest::collection::vec(proptest::prelude::any::<u8>(), 68..300),
            at in 1usize..300,
            hi in proptest::collection::vec(proptest::sample::select(vec![0u64, 1, (1 << 63) - 1, 1 << 63, u64::MAX - 1, u64::MAX]), 300),
            symbols in proptest::sample::select(vec![0u8, 2, 3, 4]),
            short in 3usize..70,
        ) {
            let n = s.len();
            let blk = 1 + at % (n - 67);
            let (s, w): (Vec<u8>, Vec<u64>) = if symbols == 0 {
                // Wide symbols whose order the low byte decides only among equal high parts.
                let w = s.iter().zip(&hi).map(|(&b, &h)| (h & !0xff) | b as u64).collect();
                (s, w)
            } else {
                // Few symbols: wide ones that differ only in their high or their low bits.
                let s: Vec<u8> = s.iter().map(|&b| b % symbols).collect();
                let w = s.iter().map(|&c| [1, 1 << 63, (1 << 63) + 1, u64::MAX][c as usize]).collect();
                (s, w)
            };
            for level in crate::simd::supported() {
                let (got_s, got_w) = (masks_at(level, &s, blk), masks_at(level, &w, blk));
                proptest::prop_assert_eq!(got_s.is_some(), level != SimdLevel::Scalar, "u8 kernel at {}", level);
                proptest::prop_assert_eq!(got_w.is_some(), level != SimdLevel::Scalar, "u64 kernel at {}", level);
                if let Some(got) = got_s {
                    proptest::prop_assert_eq!(got, masks_scalar(&s, blk), "u8 at {}", level);
                }
                if let Some(got) = got_w {
                    proptest::prop_assert_eq!(got, masks_scalar(&w, blk), "u64 at {}", level);
                }
                // The edge blocks: the first, the last, and all of a short sequence.
                for (len, blk) in [(n, 0), (n, (n - 3) / 64 * 64), (short.min(n), 0)] {
                    let end = (blk + 64).min(len - 2);
                    if let Some(got) = masks_padded_at(level, &s[..len], blk) {
                        proptest::prop_assert_eq!(got, masks_edge(&s[..len], blk, end), "u8 edge {} of {} at {}", blk, len, level);
                    }
                    if let Some(got) = masks_padded_at(level, &w[..len], blk) {
                        proptest::prop_assert_eq!(got, masks_edge(&w[..len], blk, end), "u64 edge {} of {} at {}", blk, len, level);
                    }
                }
            }
        }
    }

    /// A block of runs has changes and runs in its masks at every level (a kernel that gave
    /// no changes would leave every run open, and one that gave no runs would lose them).
    #[test]
    fn masks_show_runs_and_changes() {
        let s: Vec<u8> = (0..140).map(|i| (i / 3 % 2) as u8).collect();
        let w: Vec<u64> = s.iter().map(|&b| (b as u64) << 40).collect();
        let want = masks_scalar(&s, 1);
        assert!(want.1.count_ones() > 15 && want.2.count_ones() > 15 && want.0 == 0);
        for level in crate::simd::supported() {
            for got in [masks_at(level, &s, 1), masks_at(level, &w, 1)] {
                assert!(got.is_none_or(|g| g == want), "{level}");
            }
            for got in [masks_padded_at(level, &s, 0), masks_padded_at(level, &w, 0)] {
                assert!(got.is_none_or(|g| g == masks_edge(&s, 0, 64)), "{level}");
            }
        }
    }

    proptest::proptest! {
        /// The branch-free scan emits exactly what the rules do (small alphabets for runs).
        #[test]
        fn parse_spans_equal_rules(
            s in proptest::collection::vec(0u64..4, 0..600),
            add in 0usize..5,
        ) {
            // Every level this CPU supports, each called explicitly.
            for level in crate::simd::supported() {
                let mut want = Vec::new();
                parse_rules(&s, |lo, hi| want.push([(lo + add) as u32, (hi + add) as u32]));
                let mut got = vec![[7, 7]];
                parse_spans(level, &s, add, &mut got);
                proptest::prop_assert_eq!(&got[1..], &want[..], "{}", level);
                let b: Vec<u8> = s.iter().map(|&x| (x as u8) >> 1).collect();
                let mut want = Vec::new();
                parse_rules(&b, |lo, hi| want.push([lo as u32, hi as u32]));
                let mut got = Vec::new();
                parse_spans(level, &b, 0, &mut got);
                proptest::prop_assert_eq!(got, want, "{}", level);
            }
        }
    }

    proptest::proptest! {
        /// The same with symbols across the whole unsigned range, where the vector kernels'
        /// signed compares need the sign-bit flip, and with long runs of equal symbols.
        #[test]
        fn parse_spans_equal_rules_wide(
            s in proptest::collection::vec(proptest::sample::select(vec![0u64, 1, 2, (1 << 63) - 1, 1 << 63, (1 << 63) + 1, u64::MAX - 1, u64::MAX]), 0..600),
            run in 1usize..6,
        ) {
            let s: Vec<u64> = s.iter().flat_map(|&x| std::iter::repeat_n(x, if x & 1 == 0 { run } else { 1 })).collect();
            let b: Vec<u8> = s.iter().map(|&x| (x >> 56) as u8 ^ (x as u8)).collect();
            for level in crate::simd::supported() {
                let mut want = Vec::new();
                parse_rules(&s, |lo, hi| want.push([lo as u32, hi as u32]));
                let mut got = Vec::new();
                parse_spans(level, &s, 0, &mut got);
                proptest::prop_assert_eq!(got, want, "u64 at {}", level);
                let mut want = Vec::new();
                parse_rules(&b, |lo, hi| want.push([lo as u32, hi as u32]));
                let mut got = Vec::new();
                parse_spans(level, &b, 0, &mut got);
                proptest::prop_assert_eq!(got, want, "u8 at {}", level);
            }
        }
    }

    /// Isolated block-scan timings per SIMD level (`cargo test --release -p spearfish-lcp --
    /// --ignored --nocapture scan_timings`).
    #[test]
    #[ignore]
    fn scan_timings() {
        use std::hint::black_box;
        let mut x = 5u64;
        let mut next = move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        let n = 1 << 20;
        let codes: Vec<u8> = (0..n).map(|_| (next() & 3) as u8).collect();
        // Level-2 symbols (DCT values) are small integers.
        let vals: Vec<u64> = (0..n).map(|_| next() % 13).collect();
        let mut spans = Vec::with_capacity(2 * n);
        for level in crate::simd::supported() {
            let mut t8 = f64::INFINITY;
            let mut t64 = f64::INFINITY;
            for _ in 0..5 {
                spans.clear();
                let t = std::time::Instant::now();
                parse_spans(level, black_box(&codes), 0, &mut spans);
                t8 = t8.min(t.elapsed().as_nanos() as f64 / n as f64);
                spans.clear();
                let t = std::time::Instant::now();
                parse_spans(level, black_box(&vals), 0, &mut spans);
                t64 = t64.min(t.elapsed().as_nanos() as f64 / n as f64);
            }
            println!(
                "parse_spans {:7}: u8 {t8:.3} ns/symbol, u64 {t64:.3} ns/symbol",
                level.name()
            );
        }
    }

    #[test]
    fn lmin_cores() {
        // A=0 C=1 G=2 T=3. "CAC" is a local minimum at A.
        assert_eq!(spans(b"CACAC"), vec![(0, 3), (2, 5)]);
    }

    #[test]
    fn rint_core_includes_flanks() {
        // C AAAA G: RINT over [0, 6); run reaching the end is not a core.
        assert_eq!(spans(b"CAAAAG"), vec![(0, 6)]);
        assert_eq!(spans(b"CAAAA"), vec![]);
    }

    #[test]
    fn sseq_fills_gaps() {
        // ACGT is strictly increasing: no rule fires until the LMIN "TAC" at 3.
        // Then "ACGTTTC" ... construct: LMIN at 0 ("CAG"), plain ascent, LMIN later.
        let v = spans(b"CAGTTTTGAC");
        // Every gap between consecutive cores is filled.
        for w in v.windows(2) {
            assert!(w[1].0 <= w[0].1, "gap between {:?} and {:?}", w[0], w[1]);
        }
    }

    #[test]
    fn hierarchy_children_are_consistent() {
        let p = LcpParser::default();
        let seq: Vec<u8> = (0..5000u64)
            .map(|i| b"ACGT"[((i.wrapping_mul(0x9e3779b97f4a7c15) >> 61) & 3) as usize])
            .collect();
        let h = p.parse(&seq, 5);
        assert_eq!(h.num_levels(), 5);
        for k in 2..=5u8 {
            let prev = h.level(k - 1);
            for c in h.level(k) {
                let ch = &prev[c.child_lo as usize..c.child_hi as usize];
                assert!(ch.len() >= 2);
                assert_eq!(c.start, ch[0].start);
                assert_eq!(c.end, ch.iter().map(|x| x.end).max().unwrap());
            }
        }
    }

    #[test]
    fn n_splits_parse() {
        let p = LcpParser::default();
        let seq = b"CACACAGTGTCANNNNCACACAGTGTCA";
        let h = p.parse(seq, 1);
        for c in h.level(1) {
            assert!(!seq[c.start as usize..c.end as usize].contains(&b'N'));
        }
        // Same content on both sides of the Ns gives the same labels.
        let left: Vec<u64> = h
            .level(1)
            .iter()
            .filter(|c| c.end <= 12)
            .map(|c| c.label)
            .collect();
        let right: Vec<u64> = h
            .level(1)
            .iter()
            .filter(|c| c.start >= 16)
            .map(|c| c.label)
            .collect();
        assert_eq!(left, right);
    }
}

#[cfg(test)]
mod top_cores_tests {
    use super::*;
    use proptest::prelude::*;

    proptest! {
        #![proptest_config(ProptestConfig::with_cases(400))]

        /// The allocation-free path equals the hierarchy's top level exactly.
        #[test]
        fn top_cores_equal_parse(
            seq in prop::collection::vec(prop::sample::select(b"AACGTTTGN".to_vec()), 0..3000),
            k in 1u8..=5,
        ) {
            let p = LcpParser::default();
            let want: Vec<(u64, u32, u32)> = p.parse(&seq, k).level(k).iter().map(|c| (c.label, c.start, c.end)).collect();
            let mut sc = ParseScratch::default();
            let mut got = Vec::new();
            p.top_cores(&seq, k, &mut sc, &mut got);
            prop_assert_eq!(&got, &want);
            // Reusing the scratch gives the same result.
            let mut again = Vec::new();
            p.top_cores(&seq, k, &mut sc, &mut again);
            prop_assert_eq!(again, want);
        }

        /// Parsing 2-bit codes equals parsing their ACGT spelling, also on scratch left over
        /// from another parse.
        #[test]
        fn top_cores_codes_equal_ascii(
            codes in prop::collection::vec(prop::sample::select(vec![0u8, 0, 1, 2, 3, 3, 3, 2]), 0..3000),
            other in prop::collection::vec(prop::sample::select(b"AACGTTTGN".to_vec()), 0..500),
            k in 1u8..=5,
        ) {
            let p = LcpParser::default();
            let ascii: Vec<u8> = codes.iter().map(|&c| b"ACGT"[c as usize]).collect();
            let mut want = Vec::new();
            p.top_cores(&ascii, k, &mut ParseScratch::default(), &mut want);
            let mut sc = ParseScratch::default();
            p.top_cores(&other, k, &mut sc, &mut Vec::new());
            let mut got = Vec::new();
            p.top_cores_codes(&codes, k, &mut sc, &mut got);
            prop_assert_eq!(got, want);
        }

        /// Parsing starts only gives the full parse's labels and starts, and leaves the scratch
        /// fit for a full parse.
        #[test]
        fn top_starts_codes_equal_cores(
            codes in prop::collection::vec(prop::sample::select(vec![0u8, 0, 1, 2, 3, 3, 3, 2]), 0..3000),
            k in 1u8..=5,
        ) {
            let p = LcpParser::default();
            let mut sc = ParseScratch::default();
            let mut want = Vec::new();
            p.top_cores_codes(&codes, k, &mut sc, &mut want);
            let mut got = Vec::new();
            p.top_starts_codes(&codes, k, &mut sc, &mut got);
            prop_assert_eq!(got, want.iter().map(|&(l, s, _)| (l, s)).collect::<Vec<_>>());
            let mut again = Vec::new();
            p.top_cores_codes(&codes, k, &mut sc, &mut again);
            prop_assert_eq!(again, want);
        }
    }
}

#[cfg(test)]
mod label_tests {
    use super::*;

    /// Equal labels at a level imply equal content (spans of equal length and equal bases).
    #[test]
    fn labels_determine_content() {
        let p = LcpParser::default();
        let mut x = 99u64;
        let mut seen: std::collections::HashMap<(usize, u64), Vec<u8>> = std::collections::HashMap::new();
        for _ in 0..200 {
            // Low-entropy sequence: many repeated substrings with varying contexts.
            let seq: Vec<u8> = (0..3000)
                .map(|_| {
                    x ^= x << 13;
                    x ^= x >> 7;
                    x ^= x << 17;
                    b"AACGT"[(x % 5) as usize]
                })
                .collect();
            let h = p.parse(&seq, 5);
            for (k, l) in h.levels.iter().enumerate() {
                for c in &l.cores {
                    let content = seq[c.start as usize..c.end as usize].to_vec();
                    let e = seen.entry((k, c.label)).or_insert_with(|| content.clone());
                    assert_eq!(*e, content, "level {} label {:x}", k + 1, c.label);
                }
            }
        }
    }
}
