//! The row kernel of [`band_prefix`](crate::map::band_prefix) for processors without AVX-512:
//! sixteen cells at a time with AVX2, eight at a time with NEON.
//!
//! The kernel is written once, over the few operations on a group of cells that [`Cells`]
//! names, and built for each instruction set with those operations inlined. It follows
//! `band_rows_avx512` step for step (where a mask register selects cells there, a compared
//! group of cells does here) and gives the same tables as `band_prefix_plain`.

// (on other processors nothing here is used)
#![cfg_attr(
    not(any(target_arch = "x86_64", target_arch = "aarch64")),
    allow(dead_code, unused_imports)
)]

use crate::map::{GAP_EXT, GAP_OPEN, INF, INS_EXT, MISMATCH};

/// The most cells a group holds.
const GROUP_MAX: usize = 16;

/// `N` 16-bit cells in one register, and what the row kernel does with them.
///
/// # Safety
/// The methods may be called only where the processor has the instruction set the type is
/// written for; `load` reads and `store` writes `N` cells at the pointer.
pub(crate) trait Cells: Copy {
    const N: usize;
    unsafe fn splat(x: u16) -> Self;
    unsafe fn load(p: *const u16) -> Self;
    unsafe fn store(self, p: *mut u16);
    /// Sums and differences wrap.
    unsafe fn add(self, o: Self) -> Self;
    unsafe fn sub(self, o: Self) -> Self;
    /// The lower of each two cells (unsigned).
    unsafe fn min(self, o: Self) -> Self;
    /// All ones where the cells are equal, zero elsewhere.
    unsafe fn eq(self, o: Self) -> Self;
    unsafe fn and(self, o: Self) -> Self;
    /// The bits of `self` that `o` lacks.
    unsafe fn and_not(self, o: Self) -> Self;
    /// `yes` where `mask` is all ones, `no` where it is zero.
    unsafe fn select(mask: Self, yes: Self, no: Self) -> Self;
    /// The cells one place on: cell `k` takes cell `k + 1`, the last one the first of `after`.
    unsafe fn next(self, after: Self) -> Self;
    /// The running minimum: cell `k` takes the lowest of cells `0..=k`.
    unsafe fn run_min(self) -> Self;
    /// The last cell, in every cell.
    unsafe fn last(self) -> Self;
    /// The lowest cell.
    unsafe fn lowest(self) -> u16;
}

/// [`band_prefix`](crate::map::band_prefix), `V::N` cells at a time, and with `TABLE` unset
/// only its last cell (the second value returned; `e` is then left alone). See
/// `band_rows_avx512` for the layout: the row above is kept apart from the table, padded with
/// unreachable cells to whole groups and one group more, each group is computed in registers
/// from the row above and written once.
///
/// # Safety
/// The processor must have the instruction set `V` is written for.
#[inline(always)]
#[allow(clippy::too_many_arguments)]
unsafe fn band_rows<V: Cells, const TABLE: bool>(
    a: impl Fn(usize) -> u8,
    m: usize,
    b: impl Fn(usize) -> u8,
    n: usize,
    band: usize,
    e: &mut Vec<u16>,
    tmp: &mut Vec<u16>,
    drop: i32,
) -> (usize, u16) {
    let nn = V::N;
    debug_assert!(band >= 1 && nn <= GROUP_MAX);
    let w = 2 * band + 1;
    if TABLE {
        e.clear();
        e.resize((m + 1) * w, INF);
    }
    // the row's cells in whole groups
    let wp = w.div_ceil(nn) * nn;
    // The row above (costs, then gap states), and the bases of `b` a word each: the base
    // that cell k of row i compares with is b[i + k - band - 1], which with band + 1 words
    // in front is word i + k, for every cell of the padded row. (A word that is no base
    // differs from every base.)
    let rows_to = n.min(m + band);
    tmp.clear();
    tmp.resize(2 * (wp + nn), INF);
    tmp.resize(2 * (wp + nn) + band + 1 + rows_to.max(m) + wp + nn, 4);
    let (h, rest) = tmp.split_at_mut(wp + nn);
    let (g, bb) = rest.split_at_mut(wp + nn);
    let mut fetched = 0;
    // row 0: the corner, and a gap along the row from it
    let open_del = GAP_OPEN + GAP_EXT;
    let mut hi_prev = (n + band).min(w - 1);
    h[band] = 0;
    for (gap, cell) in h[band + 1..=hi_prev].iter_mut().enumerate() {
        *cell = (open_del as usize + gap * GAP_EXT as usize).min(INF as usize) as u16;
    }
    if TABLE {
        e[..w].copy_from_slice(&h[..w]);
    }
    let mut best = 0i32;
    let mut places = [0u16; GROUP_MAX];
    let mut steps = [0u16; GROUP_MAX];
    for k in 0..GROUP_MAX {
        places[k] = k as u16;
        steps[k] = k as u16 * GAP_EXT;
    }
    // SAFETY (all of it): the caller vouches for the instruction set; every load and store is
    // of `nn` cells of a slice that was just taken with its bounds checked (`places`, `steps`
    // and `spill` hold GROUP_MAX cells).
    unsafe {
        let iota = V::load(places.as_ptr());
        let ramp = V::load(steps.as_ptr());
        let inf = V::splat(INF);
        let ins_ext = V::splat(INS_EXT);
        let open_ins = V::splat(GAP_OPEN + INS_EXT);
        let mismatch = V::splat(MISMATCH);
        for i in 1..=m {
            if i > n + band {
                // past the end of `b`: nothing reachable in this or any later row
                if drop > 0 {
                    return (i, INF);
                }
                h.fill(INF);
                break;
            }
            let k_lo = band.saturating_sub(i);
            let k_hi = (n + band - i).min(w - 1);
            while fetched < (i + band).min(n) {
                bb[band + 1 + fetched] = b(fetched) as u16;
                fetched += 1;
            }
            let ai = V::splat(a(i - 1) as u16);
            let (first, end) = (V::splat(k_lo as u16), V::splat(k_hi as u16));
            let row = if TABLE {
                &mut e[i * w..(i + 1) * w]
            } else {
                &mut [][..]
            };
            let mut x = k_lo / nn * nn;
            let mut carry = V::splat(INF + wp as u16 * GAP_EXT);
            let mut low = inf;
            let mut p = V::load(h[x..x + nn].as_ptr());
            let mut gp = V::load(g[x..x + nn].as_ptr());
            // (as far as the row above reached: its cells past this row's end are cleared)
            while x <= hi_prev {
                let pn = V::load(h[x + nn..x + 2 * nn].as_ptr());
                let gn = V::load(g[x + nn..x + 2 * nn].as_ptr());
                let bases = V::load(bb[i + x..i + x + nn].as_ptr());
                // the cells of this group that lie in k_lo..=k_hi
                let at = iota.add(V::splat(x as u16));
                let k = first.min(at).eq(first).and(at.min(end).eq(at));
                // the cell above is k + 1 in the row above, the diagonal one the same k
                let above = p.next(pn);
                let gap = gp.next(gn);
                let up = gap.add(ins_ext).min(above.add(open_ins)).min(inf);
                let d = p.add(mismatch.and_not(bases.eq(ai)));
                let up = V::select(k, up, inf);
                let c = V::select(k, d.min(up), inf);
                // along the row (see `prefix_left_avx512`; here over the padded row)
                let a0 = open_del + (wp - 1 - x) as u16 * GAP_EXT;
                let run = c.add(V::splat(a0)).sub(ramp).run_min();
                let back = V::splat((wp - x) as u16 * GAP_EXT);
                let left = carry.min(run).sub(back).add(ramp);
                let v = V::select(k, c.min(left), inf);
                carry = carry.min(run.last());
                low = low.min(v);
                v.store(h[x..x + nn].as_mut_ptr());
                up.store(g[x..x + nn].as_mut_ptr());
                if TABLE {
                    // (the table's rows are not padded: the last cells of a row go in singly)
                    let cells = &mut row[x..];
                    if cells.len() >= nn {
                        v.store(cells.as_mut_ptr());
                    } else {
                        let mut spill = [0u16; GROUP_MAX];
                        v.store(spill.as_mut_ptr());
                        cells.copy_from_slice(&spill[..cells.len()]);
                    }
                }
                (p, gp) = (pn, gn);
                x += nn;
            }
            hi_prev = k_hi;
            if drop > 0 {
                let s = 2 * i as i32 - low.lowest() as i32;
                best = best.max(s);
                if s + drop < best {
                    return (i, INF);
                }
            }
        }
    }
    let end = if m <= n + band && n <= m + band {
        h[n + band - m]
    } else {
        INF
    };
    (m, end)
}

#[cfg(target_arch = "x86_64")]
mod x86 {
    use super::Cells;
    use std::arch::x86_64::*;

    /// Sixteen cells in a 256-bit register (AVX2).
    #[derive(Clone, Copy)]
    pub(crate) struct Avx2(__m256i);

    // SAFETY (every block below): the trait's contract, AVX2 present; `load` and `store` are
    // of sixteen cells at a pointer the caller vouches for.
    impl Cells for Avx2 {
        const N: usize = 16;
        #[inline(always)]
        unsafe fn splat(x: u16) -> Self {
            unsafe { Avx2(_mm256_set1_epi16(x as i16)) }
        }
        #[inline(always)]
        unsafe fn load(p: *const u16) -> Self {
            unsafe { Avx2(_mm256_loadu_si256(p.cast())) }
        }
        #[inline(always)]
        unsafe fn store(self, p: *mut u16) {
            unsafe { _mm256_storeu_si256(p.cast(), self.0) }
        }
        #[inline(always)]
        unsafe fn add(self, o: Self) -> Self {
            unsafe { Avx2(_mm256_add_epi16(self.0, o.0)) }
        }
        #[inline(always)]
        unsafe fn sub(self, o: Self) -> Self {
            unsafe { Avx2(_mm256_sub_epi16(self.0, o.0)) }
        }
        #[inline(always)]
        unsafe fn min(self, o: Self) -> Self {
            unsafe { Avx2(_mm256_min_epu16(self.0, o.0)) }
        }
        #[inline(always)]
        unsafe fn eq(self, o: Self) -> Self {
            unsafe { Avx2(_mm256_cmpeq_epi16(self.0, o.0)) }
        }
        #[inline(always)]
        unsafe fn and(self, o: Self) -> Self {
            unsafe { Avx2(_mm256_and_si256(self.0, o.0)) }
        }
        #[inline(always)]
        unsafe fn and_not(self, o: Self) -> Self {
            unsafe { Avx2(_mm256_andnot_si256(o.0, self.0)) }
        }
        #[inline(always)]
        unsafe fn select(mask: Self, yes: Self, no: Self) -> Self {
            unsafe { Avx2(_mm256_blendv_epi8(no.0, yes.0, mask.0)) }
        }
        #[inline(always)]
        unsafe fn next(self, after: Self) -> Self {
            unsafe {
                // (byte shifts stay inside each 128 bits: the cell that enters the lower half
                // is the upper half's first, the one that enters the upper half `after`'s)
                let entering = _mm256_permute2x128_si256::<0x21>(self.0, after.0);
                Avx2(_mm256_alignr_epi8::<2>(entering, self.0))
            }
        }
        #[inline(always)]
        unsafe fn run_min(self) -> Self {
            unsafe {
                // inside each eight cells by doubling steps (all ones enter, and change
                // nothing), then the upper eight take the last cell of the lower eight
                let ones = _mm256_set1_epi16(-1);
                let mut q = self.0;
                q = _mm256_min_epu16(q, _mm256_alignr_epi8::<14>(q, ones));
                q = _mm256_min_epu16(q, _mm256_alignr_epi8::<12>(q, ones));
                q = _mm256_min_epu16(q, _mm256_alignr_epi8::<8>(q, ones));
                let tops = _mm256_shuffle_epi8(q, _mm256_set1_epi16(0x0f0e));
                Avx2(_mm256_min_epu16(q, _mm256_permute2x128_si256::<0x02>(tops, ones)))
            }
        }
        #[inline(always)]
        unsafe fn last(self) -> Self {
            unsafe {
                let top = _mm256_permute4x64_epi64::<0xff>(self.0);
                Avx2(_mm256_shuffle_epi8(top, _mm256_set1_epi16(0x0f0e)))
            }
        }
        #[inline(always)]
        unsafe fn lowest(self) -> u16 {
            unsafe {
                let l = _mm_min_epu16(
                    _mm256_castsi256_si128(self.0),
                    _mm256_extracti128_si256::<1>(self.0),
                );
                _mm_extract_epi16::<0>(_mm_minpos_epu16(l)) as u16
            }
        }
    }

    /// Eight cells in a 128-bit register (SSE4.1): the group size of the NEON kernel, on a
    /// processor the tests can run it on.
    #[cfg(test)]
    #[derive(Clone, Copy)]
    pub(crate) struct Sse(__m128i);

    // SAFETY (every block below): the trait's contract, SSE4.1 present; `load` and `store`
    // are of eight cells at a pointer the caller vouches for.
    #[cfg(test)]
    impl Cells for Sse {
        const N: usize = 8;
        #[inline(always)]
        unsafe fn splat(x: u16) -> Self {
            unsafe { Sse(_mm_set1_epi16(x as i16)) }
        }
        #[inline(always)]
        unsafe fn load(p: *const u16) -> Self {
            unsafe { Sse(_mm_loadu_si128(p.cast())) }
        }
        #[inline(always)]
        unsafe fn store(self, p: *mut u16) {
            unsafe { _mm_storeu_si128(p.cast(), self.0) }
        }
        #[inline(always)]
        unsafe fn add(self, o: Self) -> Self {
            unsafe { Sse(_mm_add_epi16(self.0, o.0)) }
        }
        #[inline(always)]
        unsafe fn sub(self, o: Self) -> Self {
            unsafe { Sse(_mm_sub_epi16(self.0, o.0)) }
        }
        #[inline(always)]
        unsafe fn min(self, o: Self) -> Self {
            unsafe { Sse(_mm_min_epu16(self.0, o.0)) }
        }
        #[inline(always)]
        unsafe fn eq(self, o: Self) -> Self {
            unsafe { Sse(_mm_cmpeq_epi16(self.0, o.0)) }
        }
        #[inline(always)]
        unsafe fn and(self, o: Self) -> Self {
            unsafe { Sse(_mm_and_si128(self.0, o.0)) }
        }
        #[inline(always)]
        unsafe fn and_not(self, o: Self) -> Self {
            unsafe { Sse(_mm_andnot_si128(o.0, self.0)) }
        }
        #[inline(always)]
        unsafe fn select(mask: Self, yes: Self, no: Self) -> Self {
            unsafe { Sse(_mm_blendv_epi8(no.0, yes.0, mask.0)) }
        }
        #[inline(always)]
        unsafe fn next(self, after: Self) -> Self {
            unsafe { Sse(_mm_alignr_epi8::<2>(after.0, self.0)) }
        }
        #[inline(always)]
        unsafe fn run_min(self) -> Self {
            unsafe {
                let ones = _mm_set1_epi16(-1);
                let mut q = self.0;
                q = _mm_min_epu16(q, _mm_alignr_epi8::<14>(q, ones));
                q = _mm_min_epu16(q, _mm_alignr_epi8::<12>(q, ones));
                Sse(_mm_min_epu16(q, _mm_alignr_epi8::<8>(q, ones)))
            }
        }
        #[inline(always)]
        unsafe fn last(self) -> Self {
            unsafe { Sse(_mm_shuffle_epi8(self.0, _mm_set1_epi16(0x0f0e))) }
        }
        #[inline(always)]
        unsafe fn lowest(self) -> u16 {
            unsafe { _mm_extract_epi16::<0>(_mm_minpos_epu16(self.0)) as u16 }
        }
    }
}

#[cfg(target_arch = "aarch64")]
mod arm {
    use super::Cells;
    use std::arch::aarch64::*;

    /// Eight cells in a 128-bit register (NEON, which every aarch64 processor has).
    #[derive(Clone, Copy)]
    pub(crate) struct Neon(uint16x8_t);

    // SAFETY (every block below): NEON is part of the aarch64 baseline; `load` and `store`
    // are of eight cells at a pointer the caller vouches for.
    impl Cells for Neon {
        const N: usize = 8;
        #[inline(always)]
        unsafe fn splat(x: u16) -> Self {
            unsafe { Neon(vdupq_n_u16(x)) }
        }
        #[inline(always)]
        unsafe fn load(p: *const u16) -> Self {
            unsafe { Neon(vld1q_u16(p)) }
        }
        #[inline(always)]
        unsafe fn store(self, p: *mut u16) {
            unsafe { vst1q_u16(p, self.0) }
        }
        #[inline(always)]
        unsafe fn add(self, o: Self) -> Self {
            unsafe { Neon(vaddq_u16(self.0, o.0)) }
        }
        #[inline(always)]
        unsafe fn sub(self, o: Self) -> Self {
            unsafe { Neon(vsubq_u16(self.0, o.0)) }
        }
        #[inline(always)]
        unsafe fn min(self, o: Self) -> Self {
            unsafe { Neon(vminq_u16(self.0, o.0)) }
        }
        #[inline(always)]
        unsafe fn eq(self, o: Self) -> Self {
            unsafe { Neon(vceqq_u16(self.0, o.0)) }
        }
        #[inline(always)]
        unsafe fn and(self, o: Self) -> Self {
            unsafe { Neon(vandq_u16(self.0, o.0)) }
        }
        #[inline(always)]
        unsafe fn and_not(self, o: Self) -> Self {
            unsafe { Neon(vbicq_u16(self.0, o.0)) }
        }
        #[inline(always)]
        unsafe fn select(mask: Self, yes: Self, no: Self) -> Self {
            unsafe { Neon(vbslq_u16(mask.0, yes.0, no.0)) }
        }
        #[inline(always)]
        unsafe fn next(self, after: Self) -> Self {
            unsafe { Neon(vextq_u16::<1>(self.0, after.0)) }
        }
        #[inline(always)]
        unsafe fn run_min(self) -> Self {
            unsafe {
                // by doubling steps (all ones enter, and change nothing)
                let ones = vdupq_n_u16(u16::MAX);
                let mut q = self.0;
                q = vminq_u16(q, vextq_u16::<7>(ones, q));
                q = vminq_u16(q, vextq_u16::<6>(ones, q));
                Neon(vminq_u16(q, vextq_u16::<4>(ones, q)))
            }
        }
        #[inline(always)]
        unsafe fn last(self) -> Self {
            unsafe { Neon(vdupq_laneq_u16::<7>(self.0)) }
        }
        #[inline(always)]
        unsafe fn lowest(self) -> u16 {
            unsafe { vminvq_u16(self.0) }
        }
    }
}

/// [`band_rows`] sixteen cells at a time.
///
/// # Safety
/// The processor must have AVX2.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[allow(clippy::too_many_arguments)]
pub(crate) unsafe fn band_rows_avx2<const TABLE: bool>(
    a: impl Fn(usize) -> u8,
    m: usize,
    b: impl Fn(usize) -> u8,
    n: usize,
    band: usize,
    e: &mut Vec<u16>,
    tmp: &mut Vec<u16>,
    drop: i32,
) -> (usize, u16) {
    // SAFETY: AVX2 is the caller's to vouch for.
    unsafe { band_rows::<x86::Avx2, TABLE>(a, m, b, n, band, e, tmp, drop) }
}

/// [`band_rows`] eight cells at a time with SSE4.1, for the tests.
///
/// # Safety
/// The processor must have SSE4.1.
#[cfg(all(test, target_arch = "x86_64"))]
#[target_feature(enable = "sse4.1,ssse3")]
#[allow(clippy::too_many_arguments)]
pub(crate) unsafe fn band_rows_sse<const TABLE: bool>(
    a: impl Fn(usize) -> u8,
    m: usize,
    b: impl Fn(usize) -> u8,
    n: usize,
    band: usize,
    e: &mut Vec<u16>,
    tmp: &mut Vec<u16>,
    drop: i32,
) -> (usize, u16) {
    // SAFETY: SSE4.1 is the caller's to vouch for.
    unsafe { band_rows::<x86::Sse, TABLE>(a, m, b, n, band, e, tmp, drop) }
}

/// [`band_rows`] eight cells at a time (NEON is part of the aarch64 baseline).
#[cfg(target_arch = "aarch64")]
#[allow(clippy::too_many_arguments)]
pub(crate) fn band_rows_neon<const TABLE: bool>(
    a: impl Fn(usize) -> u8,
    m: usize,
    b: impl Fn(usize) -> u8,
    n: usize,
    band: usize,
    e: &mut Vec<u16>,
    tmp: &mut Vec<u16>,
    drop: i32,
) -> (usize, u16) {
    // SAFETY: every aarch64 processor has NEON.
    unsafe { band_rows::<arm::Neon, TABLE>(a, m, b, n, band, e, tmp, drop) }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rng(s: &mut u64) -> u64 {
        *s ^= *s << 13;
        *s ^= *s >> 7;
        *s ^= *s << 17;
        *s
    }

    /// Every operation of a group type against the same operation cell by cell.
    ///
    /// # Safety
    /// The processor must have the instruction set `V` is written for.
    unsafe fn check_ops<V: Cells>() {
        let n = V::N;
        let mut st = 0x9E37_79B9_7F4A_7C15u64;
        let get = |v: V| {
            let mut out = [0u16; GROUP_MAX];
            // SAFETY: `out` holds at least `n` cells.
            unsafe { v.store(out.as_mut_ptr()) };
            out[..n].to_vec()
        };
        for round in 0..2000 {
            // any values, or few values (so that some are equal)
            let cells = |st: &mut u64| -> Vec<u16> {
                (0..GROUP_MAX)
                    .map(|_| match round % 3 {
                        0 => rng(st) as u16,
                        1 => (rng(st) % 4) as u16,
                        _ => [0, u16::MAX, 0x8000, 0x7fff, 1][(rng(st) % 5) as usize],
                    })
                    .collect()
            };
            let (x, y, z) = (cells(&mut st), cells(&mut st), cells(&mut st));
            // SAFETY: the caller vouches for the instruction set; the vectors hold GROUP_MAX cells.
            unsafe {
                let (vx, vy, vz) = (V::load(x.as_ptr()), V::load(y.as_ptr()), V::load(z.as_ptr()));
                let each = |f: &dyn Fn(usize) -> u16| (0..n).map(f).collect::<Vec<u16>>();
                assert_eq!(get(vx), x[..n]);
                assert_eq!(get(V::splat(x[0])), vec![x[0]; n]);
                assert_eq!(get(vx.add(vy)), each(&|k| x[k].wrapping_add(y[k])));
                assert_eq!(get(vx.sub(vy)), each(&|k| x[k].wrapping_sub(y[k])));
                assert_eq!(get(vx.min(vy)), each(&|k| x[k].min(y[k])));
                assert_eq!(get(vx.eq(vy)), each(&|k| if x[k] == y[k] { u16::MAX } else { 0 }));
                assert_eq!(get(vx.and(vy)), each(&|k| x[k] & y[k]));
                assert_eq!(get(vx.and_not(vy)), each(&|k| x[k] & !y[k]));
                let mask = vx.eq(vy);
                assert_eq!(
                    get(V::select(mask, vy, vz)),
                    each(&|k| if x[k] == y[k] { y[k] } else { z[k] })
                );
                assert_eq!(
                    get(vx.next(vy)),
                    each(&|k| if k + 1 < n { x[k + 1] } else { y[0] })
                );
                assert_eq!(get(vx.run_min()), each(&|k| *x[..=k].iter().min().unwrap()));
                assert_eq!(get(vx.last()), vec![x[n - 1]; n]);
                assert_eq!(vx.lowest(), *x[..n].iter().min().unwrap());
            }
        }
    }

    #[test]
    fn group_operations_match_cells() {
        #[cfg(target_arch = "x86_64")]
        {
            if std::is_x86_feature_detected!("avx2") {
                // SAFETY: the feature was just detected.
                unsafe { check_ops::<x86::Avx2>() };
            }
            if std::is_x86_feature_detected!("sse4.1") && std::is_x86_feature_detected!("ssse3") {
                // SAFETY: the features were just detected.
                unsafe { check_ops::<x86::Sse>() };
            }
        }
        #[cfg(target_arch = "aarch64")]
        // SAFETY: every aarch64 processor has NEON.
        unsafe {
            check_ops::<arm::Neon>()
        };
    }
}
