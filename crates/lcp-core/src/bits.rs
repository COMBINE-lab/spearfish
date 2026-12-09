//! Variable-length bit strings for deterministic coin tossing.
//!
//! Each item is a bit string stored LSB-first: bit 0 is the low bit of the *last* symbol,
//! as in lcptools, so "first difference from the right" is a trailing-zero count.

/// Items are almost always at most 64 bits (level-1 cores under 32 bases; a few small DCT
/// values per core above), so each item's low word and length sit in flat arrays and only
/// longer items keep their further words aside.
#[derive(Default)]
pub(crate) struct BitArena {
    /// Low 64 bits of each item (0 if empty).
    head: Vec<u64>,
    len: Vec<u32>,
    /// Words past the first of items longer than 64 bits, and per such item (item, index of
    /// its second word in `tail`), in item order.
    tail: Vec<u64>,
    long: Vec<(u32, u32)>,
    cur_len: u32,
    /// The current item's first word once flushed.
    cur_head: Option<u64>,
    /// Bits of the current item not yet flushed (the low `acc_bits` bits).
    acc: u64,
    acc_bits: u32,
}

impl BitArena {
    pub(crate) fn with_capacity(items: usize) -> Self {
        BitArena {
            head: Vec::with_capacity(items),
            len: Vec::with_capacity(items),
            ..Default::default()
        }
    }

    /// Empty the arena, keeping its allocations.
    pub(crate) fn clear(&mut self) {
        self.head.clear();
        self.len.clear();
        self.tail.clear();
        self.long.clear();
        self.cur_len = 0;
        self.cur_head = None;
        self.acc = 0;
        self.acc_bits = 0;
    }

    pub(crate) fn len(&self) -> usize {
        self.len.len()
    }

    #[inline]
    fn flush(&mut self, w: u64) {
        match self.cur_head {
            None => {
                self.cur_head = Some(w);
                self.long.push((self.len.len() as u32, self.tail.len() as u32));
            }
            Some(_) => self.tail.push(w),
        }
    }

    /// Append `width` low bits of `v` above the bits already pushed for the current item.
    #[inline]
    pub(crate) fn push_bits(&mut self, v: u64, width: u32) {
        debug_assert!(width <= 64 && (width == 64 || v >> width == 0));
        if width == 0 {
            return;
        }
        let free = 64 - self.acc_bits;
        if width < free {
            self.acc |= v << self.acc_bits;
            self.acc_bits += width;
        } else {
            // Fill the accumulator, flush it, keep the rest.
            self.flush(self.acc | (v << self.acc_bits));
            self.acc = if free < 64 { v >> free } else { 0 };
            self.acc_bits = width - free;
            if self.acc_bits == 0 {
                self.acc = 0;
            }
        }
        self.cur_len += width;
    }

    /// Close the current item.
    #[inline]
    pub(crate) fn finish_item(&mut self) {
        match self.cur_head.take() {
            None => self.head.push(self.acc),
            Some(h) => {
                self.head.push(h);
                if self.acc_bits > 0 {
                    self.tail.push(self.acc);
                }
                // A flushed item of exactly 64 bits has no tail: not long after all.
                if self.cur_len <= 64 {
                    self.long.pop();
                }
            }
        }
        self.acc = 0;
        self.acc_bits = 0;
        self.len.push(self.cur_len);
        self.cur_len = 0;
    }

    /// A whole item of `width <= 64` bits (`v`'s low bits), with no item open.
    #[inline]
    pub(crate) fn push_item(&mut self, v: u64, width: u32) {
        debug_assert!(width <= 64 && self.cur_len == 0 && self.cur_head.is_none());
        self.head.push(v);
        self.len.push(width);
    }

    /// Room for `n` more items of at most 64 bits: where the low word and the length of the
    /// next item go. Items written there count once [`Self::set_items`] says so.
    #[inline]
    pub(crate) fn reserve_items(&mut self, n: usize) -> (*mut u64, *mut u32) {
        debug_assert!(self.cur_len == 0 && self.cur_head.is_none());
        self.head.reserve(n);
        self.len.reserve(n);
        let at = self.len.len();
        // SAFETY: `at` is within (or one past) both allocations.
        unsafe { (self.head.as_mut_ptr().add(at), self.len.as_mut_ptr().add(at)) }
    }

    /// Declare the arena to hold `n` items.
    ///
    /// # Safety
    /// The items past the current ones, up to `n`, were written whole (low word and length, at
    /// most 64 bits) through the pointers of [`Self::reserve_items`].
    #[inline]
    pub(crate) unsafe fn set_items(&mut self, n: usize) {
        // SAFETY: as the caller guarantees.
        unsafe {
            self.head.set_len(n);
            self.len.set_len(n);
        }
    }

    /// A whole item of DCT values, the last value lowest, each [`value_width`] bits wide.
    #[inline]
    pub(crate) fn push_values(&mut self, vals: &[u64]) {
        let (mut acc, mut nb) = (0u64, 0u32);
        for &v in vals.iter().rev() {
            let w = value_width(v);
            if nb + w > 64 {
                for &v in vals.iter().rev() {
                    self.push_bits(v, value_width(v));
                }
                self.finish_item();
                return;
            }
            acc |= v << nb;
            nb += w;
        }
        self.push_item(acc, nb);
    }

    /// Everything the arena holds (to compare two arenas).
    #[cfg(test)]
    #[allow(clippy::type_complexity)]
    pub(crate) fn parts(
        &self,
    ) -> (
        &[u64],
        &[u32],
        &[u64],
        &[(u32, u32)],
        (u32, Option<u64>, u64, u32),
    ) {
        let open = (self.cur_len, self.cur_head, self.acc, self.acc_bits);
        (&self.head, &self.len, &self.tail, &self.long, open)
    }

    /// Word `w` of item `i` (0 past its end).
    fn word(&self, i: usize, w: usize) -> u64 {
        if w == 0 {
            return self.head[i];
        }
        if (self.len[i] as usize) <= 64 * w {
            return 0;
        }
        let k = self.long.partition_point(|&(it, _)| (it as usize) < i);
        self.tail[self.long[k].1 as usize + w - 1]
    }

    /// One DCT step for item `i` (`i >= 1`) against item `i - 1`: [`dct_value`] of the two.
    #[cfg(test)]
    pub(crate) fn dct(&self, i: usize) -> u64 {
        self.dct_with(i, self.head[i - 1], self.head[i], self.len[i - 1], self.len[i])
    }

    /// The DCT step of every item `i >= 1` against item `i - 1`, into `out[i - 1]`, and its
    /// low byte into `low[i - 1]` (both are `self.len() - 1` long). Returns the bits set in
    /// any of the values.
    pub(crate) fn dct_all(&self, out: &mut [u64], low: &mut [u8]) -> u64 {
        assert!(out.len() + 1 == self.len() && low.len() == out.len());
        let pairs = self.head.windows(2).zip(self.len.windows(2));
        let mut all = 0;
        for (i, ((v, b), (h, l))) in out.iter_mut().zip(low.iter_mut()).zip(pairs).enumerate() {
            *v = self.dct_with(i + 1, h[0], h[1], l[0], l[1]);
            *b = *v as u8;
            all |= *v;
        }
        all
    }

    /// [`Self::dct_all`] eight items a step, with the value of item `i` at `out[i]` and
    /// `low[i]` (so `out` and `low` start one value earlier than there; what is written for
    /// item 0 means nothing, and up to seven values past the last item are written too). The
    /// count of trailing zeros, which AVX-512 F/BW lacks, is the count of ones below the
    /// lowest set bit, summed from a table of half bytes. Each step loads the eight items
    /// where the kernels that wrote them stored them, and takes their left neighbours from
    /// the step before: a load of what a store wrote whole does not wait for the store. The
    /// rare pairs that agree in their whole first words are done one by one afterwards.
    ///
    /// # Safety
    /// The CPU has AVX-512 F/BW/VL; `out` and `low` have room for `self.len() + 7` values.
    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx512f,avx512bw,avx512vl")]
    pub(crate) unsafe fn dct_all_avx512(&self, out: *mut u64, low: *mut u8) -> u64 {
        use std::arch::x86_64::*;
        let n = self.len();
        let ones = _mm512_broadcast_i32x4(_mm_setr_epi8(0, 1, 1, 2, 1, 2, 2, 3, 1, 2, 2, 3, 2, 3, 3, 4));
        let nibble = _mm512_set1_epi8(0x0f);
        let zero = _mm512_setzero_si512();
        let one = _mm512_set1_epi64(1);
        let mut all = zero;
        let mut slow = 0u8;
        // The items of the step before (their last is the first pair's left one).
        let (mut heads, mut lens) = (zero, _mm256_setzero_si256());
        // (item 0 has no pair)
        let mut pairs = 0xfeu8;
        let mut j = 0;
        while j < n {
            let k = if n - j >= 8 { 0xff } else { (1u8 << (n - j)) - 1 };
            // SAFETY: the lanes of `k` are items `j..j + 8` below `n`; the others are not
            // read. The stores are within the room the caller gives.
            unsafe {
                let rh = _mm512_maskz_loadu_epi64(k, self.head.as_ptr().add(j).cast());
                let right = _mm256_maskz_loadu_epi32(k, self.len.as_ptr().add(j).cast());
                let lh = _mm512_alignr_epi64::<7>(rh, heads);
                let (ll, rl) = (
                    _mm512_cvtepu32_epi64(_mm256_alignr_epi32::<7>(right, lens)),
                    _mm512_cvtepu32_epi64(right),
                );
                (heads, lens) = (rh, right);
                let x = _mm512_xor_si512(lh, rh);
                // The bits below the lowest set one (all 64 if none is set), counted.
                let below = _mm512_andnot_si512(x, _mm512_sub_epi64(x, one));
                let count = _mm512_add_epi8(
                    _mm512_shuffle_epi8(ones, _mm512_and_si512(below, nibble)),
                    _mm512_shuffle_epi8(ones, _mm512_and_si512(_mm512_srli_epi16::<4>(below), nibble)),
                );
                let zeros = _mm512_sad_epu8(count, zero);
                let p = _mm512_min_epu64(zeros, _mm512_min_epu64(ll, rl));
                // The right string's bit there, if it has one (a shift by 64 gives 0).
                let bit =
                    _mm512_maskz_and_epi64(_mm512_cmplt_epu64_mask(p, rl), _mm512_srlv_epi64(rh, p), one);
                let v = _mm512_maskz_mov_epi64(k & pairs, _mm512_add_epi64(_mm512_add_epi64(p, p), bit));
                _mm512_storeu_si512(out.add(j).cast(), v);
                _mm_storel_epi64(low.add(j).cast(), _mm512_cvtepi64_epi8(v));
                all = _mm512_or_si512(all, v);
                slow |= k & pairs & _mm512_cmpgt_epu64_mask(p, _mm512_set1_epi64(63));
            }
            pairs = 0xff;
            j += 8;
        }
        let mut all = _mm512_reduce_or_epi64(all) as u64;
        if slow != 0 {
            // SAFETY: values `1..n` are within `out` and `low`.
            all |= unsafe { self.dct_long(out.add(1), low.add(1)) };
        }
        all
    }

    /// [`Self::dct_all`] two items a step (`out` and `low` as there, through pointers). NEON
    /// counts no trailing zeros in a 64-bit lane: the count is that of the ones below the
    /// lowest set bit, summed from the bytes' counts. Lengths are far below 2^32, so the
    /// 32-bit minimum serves in the 64-bit lanes. The rare pairs that agree in their whole
    /// first words are done one by one afterwards.
    ///
    /// # Safety
    /// `out` and `low` have room for `self.len() - 1` values.
    #[cfg(target_arch = "aarch64")]
    #[target_feature(enable = "neon")]
    pub(crate) unsafe fn dct_all_neon(&self, out: *mut u64, low: *mut u8) -> u64 {
        use std::arch::aarch64::*;
        let n = self.len();
        let (head, len) = (self.head.as_ptr(), self.len.as_ptr());
        let one = vdupq_n_u64(1);
        let (mut all, mut slow) = (vdupq_n_u64(0), vdupq_n_u64(0));
        let mut i = 1;
        // SAFETY: items `i - 1..i + 2` are below `n`, and values `i - 1` and `i` within the
        // room the caller gives.
        unsafe {
            while i + 2 <= n {
                let (lh, rh) = (vld1q_u64(head.add(i - 1)), vld1q_u64(head.add(i)));
                let (ll, rl) = (vld1_u32(len.add(i - 1)), vld1_u32(len.add(i)));
                let (m, rl) = (vmovl_u32(vmin_u32(ll, rl)), vmovl_u32(rl));
                let x = veorq_u64(lh, rh);
                // The bits below the lowest set one (all 64 if none is set), counted.
                let below = vbicq_u64(vsubq_u64(x, one), x);
                let zeros = vpaddlq_u32(vpaddlq_u16(vpaddlq_u8(vcntq_u8(vreinterpretq_u8_u64(below)))));
                let p =
                    vreinterpretq_u64_u32(vminq_u32(vreinterpretq_u32_u64(zeros), vreinterpretq_u32_u64(m)));
                // (such a pair is done again: what is made of it here means nothing)
                let whole = vcgtq_u64(p, vdupq_n_u64(63));
                // The right string's bit there, if it has one.
                let at = vshlq_u64(rh, vnegq_s64(vreinterpretq_s64_u64(p)));
                let bit = vandq_u64(at, vcltq_u64(p, rl));
                let v = vbicq_u64(vsliq_n_u64::<1>(bit, p), whole);
                vst1q_u64(out.add(i - 1), v);
                let bytes = vreinterpretq_u8_u64(v);
                vst1q_lane_u8::<0>(low.add(i - 1), bytes);
                vst1q_lane_u8::<8>(low.add(i), bytes);
                all = vorrq_u64(all, v);
                slow = vorrq_u64(slow, whole);
                i += 2;
            }
        }
        let mut all = vgetq_lane_u64::<0>(all) | vgetq_lane_u64::<1>(all);
        if i < n {
            let v = self.dct_with(i, self.head[i - 1], self.head[i], self.len[i - 1], self.len[i]);
            // SAFETY: value `i - 1` is within the room the caller gives.
            unsafe {
                out.add(i - 1).write(v);
                low.add(i - 1).write(v as u8);
            }
            all |= v;
        }
        if vgetq_lane_u64::<0>(slow) | vgetq_lane_u64::<1>(slow) != 0 {
            // SAFETY: as the caller guarantees.
            all |= unsafe { self.dct_long(out, low) };
        }
        all
    }

    /// The values of the items that agree with the item before them in their whole first
    /// words, each into its place in `out` and `low` (as [`Self::dct_all`] takes them);
    /// returns the bits set in any of them.
    ///
    /// # Safety
    /// `out` and `low` have room for `self.len() - 1` values.
    #[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
    #[cold]
    #[inline(never)]
    unsafe fn dct_long(&self, out: *mut u64, low: *mut u8) -> u64 {
        let mut all = 0;
        for i in 1..self.len() {
            if self.head[i - 1] == self.head[i] && self.len[i - 1].min(self.len[i]) >= 64 {
                let v = self.dct_slow(i);
                // SAFETY: as the caller guarantees.
                unsafe {
                    out.add(i - 1).write(v);
                    low.add(i - 1).write(v as u8);
                }
                all |= v;
            }
        }
        all
    }

    /// The DCT step for item `i` given its and item `i - 1`'s low words and lengths.
    #[inline(always)]
    fn dct_with(&self, i: usize, lh: u64, rh: u64, ll: u32, rl: u32) -> u64 {
        let m = ll.min(rl);
        let x = lh ^ rh;
        // (two equal words count 64 trailing zeros, so the shorter length stands for them;
        // only strings that agree in a whole word need the further words. No branch on
        // whether the words are equal: neighbours in a repeat are, now and then)
        let p = x.trailing_zeros().min(m);
        if p >= 64 {
            return self.dct_slow(i);
        }
        2 * p as u64 + (((rh >> p) & 1) & (p < rl) as u64)
    }

    #[cold]
    fn dct_slow(&self, i: usize) -> u64 {
        let m = self.len[i - 1].min(self.len[i]);
        let mut p = m;
        for w in 0..m.div_ceil(64) as usize {
            let x = self.word(i - 1, w) ^ self.word(i, w);
            if x != 0 {
                p = (64 * w as u32 + x.trailing_zeros()).min(m);
                break;
            }
        }
        let b = if p < self.len[i] {
            (self.word(i, (p / 64) as usize) >> (p % 64)) & 1
        } else {
            0
        };
        2 * p as u64 + b
    }
}

/// Width of a DCT value when it is concatenated into the next level's bit strings
/// (lcptools: bit length, at least 2).
#[inline]
pub(crate) fn value_width(v: u64) -> u32 {
    (64 - v.leading_zeros()).max(2)
}

/// One DCT step on single-word bit strings: compress `right` relative to its left neighbour.
/// Returns `2p + b`, where `p` is the index of the first differing bit from the right (capped
/// at the shorter length) and `b` is `right`'s bit at `p` (0 past its end).
#[inline]
pub(crate) fn dct_value_words(left: u64, left_len: u32, right: u64, right_len: u32) -> u64 {
    let m = left_len.min(right_len);
    let x = left ^ right;
    let p = if x != 0 { x.trailing_zeros().min(m) } else { m };
    let b = if p < right_len && p < 64 {
        (right >> p) & 1
    } else {
        0
    };
    2 * p as u64 + b
}

#[cfg(test)]
mod tests {
    use super::*;

    fn arena(items: &[&[(u64, u32)]]) -> BitArena {
        let mut a = BitArena::with_capacity(items.len());
        for it in items {
            for &(v, w) in it.iter() {
                a.push_bits(v, w);
            }
            a.finish_item();
        }
        a
    }

    #[test]
    fn push_across_word_boundary() {
        let a = arena(&[&[(0x3, 2); 40]]);
        assert_eq!(a.len[0], 80);
        assert_eq!((a.word(0, 0), a.word(0, 1), a.word(0, 2)), (u64::MAX, 0xffff, 0));
    }

    #[test]
    fn dct_first_difference() {
        // left = ...0b1010, right = ...0b0110: lowest differing bit is bit 2, right has 1 there.
        let a = arena(&[&[(0b1010, 4)], &[(0b0110, 4)]]);
        assert_eq!(a.dct(1), 2 * 2 + 1);
        assert_eq!(dct_value_words(0b1010, 4, 0b0110, 4), 5);
    }

    #[test]
    fn dct_suffix_match_uses_next_bit_of_right() {
        // right = 0b1_01 (3 bits), left = 0b01 (2 bits): all 2 shared bits match, p = 2,
        // right's bit 2 is 1.
        assert_eq!(dct_value_words(0b01, 2, 0b101, 3), 5);
        // right shorter: the bit past its end is 0.
        assert_eq!(dct_value_words(0b101, 3, 0b01, 2), 4);
    }

    #[test]
    fn dct_difference_in_second_word() {
        let a = arena(&[&[(0, 64), (0b1, 2)], &[(0, 64), (0b0, 2)]]);
        assert_eq!(a.dct(1), 2 * 64);
        // Long items among short ones keep their own words.
        let a = arena(&[
            &[(1, 2)],
            &[(0, 64), (0b10, 2)],
            &[(0, 64)],
            &[(0, 64), (0b11, 2)],
        ]);
        // Bit 0 differs (1 vs 0), and right's bit 0 is 0.
        assert_eq!(a.dct(1), 0);
        assert_eq!(a.dct(2), 2 * 64);
        // All 64 shared bits agree; right's bit 64 is 1.
        assert_eq!(a.dct(3), 2 * 64 + 1);
        assert_eq!(a.word(3, 1), 0b11);
        assert_eq!(a.word(1, 1), 0b10);
    }

    /// The flat layout gives what the bits spell out, item by item.
    #[test]
    fn dct_matches_bit_strings() {
        let mut x = 7u64;
        let mut rnd = || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        for _ in 0..2000 {
            let items: Vec<Vec<(u64, u32)>> = (0..6)
                .map(|_| {
                    let k = (rnd() % 30) as usize;
                    // Few distinct values, so neighbours often share long suffixes.
                    (0..k)
                        .map(|_| (rnd() % 2, 1 + (rnd() % 2) as u32))
                        .map(|(v, w)| (v & ((1 << w) - 1), w))
                        .collect()
                })
                .collect();
            let refs: Vec<&[(u64, u32)]> = items.iter().map(|v| v.as_slice()).collect();
            let a = arena(&refs);
            let bits: Vec<Vec<u8>> = items
                .iter()
                .map(|it| {
                    it.iter()
                        .flat_map(|&(v, w)| (0..w).map(move |b| ((v >> b) & 1) as u8))
                        .collect()
                })
                .collect();
            let mut all = vec![0; items.len() - 1];
            let mut low = vec![0; items.len() - 1];
            let set = a.dct_all(&mut all, &mut low);
            assert_eq!(set, all.iter().fold(0, |x, &v| x | v));
            assert_eq!(low, all.iter().map(|&v| v as u8).collect::<Vec<_>>());
            #[cfg(target_arch = "aarch64")]
            {
                let (mut wide, mut bytes) = (vec![9u64; items.len() - 1], vec![9u8; items.len() - 1]);
                // SAFETY: both have `a.len() - 1` values.
                let got = unsafe { a.dct_all_neon(wide.as_mut_ptr(), bytes.as_mut_ptr()) };
                assert_eq!((got, &wide, &bytes), (set, &all, &low), "{:?}", items);
            }
            #[cfg(target_arch = "x86_64")]
            if crate::simd::detected().includes(crate::simd::Level::Avx512) {
                let (mut wide, mut bytes) = (vec![9u64; items.len() + 7], vec![9u8; items.len() + 7]);
                // SAFETY: the CPU has the features, and both have `a.len() + 7` values.
                let got = unsafe { a.dct_all_avx512(wide.as_mut_ptr(), bytes.as_mut_ptr()) };
                assert_eq!(
                    (got, &wide[1..items.len()], &bytes[1..items.len()]),
                    (set, &all[..], &low[..])
                );
                assert_eq!((wide[0], bytes[0]), (0, 0));
            }
            for i in 1..items.len() {
                let (l, r) = (&bits[i - 1], &bits[i]);
                let m = l.len().min(r.len());
                let p = (0..m).find(|&k| l[k] != r[k]).unwrap_or(m);
                let want = 2 * p as u64 + r.get(p).copied().unwrap_or(0) as u64;
                assert_eq!(a.dct(i), want, "{:?}", items);
                assert_eq!(all[i - 1], want, "{:?}", items);
            }
        }
    }
}
