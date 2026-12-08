//! Explaining read bases between two anchors, or past the last one, with zero or more exons.
//!
//! The read bases start at a fixed point that corresponds to a genome position. They are
//! explained by continuing on the genome from there (the upstream exon), then optionally
//! passing through candidate exon windows, each entered after an intron and left before the
//! next one, and finally either arriving at a far fixed point (a gap between two anchors) or
//! stopping with the rest of the read clipped (a read end). Every read base is paid for:
//! aligned (banded affine costs), or clipped. Each
//! window used costs `EXTRA_INTRON` on top of its splice sites, so an exon is added only when
//! it explains more than it costs.
//!
//! A `View` reads the genome forwards or backwards from an origin, so that the read's left end
//! is solved by the same code as its right end.

use crate::index::GenomeIndex;
use crate::map::{
    GAP_EXT, GAP_OPEN, INF, INS_EXT, MISMATCH, acceptor_motif, acceptor_pen, band_prefix, donor_motif,
    donor_pen, site_pens,
};

/// Price of each exon added between two fixed points (besides its splice sites).
pub(crate) const EXTRA_INTRON: u32 = 20;
/// Price of a read base left unaligned at a read end (the match it forgoes).
pub(crate) const CLIP: u32 = 2;
const BIG: u32 = 1 << 28;

/// The genome read from `origin`, forwards or backwards. Position `p` of the view is the
/// boundary after its first `p` bases.
#[derive(Clone, Copy, Debug)]
pub(crate) struct View {
    pub origin: u32,
    pub rev: bool,
}

impl View {
    #[inline]
    pub fn base(&self, ix: &GenomeIndex, k: u32) -> u8 {
        if self.rev {
            ix.base(self.origin - 1 - k)
        } else {
            ix.base(self.origin + k)
        }
    }
    #[inline]
    pub fn real(&self, p: u32) -> u32 {
        if self.rev {
            self.origin - p
        } else {
            self.origin + p
        }
    }
    /// The 32 bases from view position `p` on, in the direction of travel, packed two bits
    /// each with the first base lowest; `None` too close to the genome's start to read them.
    #[inline]
    pub fn word(&self, ix: &GenomeIndex, p: u32) -> Option<u64> {
        if !self.rev {
            return Some(ix.word(self.origin + p));
        }
        let x = self.origin - p; // the bases x-1, x-2, ... in that order
        if x < 32 {
            return None;
        }
        // reverse the order of the 32 two-bit groups
        let mut w = ix.word(x - 32).swap_bytes();
        w = ((w >> 4) & 0x0f0f_0f0f_0f0f_0f0f) | ((w & 0x0f0f_0f0f_0f0f_0f0f) << 4);
        w = ((w >> 2) & 0x3333_3333_3333_3333) | ((w & 0x3333_3333_3333_3333) << 2);
        Some(w)
    }
    /// Bases the view has before it reaches the end of the sequence it starts in (see
    /// [`GenomeIndex::seq_room`]): an alignment never runs on into the next sequence.
    pub fn room(&self, ix: &GenomeIndex) -> u32 {
        ix.seq_room(self.origin, self.rev)
    }
    /// Cost of an intron starting at boundary `p` in the direction of travel.
    #[inline]
    fn leave(&self, ix: &GenomeIndex, p: u32, minus: bool) -> u32 {
        let x = self.real(p);
        (if self.rev {
            acceptor_pen(ix, x, minus)
        } else {
            donor_pen(ix, x, minus)
        }) as u32
    }
    /// Cost of an intron ending at boundary `p` in the direction of travel.
    /// The motif part of [`Self::enter`] alone.
    #[inline]
    pub fn enter_motif(&self, ix: &GenomeIndex, p: u32, minus: bool) -> u32 {
        let x = self.real(p);
        (if self.rev {
            donor_motif(ix, x, minus)
        } else {
            acceptor_motif(ix, x, minus)
        }) as u32
    }
    /// For the `len + 1` boundaries from `vs` on: the cost of an intron ending there plus
    /// `add`, the cost of one starting there, and (when wanted) the base before each (4
    /// before the first).
    #[allow(clippy::too_many_arguments)]
    fn sites(
        &self,
        ix: &GenomeIndex,
        vs: u32,
        len: usize,
        minus: bool,
        add: u32,
        s: &mut Sites,
        want_bases: bool,
    ) {
        self.sites_of(ix, vs, len, minus, add, s, want_bases);
        if s.both {
            let (e, l) = (std::mem::take(&mut s.enter), std::mem::take(&mut s.leave));
            self.sites_of(ix, vs, len, !minus, add, s, want_bases);
            for (x, y) in s.enter.iter_mut().zip(&e) {
                *x = (*x).min(*y);
            }
            for (x, y) in s.leave.iter_mut().zip(&l) {
                *x = (*x).min(*y);
            }
            (s.enter2, s.leave2) = (e, l);
        }
    }
    /// [`Self::sites`] for one transcript strand.
    #[allow(clippy::too_many_arguments)]
    fn sites_of(
        &self,
        ix: &GenomeIndex,
        vs: u32,
        len: usize,
        minus: bool,
        add: u32,
        s: &mut Sites,
        want_bases: bool,
    ) {
        let l = len as u32;
        let (lo, hi) = if self.rev {
            ((self.origin - vs).wrapping_sub(l), self.origin - vs)
        } else {
            (self.origin + vs, self.origin + vs + l)
        };
        s.enter.clear();
        s.leave.clear();
        s.gb.clear();
        let fits = !self.rev || self.origin - vs >= l;
        if fits && site_pens(ix, lo, hi, minus, &mut s.bases, &mut s.donors, &mut s.acceptors) {
            if self.rev {
                s.enter.extend(s.donors.iter().rev().map(|&c| c + add));
                s.leave.extend(s.acceptors.iter().rev());
            } else {
                s.enter.extend(s.acceptors.iter().map(|&c| c + add));
                s.leave.extend_from_slice(&s.donors);
            }
            if want_bases {
                s.gb.push(4);
                if self.rev {
                    s.gb.extend(s.bases[3..len + 3].iter().rev());
                } else {
                    s.gb.extend_from_slice(&s.bases[3..len + 3]);
                }
            }
            return;
        }
        s.enter
            .extend((0..=l).map(|j| add + self.enter(ix, vs + j, minus)));
        s.leave.extend((0..=l).map(|j| self.leave(ix, vs + j, minus)));
        if want_bases {
            s.gb.push(4);
            s.gb.extend((0..l).map(|j| self.base(ix, vs + j)));
        }
    }
    #[inline]
    pub fn enter(&self, ix: &GenomeIndex, p: u32, minus: bool) -> u32 {
        let x = self.real(p);
        (if self.rev {
            donor_pen(ix, x, minus)
        } else {
            acceptor_pen(ix, x, minus)
        }) as u32
    }
}

/// Splice-site costs and bases of a stretch of a view (see [`View::sites`]), and the buffers
/// they are worked out in.
#[derive(Default)]
pub(crate) struct Sites {
    enter: Vec<u32>,
    leave: Vec<u32>,
    gb: Vec<u8>,
    bases: Vec<u8>,
    donors: Vec<u32>,
    acceptors: Vec<u32>,
    /// Set: every cost is the lower of the two transcript strands' (for a bound that holds
    /// for both strands).
    both: bool,
    enter2: Vec<u32>,
    leave2: Vec<u32>,
}

/// The read from position `q`, forwards or backwards.
#[derive(Clone, Copy, Debug)]
pub(crate) struct ReadView {
    pub q: u32,
    pub rev: bool,
}

impl ReadView {
    #[inline]
    pub fn base(&self, read: &[u8], i: usize) -> u8 {
        if self.rev {
            read[self.q as usize - 1 - i]
        } else {
            read[self.q as usize + i]
        }
    }
    #[inline]
    pub fn real(&self, i: u32) -> u32 {
        if self.rev { self.q - i } else { self.q + i }
    }
}

/// One intron of a solution, in the direction of travel and in real coordinates: the read
/// boundary where it falls, where the genome is left and where it is entered again.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Hop {
    pub q: u32,
    pub leave: u32,
    pub enter: u32,
}

#[derive(Clone, Debug, Default)]
pub(crate) struct Solved {
    pub cost: u32,
    pub hops: Vec<Hop>,
    /// Read ends only: where the alignment stops (read boundary, genome boundary), real.
    pub end: (u32, u32),
}

/// The solver's working storage, kept between solves. `cur`, `curp`: per read position, the
/// cost of having left the genome there and where, for the level being built. `lev_p`: `curp`
/// as it was after each level, one after another. `via`: per level and read position, where
/// the level's window was entered (read position, view position) by the path that left the
/// genome there, or `NO_VIA`. `rows`: the rows of a window's table.
#[derive(Default)]
struct Work {
    cur: Vec<u32>,
    curp: Vec<u32>,
    lev_p: Vec<u32>,
    via: Vec<(u32, u32)>,
    rows: [Vec<u64>; 4],
    /// The rows of a window's table in narrow cells, and the window's entering and leaving
    /// costs prepared for them (see [`Narrow`]).
    rows32: [Vec<u32>; 4],
    en32: Vec<u32>,
    lv32: Vec<u32>,
}
const NO_VIA: (u32, u32) = (u32::MAX, 0);

/// What a pair of prefix tables was computed for: where the read and the genome start, the
/// direction, the length and the far point (`None` before any).
type Key = Option<(u32, bool, usize, u32, Option<u32>)>;

#[derive(Default)]
pub(crate) struct Bufs {
    e1: Vec<u16>,
    e2: Vec<u16>,
    tmp: Vec<u16>,
    /// What `e1` (and `e2`) currently hold: the tables depend only on where the read and the
    /// genome start, the direction, the length and the far point, not on the strand or the
    /// windows, so repeated solves of one gap reuse them.
    key1: Key,
    key2: Key,
    /// Level 0 and the far side, cached per tables and strand.
    l0_key: Option<(Key, bool)>,
    l0_cur: Vec<u32>,
    l0_p: Vec<u32>,
    l0_end: (u32, usize, u32),
    r_key: Option<(Key, bool)>,
    r_cost: Vec<u32>,
    r_j: Vec<u32>,
    r_leave: Vec<u32>,
    sites: Sites,
    work: Work,
    /// Work counters: solves, prefix-table cells filled, window cells filled.
    /// Set while the windows given are known exons (and the answer is kept only if every
    /// junction in it is a known one): an exon then costs nothing on top of its sites, so
    /// that a known exon of three bases beats writing them as an insertion.
    pub known_only: bool,
    /// What an exon costs on top of its sites while `known_only` is set.
    pub known_extra: u32,
    pub calls: u64,
    pub prefix_cells: u64,
    pub window_cells: u64,
    /// Window cells filled as narrow cells (of `window_cells`).
    pub narrow_cells: u64,
}

/// A copy of the prefix tables of one gap, to solve it again later without recomputing them.
#[derive(Clone, Default)]
pub(crate) struct Tables {
    key: Key,
    e1: Vec<u16>,
    e2: Vec<u16>,
}

impl Bufs {
    /// Price every splice site as on its cheaper transcript strand (`on`), or per strand
    /// again; what is cached per strand is dropped either way.
    pub fn set_both_strands(&mut self, on: bool) {
        self.sites.both = on;
        self.l0_key = None;
        self.r_key = None;
    }
    /// The tables of the gap solved last (both must be present: a gap between two anchors).
    pub fn stash(&self) -> Tables {
        debug_assert!(self.key1 == self.key2);
        Tables {
            key: self.key1,
            e1: self.e1.clone(),
            e2: self.e2.clone(),
        }
    }

    /// Put stashed tables back, unless they are the current ones.
    pub fn restore(&mut self, t: &Tables) {
        if t.key.is_some() && self.key1 != t.key {
            self.e1.clear();
            self.e1.extend_from_slice(&t.e1);
            self.e2.clear();
            self.e2.extend_from_slice(&t.e2);
            self.key1 = t.key;
            self.key2 = t.key;
            self.l0_key = None;
            self.r_key = None;
        }
    }

    /// Forget the cached tables (the read changed).
    pub fn reset(&mut self) {
        self.key1 = None;
        self.key2 = None;
        self.l0_key = None;
        self.r_key = None;
    }
}

/// Solve `m` read bases from `rv` against the genome from `gv`.
///
/// `far` is the real genome position of the far fixed point (the read bases then end exactly
/// there; `gv` and `rv` must be forward); without it the read end is free and unexplained
/// bases are clipped. `windows` are candidate exons as (view position, length, read offset
/// that goes with the window's start, half-width of the band around that diagonal or 0 for the
/// usual one), in travel order; they may overlap. `minus` is the transcript strand.
const SH: u32 = 32;

/// Narrow cells are used unless `SPEARFISH_WIDE_ROWS` is set (for comparing the two).
fn narrow_rows() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("SPEARFISH_WIDE_ROWS").is_none())
}
const BIGP: u64 = (BIG as u64) << SH;

/// One row of a candidate exon's table. A cell is one word: its cost above, and below it where
/// its path entered the window. `pd`, `pu` are the row above at the same and the next k, `ur`
/// its cells that end in read bases left out (next k); `hr`, `nu` receive this row. Returns the
/// cheapest way to leave the window in this row and the cheapest cell to end the read in, each
/// as cost above and offset in the row below (`u64::MAX`: none), and the row's lowest cost.
#[allow(clippy::too_many_arguments)]
#[inline(always)]
fn window_row_body<const WIDE: bool>(
    pd: &[u64],
    pu: &[u64],
    ur: &[u64],
    hr: &mut [u64],
    nu: &mut [u64],
    en: &[u32],
    lv: &[u32],
    g: &[u8],
    ri: u8,
    entry: u64,
    j_lo: usize,
    j_min: usize,
) -> (u64, u64, u64) {
    let open_ins = ((GAP_OPEN + INS_EXT) as u64) << SH;
    let ins_ext = (INS_EXT as u64) << SH;
    let mismatch = (MISMATCH as u64) << SH;
    let len = hr.len();
    let (pd, pu, ur, nu) = (&pd[..len], &pu[..len], &ur[..len], &mut nu[..len]);
    let (en, lv, g) = (&en[..len], &lv[..len], &g[..len]);
    // every way into a cell but along the row
    for x in 0..len {
        let j = j_lo + x;
        // (selections are written as masks: these branches are not predictable)
        let may = ((j >= j_min) as u64).wrapping_neg();
        let e = ((entry + (((en[x] as u64) << SH) | j as u64)) & may) | (BIGP & !may);
        // (i - 1, j) is k + 1 in the row above
        let f = (ur[x] + ins_ext).min(pu[x] + open_ins).min(BIGP);
        // (i - 1, j - 1) is the same k in the row above
        let d = pd[x] + ((ri != g[x]) as u64) * mismatch;
        nu[x] = f;
        hr[x] = e.min(d).min(f).min(BIGP);
    }
    // along the row (`left` never exceeds BIGP + open_del, since a cell is at most BIGP)
    #[cfg(target_arch = "x86_64")]
    if WIDE {
        // SAFETY: WIDE is set only by the copy built (and called) with AVX-512.
        unsafe { row_gap_avx512(hr) };
    } else {
        row_gap(hr);
    }
    #[cfg(target_arch = "aarch64")]
    row_gap_fours(hr);
    #[cfg(not(any(target_arch = "x86_64", target_arch = "aarch64")))]
    row_gap(hr);
    // something of the window is used: it can be left here, or the read can end
    let (mut bl, mut be, mut low) = (u64::MAX, u64::MAX, u64::MAX);
    for x in 0..len {
        let c = hr[x];
        low = low.min(c);
        let unused = (((c < BIGP) & ((j_lo + x) as u64 > (c & 0xffff))) as u64).wrapping_sub(1);
        let cost = c >> SH;
        let l = (((cost + lv[x] as u64) << 16) | x as u64) | unused;
        let t = ((cost << 16) | x as u64) | unused;
        bl = bl.min(l);
        be = be.min(t);
    }
    (bl, be, low >> SH)
}

/// The gap along a row: every cell becomes the cheaper of itself and a gap from a cell before
/// it (opening costs GAP_OPEN + GAP_EXT, each further base GAP_EXT).
#[cfg(any(not(target_arch = "aarch64"), test))]
#[inline(always)]
fn row_gap(hr: &mut [u64]) {
    let open_del = ((GAP_OPEN + GAP_EXT) as u64) << SH;
    let del_ext = (GAP_EXT as u64) << SH;
    // (`left` never exceeds BIGP + open_del, since a cell is at most BIGP; a gap opened from
    // a cell that a gap just lowered never beats that gap extended, so the cell as it was is
    // enough here and the chain from cell to cell is one addition and one comparison)
    let mut left = BIGP;
    for c in hr.iter_mut() {
        let open = *c + open_del;
        *c = (*c).min(left);
        left = (left + del_ext).min(open);
    }
}

/// `row_gap`, four cells at a time and without its chain from cell to cell: as in
/// `row_gap_avx512`, the cheapest gap into cell x is the least a[y] before x, less
/// (len - x) * ext, with a[y] = cell y + open + (len - 1 - y) * ext. Inside the four the
/// running minimum is taken afresh, so one comparison per four cells (the carried minimum) is
/// all that waits for the cells before; the processor works on several fours at once. Plain
/// code, for aarch64, where NEON has no 64-bit minimum. The results are those of `row_gap`
/// exactly.
#[cfg(any(target_arch = "aarch64", test))]
#[inline(always)]
fn row_gap_fours(hr: &mut [u64]) {
    let open_del = ((GAP_OPEN + GAP_EXT) as u64) << SH;
    let del_ext = (GAP_EXT as u64) << SH;
    let len = hr.len();
    // (a[y] for the first cell of the four, and what brings a minimum back to a cost there)
    let mut a = open_del + len as u64 * del_ext - del_ext;
    let mut back = len as u64 * del_ext;
    let mut carry = BIGP + back;
    let (fours, rest) = hr.as_chunks_mut::<4>();
    for c in fours {
        let p0 = c[0] + a;
        let p1 = (c[1] + (a - del_ext)).min(p0);
        let p2 = (c[2] + (a - 2 * del_ext)).min(p1);
        let p3 = (c[3] + (a - 3 * del_ext)).min(p2);
        c[0] = c[0].min(carry - back);
        c[1] = c[1].min(carry.min(p0) - (back - del_ext));
        c[2] = c[2].min(carry.min(p1) - (back - 2 * del_ext));
        c[3] = c[3].min(carry.min(p2) - (back - 3 * del_ext));
        carry = carry.min(p3);
        a -= 4 * del_ext;
        back -= 4 * del_ext;
    }
    // the cells left over, one by one as in `row_gap`
    let mut left = carry - back;
    for c in rest {
        let open = *c + open_del;
        *c = (*c).min(left);
        left = (left + del_ext).min(open);
    }
}

/// `row_gap`, eight cells at a time. The gap that reaches cell x from cell y < x costs
/// open + (x - 1 - y) * ext, so with a[y] = cell y + open + (len - 1 - y) * ext the cheapest
/// gap into x is the least a[y] before x, less (len - x) * ext: a running minimum, taken by
/// three doubling steps inside the eight and one carried word between them. The results are
/// those of `row_gap` exactly.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx512f")]
unsafe fn row_gap_avx512(hr: &mut [u64]) {
    use std::arch::x86_64::*;
    let open_del = ((GAP_OPEN + GAP_EXT) as u64) << SH;
    let del_ext = (GAP_EXT as u64) << SH;
    let len = hr.len();
    // SAFETY (all of it): loads and stores are of whole eights inside `hr`, or masked to
    // the cells that remain.
    unsafe {
        let ramp = _mm512_mullo_epi64(
            _mm512_set_epi64(7, 6, 5, 4, 3, 2, 1, 0),
            _mm512_set1_epi64(del_ext as i64),
        );
        let none = _mm512_set1_epi64(-1);
        let last = _mm512_set1_epi64(7);
        let mut carry = _mm512_set1_epi64((BIGP + len as u64 * del_ext) as i64);
        let mut x = 0;
        while x < len {
            let rem = len - x;
            let k: __mmask8 = if rem >= 8 { 0xff } else { (1u8 << rem) - 1 };
            let at = hr.as_mut_ptr().add(x) as *mut i64;
            // (cells past the end read as "none"; what they turn into is never stored and
            // never reaches a cell before them)
            let c = _mm512_mask_loadu_epi64(none, k, at);
            let a0 = (open_del + (len - 1 - x) as u64 * del_ext) as i64;
            let mut p = _mm512_sub_epi64(_mm512_add_epi64(c, _mm512_set1_epi64(a0)), ramp);
            p = _mm512_min_epu64(p, _mm512_alignr_epi64::<7>(p, none));
            p = _mm512_min_epu64(p, _mm512_alignr_epi64::<6>(p, none));
            p = _mm512_min_epu64(p, _mm512_alignr_epi64::<4>(p, none));
            // (the running minimum includes the cell itself, as a gap of no length that
            // costs GAP_OPEN: never cheaper than the cell)
            let before = _mm512_min_epu64(carry, p);
            let back = _mm512_set1_epi64(((len - x) as u64 * del_ext) as i64);
            let left = _mm512_add_epi64(_mm512_sub_epi64(before, back), ramp);
            _mm512_mask_storeu_epi64(at, k, _mm512_min_epu64(c, left));
            carry = _mm512_min_epu64(carry, _mm512_permutexvar_epi64(last, p));
            x += 8;
        }
    }
}

/// How the cells of one window's table are packed into 32 bits. From the top: the cost, in
/// as many bits as the window can need; then which cell the path entered the window in, as
/// its number counted row by row from the window's first row (so that the order of two entries
/// is the order of their read positions and then their window positions, as in the wide
/// cell); and in the lowest bit whether the path has used a base of the window. One unsigned
/// comparison of two cells is then the comparison the wide cells make, and twice as many
/// cells fit a vector.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Narrow {
    /// Bits below the cost.
    sh: u32,
    /// The cost that stands for "no path" (a power of two; real costs are below it).
    big: u32,
}

/// A leaving cost that stands for "no site" in a narrow row.
const NO_LEAVE: u32 = 1 << 23;

impl Narrow {
    /// The packing for a window of `rows` rows of `ww` cells whose entry costs are `cur` and
    /// whose sites cost `enter` and `leave`, or `None` when a cell could not hold every cost
    /// and entry the window can produce (the wide cells are used then).
    fn of(rows: usize, ww: usize, cur: &[u32], enter: &[u32], leave: &[u32]) -> Option<Narrow> {
        if ww > 256 || rows > 1 << 20 {
            return None;
        }
        let most = |v: &[u32]| v.iter().copied().filter(|&c| c < BIG).max().unwrap_or(0) as u64;
        // (a path gains a row by a match, a mismatch or a read base left out, and a cell along
        // the row by a genome base left out, of which a band allows `ww` more than rows)
        let step = (MISMATCH as u64).max((GAP_OPEN + INS_EXT) as u64);
        let along = (GAP_OPEN + GAP_EXT) as u64;
        let reach =
            most(cur) + most(enter) + most(leave) + rows as u64 * step + (rows + ww) as u64 * along + 16;
        if reach >= 1 << 22 {
            return None;
        }
        let k = 64 - reach.max(1023).leading_zeros();
        let sh = 32 - (k + 1);
        (((rows * ww) as u64) <= 1 << (sh - 1)).then_some(Narrow { sh, big: 1 << k })
    }
    /// Where the path of cell `c` entered the window: rows after the window's first, and cell
    /// of that row.
    #[inline]
    fn entry(&self, c: u32, ww: usize) -> (usize, usize) {
        let id = ((c & ((1 << self.sh) - 1)) >> 1) as usize;
        (id / ww, id % ww)
    }
}

/// [`window_row_body`] on narrow cells. `en`, `lv` are the window's costs as prepared by
/// `solve` (`en` shifted, and both with their own "none"); `entry` is the entry cost shifted,
/// `id0` the number of the row's first cell (shifted past the low bit), `x_min` the first cell
/// the window may be entered in. Returns the cheapest way to leave and the cheapest cell to
/// end the read in, each as cost above and offset in the low 8 bits (`u32::MAX`: none; a cost
/// of `NO_LEAVE` or more: none), and the row's lowest cost.
#[allow(clippy::too_many_arguments)]
#[inline(always)]
fn window_row32_body(
    pd: &[u32],
    pu: &[u32],
    ur: &[u32],
    hr: &mut [u32],
    nu: &mut [u32],
    en: &[u32],
    lv: &[u32],
    g: &[u8],
    ri: u8,
    entry: u32,
    id0: u32,
    x_min: usize,
    nw: Narrow,
) -> (u32, u32, u32) {
    let sh = nw.sh;
    let bigp = nw.big << sh;
    let open_ins = ((GAP_OPEN + INS_EXT) as u32) << sh;
    let ins_ext = (INS_EXT as u32) << sh;
    let mismatch = (MISMATCH as u32) << sh;
    let len = hr.len();
    let (pd, pu, ur, nu) = (&pd[..len], &pu[..len], &ur[..len], &mut nu[..len]);
    let (en, lv, g) = (&en[..len], &lv[..len], &g[..len]);
    let enter = entry.wrapping_add(id0);
    for x in 0..len {
        let may = ((x >= x_min) as u32).wrapping_neg();
        let e = (enter.wrapping_add(en[x]).wrapping_add(2 * x as u32) & may) | (bigp & !may);
        let f = (ur[x] + ins_ext).min(pu[x] + open_ins).min(bigp);
        // (a step along the diagonal uses a base of the window)
        let d = (pd[x] + ((ri != g[x]) as u32) * mismatch) | 1;
        nu[x] = f;
        hr[x] = e.min(d).min(f).min(bigp);
    }
    row_gap32(hr, sh, bigp);
    let (mut bl, mut be, mut low) = (u32::MAX, u32::MAX, u32::MAX);
    for x in 0..len {
        let c = hr[x];
        low = low.min(c);
        let unused = (((c < bigp) & (c & 1 == 1)) as u32).wrapping_sub(1);
        let cost = c >> sh;
        let l = (((cost + lv[x]) << 8) | x as u32) | unused;
        let t = ((cost << 8) | x as u32) | unused;
        bl = bl.min(l);
        be = be.min(t);
    }
    (bl, be, low >> sh)
}

/// [`row_gap`] on narrow cells (a gap along the row uses a base of the window).
#[inline(always)]
fn row_gap32(hr: &mut [u32], sh: u32, bigp: u32) {
    let open_del = ((GAP_OPEN + GAP_EXT) as u32) << sh;
    let del_ext = (GAP_EXT as u32) << sh;
    let mut left = bigp;
    for c in hr.iter_mut() {
        let open = (*c | 1) + open_del;
        *c = (*c).min(left);
        left = (left + del_ext).min(open);
    }
}

/// [`window_row32_body`] by vectors of sixteen cells, in one pass: each sixteen is taken from
/// the rows above, sent along the row and searched for the row's best cells while it is in
/// registers. The gap along the row is the running minimum of [`row_gap_avx512`], counted
/// from the sixteen cells at hand: with a[y] = cell y + open + (15 - y) * ext for the cells
/// of the sixteen, the cheapest gap into cell x of them is the least of a[y] before x and of
/// the cheapest gap into the first cell of the next sixteen that comes from before these,
/// less (16 - x) * ext. A row has at most 256 cells and "no path" is at least 1024, so those
/// sums stay inside the cost's bits. The results are those of the plain code exactly.
#[cfg(target_arch = "x86_64")]
#[allow(clippy::too_many_arguments)]
#[target_feature(enable = "avx512f,avx512bw,avx512vl")]
unsafe fn window_row32_avx512(
    pd: &[u32],
    pu: &[u32],
    ur: &[u32],
    hr: &mut [u32],
    nu: &mut [u32],
    en: &[u32],
    lv: &[u32],
    g: &[u8],
    ri: u8,
    entry: u32,
    id0: u32,
    x_min: usize,
    nw: Narrow,
) -> (u32, u32, u32) {
    use std::arch::x86_64::*;
    let sh = nw.sh;
    let bigp = nw.big << sh;
    let len = hr.len();
    assert!(
        pd.len() >= len
            && pu.len() >= len
            && ur.len() >= len
            && nu.len() >= len
            && en.len() >= len
            && lv.len() >= len
            && g.len() >= len
    );
    let open_del = ((GAP_OPEN + GAP_EXT) as u32) << sh;
    let del_ext = (GAP_EXT as u32) << sh;
    // SAFETY (all of it): every load and store is of sixteen cells inside the slices, whose
    // lengths were just checked, or masked to the cells that remain.
    unsafe {
        let iota = _mm512_set_epi32(15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1, 0);
        // For the gap along the row, counted from the sixteen at hand, so that nothing of it
        // moves on with the row but the one minimum: what a gap opened in a cell costs when
        // it reaches the first cell of the next sixteen, and how much less a gap that
        // reaches that cell costs when it stops at this one.
        let ramp = _mm512_mullo_epi32(iota, _mm512_set1_epi32(del_ext as i32));
        let av = _mm512_sub_epi32(_mm512_set1_epi32((open_del + 15 * del_ext) as i32), ramp);
        let backv = _mm512_sub_epi32(_mm512_set1_epi32((16 * del_ext) as i32), ramp);
        let step = _mm512_set1_epi32((16 * del_ext) as i32);
        let sixteen = _mm512_set1_epi32(16);
        let none = _mm512_set1_epi32(-1);
        let one = _mm512_set1_epi32(1);
        let last = _mm512_set1_epi32(15);
        let bigv = _mm512_set1_epi32(bigp as i32);
        let open_ins = _mm512_set1_epi32((((GAP_OPEN + INS_EXT) as u32) << sh) as i32);
        let ins_ext = _mm512_set1_epi32(((INS_EXT as u32) << sh) as i32);
        let mismatch = _mm512_set1_epi32(((MISMATCH as u32) << sh) as i32);
        let enter = _mm512_set1_epi32(entry.wrapping_add(id0) as i32);
        let first_in = _mm512_set1_epi32(x_min.min(1 << 30) as i32);
        let read = _mm_set1_epi8(ri as i8);
        let count = _mm_cvtsi32_si128(sh as i32);
        // (the cheapest gap into the first cell of the sixteen at hand)
        let mut carry = bigv;
        let mut xs = iota;
        let (mut blv, mut bev, mut lowv) = (none, none, none);
        let mut x = 0;
        while x < len {
            let rem = len - x;
            let k: __mmask16 = if rem >= 16 { 0xffff } else { (1u16 << rem) - 1 };
            // every way into a cell but along the row
            let may = _mm512_cmpge_epu32_mask(xs, first_in);
            let e = _mm512_add_epi32(
                _mm512_add_epi32(
                    enter,
                    _mm512_maskz_loadu_epi32(k, en.as_ptr().add(x) as *const i32),
                ),
                _mm512_add_epi32(xs, xs),
            );
            let e = _mm512_mask_blend_epi32(may, bigv, e);
            let f = _mm512_min_epu32(
                _mm512_add_epi32(
                    _mm512_maskz_loadu_epi32(k, ur.as_ptr().add(x) as *const i32),
                    ins_ext,
                ),
                _mm512_add_epi32(
                    _mm512_maskz_loadu_epi32(k, pu.as_ptr().add(x) as *const i32),
                    open_ins,
                ),
            );
            let f = _mm512_min_epu32(f, bigv);
            let differ = _mm_cmpneq_epi8_mask(_mm_maskz_loadu_epi8(k, g.as_ptr().add(x) as *const i8), read);
            let d = _mm512_maskz_loadu_epi32(k, pd.as_ptr().add(x) as *const i32);
            let d = _mm512_or_si512(_mm512_mask_add_epi32(d, differ, d, mismatch), one);
            _mm512_mask_storeu_epi32(nu.as_mut_ptr().add(x) as *mut i32, k, f);
            let c = _mm512_min_epu32(_mm512_min_epu32(e, d), f);
            // along the row (cells past the end count as "none" and are never stored)
            let p = _mm512_add_epi32(_mm512_or_si512(c, one), av);
            let mut p = _mm512_mask_blend_epi32(k, none, p);
            p = _mm512_min_epu32(p, _mm512_alignr_epi32::<15>(p, none));
            p = _mm512_min_epu32(p, _mm512_alignr_epi32::<14>(p, none));
            p = _mm512_min_epu32(p, _mm512_alignr_epi32::<12>(p, none));
            p = _mm512_min_epu32(p, _mm512_alignr_epi32::<8>(p, none));
            let ahead = _mm512_add_epi32(carry, step);
            let left = _mm512_sub_epi32(_mm512_min_epu32(ahead, p), backv);
            let c = _mm512_min_epu32(c, left);
            _mm512_mask_storeu_epi32(hr.as_mut_ptr().add(x) as *mut i32, k, c);
            carry = _mm512_min_epu32(ahead, _mm512_permutexvar_epi32(last, p));
            // leaving the window in this row, or ending the read
            lowv = _mm512_mask_min_epu32(lowv, k, lowv, c);
            // (no cell is above "no path", which has no low bit: the low bit alone says a
            // cell is a path that used the window. The cell's number goes under the cost,
            // and the cost of leaving is added above it.)
            let used = _mm512_mask_test_epi32_mask(k, c, one);
            let t = _mm512_or_si512(_mm512_slli_epi32::<8>(_mm512_srl_epi32(c, count)), xs);
            let l = _mm512_add_epi32(
                t,
                _mm512_slli_epi32::<8>(_mm512_maskz_loadu_epi32(k, lv.as_ptr().add(x) as *const i32)),
            );
            blv = _mm512_mask_min_epu32(blv, used, blv, l);
            bev = _mm512_mask_min_epu32(bev, used, bev, t);
            xs = _mm512_add_epi32(xs, sixteen);
            x += 16;
        }
        (
            _mm512_reduce_min_epu32(blv),
            _mm512_reduce_min_epu32(bev),
            _mm512_reduce_min_epu32(lowv) >> sh,
        )
    }
}

/// [`window_row32_avx512`] by vectors of eight cells; the cells left over at the end of the
/// row are done one by one.
#[cfg(target_arch = "x86_64")]
#[allow(clippy::too_many_arguments)]
#[target_feature(enable = "avx2")]
unsafe fn window_row32_avx2(
    pd: &[u32],
    pu: &[u32],
    ur: &[u32],
    hr: &mut [u32],
    nu: &mut [u32],
    en: &[u32],
    lv: &[u32],
    g: &[u8],
    ri: u8,
    entry: u32,
    id0: u32,
    x_min: usize,
    nw: Narrow,
) -> (u32, u32, u32) {
    use std::arch::x86_64::*;
    let sh = nw.sh;
    let bigp = nw.big << sh;
    let len = hr.len();
    assert!(
        pd.len() >= len
            && pu.len() >= len
            && ur.len() >= len
            && nu.len() >= len
            && en.len() >= len
            && lv.len() >= len
            && g.len() >= len
    );
    let open_del = ((GAP_OPEN + GAP_EXT) as u32) << sh;
    let del_ext = (GAP_EXT as u32) << sh;
    let open_ins_s = ((GAP_OPEN + INS_EXT) as u32) << sh;
    let ins_ext_s = (INS_EXT as u32) << sh;
    let mismatch_s = (MISMATCH as u32) << sh;
    let enter_s = entry.wrapping_add(id0);
    let (mut bl, mut be, mut low) = (u32::MAX, u32::MAX, u32::MAX);
    // (the cheapest gap along the row into the cell at hand)
    let mut left = bigp;
    let mut x = 0;
    // SAFETY: every load and store is of eight cells inside the slices, whose lengths were
    // just checked.
    unsafe {
        let iota = _mm256_set_epi32(7, 6, 5, 4, 3, 2, 1, 0);
        // For the gap along the row, counted from the eight at hand (see
        // `window_row32_avx512`): what a gap opened in a cell costs when it reaches the first
        // cell of the next eight, and how much less a gap that reaches that cell costs when
        // it stops at this one.
        let ramp = _mm256_mullo_epi32(iota, _mm256_set1_epi32(del_ext as i32));
        let av = _mm256_sub_epi32(_mm256_set1_epi32((open_del + 7 * del_ext) as i32), ramp);
        let backv = _mm256_sub_epi32(_mm256_set1_epi32((8 * del_ext) as i32), ramp);
        let step = _mm256_set1_epi32((8 * del_ext) as i32);
        let eight = _mm256_set1_epi32(8);
        let zero = _mm256_setzero_si256();
        let none = _mm256_set1_epi32(-1);
        let one = _mm256_set1_epi32(1);
        let by1 = _mm256_set_epi32(6, 5, 4, 3, 2, 1, 0, 0);
        let by2 = _mm256_set_epi32(5, 4, 3, 2, 1, 0, 0, 0);
        let last = _mm256_set1_epi32(7);
        let bigv = _mm256_set1_epi32(bigp as i32);
        let open_ins = _mm256_set1_epi32(open_ins_s as i32);
        let ins_ext = _mm256_set1_epi32(ins_ext_s as i32);
        let mismatch = _mm256_set1_epi32(mismatch_s as i32);
        let enter = _mm256_set1_epi32(enter_s as i32);
        // (cell numbers are small, so a signed comparison serves)
        let before_in = _mm256_set1_epi32(x_min.min(1 << 30) as i32 - 1);
        let read = _mm256_set1_epi32(ri as i32);
        let count = _mm_cvtsi32_si128(sh as i32);
        // (the cheapest gap into the first cell of the eight at hand)
        let mut carry = bigv;
        let mut xs = iota;
        let (mut blv, mut bev, mut lowv) = (none, none, none);
        let ld = |v: &[u32], x: usize| _mm256_loadu_si256(v.as_ptr().add(x) as *const __m256i);
        while x + 8 <= len {
            let may = _mm256_cmpgt_epi32(xs, before_in);
            let e = _mm256_add_epi32(_mm256_add_epi32(enter, ld(en, x)), _mm256_add_epi32(xs, xs));
            let e = _mm256_blendv_epi8(bigv, e, may);
            let f = _mm256_min_epu32(
                _mm256_add_epi32(ld(ur, x), ins_ext),
                _mm256_add_epi32(ld(pu, x), open_ins),
            );
            let f = _mm256_min_epu32(f, bigv);
            let gs = _mm256_cvtepu8_epi32(_mm_loadl_epi64(g.as_ptr().add(x) as *const __m128i));
            let same = _mm256_cmpeq_epi32(gs, read);
            let d = _mm256_or_si256(
                _mm256_add_epi32(ld(pd, x), _mm256_andnot_si256(same, mismatch)),
                one,
            );
            _mm256_storeu_si256(nu.as_mut_ptr().add(x) as *mut __m256i, f);
            let c = _mm256_min_epu32(_mm256_min_epu32(e, d), f);
            let mut p = _mm256_add_epi32(_mm256_or_si256(c, one), av);
            p = _mm256_min_epu32(
                p,
                _mm256_blend_epi32::<0x01>(_mm256_permutevar8x32_epi32(p, by1), none),
            );
            p = _mm256_min_epu32(
                p,
                _mm256_blend_epi32::<0x03>(_mm256_permutevar8x32_epi32(p, by2), none),
            );
            p = _mm256_min_epu32(
                p,
                _mm256_blend_epi32::<0x0f>(_mm256_permute2x128_si256::<0x08>(p, p), none),
            );
            let ahead = _mm256_add_epi32(carry, step);
            let c = _mm256_min_epu32(c, _mm256_sub_epi32(_mm256_min_epu32(ahead, p), backv));
            _mm256_storeu_si256(hr.as_mut_ptr().add(x) as *mut __m256i, c);
            carry = _mm256_min_epu32(ahead, _mm256_permutevar8x32_epi32(p, last));
            lowv = _mm256_min_epu32(lowv, c);
            // (no cell is above "no path", which has no low bit: the low bit alone says a
            // cell is a path that used the window. The cell's number goes under the cost,
            // and the cost of leaving is added above it.)
            let unused = _mm256_cmpeq_epi32(_mm256_and_si256(c, one), zero);
            let t = _mm256_or_si256(_mm256_slli_epi32::<8>(_mm256_srl_epi32(c, count)), xs);
            let l = _mm256_add_epi32(t, _mm256_slli_epi32::<8>(ld(lv, x)));
            blv = _mm256_min_epu32(blv, _mm256_or_si256(l, unused));
            bev = _mm256_min_epu32(bev, _mm256_or_si256(t, unused));
            xs = _mm256_add_epi32(xs, eight);
            x += 8;
        }
        let least = |v: __m256i| {
            let m = _mm_min_epu32(_mm256_castsi256_si128(v), _mm256_extracti128_si256::<1>(v));
            let m = _mm_min_epu32(m, _mm_shuffle_epi32::<0b01_00_11_10>(m));
            let m = _mm_min_epu32(m, _mm_shuffle_epi32::<0b00_00_00_01>(m));
            _mm_cvtsi128_si32(m) as u32
        };
        if x > 0 {
            (bl, be, low) = (least(blv), least(bev), least(lowv));
            left = _mm256_extract_epi32::<0>(carry) as u32;
        }
    }
    // the cells left over, as in the plain code
    while x < len {
        let may = ((x >= x_min) as u32).wrapping_neg();
        let e = (enter_s.wrapping_add(en[x]).wrapping_add(2 * x as u32) & may) | (bigp & !may);
        let f = (ur[x] + ins_ext_s).min(pu[x] + open_ins_s).min(bigp);
        let d = (pd[x] + ((ri != g[x]) as u32) * mismatch_s) | 1;
        nu[x] = f;
        let c0 = e.min(d).min(f).min(bigp);
        let c = c0.min(left);
        left = (left + del_ext).min((c0 | 1) + open_del);
        hr[x] = c;
        low = low.min(c);
        let unused = (((c < bigp) & (c & 1 == 1)) as u32).wrapping_sub(1);
        let cost = c >> sh;
        bl = bl.min((((cost + lv[x]) << 8) | x as u32) | unused);
        be = be.min(((cost << 8) | x as u32) | unused);
        x += 1;
    }
    (bl, be, low >> sh)
}

/// [`window_row32_avx2`] by vectors of four cells (NEON, which every aarch64 processor has),
/// in one pass as there; the cells left over at the end of the row are done one by one. The
/// running minimum inside the four takes two doubling steps, and one register carries the
/// least of the cells before. The loop is bound by the number of vector operations a cell
/// takes, so it is written to take few: the gap along the row is counted from the four cells
/// at hand, not from the end of the row, and a cell's number goes under its cost with the
/// shift that makes room for it. The results are those of the plain code exactly.
#[cfg(target_arch = "aarch64")]
#[allow(clippy::too_many_arguments)]
fn window_row32_neon(
    pd: &[u32],
    pu: &[u32],
    ur: &[u32],
    hr: &mut [u32],
    nu: &mut [u32],
    en: &[u32],
    lv: &[u32],
    g: &[u8],
    ri: u8,
    entry: u32,
    id0: u32,
    x_min: usize,
    nw: Narrow,
) -> (u32, u32, u32) {
    use std::arch::aarch64::*;
    let sh = nw.sh;
    let bigp = nw.big << sh;
    let len = hr.len();
    assert!(
        pd.len() >= len
            && pu.len() >= len
            && ur.len() >= len
            && nu.len() >= len
            && en.len() >= len
            && lv.len() >= len
            && g.len() >= len
    );
    let open_del = ((GAP_OPEN + GAP_EXT) as u32) << sh;
    let del_ext = (GAP_EXT as u32) << sh;
    let open_ins_s = ((GAP_OPEN + INS_EXT) as u32) << sh;
    let ins_ext_s = (INS_EXT as u32) << sh;
    let mismatch_s = (MISMATCH as u32) << sh;
    let enter_s = entry.wrapping_add(id0);
    let (mut bl, mut be, mut low) = (u32::MAX, u32::MAX, u32::MAX);
    // (the cheapest gap along the row into the cell at hand)
    let mut left = bigp;
    let mut x = 0;
    // (a cell's number is kept in eight bits below its cost)
    if (4..=256).contains(&len) {
        // Per cell of the four: its number; and for the gap along the row, counted from the
        // four at hand, so that nothing of it moves on with the row but the one minimum: what
        // a gap opened in the cell costs when it reaches the first cell of the next four,
        // and how much less a gap that reaches that cell costs when it stops at this one.
        let lanes = |f: &dyn Fn(u32) -> u32| [f(0), f(1), f(2), f(3)];
        let xs0 = lanes(&|k| k);
        let ex0 = lanes(&|k| enter_s.wrapping_add(2 * k));
        let a0 = lanes(&|k| open_del + (3 - k) * del_ext);
        let back0 = lanes(&|k| (4 - k) * del_ext);
        // (the bytes of one cell's lane all become that cell's genome base)
        let spread: [u8; 16] = [0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3];
        // SAFETY: NEON is part of the aarch64 baseline; every load and store is of four cells
        // (of `g`, four bytes) inside the slices, whose lengths were just checked, or of the
        // arrays above.
        unsafe {
            let none = vdupq_n_u32(u32::MAX);
            let one = vdupq_n_u32(1);
            let four = vdupq_n_u32(4);
            let eight = vdupq_n_u32(8);
            let step = vdupq_n_u32(4 * del_ext);
            let bigv = vdupq_n_u32(bigp);
            let open_ins = vdupq_n_u32(open_ins_s);
            let ins_ext = vdupq_n_u32(ins_ext_s);
            let mismatch = vdupq_n_u32(mismatch_s);
            let first_in = vdupq_n_u32(x_min.min(1 << 30) as u32);
            let read = vdupq_n_u8(ri);
            let spread = vld1q_u8(spread.as_ptr());
            let down = vdupq_n_s32(-(sh as i32));
            let mut xs = vld1q_u32(xs0.as_ptr());
            let mut ex = vld1q_u32(ex0.as_ptr());
            let av = vld1q_u32(a0.as_ptr());
            let backv = vld1q_u32(back0.as_ptr());
            // (the cheapest gap into the first cell of the four at hand)
            let mut carry = vdupq_n_u32(left);
            let (mut blv, mut bev, mut lowv) = (none, none, none);
            while x + 4 <= len {
                // every way into a cell but along the row (a cell the window may not be
                // entered in gets all ones there, which the cell from above undercuts)
                let e = vorrq_u32(
                    vaddq_u32(ex, vld1q_u32(en.as_ptr().add(x))),
                    vcgtq_u32(first_in, xs),
                );
                let f = vminq_u32(
                    vaddq_u32(vld1q_u32(ur.as_ptr().add(x)), ins_ext),
                    vaddq_u32(vld1q_u32(pu.as_ptr().add(x)), open_ins),
                );
                let f = vminq_u32(f, bigv);
                // (four bases as one word; `g` is bytes, so the read must not assume alignment)
                let gs =
                    vreinterpretq_u8_u32(vdupq_n_u32((g.as_ptr().add(x) as *const u32).read_unaligned()));
                let same = vreinterpretq_u32_u8(vceqq_u8(vqtbl1q_u8(gs, spread), read));
                let dv = vld1q_u32(pd.as_ptr().add(x));
                let d = vorrq_u32(vbslq_u32(same, dv, vaddq_u32(dv, mismatch)), one);
                vst1q_u32(nu.as_mut_ptr().add(x), f);
                let c = vminq_u32(vminq_u32(e, d), f);
                // along the row
                let mut p = vaddq_u32(vorrq_u32(c, one), av);
                p = vminq_u32(p, vextq_u32::<3>(none, p));
                p = vminq_u32(p, vextq_u32::<2>(none, p));
                let ahead = vaddq_u32(carry, step);
                let c = vminq_u32(c, vsubq_u32(vminq_u32(ahead, p), backv));
                vst1q_u32(hr.as_mut_ptr().add(x), c);
                carry = vminq_u32(ahead, vdupq_laneq_u32::<3>(p));
                // leaving the window in this row, or ending the read ("no path" has no low
                // bit, so the low bit alone says a cell is a path that used the window). A
                // cell that did not is given a cost of all ones, which the sum with the cost
                // of leaving stays at; with its number below, it is still above every cell
                // that did (whose cost and cost of leaving are far smaller), and such a
                // minimum is told apart at the end.
                lowv = vminq_u32(lowv, c);
                let cost = vornq_u32(vshlq_u32(c, down), vtstq_u32(c, one));
                let l = vsliq_n_u32::<8>(xs, vqaddq_u32(cost, vld1q_u32(lv.as_ptr().add(x))));
                let t = vsliq_n_u32::<8>(xs, cost);
                blv = vminq_u32(blv, l);
                bev = vminq_u32(bev, t);
                xs = vaddq_u32(xs, four);
                ex = vaddq_u32(ex, eight);
                x += 4;
            }
            let found = |v: u32| if v >= 0xffff_ff00 { u32::MAX } else { v };
            (bl, be, low) = (found(vminvq_u32(blv)), found(vminvq_u32(bev)), vminvq_u32(lowv));
            left = vgetq_lane_u32::<0>(carry);
        }
    }
    // the cells left over, as in the plain code
    while x < len {
        let may = ((x >= x_min) as u32).wrapping_neg();
        let e = (enter_s.wrapping_add(en[x]).wrapping_add(2 * x as u32) & may) | (bigp & !may);
        let f = (ur[x] + ins_ext_s).min(pu[x] + open_ins_s).min(bigp);
        let d = (pd[x] + ((ri != g[x]) as u32) * mismatch_s) | 1;
        nu[x] = f;
        let c0 = e.min(d).min(f).min(bigp);
        let c = c0.min(left);
        left = (left + del_ext).min((c0 | 1) + open_del);
        hr[x] = c;
        low = low.min(c);
        let unused = (((c < bigp) & (c & 1 == 1)) as u32).wrapping_sub(1);
        let cost = c >> sh;
        bl = bl.min((((cost + lv[x]) << 8) | x as u32) | unused);
        be = be.min(((cost << 8) | x as u32) | unused);
        x += 1;
    }
    (bl, be, low >> sh)
}

/// `window_row32_body` built for the instruction set found when the program runs.
#[allow(clippy::too_many_arguments)]
#[inline]
fn window_row32(
    pd: &[u32],
    pu: &[u32],
    ur: &[u32],
    hr: &mut [u32],
    nu: &mut [u32],
    en: &[u32],
    lv: &[u32],
    g: &[u8],
    ri: u8,
    entry: u32,
    id0: u32,
    x_min: usize,
    nw: Narrow,
) -> (u32, u32, u32) {
    #[cfg(target_arch = "x86_64")]
    match crate::simd_level() {
        // SAFETY: the level says AVX-512 F, BW and VL are there.
        lcp_core::simd::Level::Avx512 => {
            return unsafe { window_row32_avx512(pd, pu, ur, hr, nu, en, lv, g, ri, entry, id0, x_min, nw) };
        }
        // SAFETY: the level includes AVX2.
        lcp_core::simd::Level::Avx2 => {
            return unsafe { window_row32_avx2(pd, pu, ur, hr, nu, en, lv, g, ri, entry, id0, x_min, nw) };
        }
        _ => {}
    }
    #[cfg(target_arch = "aarch64")]
    if crate::simd_level() == lcp_core::simd::Level::Neon {
        return window_row32_neon(pd, pu, ur, hr, nu, en, lv, g, ri, entry, id0, x_min, nw);
    }
    window_row32_body(pd, pu, ur, hr, nu, en, lv, g, ri, entry, id0, x_min, nw)
}

#[cfg(target_arch = "x86_64")]
#[allow(clippy::too_many_arguments)]
mod window_row_x86 {
    use super::*;
    #[target_feature(enable = "avx2")]
    pub(super) unsafe fn avx2(
        pd: &[u64],
        pu: &[u64],
        ur: &[u64],
        hr: &mut [u64],
        nu: &mut [u64],
        en: &[u32],
        lv: &[u32],
        g: &[u8],
        ri: u8,
        entry: u64,
        j_lo: usize,
        j_min: usize,
    ) -> (u64, u64, u64) {
        window_row_body::<false>(pd, pu, ur, hr, nu, en, lv, g, ri, entry, j_lo, j_min)
    }
    #[target_feature(enable = "avx512f,avx512bw,avx512vl,avx512dq")]
    pub(super) unsafe fn avx512(
        pd: &[u64],
        pu: &[u64],
        ur: &[u64],
        hr: &mut [u64],
        nu: &mut [u64],
        en: &[u32],
        lv: &[u32],
        g: &[u8],
        ri: u8,
        entry: u64,
        j_lo: usize,
        j_min: usize,
    ) -> (u64, u64, u64) {
        window_row_body::<true>(pd, pu, ur, hr, nu, en, lv, g, ri, entry, j_lo, j_min)
    }
}

/// `window_row_body` built for the instruction set found when the program runs.
#[allow(clippy::too_many_arguments)]
#[inline]
fn window_row(
    pd: &[u64],
    pu: &[u64],
    ur: &[u64],
    hr: &mut [u64],
    nu: &mut [u64],
    en: &[u32],
    lv: &[u32],
    g: &[u8],
    ri: u8,
    entry: u64,
    j_lo: usize,
    j_min: usize,
) -> (u64, u64, u64) {
    #[cfg(target_arch = "x86_64")]
    match crate::simd_level() {
        // SAFETY: the level says AVX-512 F, BW and VL are there, and DQ was just detected.
        lcp_core::simd::Level::Avx512 if std::is_x86_feature_detected!("avx512dq") => {
            return unsafe { window_row_x86::avx512(pd, pu, ur, hr, nu, en, lv, g, ri, entry, j_lo, j_min) };
        }
        // SAFETY: both levels include AVX2.
        lcp_core::simd::Level::Avx512 | lcp_core::simd::Level::Avx2 => {
            return unsafe { window_row_x86::avx2(pd, pu, ur, hr, nu, en, lv, g, ri, entry, j_lo, j_min) };
        }
        _ => {}
    }
    window_row_body::<false>(pd, pu, ur, hr, nu, en, lv, g, ri, entry, j_lo, j_min)
}

/// The cheapest cell of a prefix-table row once the cost of leaving the genome there is
/// added: cost above, offset in the row in the low 8 bits (the first of equals);
/// `u32::MAX` when no cell is reachable.
#[inline(always)]
fn row_best_body(row: &[u16], lv: &[u32]) -> u32 {
    let len = row.len();
    let lv = &lv[..len];
    let mut best = u32::MAX;
    for x in 0..len {
        let e = row[x] as u32;
        let c = (((e + lv[x]) << 8) | x as u32) | ((e < INF as u32) as u32).wrapping_sub(1);
        best = best.min(c);
    }
    best
}
avx2_variant! {
    fn row_best = row_best_body, row_best_avx2(row: &[u16], lv: &[u32]) -> u32
}

/// The cheapest cell of a prefix-table row, the nearest to the diagonal of equals (`off0` is
/// the first cell's signed distance from it): cost above, then distance, then offset.
#[inline(always)]
fn row_end_body(row: &[u16], off0: i32) -> u32 {
    let mut end = u32::MAX;
    for (x, &e) in row.iter().enumerate() {
        let e = e as u32;
        let off = (off0 + x as i32).unsigned_abs();
        let c = ((e << 16) | (off << 8) | x as u32) | ((e < INF as u32) as u32).wrapping_sub(1);
        end = end.min(c);
    }
    end
}
avx2_variant! {
    pub(crate) fn row_end = row_end_body, row_end_avx2(row: &[u16], off0: i32) -> u32
}

/// The cheapest pairing of a level (`cur`, `curp`: per read position, the cost of having left
/// the genome and where) with the far side: cost, read position, where the genome is entered
/// (real). The far side's cheapest arrival per number of read bases is cached, so a pairing is
/// one addition; only when that arrival would overlap the place the genome was left is the
/// row searched.
#[allow(clippy::too_many_arguments)]
fn pair_far(
    b: &Bufs,
    cur: &[u32],
    curp: &[u32],
    gv: View,
    t1: u32,
    m: usize,
    n: usize,
    band: usize,
    min_gap: u32,
) -> (u32, usize, u32) {
    let w = 2 * band + 1;
    let mut best = (BIG, 0usize, 0u32);
    for (x, &c0) in cur.iter().enumerate() {
        let rest = m - x;
        if c0 >= BIG || b.r_cost[rest] >= BIG || c0 + b.r_cost[rest] >= best.0 {
            continue;
        }
        let enter = t1 - b.r_j[rest];
        if gv.real(curp[x]) + min_gap <= enter {
            best = (c0 + b.r_cost[rest], x, enter);
            continue;
        }
        let (j_lo, j_hi) = (rest.saturating_sub(band), (rest + band).min(n));
        for j in j_lo..=j_hi {
            let e = b.e2[rest * w + j + band - rest] as u32;
            if e >= INF as u32 {
                continue;
            }
            let c = c0 + e + b.r_leave[j];
            let enter = t1 - j as u32;
            if c < best.0 && gv.real(curp[x]) + min_gap <= enter {
                best = (c, x, enter);
            }
        }
    }
    best
}

#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub(crate) fn solve(
    ix: &GenomeIndex,
    read: &[u8],
    rv: ReadView,
    m: usize,
    gv: View,
    far: Option<u32>,
    windows: &[(u32, u32, i64, i64)],
    minus: bool,
    min_gap: u32,
    b: &mut Bufs,
) -> Solved {
    let band = (16 + m / 8).min(40);
    let w = 2 * band + 1;
    let limit = match far {
        Some(t1) => (t1 - gv.origin) as usize,
        None => gv.room(ix) as usize,
    };
    let n = (m + band).min(limit);
    let key = Some((rv.q, rv.rev, m, gv.origin, far));
    b.calls += 1;
    if b.key1 != key {
        b.prefix_cells += ((m + 1) * w) as u64;
        band_prefix(
            |i| rv.base(read, i),
            m,
            |j| gv.base(ix, j as u32),
            n,
            band,
            &mut b.e1,
            &mut b.tmp,
            0,
        );
        b.key1 = key;
    }
    // Level 0: the upstream exon alone. cur[i] = cost of read[..i] and of leaving at p[i].
    // It depends on the tables and the strand only, so repeated solves of one gap reuse it.
    if b.l0_key != Some((key, minus)) {
        b.l0_cur.clear();
        b.l0_cur.resize(m + 1, BIG);
        b.l0_p.clear();
        b.l0_p.resize(m + 1, 0);
        b.l0_end = (BIG, 0, 0);
        gv.sites(ix, 0, n, minus, 0, &mut b.sites, false);
        let leave0 = &b.sites.leave;
        // (per row: the cheapest cell with its leaving cost, the first of equals; and, for a
        // read end, the cheapest cell, the nearest to the diagonal of equals)
        let want_end = far.is_none();
        for i in 0..=m {
            let (j_lo, j_hi) = (i.saturating_sub(band), (i + band).min(n));
            if j_hi < j_lo {
                continue;
            }
            let len = j_hi - j_lo + 1;
            let row = &b.e1[i * w + j_lo + band - i..][..len];
            let lv = &leave0[j_lo..][..len];
            let best = row_best(row, lv);
            if best != u32::MAX {
                b.l0_cur[i] = best >> 8;
                b.l0_p[i] = (j_lo + (best & 0xff) as usize) as u32;
            }
            if want_end {
                let end = row_end(row, j_lo as i32 - i as i32);
                if end != u32::MAX {
                    let c = (end >> 16) + CLIP * (m - i) as u32;
                    if c < b.l0_end.0 {
                        b.l0_end = (c, i, (j_lo + (end & 0xff) as usize) as u32);
                    }
                }
            }
        }
        b.l0_key = Some((key, minus));
    }
    let mut wk = std::mem::take(&mut b.work);
    let Work {
        cur,
        curp,
        lev_p,
        via,
        rows: [prev, here, up, up2],
        rows32: [prev32, here32, up32, up232],
        en32,
        lv32,
    } = &mut wk;
    cur.clear();
    cur.extend_from_slice(&b.l0_cur);
    curp.clear();
    curp.extend_from_slice(&b.l0_p);
    let m1 = m + 1;
    let mut best_end = (BIG, 0usize, 0usize, 0u32, None::<(u32, u32)>); // cost, level, i, end p, entry
    if far.is_none() && b.l0_end.0 < BIG {
        best_end = (b.l0_end.0, 0, b.l0_end.1, b.l0_end.2, None);
    }
    // The far side (its tables, cached like level 0), before the windows: the answer without
    // any window bounds what a window's cells may cost and still matter.
    let mut bound = BIG;
    if let Some(t1) = far {
        let fv = View {
            origin: t1,
            rev: true,
        };
        let rr = ReadView {
            q: rv.q + m as u32,
            rev: true,
        };
        if b.key2 != key {
            band_prefix(
                |x| rr.base(read, x),
                m,
                |j| fv.base(ix, j as u32),
                n,
                band,
                &mut b.e2,
                &mut b.tmp,
                0,
            );
            b.key2 = key;
        }
        // Per number of read bases it takes: its cheapest arrival, cached like
        // level 0. The pairing with level 0 then costs one addition per read position; only
        // when that arrival would overlap the place the genome was left is the row searched.
        if b.r_key != Some((key, minus)) {
            fv.sites(ix, 0, n, minus, 0, &mut b.sites, false);
            b.r_cost.clear();
            b.r_cost.resize(m + 1, BIG);
            b.r_j.clear();
            b.r_j.resize(m + 1, 0);
            b.r_leave.clear();
            b.r_leave.extend_from_slice(&b.sites.leave);
            for rest in 0..=m {
                let (j_lo, j_hi) = (rest.saturating_sub(band), (rest + band).min(n));
                if j_hi < j_lo {
                    continue;
                }
                let len = j_hi - j_lo + 1;
                let row = &b.e2[rest * w + j_lo + band - rest..][..len];
                let lv = &b.r_leave[j_lo..][..len];
                let best = row_best(row, lv);
                if best != u32::MAX {
                    b.r_cost[rest] = best >> 8;
                    b.r_j[rest] = (j_lo + (best & 0xff) as usize) as u32;
                }
            }
            b.r_key = Some((key, minus));
        }
        if !windows.is_empty() {
            bound = pair_far(b, cur, curp, gv, t1, m, n, band, min_gap).0;
        }
    }
    // Candidate exons, one level each. A level keeps, per read position, the cheapest way to
    // have left the genome there, through this window or not.
    lev_p.clear();
    lev_p.extend_from_slice(curp);
    via.clear();
    let mut levels = 0usize;
    for &(vs, vl, i0, band) in windows {
        let vl = vl as usize;
        // Only cells near the diagonal the window's seed hits lie on: window position j goes
        // with read position i0 + j, give or take `wb`.
        let wb = if band > 0 { band } else { 20 + vl as i64 / 16 };
        let ww = (2 * wb + 1) as usize;
        let i_lo = (i0 - wb).clamp(0, m as i64) as usize;
        let i_hi = (i0 + vl as i64 + wb).clamp(0, m as i64) as usize;
        // A cell that costs more than an answer already in hand cannot be part of a better
        // one, and costs only grow along a path. So a row matters only if the row above has
        // such a cell or the window can be entered in it; the rows before the first place
        // it can be entered and after the last, once nothing is left, are not filled.
        let ub = if far.is_some() { bound } else { best_end.0 };
        let extra = if b.known_only { b.known_extra } else { EXTRA_INTRON };
        let enters = |c: u32, ub: u32| c < BIG && (ub >= BIG || c + extra <= ub);
        let first = (i_lo..=i_hi).find(|&i| enters(cur[i], ub));
        let Some(first) = first else {
            lev_p.extend_from_slice(curp);
            via.resize(via.len() + m1, NO_VIA);
            levels += 1;
            continue;
        };
        let last = (first..=i_hi).rev().find(|&i| enters(cur[i], ub)).unwrap();
        let rows = i_hi - first + 1;
        b.window_cells += (rows * ww) as u64;
        // (gb[j] is the genome base before window position j)
        gv.sites(ix, vs, vl, minus, extra, &mut b.sites, true);
        let (enter, leave, gb) = (&b.sites.enter, &b.sites.leave, &b.sites.gb);
        // (a row reads its own entry of `cur` and `curp` before it replaces them, and no
        // other row's, so the level is built in place)
        let v0 = via.len();
        via.resize(v0 + m1, NO_VIA);
        // Affine gaps, as outside the windows. Only two rows are kept. A cell is one word: its
        // cost above, and below it where its path entered the window (read position and window
        // position), so the cheapest of several ways is one comparison and no table is walked
        // back. `up` holds, per k, the best cell of the row above that ends in read bases left
        // out. All three rows have one spare cell at the end.
        // Narrow cells where the window allows them (the same answers, in half the room).
        let nw = if narrow_rows() {
            Narrow::of(rows, ww, &cur[first..=i_hi], enter, leave)
        } else {
            None
        };
        if let Some(nw) = nw {
            b.narrow_cells += (rows * ww) as u64;
            let bigp = nw.big << nw.sh;
            for r in [&mut *prev32, &mut *here32, &mut *up32, &mut *up232] {
                r.clear();
                r.resize(ww + 1, bigp);
            }
            en32.clear();
            en32.extend(enter.iter().map(|&c| c.min(nw.big) << nw.sh));
            lv32.clear();
            lv32.extend(leave.iter().map(|&c| if c < BIG { c } else { NO_LEAVE }));
        } else {
            for r in [&mut *prev, &mut *here, &mut *up, &mut *up2] {
                r.clear();
                r.resize(ww + 1, BIGP);
            }
        }
        let mut alive = false;
        for i in first..=i_hi {
            let ub = if far.is_some() { bound } else { best_end.0 };
            let may_enter = enters(cur[i], ub);
            if !alive && !may_enter {
                // (the rows above are empty already)
                if i > last {
                    break;
                }
                continue;
            }
            let ri = if i > 0 { rv.base(read, i - 1) } else { 0 };
            // window position j = base_j + k
            let base_j = i as i64 - i0 - wb;
            let k_lo = (-base_j).max(0) as usize;
            let k_hi = (vl as i64 - base_j).min(ww as i64 - 1);
            if k_hi < k_lo as i64 {
                if let Some(nw) = nw {
                    here32.fill(nw.big << nw.sh);
                    up32.fill(nw.big << nw.sh);
                    std::mem::swap(prev32, here32);
                } else {
                    here.fill(BIGP);
                    up.fill(BIGP);
                    std::mem::swap(prev, here);
                }
                alive = false;
                continue;
            }
            let k_hi = k_hi as usize;
            let j_lo = (base_j + k_lo as i64) as usize;
            let len = k_hi - k_lo + 1;
            // entering here is allowed where the genome was left far enough before
            let j_min = if may_enter {
                (curp[i] + min_gap).saturating_sub(vs) as usize
            } else {
                usize::MAX
            };
            // The row: the cheapest way to leave the window in it and the cheapest cell to end
            // the read in, each as (cost, cell of the row), and the row's lowest cost.
            type Best = Option<(u32, usize)>;
            let (bl, be, low): (Best, Best, u32);
            if let Some(nw) = nw {
                let bigp = nw.big << nw.sh;
                let x_min = j_min.saturating_sub(j_lo);
                let (l, e, lo) = window_row32(
                    &prev32[k_lo..k_lo + len],
                    &prev32[k_lo + 1..k_lo + 1 + len],
                    &up32[k_lo + 1..k_lo + 1 + len],
                    &mut here32[k_lo..k_lo + len],
                    &mut up232[k_lo..k_lo + len],
                    &en32[j_lo..j_lo + len],
                    &lv32[j_lo..j_lo + len],
                    &gb[j_lo..j_lo + len],
                    ri,
                    cur[i].min(nw.big) << nw.sh,
                    (((i - first) * ww + k_lo) as u32) << 1,
                    x_min,
                    nw,
                );
                here32[..k_lo].fill(bigp);
                here32[k_hi + 1..].fill(bigp);
                up232[..k_lo].fill(bigp);
                up232[k_hi + 1..].fill(bigp);
                std::mem::swap(up32, up232);
                let pick =
                    |v: u32| (v != u32::MAX && v >> 8 < NO_LEAVE).then_some((v >> 8, (v & 0xff) as usize));
                (bl, be) = (pick(l), pick(e));
                low = if lo >= nw.big { BIG } else { lo };
                std::mem::swap(prev32, here32);
            } else {
                let entry = ((cur[i] as u64) << SH) | ((i as u64) << 16);
                let (l, e, lo) = window_row(
                    &prev[k_lo..k_lo + len],
                    &prev[k_lo + 1..k_lo + 1 + len],
                    &up[k_lo + 1..k_lo + 1 + len],
                    &mut here[k_lo..k_lo + len],
                    &mut up2[k_lo..k_lo + len],
                    &enter[j_lo..j_lo + len],
                    &leave[j_lo..j_lo + len],
                    &gb[j_lo..j_lo + len],
                    ri,
                    entry,
                    j_lo,
                    j_min,
                );
                // (the row's own cells were all written; only those beside them are cleared)
                here[..k_lo].fill(BIGP);
                here[k_hi + 1..].fill(BIGP);
                up2[..k_lo].fill(BIGP);
                up2[k_hi + 1..].fill(BIGP);
                std::mem::swap(up, up2);
                let pick = |v: u64| (v != u64::MAX).then_some(((v >> 16) as u32, (v & 0xffff) as usize));
                (bl, be) = (pick(l), pick(e));
                low = lo as u32;
                std::mem::swap(prev, here);
            }
            // (where the path of cell x of this row, now `prev`, entered the window: read
            // position and view position)
            let entered = |x: usize| match nw {
                Some(nw) => {
                    let (r, k) = nw.entry(prev32[k_lo + x], ww);
                    let ie = first + r;
                    (ie as u32, vs + (ie as i64 - i0 - wb + k as i64) as u32)
                }
                None => {
                    let o = prev[k_lo + x] as u32;
                    ((o >> 16) & 0xffff, vs + (o & 0xffff))
                }
            };
            if let Some((c, x)) = bl
                && c < cur[i]
            {
                cur[i] = c;
                curp[i] = vs + (j_lo + x) as u32;
                via[v0 + i] = entered(x);
            }
            if far.is_none()
                && let Some((c, x)) = be
            {
                let e = c + CLIP * (m - i) as u32;
                if e < best_end.0 {
                    best_end = (e, levels + 1, i, vs + (j_lo + x) as u32, Some(entered(x)));
                }
            }
            alive = ub >= BIG || low <= ub;
            if !alive {
                if let Some(nw) = nw {
                    prev32.fill(nw.big << nw.sh);
                    up32.fill(nw.big << nw.sh);
                } else {
                    prev.fill(BIGP);
                    up.fill(BIGP);
                }
            }
        }
        lev_p.extend_from_slice(curp);
        levels += 1;
    }
    // Finish, then walk back through the levels.
    let mut out = Solved {
        cost: BIG,
        ..Default::default()
    };
    'done: {
        let (mut level, mut i);
        let mut hops: Vec<(u32, u32, u32)> = Vec::new(); // read i, leave p, enter (real)
        if let Some(t1) = far {
            let best = pair_far(b, cur, curp, gv, t1, m, n, band, min_gap);
            if best.0 >= BIG {
                break 'done;
            }
            out.cost = best.0;
            level = levels;
            i = best.1;
            hops.push((i as u32, gv.real(lev_p[level * m1 + i]), best.2));
        } else {
            if best_end.0 >= BIG {
                break 'done;
            }
            out.cost = best_end.0;
            out.end = (rv.real(best_end.2 as u32), gv.real(best_end.3));
            level = best_end.1;
            i = best_end.2;
            if let Some((i1, ep)) = best_end.4 {
                level -= 1;
                hops.push((i1, gv.real(lev_p[level * m1 + i1 as usize]), gv.real(ep)));
                i = i1 as usize;
            }
        }
        while level > 0 {
            let (i1, ep) = via[(level - 1) * m1 + i];
            if (i1, ep) != NO_VIA {
                hops.push((i1, gv.real(lev_p[(level - 1) * m1 + i1 as usize]), gv.real(ep)));
                i = i1 as usize;
            }
            level -= 1;
        }
        hops.reverse();
        out.hops = hops
            .into_iter()
            .map(|(i, leave, enter)| Hop {
                q: rv.real(i),
                leave,
                enter,
            })
            .collect();
    }
    b.work = wk;
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn gap_rows() -> impl Iterator<Item = Vec<u64>> {
        let mut st = 0x9E37_79B9_7F4A_7C15u64;
        let mut rng = move || {
            st ^= st << 13;
            st ^= st >> 7;
            st ^= st << 17;
            st
        };
        (0..4000).map(move |_| {
            let len = (rng() % 71) as usize;
            (0..len)
                .map(|_| match rng() % 8 {
                    0 => BIGP,
                    1 => ((rng() % (BIG as u64)) << SH) | (rng() & 0xffff_ffff),
                    _ => ((rng() % 40) << SH) | (rng() & 0xffff_ffff),
                })
                .collect()
        })
    }

    /// The gap pass of a window's row, four cells at a time, against the cell-by-cell one.
    #[test]
    fn row_gaps_by_fours_match() {
        for (round, row) in gap_rows().enumerate() {
            let (mut x, mut y) = (row.clone(), row.clone());
            row_gap(&mut x);
            row_gap_fours(&mut y);
            assert_eq!(x, y, "round {round} {row:?}");
        }
    }

    /// A narrow row by vectors against the plain code: random rows above, sites and bases.
    #[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
    #[test]
    fn narrow_rows_match() {
        let mut st = 0x2545_F491_4F6C_DD1Du64;
        let mut rng = move || {
            st ^= st << 13;
            st ^= st >> 7;
            st ^= st << 17;
            st
        };
        for round in 0..20000 {
            let nw = match rng() % 3 {
                0 => Narrow { sh: 21, big: 1 << 10 },
                1 => Narrow { sh: 17, big: 1 << 13 },
                _ => Narrow { sh: 12, big: 1 << 19 },
            };
            let (sh, bigp) = (nw.sh, nw.big << nw.sh);
            let len = (rng() % 100) as usize;
            let mut cell = |spare: bool| match rng() % 6 {
                0 => bigp,
                _ if spare && rng() % 9 == 0 => bigp,
                1 => (((rng() % nw.big as u64) as u32) << sh) | (rng() as u32 & ((1 << sh) - 1)),
                _ => (((rng() % 60) as u32) << sh) | (rng() as u32 & ((1 << sh) - 1)),
            };
            let above: Vec<u32> = (0..len + 1).map(|_| cell(false)).collect();
            let ur: Vec<u32> = (0..len + 1).map(|_| cell(true)).collect();
            let en: Vec<u32> = (0..len)
                .map(|_| {
                    if rng() % 5 == 0 {
                        nw.big << sh
                    } else {
                        ((rng() % 30) as u32) << sh
                    }
                })
                .collect();
            let lv: Vec<u32> = (0..len)
                .map(|_| {
                    if rng() % 5 == 0 {
                        NO_LEAVE
                    } else {
                        (rng() % 30) as u32
                    }
                })
                .collect();
            let g: Vec<u8> = (0..len).map(|_| (rng() % 5) as u8).collect();
            let ri = (rng() % 4) as u8;
            let entry = ((rng() % if rng() % 4 == 0 { nw.big as u64 + 1 } else { 200 }) as u32) << sh;
            let id0 = ((rng() % (1 << (sh - 2))) as u32) << 1;
            let x_min = match rng() % 4 {
                0 => usize::MAX,
                1 => 0,
                _ => (rng() % 100) as usize,
            };
            type Row<'a> = &'a dyn Fn(&mut [u32], &mut [u32]) -> (u32, u32, u32);
            let run = |f: Row| {
                let (mut hr, mut nu) = (vec![7u32; len], vec![9u32; len]);
                let r = f(&mut hr, &mut nu);
                (hr, nu, r)
            };
            let (pd, pu, u) = (&above[..len], &above[1..], &ur[1..]);
            let plain =
                run(&|hr, nu| window_row32_body(pd, pu, u, hr, nu, &en, &lv, &g, ri, entry, id0, x_min, nw));
            #[cfg(target_arch = "aarch64")]
            {
                let v = run(&|hr, nu| {
                    window_row32_neon(pd, pu, u, hr, nu, &en, &lv, &g, ri, entry, id0, x_min, nw)
                });
                assert_eq!(plain, v, "neon, round {round}");
            }
            #[cfg(target_arch = "x86_64")]
            if std::is_x86_feature_detected!("avx2") {
                // SAFETY: AVX2 was just detected.
                let v = run(&|hr, nu| unsafe {
                    window_row32_avx2(pd, pu, u, hr, nu, &en, &lv, &g, ri, entry, id0, x_min, nw)
                });
                assert_eq!(plain, v, "avx2, round {round}");
            }
            #[cfg(target_arch = "x86_64")]
            if std::is_x86_feature_detected!("avx512bw") && std::is_x86_feature_detected!("avx512vl") {
                // SAFETY: AVX-512 F, BW and VL were just detected.
                let v = run(&|hr, nu| unsafe {
                    window_row32_avx512(pd, pu, u, hr, nu, &en, &lv, &g, ri, entry, id0, x_min, nw)
                });
                assert_eq!(plain, v, "avx512, round {round}");
            }
        }
    }

    /// The gap pass of a window's row, eight cells at a time, against the cell-by-cell one.
    #[cfg(target_arch = "x86_64")]
    #[test]
    fn row_gaps_match() {
        if !std::is_x86_feature_detected!("avx512f") {
            return;
        }
        let mut st = 0x9E37_79B9_7F4A_7C15u64;
        let mut rng = move || {
            st ^= st << 13;
            st ^= st >> 7;
            st ^= st << 17;
            st
        };
        for round in 0..2000 {
            let len = 1 + (rng() % 70) as usize;
            let row: Vec<u64> = (0..len)
                .map(|_| match rng() % 8 {
                    0 => BIGP,
                    1 => ((rng() % (BIG as u64)) << SH) | (rng() & 0xffff_ffff),
                    _ => ((rng() % 40) << SH) | (rng() & 0xffff_ffff),
                })
                .collect();
            let (mut x, mut y) = (row.clone(), row.clone());
            row_gap(&mut x);
            // SAFETY: the feature was just detected.
            unsafe { row_gap_avx512(&mut y) };
            assert_eq!(x, y, "round {round} {row:?}");
        }
    }
}
