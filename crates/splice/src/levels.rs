//! Alignment of a read stretch to a genome stretch from end to end, along a few bands of
//! diagonals, with two gap costs.
//!
//! A stretch around a long insertion or deletion runs along one diagonal, crosses to
//! another by the gap, and runs on along that one. A table over every diagonal between the
//! two grows with the square of the gap, and nearly all of it is cells that no good
//! alignment visits. Here the table holds only the cells asked for (bands of diagonals, each
//! over the read positions where an alignment is expected to run along it), and a gap may
//! cross from any cell to any other cell of its row or column, whatever lies between: the
//! best gap into a cell is
//! found from a running best over its row and one kept for each column, so a cell costs
//! the same few operations however long the gaps are.
//!
//! A gap of `l` bases costs the lesser of `q1 + e1 * l` and `q2 + e2 * l`; a match scores
//! 2, a mismatch `-mismatch`.

const M: u32 = 0;
const I: u32 = 1;
const D: u32 = 2;
const X: u32 = 8;

/// A score no alignment has: of a cell that nothing reaches.
const NEG: i32 = i32::MIN / 4;

/// The costs: of a mismatch, and of opening and extending a gap by the first and by the
/// second cost.
#[derive(Clone, Copy)]
pub(crate) struct Costs {
    pub mismatch: i32,
    pub q1: i32,
    pub e1: i32,
    pub q2: i32,
    pub e2: i32,
}

/// The costs of the table (fixed, so that the compiler multiplies by none of them).
pub(crate) const COSTS: Costs = Costs {
    mismatch: 4,
    q1: 4,
    e1: 2,
    q2: 24,
    e2: 1,
};

impl Costs {
    /// What a gap of `l` bases costs.
    pub(crate) fn gap(&self, l: i64) -> i64 {
        (self.q1 as i64 + self.e1 as i64 * l).min(self.q2 as i64 + self.e2 as i64 * l)
    }
}

/// Cells that are filled together (see `line_body`): a band whose diagonals are a multiple of
/// twice this many has lines of whole groups.
pub(crate) const LANES: usize = 16;

/// A band of the table: the diagonals `ka..=kb` (a diagonal is the genome position less the
/// read position) at the read positions `ia..=ib`.
pub(crate) type Band = (i64, i64, usize, usize);

/// Working memory of [`align`].
#[derive(Default)]
pub(crate) struct Levels {
    /// The best score of each cell (see `Layout`), and the last step of its best alignment:
    /// a pair of bases (0), a gap along the row (1) or a gap down the column (2).
    h: Vec<i32>,
    step: Vec<u8>,
    /// For each read position, the best of the cells before it in its row, for each gap
    /// cost; and for each genome position, counted from the end, the best of the cells
    /// above it in its column (see `align`).
    rows: [Vec<i32>; 2],
    cols: [Vec<i32>; 2],
    /// The genome stretch from its end.
    back: Vec<u8>,
    /// Scores of cells that are not there.
    none: Vec<i32>,
    layout: Vec<Layout>,
    rev: Vec<u32>,
}

/// Where the cells of a band are kept. The table is filled a line of cells at a time on
/// which read and genome position add up to the same number (`r`): no cell of such a line
/// needs another of it, so the compiler can fill several at once. A band keeps each of its
/// lines in `width` places, a cell at its read position less the least one that the line
/// can have in the band; the cell one read base and one genome base back is then at the
/// same place two lines earlier.
#[derive(Clone, Copy)]
struct Layout {
    band: Band,
    /// The first line of the band, the places of a line, and where the band begins.
    first: i64,
    width: usize,
    start: usize,
}

impl Layout {
    /// The least read position that line `r` can have in the band.
    fn least(&self, r: i64) -> i64 {
        (r - self.band.1 + 1).div_euclid(2)
    }

    /// Where line `r` begins.
    fn line(&self, r: i64) -> usize {
        self.start + (r - self.first) as usize * self.width
    }

    /// Where the cell of read position `i` and genome position `j` is, if the band has it.
    fn at(&self, i: usize, j: usize) -> Option<usize> {
        let (ka, kb, ia, ib) = self.band;
        let (k, r) = (j as i64 - i as i64, (i + j) as i64);
        (ka <= k && k <= kb && ia <= i && i <= ib).then(|| self.line(r) + (i as i64 - self.least(r)) as usize)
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

/// The cells of a table over `bands`.
pub(crate) fn cells(bands: &[Band]) -> usize {
    bands
        .iter()
        .map(|&(ka, kb, ia, ib)| (kb - ka + 1) as usize * (ib - ia + 1))
        .sum()
}

/// Cells of one line of one band, at read positions from `i` on and genome positions from
/// `j` down: their scores into `here` and last steps into `step`, from the cells a pair of
/// bases back (`diag`), the read bases `a` and genome bases `g` of the pairs, and the bests
/// of the rows (`r1`, `r2`) and columns (`c1`, `c2`), which take the new cells in.
#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn line_body(
    diag: &[i32],
    a: &[u8],
    g: &[u8],
    r1: &mut [i32],
    r2: &mut [i32],
    c1: &mut [i32],
    c2: &mut [i32],
    here: &mut [i32],
    step: &mut [u8],
    i: i32,
    j: i32,
) {
    let c = COSTS;
    let len = here.len();
    let (diag, a, g) = (&diag[..len], &a[..len], &g[..len]);
    let (r1, r2, c1, c2) = (&mut r1[..len], &mut r2[..len], &mut c1[..len], &mut c2[..len]);
    let step = &mut step[..len];
    // (a band's lines are a multiple of LANES cells but at its corners: whole registers, and
    // no cells left over)
    for x in 0..len {
        let (i, j) = (i + x as i32, j - x as i32);
        let pair = diag[x] + if a[x] == g[x] { 2 } else { -c.mismatch };
        let along = (r1[x] - c.e1 * j - c.q1).max(r2[x] - c.e2 * j - c.q2);
        let down = (c1[x] - c.e1 * i - c.q1).max(c2[x] - c.e2 * i - c.q2);
        let gap = along.max(down);
        let best = pair.max(gap);
        here[x] = best;
        step[x] = if gap > pair { 1 + (down > along) as u8 } else { 0 };
        r1[x] = r1[x].max(best + c.e1 * j);
        r2[x] = r2[x].max(best + c.e2 * j);
        c1[x] = c1[x].max(best + c.e1 * i);
        c2[x] = c2[x].max(best + c.e2 * i);
    }
}

/// The table over the bands of `layout`, a line at a time: every cell but the first.
#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn fill_body(
    layout: &[Layout],
    a: &[u8],
    back: &[u8],
    none: &[i32],
    r1: &mut [i32],
    r2: &mut [i32],
    c1: &mut [i32],
    c2: &mut [i32],
    h: &mut [i32],
    step: &mut [u8],
) {
    let (m, n) = (a.len(), back.len());
    for r in 1..=(m + n) as i64 {
        for l in layout {
            let (ka, kb, ia, ib) = l.band;
            if r < l.first || r > 2 * ib as i64 + kb {
                continue;
            }
            let least = l.least(r);
            let lo = least.max(ia as i64).max(r - n as i64);
            let hi = (r - ka).div_euclid(2).min(ib as i64).min(r);
            if lo > hi {
                continue;
            }
            let row = l.line(r);
            let (before, here) = h.split_at_mut(row);
            // The cells at the start of the read or of the genome have no pair of bases:
            // they are given one that scores nothing.
            if lo == 0 {
                let e = (n as i64 - r) as usize;
                let s = (-least) as usize;
                line_body(
                    none,
                    &[0],
                    &[1],
                    &mut r1[..1],
                    &mut r2[..1],
                    &mut c1[e..e + 1],
                    &mut c2[e..e + 1],
                    &mut here[s..s + 1],
                    &mut step[row + s..row + s + 1],
                    0,
                    r as i32,
                );
            }
            if hi == r {
                let (i, s) = (r as usize, (r - least) as usize);
                line_body(
                    none,
                    &[0],
                    &[1],
                    &mut r1[i..i + 1],
                    &mut r2[i..i + 1],
                    &mut c1[n..],
                    &mut c2[n..],
                    &mut here[s..s + 1],
                    &mut step[row + s..row + s + 1],
                    r as i32,
                    0,
                );
            }
            // The others, by read position `x..y`; in the columns kept from the end, the
            // cell of read position `i` is at `i + n - r`.
            let (x, y) = (lo.max(1), hi.min(r - 1) + 1);
            if x >= y {
                continue;
            }
            let (s, len) = ((x - least) as usize, (y - x) as usize);
            let (i, e) = (x as usize, (x + n as i64 - r) as usize);
            let diag = if r - 2 >= l.first {
                &before[row - 2 * l.width + s..][..len]
            } else {
                &none[..len]
            };
            line_body(
                diag,
                &a[i - 1..i - 1 + len],
                &back[e..e + len],
                &mut r1[i..i + len],
                &mut r2[i..i + len],
                &mut c1[e..e + len],
                &mut c2[e..e + len],
                &mut here[s..s + len],
                &mut step[row + s..row + s + len],
                x as i32,
                (r - x) as i32,
            );
        }
    }
}

avx2_variant! {
    #[allow(clippy::too_many_arguments)]
    fn fill = fill_body, fill_x86(
        layout: &[Layout], a: &[u8], back: &[u8], none: &[i32], r1: &mut [i32], r2: &mut [i32],
        c1: &mut [i32], c2: &mut [i32], h: &mut [i32], step: &mut [u8],
    ) -> ()
}

/// Align all of `a` (read) to all of `g` (genome), both of bases alone, through the cells
/// of `bands` (in rising order of their diagonals, no diagonal in two of them). Appends the
/// operations, matches and mismatches told apart, and returns the score; `None`, with
/// nothing appended, when no alignment stays within the bands.
///
/// The best score of a cell ending in a gap along its row is the best, over the cells to
/// its left, of that cell's score less the cost of the gap between them. With the cost
/// linear in the length that is a running best of score plus extension times position,
/// kept for each row; the same holds down a column. Two costs make two of each. A cell
/// keeps its score and the kind of its last step; how long a gap was is found on the way
/// back, by asking which cell of the row or column gives the score.
pub(crate) fn align(lv: &mut Levels, a: &[u8], g: &[u8], bands: &[Band], ops: &mut Vec<u32>) -> Option<i32> {
    let c = COSTS;
    let (m, n) = (a.len(), g.len());
    lv.layout.clear();
    let (mut size, mut widest) = (0usize, 0usize);
    for &band in bands {
        let (ka, kb, ia, ib) = band;
        let width = ((kb - ka) / 2 + 1) as usize;
        lv.layout.push(Layout {
            band,
            first: 2 * ia as i64 + ka,
            width,
            start: size,
        });
        size += (2 * (ib - ia) + (kb - ka) as usize + 1) * width;
        widest = widest.max(width);
    }
    let at = |layout: &[Layout], i: usize, j: usize| layout.iter().find_map(|l| l.at(i, j));
    at(&lv.layout, 0, 0)?;
    let last = at(&lv.layout, m, n)?;
    lv.h.clear();
    lv.h.resize(size, NEG);
    lv.step.clear();
    lv.step.resize(size, 0);
    lv.none.clear();
    lv.none.resize(widest, NEG);
    for v in lv.rows.iter_mut() {
        v.clear();
        v.resize(m + 1, NEG);
    }
    for v in lv.cols.iter_mut() {
        v.clear();
        v.resize(n + 1, NEG);
    }
    lv.back.clear();
    lv.back.extend(g.iter().rev());
    lv.h[at(&lv.layout, 0, 0)?] = 0;
    let [r1, r2] = &mut lv.rows;
    let [c1, c2] = &mut lv.cols;
    (r1[0], r2[0], c1[n], c2[n]) = (0, 0, 0, 0);
    fill(
        &lv.layout,
        a,
        &lv.back,
        &lv.none,
        r1,
        r2,
        c1,
        c2,
        &mut lv.h,
        &mut lv.step,
    );
    let score = lv.h[last];
    if score <= NEG / 2 {
        return None;
    }
    // The way back, by the last step of each cell; of a gap, the nearest cell of the row or
    // column from which it gives the score. (A pair of bases wins a tie with a gap, so a
    // gap lies as far left as it can.)
    lv.rev.clear();
    let (mut i, mut j) = (m, n);
    while i > 0 || j > 0 {
        let x = at(&lv.layout, i, j)?;
        let h = lv.h[x];
        if lv.step[x] == 0 {
            // (the first cell is no step: only a table that does not reach it ends there)
            if i == 0 || j == 0 {
                return None;
            }
            push(&mut lv.rev, 1, if a[i - 1] == g[j - 1] { M } else { X });
            i -= 1;
            j -= 1;
            continue;
        }
        let gap = |from: i32, l: usize| from > NEG / 2 && from as i64 - c.gap(l as i64) == h as i64;
        if lv.step[x] == 1 {
            let l = (1..=j).find(|&l| at(&lv.layout, i, j - l).is_some_and(|x| gap(lv.h[x], l)))?;
            push(&mut lv.rev, l as u32, D);
            j -= l;
        } else {
            let l = (1..=i).find(|&l| at(&lv.layout, i - l, j).is_some_and(|x| gap(lv.h[x], l)))?;
            push(&mut lv.rev, l as u32, I);
            i -= l;
        }
    }
    for &o in lv.rev.iter().rev() {
        push(ops, o >> 4, o & 15);
    }
    Some(score)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn pair(x: u8, y: u8, mismatch: i32) -> i32 {
        if x == y { 2 } else { -mismatch }
    }

    fn random(n: usize, mut x: u64) -> Vec<u8> {
        (0..n)
            .map(|_| {
                x = x
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                (x >> 33) as u8 & 3
            })
            .collect()
    }

    /// The best score by a table over every cell, each gap tried at every length.
    fn slow(a: &[u8], g: &[u8], c: Costs) -> i32 {
        let (m, n) = (a.len(), g.len());
        let mut h = vec![vec![NEG; n + 1]; m + 1];
        h[0][0] = 0;
        for i in 0..=m {
            for j in 0..=n {
                let mut best = h[i][j];
                if i > 0 && j > 0 {
                    best = best.max(h[i - 1][j - 1] + pair(a[i - 1], g[j - 1], c.mismatch));
                }
                for l in 1..=j {
                    best = best.max(h[i][j - l] - c.gap(l as i64) as i32);
                }
                for l in 1..=i {
                    best = best.max(h[i - l][j] - c.gap(l as i64) as i32);
                }
                h[i][j] = best;
            }
        }
        h[m][n]
    }

    /// The score of operations, which must spell the two sequences.
    fn scored(a: &[u8], g: &[u8], ops: &[u32], c: Costs) -> i32 {
        let (mut i, mut j, mut s) = (0usize, 0usize, 0i32);
        for &o in ops {
            let l = (o >> 4) as usize;
            match o & 15 {
                M | X => {
                    for k in 0..l {
                        assert_eq!(a[i + k] == g[j + k], o & 15 == M);
                        s += pair(a[i + k], g[j + k], c.mismatch);
                    }
                    i += l;
                    j += l;
                }
                I => {
                    i += l;
                    s -= c.gap(l as i64) as i32;
                }
                _ => {
                    j += l;
                    s -= c.gap(l as i64) as i32;
                }
            }
        }
        assert_eq!((i, j), (a.len(), g.len()));
        s
    }

    #[test]
    fn every_diagonal_allowed_gives_the_best_alignment() {
        for seed in 0..40u64 {
            let g = random(60 + (seed as usize * 7) % 50, seed + 1);
            // (the read: the genome stretch with a few changes, a deletion and an insertion)
            let mut a = g.clone();
            let cut = 10 + (seed as usize * 3) % 20;
            a.drain(cut..cut + (seed as usize % 30));
            let extra = random(seed as usize % 26, seed + 99);
            let at = (seed as usize * 5) % a.len();
            a.splice(at..at, extra);
            for x in (0..a.len()).step_by(11) {
                a[x] = (a[x] + 1 + (seed as u8 & 1)) & 3;
            }
            let (m, n) = (a.len() as i64, g.len() as i64);
            let mut lv = Levels::default();
            let mut ops = Vec::new();
            let got = align(&mut lv, &a, &g, &[(-m, n, 0, m as usize)], &mut ops).unwrap();
            assert_eq!(got, slow(&a, &g, COSTS), "seed {seed}");
            assert_eq!(got, scored(&a, &g, &ops, COSTS), "seed {seed}");
        }
    }

    #[test]
    fn a_long_gap_crosses_between_two_bands() {
        // The read lacks 300 bases of the genome stretch, and differs in a base on each side.
        let g = random(700, 7);
        let mut a = g.clone();
        a.drain(200..500);
        a[50] = (a[50] + 1) & 3;
        a[300] = (a[300] + 2) & 3;
        let mut lv = Levels::default();
        let mut ops = Vec::new();
        // (the diagonal before the gap as far as the read may go on along it, and the one
        // after it from as early as the read may have been on it)
        let bands = [(-8, 8, 0, 240), (292, 308, 160, 400)];
        let got = align(&mut lv, &a, &g, &bands, &mut ops).unwrap();
        assert_eq!(got, 2 * 398 - 2 * 4 - (24 + 300));
        assert_eq!(got, scored(&a, &g, &ops, COSTS));
        assert_eq!(
            ops.iter()
                .filter(|&&o| o & 15 == D)
                .map(|o| o >> 4)
                .collect::<Vec<_>>(),
            [300]
        );
        // (far fewer cells than the table between the two diagonals has)
        assert!(cells(&bands) < 10_000);
        // A band that the far corner is not in holds no alignment.
        assert!(align(&mut lv, &a, &g, &[(-8, 8, 0, 400)], &mut ops).is_none());
    }

    #[test]
    fn a_gap_in_a_repeat_lies_as_far_left_as_it_goes() {
        // Ten copies of a unit in the genome, eight in the read: the two missing are the first.
        let unit = random(12, 3);
        let flank = random(40, 5);
        let mut g = flank.clone();
        let mut a = flank.clone();
        for k in 0..10 {
            g.extend_from_slice(&unit);
            if k < 8 {
                a.extend_from_slice(&unit);
            }
        }
        let tail = random(40, 9);
        g.extend_from_slice(&tail);
        a.extend_from_slice(&tail);
        let mut lv = Levels::default();
        let mut ops = Vec::new();
        align(&mut lv, &a, &g, &[(-4, 28, 0, a.len())], &mut ops).unwrap();
        assert_eq!(ops.len(), 3);
        assert_eq!(ops[1], 24 << 4 | D);
        // (the unit may begin with the bases the flank ends with: the gap is at or before the
        // first copy)
        assert!(ops[0] >> 4 <= 40);
    }
}
