//! Stage 0 probe for genomic DNA reads: which cores should seed them, and can a sample of a
//! read's seeds place it?
//!
//! `dna_probe <genome.fa> <levels, e.g. 3,4,5> <reads.fq>...`
//!
//! Read names carry the origin: `r<i>!<contig>!<start>!<end>!<strand>` (0-based, half-open).
//! The genome is seeded with LCP cores of each level (no homopolymer compression, as the genome
//! index does). For every read set the probe reports, per level, how many of a read's cores
//! occur at its true place and how rare those are, and whether votes over diagonal bins find the
//! true place from all seeds under a cap, and from one rare seed per tile of the read.

use std::fs::File;
use std::io::{BufRead, BufReader};
use std::time::Instant;

use rayon::prelude::*;
use rustc_hash::FxHashMap;
use seeds::BaseSeeder;

const CHUNK: usize = 8 << 20;
/// Width of a diagonal bin of the vote, in bases.
const BIN: i64 = 2048;
const TILES: usize = 128;

struct Genome {
    seq: Vec<u8>,
    offset: FxHashMap<String, u32>,
}

fn read_genome(path: &str) -> anyhow::Result<Genome> {
    let mut seq = Vec::with_capacity(3_200_000_000);
    let mut offset = FxHashMap::default();
    for line in BufReader::with_capacity(1 << 24, File::open(path)?).lines() {
        let line = line?;
        if let Some(h) = line.strip_prefix('>') {
            offset.insert(h.split_whitespace().next().unwrap().to_string(), seq.len() as u32);
        } else {
            seq.extend(line.bytes().map(|b| b.to_ascii_uppercase()));
        }
    }
    anyhow::ensure!(
        seq.len() < u32::MAX as usize,
        "genome too long for 32-bit positions"
    );
    Ok(Genome { seq, offset })
}

fn segments(seq: &[u8]) -> Vec<(usize, usize)> {
    let mut v = Vec::new();
    let mut i = 0;
    while i < seq.len() {
        if !matches!(seq[i], b'A' | b'C' | b'G' | b'T') {
            i += 1;
            continue;
        }
        let s = i;
        while i < seq.len() && matches!(seq[i], b'A' | b'C' | b'G' | b'T') {
            i += 1;
        }
        let mut a = s;
        while a < i {
            let b = (a + CHUNK).min(i);
            v.push((a, b));
            a = b;
        }
    }
    v
}

/// One level's table: every core of the genome as (label, start), sorted.
struct Table {
    level: u8,
    seeder: BaseSeeder,
    t: Vec<(u64, u32)>,
    mean_len: f64,
}

fn build(g: &Genome, level: u8) -> Table {
    let seeder = BaseSeeder::new(&format!("lcp:K={level}"), false).unwrap();
    let segs = segments(&g.seq);
    let parts: Vec<(Vec<(u64, u32)>, u64)> = segs
        .par_iter()
        .map(|&(a, b)| {
            let v = seeder.seed_parsed(&g.seq[a..b]);
            let len: u64 = v.iter().map(|s| (s.end - s.start) as u64).sum();
            (v.iter().map(|s| (s.label, a as u32 + s.start)).collect(), len)
        })
        .collect();
    let total_len: u64 = parts.iter().map(|p| p.1).sum();
    let mut t: Vec<(u64, u32)> = parts.into_iter().flat_map(|p| p.0).collect();
    t.par_sort_unstable();
    let mean_len = total_len as f64 / t.len().max(1) as f64;
    Table {
        level,
        seeder,
        t,
        mean_len,
    }
}

fn occ(t: &[(u64, u32)], label: u64) -> &[(u64, u32)] {
    let lo = t.partition_point(|x| x.0 < label);
    let hi = lo + t[lo..].partition_point(|x| x.0 == label);
    &t[lo..hi]
}

fn occupancy(tb: &Table, acgt: usize) {
    let t = &tb.t;
    let caps = [1usize, 64, 1000, 4095];
    let (mut distinct, mut over) = (0u64, [0u64; 4]);
    let mut i = 0;
    while i < t.len() {
        let mut j = i + 1;
        while j < t.len() && t[j].0 == t[i].0 {
            j += 1;
        }
        distinct += 1;
        for (k, &c) in caps.iter().enumerate() {
            if j - i > c {
                over[k] += (j - i) as u64;
            }
        }
        i = j;
    }
    println!(
        "genome\tL{}\tcores={}\tper_kb={:.1}\tmean_len={:.1}\tdistinct={}\tshare_occ>1={:.4}\t>64={:.4}\t>1000={:.4}\t>4095={:.4}",
        tb.level,
        t.len(),
        1000.0 * t.len() as f64 / acgt as f64,
        tb.mean_len,
        distinct,
        over[0] as f64 / t.len() as f64,
        over[1] as f64 / t.len() as f64,
        over[2] as f64 / t.len() as f64,
        over[3] as f64 / t.len() as f64
    );
}

struct Read {
    seq: Vec<u8>,
    /// True start on the concatenated genome, and whether the read is the reverse strand.
    start: i64,
    minus: bool,
}

fn read_fastq(path: &str, g: &Genome) -> anyhow::Result<Vec<Read>> {
    let mut v = Vec::new();
    let mut lines = BufReader::with_capacity(1 << 22, File::open(path)?).lines();
    while let Some(h) = lines.next() {
        let h = h?;
        let seq = lines.next().unwrap()?;
        lines.next();
        lines.next();
        let name = h[1..].split_whitespace().next().unwrap();
        let f: Vec<&str> = name.split('!').collect();
        anyhow::ensure!(f.len() == 5, "read name without an origin: {name}");
        let Some(&off) = g.offset.get(f[1]) else { continue };
        v.push(Read {
            seq: seq.into_bytes(),
            start: off as i64 + f[2].parse::<i64>()?,
            minus: f[4] == "-",
        });
    }
    Ok(v)
}

fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|&b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            x => x,
        })
        .collect()
}

/// A read's seed with what the table says of it.
#[derive(Clone, Copy)]
struct Hit {
    q: u32,
    /// Occurrences on the genome (0: absent).
    n: u32,
    /// One occurrence lies on the read's true diagonal.
    truth: bool,
    lo: u32,
    level: u8,
}

/// The seeds of one orientation of a read at one level. `truth`: the diagonal of the read's
/// origin if this is the orientation it was read in.
fn hits(tb: &Table, seq: &[u8], truth: Option<(i64, i64)>, out: &mut Vec<Hit>) {
    for s in tb.seeder.seed_parsed(seq) {
        let o = occ(&tb.t, s.label);
        let lo = tb.t.partition_point(|x| x.0 < s.label) as u32;
        let t =
            truth.is_some_and(|(d, tol)| o.iter().any(|x| (x.1 as i64 - s.start as i64 - d).abs() <= tol));
        out.push(Hit {
            q: s.start,
            n: o.len() as u32,
            truth: t,
            lo,
            level: tb.level,
        });
    }
}

/// The best diagonal bin of a vote: each seed counts once for a bin and its right neighbor.
/// Returns (correct, best votes, second votes of a bin away from the best, occurrences read).
fn vote(
    tables: &[Table],
    per_strand: [&[Hit]; 2],
    true_minus: bool,
    d: i64,
    tol: i64,
) -> (bool, u32, u32, u64, bool) {
    let mut bins: FxHashMap<(bool, i64), (u32, u32)> = FxHashMap::default();
    let mut touched = 0u64;
    let mut id = 0u32;
    for (si, hs) in per_strand.iter().enumerate() {
        for h in hs.iter() {
            id += 1;
            let tb = tables.iter().find(|t| t.level == h.level).unwrap();
            touched += h.n as u64;
            for x in &tb.t[h.lo as usize..(h.lo + h.n) as usize] {
                let b = (x.1 as i64 - h.q as i64).div_euclid(BIN);
                for bb in [b - 1, b] {
                    let e = bins.entry((si == 1, bb)).or_insert((0, 0));
                    if e.1 != id {
                        e.0 += 1;
                        e.1 = id;
                    }
                }
            }
        }
    }
    // Bin `bb` holds the seeds of diagonals [bb*BIN, (bb+2)*BIN).
    let Some((&(bs, bb), &(best, _))) = bins.iter().max_by_key(|(k, v)| (v.0, std::cmp::Reverse(**k))) else {
        return (false, 0, 0, touched, false);
    };
    let second = bins
        .iter()
        .filter(|(k, _)| k.0 != bs || (k.1 - bb).abs() > 2)
        .map(|(_, v)| v.0)
        .max()
        .unwrap_or(0);
    let (lo, hi) = (bb * BIN, (bb + 2) * BIN);
    let ok = bs == true_minus && lo <= d + tol && d - tol <= hi;
    // The four strongest peaks (a bin within two of a stronger one on its strand is not a peak).
    let mut order: Vec<(u32, bool, i64)> = bins.iter().map(|(k, v)| (v.0, k.0, k.1)).collect();
    order.sort_unstable_by_key(|&(v, s, b)| (std::cmp::Reverse(v), s, b));
    let mut peaks: Vec<(bool, i64)> = Vec::new();
    for &(_, s, b) in order.iter().take(4096) {
        if peaks.iter().all(|&(ps, pb)| ps != s || (pb - b).abs() > 2) {
            peaks.push((s, b));
            if peaks.len() == 4 {
                break;
            }
        }
    }
    let ok4 = peaks
        .iter()
        .any(|&(s, b)| s == true_minus && b * BIN <= d + tol && d - tol <= (b + 2) * BIN);
    (ok, best, second, touched, ok4)
}

/// One seed per tile of the read: the rarest present one under `cap`, the longer level on a tie.
fn sample(hs: &[Hit], len: usize, cap: u32, ntiles: usize, per: usize) -> Vec<Hit> {
    let tiles = ntiles.min(len / 64).max(1);
    if per > 1 {
        let mut by: Vec<Vec<Hit>> = vec![Vec::new(); tiles];
        for h in hs.iter().filter(|h| h.n > 0 && h.n <= cap) {
            by[(h.q as usize * tiles / len.max(1)).min(tiles - 1)].push(*h);
        }
        return by
            .into_iter()
            .flat_map(|mut v| {
                v.sort_unstable_by_key(|h| (h.n, std::cmp::Reverse(h.level)));
                v.truncate(per);
                v
            })
            .collect();
    }
    let mut pick: Vec<Option<Hit>> = vec![None; tiles];
    for h in hs.iter().filter(|h| h.n > 0 && h.n <= cap) {
        let t = (h.q as usize * tiles / len.max(1)).min(tiles - 1);
        if pick[t].is_none_or(|p| (h.n, std::cmp::Reverse(h.level)) < (p.n, std::cmp::Reverse(p.level))) {
            pick[t] = Some(*h);
        }
    }
    pick.into_iter().flatten().collect()
}

#[derive(Default, Clone)]
struct Tally {
    reads: u64,
    /// Per level: reads with no / under three true seeds at occurrence caps 1, 64, 1000, any.
    none: Vec<[u64; 4]>,
    few: Vec<[u64; 4]>,
    seeds: Vec<u64>,
    true_seeds: Vec<u64>,
    /// Votes: correct, confident (second <= 0.8 best) and correct, confident and wrong, occurrences.
    votes: Vec<[u64; 5]>,
    /// Reads with under three true level-3 seeds at cap 64 ("starved"), and of those, how many
    /// have three or more true seeds at cap 64 at each level.
    starved: u64,
    starved_saved: Vec<u64>,
}

const VOTES: [&str; 8] = [
    "all L3 <=64",
    "all L3 <=1000",
    "128 tiles L3 x1",
    "128 tiles L3+ x1",
    "128 tiles L3 x2",
    "256 tiles L3 x1",
    "128 tiles L3 x4",
    "all levels <=64",
];

fn main() -> anyhow::Result<()> {
    let a: Vec<String> = std::env::args().collect();
    anyhow::ensure!(
        a.len() >= 4,
        "usage: dna_probe <genome.fa> <levels> <reads.fq>..."
    );
    let t0 = Instant::now();
    let g = read_genome(&a[1])?;
    let acgt = g
        .seq
        .iter()
        .filter(|b| matches!(b, b'A' | b'C' | b'G' | b'T'))
        .count();
    let levels: Vec<u8> = a[2].split(',').map(|x| x.parse().unwrap()).collect();
    let tables: Vec<Table> = levels.iter().map(|&l| build(&g, l)).collect();
    eprintln!("genome seeded in {:.0} s", t0.elapsed().as_secs_f64());
    for tb in &tables {
        occupancy(tb, acgt);
    }
    let nl = tables.len();
    for path in &a[3..] {
        let reads = read_fastq(path, &g)?;
        let zero = Tally {
            none: vec![[0; 4]; nl],
            few: vec![[0; 4]; nl],
            seeds: vec![0; nl],
            true_seeds: vec![0; nl],
            votes: vec![[0; 5]; VOTES.len()],
            starved_saved: vec![0; nl],
            ..Default::default()
        };
        let sum = reads
            .par_iter()
            .fold(
                || zero.clone(),
                |mut t, r| {
                    let len = r.seq.len();
                    let tol = (len as i64) * 8 / 100 + 500;
                    let rc = revcomp(&r.seq);
                    // per level, per orientation (0: as read, 1: reverse complement)
                    let mut hs: Vec<[Vec<Hit>; 2]> = Vec::new();
                    for tb in &tables {
                        let mut f = Vec::new();
                        let mut b = Vec::new();
                        hits(tb, &r.seq, (!r.minus).then_some((r.start, tol)), &mut f);
                        hits(tb, &rc, r.minus.then_some((r.start, tol)), &mut b);
                        hs.push([f, b]);
                    }
                    t.reads += 1;
                    let caps = [1u32, 64, 1000, u32::MAX];
                    let mut t64 = vec![0u32; nl];
                    for (li, h) in hs.iter().enumerate() {
                        let own = &h[r.minus as usize];
                        t.seeds[li] += own.len() as u64;
                        t.true_seeds[li] += own.iter().filter(|x| x.truth).count() as u64;
                        for (ci, &c) in caps.iter().enumerate() {
                            let n = own.iter().filter(|x| x.truth && x.n <= c).count();
                            t.none[li][ci] += (n == 0) as u64;
                            t.few[li][ci] += (n < 3) as u64;
                            if ci == 1 {
                                t64[li] = n as u32;
                            }
                        }
                    }
                    let l3 = levels.iter().position(|&l| l == 3).unwrap_or(0);
                    if t64[l3] < 3 {
                        t.starved += 1;
                        for li in 0..nl {
                            t.starved_saved[li] += (t64[li] >= 3) as u64;
                        }
                    }
                    let capped = |li: usize, s: usize, c: u32| -> Vec<Hit> {
                        hs[li][s]
                            .iter()
                            .filter(|x| x.n > 0 && x.n <= c)
                            .copied()
                            .collect()
                    };
                    let all =
                        |s: usize, c: u32| -> Vec<Hit> { (0..nl).flat_map(|li| capped(li, s, c)).collect() };
                    let every =
                        |s: usize| -> Vec<Hit> { (0..nl).flat_map(|li| hs[li][s].iter().copied()).collect() };
                    let sm = |s: usize, nt: usize, per: usize| sample(&hs[l3][s], len, 4095, nt, per);
                    let sets: [[Vec<Hit>; 2]; 8] = [
                        [capped(l3, 0, 64), capped(l3, 1, 64)],
                        [capped(l3, 0, 1000), capped(l3, 1, 1000)],
                        [sm(0, TILES, 1), sm(1, TILES, 1)],
                        [
                            sample(&every(0), len, 4095, TILES, 1),
                            sample(&every(1), len, 4095, TILES, 1),
                        ],
                        [sm(0, TILES, 2), sm(1, TILES, 2)],
                        [sm(0, 2 * TILES, 1), sm(1, 2 * TILES, 1)],
                        [sm(0, TILES, 4), sm(1, TILES, 4)],
                        [all(0, 64), all(1, 64)],
                    ];
                    for (vi, s) in sets.iter().enumerate() {
                        let (ok, best, second, touched, ok4) =
                            vote(&tables, [&s[0], &s[1]], r.minus, r.start, tol);
                        let sure = best >= 3 && (second as f64) <= 0.8 * best as f64;
                        t.votes[vi][0] += ok as u64;
                        t.votes[vi][1] += (ok && sure) as u64;
                        t.votes[vi][2] += (!ok && sure) as u64;
                        t.votes[vi][3] += touched;
                        t.votes[vi][4] += ok4 as u64;
                    }
                    t
                },
            )
            .reduce(
                || zero.clone(),
                |mut x, y| {
                    x.reads += y.reads;
                    x.starved += y.starved;
                    for i in 0..nl {
                        for c in 0..4 {
                            x.none[i][c] += y.none[i][c];
                            x.few[i][c] += y.few[i][c];
                        }
                        x.seeds[i] += y.seeds[i];
                        x.true_seeds[i] += y.true_seeds[i];
                        x.starved_saved[i] += y.starved_saved[i];
                    }
                    for i in 0..VOTES.len() {
                        for c in 0..5 {
                            x.votes[i][c] += y.votes[i][c];
                        }
                    }
                    x
                },
            );
        let n = sum.reads as f64;
        let name = path.rsplit('/').next().unwrap();
        println!("\n== {name}: {} reads", sum.reads);
        for (li, tb) in tables.iter().enumerate() {
            println!(
                "seeds\tL{}\tper_read={:.0}\tat_true_place={:.3}\treads_with_<3_true_seeds: unique={:.3}% occ<=64={:.3}% occ<=1000={:.3}% any={:.3}%\tnone: unique={:.3}% occ<=64={:.3}% any={:.3}%",
                tb.level,
                sum.seeds[li] as f64 / n,
                sum.true_seeds[li] as f64 / sum.seeds[li].max(1) as f64,
                100.0 * sum.few[li][0] as f64 / n,
                100.0 * sum.few[li][1] as f64 / n,
                100.0 * sum.few[li][2] as f64 / n,
                100.0 * sum.few[li][3] as f64 / n,
                100.0 * sum.none[li][0] as f64 / n,
                100.0 * sum.none[li][1] as f64 / n,
                100.0 * sum.none[li][3] as f64 / n,
            );
        }
        print!(
            "starved (under 3 true L3 seeds at occ<=64): {} reads;",
            sum.starved
        );
        for (li, tb) in tables.iter().enumerate() {
            print!(" with >=3 at L{}: {}", tb.level, sum.starved_saved[li]);
        }
        println!();
        for (vi, v) in VOTES.iter().enumerate() {
            let x = sum.votes[vi];
            println!(
                "vote\t{v:18}\tcorrect={:.3}%\tin_top4={:.3}%\tsure_and_correct={:.3}%\tsure_and_wrong={}\tocc_per_read={:.0}",
                100.0 * x[0] as f64 / n,
                100.0 * x[4] as f64 / n,
                100.0 * x[1] as f64 / n,
                x[2],
                x[3] as f64 / n
            );
        }
    }
    Ok(())
}
