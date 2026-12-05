//! Benchmark of the DNA mapper's base-level kernel on alignments recorded from real reads:
//! `dna_kernel <dump> [new|old|back] [repeats]`.
//!
//! The dump is written by `dna_map` with `DNA_DUMP=<file>` set (a sample of the calls of
//! `extend`, see `wave::dump`). `new` replays them through the packed kernel, `old` through
//! the byte-wise search, `back` through the packed kernel on reversed copies read backward
//! (which must give the same checksum). Reported: nanoseconds per call (the best of the
//! repeats), the cells charged, a checksum of every result, and the same by the edits a call
//! took, since the search costs the square of them.

use std::time::Instant;

use spearfish_splice::wave::{self, End, Packed, Scratch, dump::Call};

/// The classes calls are reported in: extensions by the waves they took (the edits searched,
/// which is what the search costs the square of; an extension that is given up returns fewer
/// edits than it searched), then closures.
const CLASSES: [&str; 12] = [
    "free 0",
    "free 1-3",
    "free 4-7",
    "free 8-15",
    "free 16-31",
    "free 32-63",
    "free 64-127",
    "free 128+",
    "both <24",
    "both 24-99",
    "both 100+",
    "both failed",
];

struct Outcome {
    class: usize,
    edits: u32,
    gave_up: bool,
    cells: u64,
    sum: u64,
}

fn mix(h: u64, x: u64) -> u64 {
    (h ^ x).wrapping_mul(0x100_0000_01B3).rotate_left(23)
}

fn outcome(end: End, r: Option<(usize, usize, u32, bool)>, ops: &[u32], cells: u64) -> Outcome {
    let mut sum = 0xCBF2_9CE4_8422_2325u64;
    // (the waves an alignment took: it is charged the square of one more)
    let waves = (cells as f64).sqrt().round() as u32 - 1;
    let (class, edits, gave_up) = match (end, r) {
        (End::Both, None) => (11, 0, true),
        (End::Both, Some(r)) => (
            if r.2 < 24 {
                8
            } else if r.2 < 100 {
                9
            } else {
                10
            },
            r.2,
            false,
        ),
        (End::Free { .. }, r) => {
            let r = r.unwrap();
            let class = match waves {
                0 => 0,
                1..=3 => 1,
                w => (31 - w.leading_zeros() as usize).min(7),
            };
            (class, r.2, !r.3)
        }
    };
    if let Some((q, t, e, done)) = r {
        for x in [q as u64, t as u64, e as u64, done as u64] {
            sum = mix(sum, x);
        }
    }
    for &o in ops {
        sum = mix(sum, o as u64);
    }
    Outcome {
        class,
        edits,
        gave_up,
        cells,
        sum: mix(sum, cells),
    }
}

fn main() -> anyhow::Result<()> {
    let a: Vec<String> = std::env::args().collect();
    anyhow::ensure!(a.len() >= 2, "usage: dna_kernel <dump> [new|old|back] [repeats]");
    let kernel = a.get(2).map_or("new", |s| s.as_str());
    let repeats: usize = a.get(3).map_or(Ok(3), |s| s.parse())?;
    let mut calls: Vec<Call> = wave::dump::read(std::path::Path::new(&a[1]))?;
    if calls.first().is_some_and(|c| c.polish.is_some()) {
        return polish(&calls, repeats);
    }
    if kernel == "back" {
        for c in &mut calls {
            c.a.reverse();
            c.g.reverse();
        }
    }
    let packed: Vec<(Packed, Packed)> = if kernel == "old" {
        Vec::new()
    } else {
        calls
            .iter()
            .map(|c| {
                let (mut pa, mut pg) = (Packed::default(), Packed::default());
                anyhow::ensure!(
                    pa.set(&c.a) && pg.set(&c.g),
                    "a call with a symbol other than a base"
                );
                Ok((pa, pg))
            })
            .collect::<anyhow::Result<_>>()?
    };
    let mut sc = Scratch::default();
    let mut waves = Vec::new();
    let mut ops = Vec::new();
    let mut one = |k: usize, sc: &mut Scratch, ops: &mut Vec<u32>| -> Outcome {
        let c = &calls[k];
        ops.clear();
        match kernel {
            "old" => {
                let r = wave::reference(&c.a, &c.g, c.end, c.cap, &mut waves, ops);
                outcome(c.end, r, ops, waves.len() as u64)
            }
            _ => {
                let (pa, pg) = &packed[k];
                let back = kernel == "back";
                let (sa, sg) = if back {
                    (pa.backward(0, pa.len()), pg.backward(0, pg.len()))
                } else {
                    (pa.forward(0, pa.len()), pg.forward(0, pg.len()))
                };
                let r = wave::extend(sa, sg, back, c.end, c.cap, sc, ops);
                outcome(c.end, r, ops, sc.cells)
            }
        }
    };
    // Once in the order recorded, for the outcome of each call and the time of the whole.
    let mut total = f64::INFINITY;
    let mut outs: Vec<Outcome> = Vec::new();
    for _ in 0..repeats {
        let t = Instant::now();
        outs = (0..calls.len()).map(|k| one(k, &mut sc, &mut ops)).collect();
        total = total.min(t.elapsed().as_secs_f64());
    }
    let sum = outs.iter().fold(0u64, |h, o| mix(h, o.sum));
    let cells: u64 = outs.iter().map(|o| o.cells).sum();
    println!(
        "{kernel}: {} calls, {:.1} ns per call, {:.3} s in all, {:.1} M cells, checksum {sum:016x}",
        calls.len(),
        total * 1e9 / calls.len() as f64,
        total,
        cells as f64 / 1e6
    );
    // Then class by class, each class's calls one after the other.
    println!(
        "{:<12} {:>9} {:>7} {:>9} {:>10} {:>11} {:>10} {:>7}",
        "class", "calls", "% calls", "% gave up", "mean edits", "cells/call", "ns/call", "% time"
    );
    let mut rows = Vec::new();
    for (class, name) in CLASSES.iter().enumerate() {
        let ks: Vec<usize> = (0..calls.len()).filter(|&k| outs[k].class == class).collect();
        if ks.is_empty() {
            continue;
        }
        let mut best = f64::INFINITY;
        for _ in 0..repeats {
            let t = Instant::now();
            for &k in &ks {
                std::hint::black_box(one(k, &mut sc, &mut ops));
            }
            best = best.min(t.elapsed().as_secs_f64());
        }
        let edits: u64 = ks.iter().map(|&k| outs[k].edits as u64).sum();
        let cells: u64 = ks.iter().map(|&k| outs[k].cells).sum();
        let gave_up = ks.iter().filter(|&&k| outs[k].gave_up).count();
        rows.push((name, ks.len(), gave_up, edits, cells, best));
    }
    let all: f64 = rows.iter().map(|r| r.5).sum();
    for (name, n, gave_up, edits, cells, t) in rows {
        println!(
            "{name:<12} {n:>9} {:>7.2} {:>9.1} {:>10.1} {:>11.0} {:>10.1} {:>7.1}",
            100.0 * n as f64 / calls.len() as f64,
            100.0 * gave_up as f64 / n as f64,
            edits as f64 / n as f64,
            cells as f64 / n as f64,
            t * 1e9 / n as f64,
            100.0 * t / all
        );
    }
    Ok(())
}

/// The stretches recorded from the indel polish (`DNA_DUMP_POLISH`): the mapper's kernels
/// (`ksw2rs` with one gap cost, this crate's banded table for a stretch with a long gap)
/// against the banded table alone, and how often the two give another alignment.
fn polish(calls: &[Call], repeats: usize) -> anyhow::Result<()> {
    let mut sc = wave::dump::PolishScratch::default();
    let mut sums = [0u64; 2];
    let mut ops = Vec::new();
    for (v, own) in [false, true].into_iter().enumerate() {
        let mut best = f64::INFINITY;
        for _ in 0..repeats {
            let mut sum = 0u64;
            let t = Instant::now();
            for c in calls {
                ops.clear();
                let done = wave::dump::polish(c, own, &mut sc, &mut ops);
                sum = mix(sum, done as u64);
                for &o in &ops {
                    sum = mix(sum, o as u64);
                }
            }
            best = best.min(t.elapsed().as_secs_f64());
            sums[v] = sum;
        }
        println!(
            "{}: {} stretches, {:.1} ns per stretch, checksum {:016x}",
            if own {
                "banded table alone"
            } else {
                "as the mapper (ksw2rs)"
            },
            calls.len(),
            best * 1e9 / calls.len() as f64,
            sums[v]
        );
    }
    let (mut differ, mut long, mut bases) = (0usize, 0usize, 0usize);
    let (mut x, mut y) = (Vec::new(), Vec::new());
    for c in calls {
        x.clear();
        y.clear();
        let dx = wave::dump::polish(c, false, &mut sc, &mut x);
        let dy = wave::dump::polish(c, true, &mut sc, &mut y);
        differ += ((dx, &x) != (dy, &y)) as usize;
        long += (c.polish.unwrap() >= 10) as usize;
        bases += c.a.len();
    }
    println!(
        "mean read bases {:.1}; with a gap of 10 or more {:.1}%; alignments that differ between the two {:.2}%",
        bases as f64 / calls.len() as f64,
        100.0 * long as f64 / calls.len() as f64,
        100.0 * differ as f64 / calls.len() as f64
    );
    Ok(())
}
