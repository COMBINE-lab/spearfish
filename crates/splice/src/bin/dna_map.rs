//! Development driver of the DNA mapper: `dna_map <index> <reads.fq> <threads> [sam]`, PAF (or
//! SAM records) on standard output.

use std::io::{BufRead, BufReader, Write};
use std::sync::Arc;

use rayon::prelude::*;
use spearfish_splice::dna::{DnaMapper, DnaOptions, DnaScratch, paf_line, sam_lines};
use spearfish_splice::index::GenomeIndex;

fn main() -> anyhow::Result<()> {
    let a: Vec<String> = std::env::args().collect();
    anyhow::ensure!(a.len() >= 4, "usage: dna_map <index> <reads.fq> <threads> [sam]");
    let sam = a.get(4).is_some_and(|x| x == "sam");
    let mut opt = DnaOptions::default();
    let env = |k: &str| std::env::var(k).ok().and_then(|v| v.parse::<i64>().ok());
    opt.trace = std::env::var("DNA_TRACE").is_ok();
    opt.retry_noisy = std::env::var("DNA_NO_RETRY").is_err();
    opt.weighted = std::env::var("DNA_WEIGHT").is_ok();
    if let Some(v) = env("DNA_POOR") {
        opt.poor = v as u32
    }
    if let Some(v) = env("DNA_DROP_COST") {
        opt.drop_cost = v as i32
    }
    if let Some(v) = env("DNA_DENSE_CANDIDATES") {
        opt.dense_candidates = v as usize
    }
    if let Some(v) = env("DNA_POLISH") {
        opt.polish = v as u8
    }
    if let Some(v) = env("DNA_VOTE_CAP") {
        opt.vote_cap = v as u64
    }
    if let Some(v) = env("DNA_CELLS") {
        opt.cells_per_base = v as u64
    }
    if let Some(v) = env("DNA_MAX_WALKS") {
        opt.max_walks = v as u32
    }
    if let Some(v) = env("DNA_MAX_PLACES") {
        opt.max_places = v as u32
    }
    if let Some(v) = env("DNA_TWINS") {
        opt.twins = v as usize
    }
    if let Some(v) = env("DNA_OCC_CAP") {
        opt.occ_cap = v as u32
    }
    if let Some(v) = env("DNA_TILES") {
        opt.tiles = v as usize
    }
    if let Some(v) = env("DNA_TILE_LEN") {
        opt.tile_len = v as usize
    }
    if let Some(v) = env("DNA_WINDOW") {
        opt.window = v as usize
    }
    if let Some(v) = env("DNA_RARE") {
        opt.rare = v as u32
    }
    if let Some(v) = env("DNA_PER_TILE") {
        opt.per_tile = v as usize
    }
    if let Some(v) = env("DNA_CANDIDATES") {
        opt.candidates = v as usize
    }
    if let Some(v) = env("DNA_DROP") {
        opt.drop = v as i32
    }
    if let Some(v) = env("DNA_EDIT_COST") {
        opt.edit_cost = v as i32
    }
    if let Some(v) = std::env::var("DNA_TYPICAL")
        .ok()
        .and_then(|v| v.parse::<f32>().ok())
    {
        opt.typical_error = v
    }
    if let Some(v) = env("DNA_ANCHOR_RETRIES") {
        opt.anchor_retries = v as u32
    }
    opt.anchor_side = std::env::var("DNA_NO_SIDE").is_err();
    if let Some(v) = std::env::var("DNA_RIVAL_LEAD")
        .ok()
        .and_then(|v| v.parse::<f64>().ok())
    {
        opt.rival_lead = v
    }
    opt.sample_scale = std::env::var("DNA_NO_SCALE").is_err();
    opt.skip_unsure = std::env::var("DNA_NO_SKIP").is_err();
    if let Some(v) = env("DNA_SHORT_RECORD") {
        opt.short_record = v as u32;
    }
    opt.gaps_as_events = std::env::var("DNA_NO_EVENTS").is_err();
    if let Some(v) = env("DNA_LONG_READ") {
        opt.long_read = v as u32;
    }
    if let Some(v) = env("DNA_PER_PLACE") {
        opt.per_place = v as u32;
    }
    opt.retry_by_cover = std::env::var("DNA_NO_COVER").is_err();
    opt.through = std::env::var("DNA_NO_THROUGH").is_err();
    opt.regap = std::env::var("DNA_NO_REGAP").is_err();
    opt.first_place = std::env::var("DNA_NO_FIRST").is_err();
    opt.copy_excess = std::env::var("DNA_COPY_EXCESS").is_ok();
    opt.peers_doubt = std::env::var("DNA_PEERS").is_ok();
    opt.gap_events = std::env::var("DNA_NO_GAP_EVENTS").is_err();
    opt.more_copies = std::env::var("DNA_MORE_COPIES").is_ok();
    opt.event_stretches = std::env::var("DNA_EVENT_STRETCHES").is_ok();
    if let Ok(v) = std::env::var("DNA_STRETCH_KNOBS") {
        let k: Vec<i64> = v.split(',').map(|x| x.parse().unwrap()).collect();
        opt.stretch_knobs = (k[0], k[1], k[2] as u32, k[3] as usize);
    }
    opt.through_ends = std::env::var("DNA_NO_THROUGH_ENDS").is_err();
    opt.through_records = std::env::var("DNA_NO_THROUGH_RECORDS").is_err();
    opt.twin_places = std::env::var("DNA_NO_TWIN").is_err();
    opt.part_rivals = std::env::var("DNA_NO_PART_RIVALS").is_err();
    opt.joined_parts = std::env::var("DNA_NO_JOINED_PARTS").is_err();
    if let Some(v) = std::env::var("DNA_DIVERGENCE")
        .ok()
        .and_then(|v| v.parse::<f32>().ok())
    {
        opt.divergence = v;
    }
    // DNA_QUAL: the base qualities set the costs, as the command does.
    let with_qual = std::env::var("DNA_QUAL").is_ok();
    let slow: f64 = std::env::var("DNA_SLOW")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(0.0);
    let ix = Arc::new(GenomeIndex::open(std::path::Path::new(&a[1]))?);
    rayon::ThreadPoolBuilder::new()
        .num_threads(a[3].parse()?)
        .build_global()?;
    let mut mapper = DnaMapper::new(ix.clone(), opt);
    // DNA_EXTRA=<level>:<genome.fa>: cores of a higher level vote beside the index's.
    if let Ok(v) = std::env::var("DNA_EXTRA") {
        let (level, fa) = v.split_once(':').unwrap();
        let mut seq = Vec::with_capacity(ix.total_len() as usize);
        for line in BufReader::with_capacity(1 << 24, std::fs::File::open(fa)?).lines() {
            let line = line?;
            if !line.starts_with('>') {
                seq.extend(line.bytes().map(|b| b.to_ascii_uppercase()));
            }
        }
        anyhow::ensure!(
            seq.len() == ix.total_len() as usize,
            "the FASTA is not the index's genome"
        );
        let t = std::time::Instant::now();
        mapper.extra = Some(Arc::new(spearfish_splice::dna::ExtraTable::build(
            &seq,
            level.parse()?,
        )));
        eprintln!("extra table in {:.0} s", t.elapsed().as_secs_f64());
    }
    let mut lines = BufReader::with_capacity(1 << 24, std::fs::File::open(&a[2])?).lines();
    let stdout = std::io::stdout();
    let t0 = std::time::Instant::now();
    let (mut reads, mut bases) = (0u64, 0u64);
    loop {
        let mut batch: Vec<(String, String, String)> = Vec::new();
        while batch.len() < 4096 {
            let Some(h) = lines.next() else { break };
            let (h, s) = (h?, lines.next().unwrap()?);
            lines.next();
            let q = lines.next().unwrap()?;
            batch.push((h[1..].split_whitespace().next().unwrap_or("").to_string(), s, q));
        }
        if batch.is_empty() {
            break;
        }
        reads += batch.len() as u64;
        bases += batch.iter().map(|b| b.1.len() as u64).sum::<u64>();
        let outs: Vec<Vec<u8>> = batch
            .par_iter()
            .map_init(DnaScratch::default, |sc, (name, seq, qual)| {
                if mapper.opt.trace {
                    eprintln!("read {name}");
                }
                let t = std::time::Instant::now();
                let hits = if with_qual {
                    mapper.map_with_qualities(seq.as_bytes(), Some(qual.as_bytes()), sc)
                } else {
                    mapper.map(seq.as_bytes(), sc)
                };
                let ms = t.elapsed().as_secs_f64() * 1e3;
                if slow > 0.0 {
                    eprintln!("time\t{ms:.2}\t{}\t{}\t{name}", seq.len(), hits.len());
                }
                let mut out = Vec::new();
                if sam {
                    sam_lines(&ix, name, seq.as_bytes(), Some(qual.as_bytes()), &hits, &mut out);
                } else {
                    for h in &hits {
                        paf_line(&ix, name, seq.len() as u32, h, &mut out);
                    }
                }
                out
            })
            .collect();
        let mut o = stdout.lock();
        for b in outs {
            o.write_all(&b)?;
        }
    }
    eprintln!(
        "{reads} reads, {:.1} Mbp in {:.2} s",
        bases as f64 / 1e6,
        t0.elapsed().as_secs_f64()
    );
    spearfish_splice::wave::dump::flush();
    let st: Vec<u64> = spearfish_splice::dna::STATS
        .iter()
        .map(|x| x.load(std::sync::atomic::Ordering::Relaxed))
        .collect();
    eprintln!(
        "extend free: {} calls, {} M cells, {} given up; both ends: {} calls, {} M cells, {} failed",
        st[0],
        st[1] / 1_000_000,
        st[2],
        st[3],
        st[4] / 1_000_000,
        st[5]
    );
    eprintln!(
        "free cells (M) by edits reached, ended/given up: <16 {}/{}; 16-47 {}/{}; 48-95 {}/{}; >=96 {}/{}",
        st[6] / 1_000_000,
        st[7] / 1_000_000,
        st[8] / 1_000_000,
        st[9] / 1_000_000,
        st[10] / 1_000_000,
        st[11] / 1_000_000,
        st[12] / 1_000_000,
        st[13] / 1_000_000
    );
    Ok(())
}
