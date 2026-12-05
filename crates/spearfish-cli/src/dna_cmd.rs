//! `spearfish map-dna`: map long genomic DNA reads to a genome index (in development).
//!
//! Alignments are written as PAF (`--paf`, the default on stdout), SAM (`--sam`) or BAM
//! (`--bam`), base by base. Reads appear in completion order; a read's records are adjacent.
//! Every run also writes a run record, `<first output>.meta.json` (or `--meta`).

use std::io::Write;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::sync::atomic::AtomicU64;
use std::time::Instant;

use anyhow::{Context, Result, bail};
use clap::ValueEnum;
use serde::Serialize;
use spearfish::dna::{DnaCounts, DnaMapper, DnaOptions, DnaPreset};
use spearfish::genome::{FileOutputs, GenomeIndex, GenomeManifest, output};

use crate::runinfo::{self, Invocation, Usage};

const HEADING: &str = "Mapping";
const IO: &str = "Input and output";

#[derive(Clone, Copy, Debug, Default, ValueEnum)]
pub enum PresetArg {
    /// PacBio HiFi.
    #[default]
    Hifi,
    /// ONT of a recent chemistry (R10.4.1; about 98% identity or more).
    Ont,
    /// ONT of about 95% identity.
    OntNoisy,
}

impl From<PresetArg> for DnaPreset {
    fn from(p: PresetArg) -> Self {
        match p {
            PresetArg::Hifi => DnaPreset::Hifi,
            PresetArg::Ont => DnaPreset::Ont,
            PresetArg::OntNoisy => DnaPreset::OntNoisy,
        }
    }
}

#[derive(clap::Args, Debug)]
pub struct Args {
    /// Genome index built by `spearfish index --genome`.
    index: PathBuf,
    /// Reads (FASTA/FASTQ, optionally gzip/bzip2/zstd-compressed); `-` reads stdin.
    reads: PathBuf,
    /// Worker threads (0: every available CPU).
    #[arg(short, long, default_value_t = 0, help_heading = IO)]
    threads: usize,
    /// PAF output (`-`: stdout; the default when no output is given).
    #[arg(long, value_name = "FILE", help_heading = IO)]
    paf: Option<PathBuf>,
    /// SAM output.
    #[arg(long, value_name = "FILE", help_heading = IO)]
    sam: Option<PathBuf>,
    /// BAM output, unsorted.
    #[arg(long, value_name = "FILE", help_heading = IO)]
    bam: Option<PathBuf>,
    /// BAM compression level, 0 to 9.
    #[arg(long, value_name = "N", default_value_t = 1, value_parser = clap::value_parser!(u8).range(0..=9), help_heading = IO)]
    bam_level: u8,
    /// Leave reads that do not map out of SAM and BAM.
    #[arg(long, help_heading = IO)]
    no_unmapped: bool,
    /// Leave base qualities out of SAM and BAM.
    #[arg(long, help_heading = IO)]
    no_qualities: bool,
    /// Run record (JSON) [default: <first output file>.meta.json; none if no output is a regular
    /// file].
    #[arg(long, value_name = "FILE", help_heading = IO)]
    meta: Option<PathBuf>,
    /// Reads per work batch.
    #[arg(long, default_value_t = crate::map_cmd::DEFAULT_BATCH_SIZE, hide_short_help = true, help_heading = IO)]
    batch_size: usize,
    /// Read type.
    #[arg(long, value_enum, default_value = "hifi", help_heading = HEADING)]
    preset: PresetArg,
    /// The longest insertion or deletion one record holds; parts of a read further apart get
    /// records of their own [default: 20000].
    #[arg(long, value_name = "BASES", help_heading = HEADING)]
    max_gap: Option<u32>,
    /// Indel placement after the alignment of fewest edits: 0 none, 1 left-aligned, 2 also
    /// clusters of edits aligned again with affine gaps, 3 every indel (development).
    #[arg(long, value_name = "N", hide = true, help_heading = HEADING)]
    polish: Option<u8>,
    /// Mismatch,open,extension costs of the affine re-alignment (development).
    #[arg(long, value_name = "B,O,E", value_delimiter = ',', num_args = 3, hide = true, help_heading = HEADING)]
    polish_costs: Option<Vec<i8>>,
}

#[derive(Serialize)]
struct Outputs {
    #[serde(skip_serializing_if = "Option::is_none")]
    paf: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    sam: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    bam: Option<String>,
}

#[derive(Serialize)]
struct IndexInfo {
    path: String,
    kind: &'static str,
    index_id: String,
    sequences: usize,
    bases: u64,
    #[serde(skip_serializing_if = "Option::is_none")]
    manifest: Option<GenomeManifest>,
}

#[derive(Serialize)]
struct RunStats {
    #[serde(flatten)]
    counts: DnaCounts,
    mean_read_length: f64,
    index_load_seconds: f64,
    mapping_seconds: f64,
    wall_seconds: f64,
    reads_per_second: f64,
    mbp_per_second: f64,
    #[serde(flatten)]
    usage: Usage,
}

#[derive(Serialize)]
struct RunRecord<'a> {
    kind: &'static str,
    #[serde(flatten)]
    invocation: &'a Invocation,
    index: IndexInfo,
    reads: String,
    outputs: Outputs,
    preset: &'static str,
    /// Every parameter used.
    parameters: &'a DnaOptions,
    bam_deflate: &'static str,
    finished_unix: u64,
    stats: RunStats,
}

/// `spearfish map-dna`.
pub fn run(args: Args) -> Result<()> {
    if spearfish::index_kind(&args.index).with_context(|| format!("index {}", args.index.display()))?
        == spearfish::IndexKind::Transcriptome
    {
        bail!(
            "{} is a transcriptome index: build a genome index with `spearfish index --genome`",
            args.index.display()
        );
    }
    let preset: DnaPreset = args.preset.into();
    let mut opts = DnaOptions::preset(preset);
    if let Some(g) = args.max_gap {
        opts.max_gap = g;
    }
    if let Some(p) = args.polish {
        opts.polish = p;
    }
    if let Some(c) = &args.polish_costs {
        opts.polish_costs = (c[0], c[1], c[2]);
    }
    // PAF on stdout when no output is named.
    let paf_path = match (&args.paf, &args.sam, &args.bam) {
        (None, None, None) => Some(PathBuf::from("-")),
        (p, _, _) => p.clone(),
    };
    let outs = [&paf_path, &args.sam, &args.bam];
    if outs
        .iter()
        .filter(|o| o.as_ref().is_some_and(|p| p.as_os_str() == "-"))
        .count()
        > 1
    {
        bail!("only one output can go to stdout");
    }
    let meta_path = args.meta.clone().or_else(|| {
        outs.into_iter()
            .flatten()
            .find(|p| crate::map_cmd::is_file_output(p))
            .map(|p| runinfo::with_suffix(p, ".meta.json"))
    });
    let threads = runinfo::threads(args.threads);
    let invocation = Invocation::new(threads);
    let command_line = invocation.command_line.join(" ");
    let input = Some(args.reads.clone()).filter(|p| p.as_os_str() != "-");
    if let Some(p) = &input {
        std::fs::metadata(p).with_context(|| format!("reads {}", p.display()))?;
    }
    let t0 = Instant::now();
    let idx = GenomeIndex::open(&args.index).with_context(|| format!("index {}", args.index.display()))?;
    let index_info = IndexInfo {
        path: spearfish::provenance::absolute(&args.index),
        kind: "genome",
        index_id: idx.id(),
        sequences: idx.n_sequences(),
        bases: idx.total_len(),
        manifest: idx.manifest(),
    };
    let mapper = Arc::new(DnaMapper::new(idx, &opts)?);
    let load = t0.elapsed().as_secs_f64();
    let open = |p: &Option<PathBuf>| -> Result<Option<Box<dyn Write + Send>>> {
        Ok(match p {
            Some(p) if p.as_os_str() == "-" => Some(Box::new(std::io::stdout())),
            Some(p) => Some(Box::new(
                std::fs::File::create(p).with_context(|| format!("creating {}", p.display()))?,
            )),
            None => None,
        })
    };
    let outputs = FileOutputs {
        paf: open(&paf_path)?,
        sam: open(&args.sam)?,
        bam: open(&args.bam)?,
        bam_level: args.bam_level,
        unmapped: !args.no_unmapped,
        qualities: !args.no_qualities,
        command_line,
    };
    let progress = Arc::new(AtomicU64::new(0));
    let t1 = Instant::now();
    let c = {
        let _p = crate::map_cmd::Progress::start(progress.clone());
        spearfish::dna::map_file(
            &mapper,
            input.as_deref(),
            outputs,
            threads,
            args.batch_size,
            Some(progress),
        )
        .with_context(|| format!("mapping {}", args.reads.display()))?
    };
    let secs = t1.elapsed().as_secs_f64();
    log::info!(
        "map: {} reads ({:.1}% mapped, {:.1}% of them in more than one record), {:.1} Mbp in {secs:.2} s ({:.0} reads/s, {:.1} Mbp/s); index load {load:.2} s",
        c.reads,
        100.0 * c.mapped as f64 / c.reads.max(1) as f64,
        100.0 * c.split as f64 / c.mapped.max(1) as f64,
        c.bases as f64 / 1e6,
        c.reads as f64 / secs,
        c.bases as f64 / 1e6 / secs
    );
    log::info!("map: read noise: {}", c.noise.evidence());
    // (the settings for noisy reads only cost time on reads that are clearly not noisy; the
    // other two presets are the same settings today, so a mix-up between them is harmless)
    if preset == DnaPreset::OntNoisy && c.noise.clearly_recent() {
        log::warn!(
            "--preset ont-noisy is for reads of about 95% identity, and these look like reads of a recent chemistry: {}. --preset ont maps them faster.",
            c.noise.evidence()
        );
    }
    if let Some(m) = &meta_path {
        let abs = |p: &Path| {
            if p.as_os_str() == "-" {
                "-".to_string()
            } else {
                spearfish::provenance::absolute(p)
            }
        };
        let show = |p: &Option<PathBuf>| p.as_deref().map(abs);
        let record = RunRecord {
            kind: "spearfish-dna-map-run",
            invocation: &invocation,
            index: index_info,
            reads: abs(&args.reads),
            outputs: Outputs {
                paf: show(&paf_path),
                sam: show(&args.sam),
                bam: show(&args.bam),
            },
            preset: preset.name(),
            parameters: &opts,
            bam_deflate: output::deflate_engine(),
            finished_unix: runinfo::unix_now(),
            stats: RunStats {
                counts: c,
                mean_read_length: c.bases as f64 / c.reads.max(1) as f64,
                index_load_seconds: load,
                mapping_seconds: secs,
                wall_seconds: t0.elapsed().as_secs_f64(),
                reads_per_second: c.reads as f64 / secs,
                mbp_per_second: c.bases as f64 / 1e6 / secs,
                usage: Usage::now(),
            },
        };
        runinfo::write_json(m, &record)?;
    }
    Ok(())
}
