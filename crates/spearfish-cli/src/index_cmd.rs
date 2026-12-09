//! `spearfish index`: build the core-graph index from a transcript FASTA (or, with
//! `--genome`, a genome index: see [`crate::genome_cmd`]), and
//! `spearfish inspect`: report on a built index.

use std::io::Write;
use std::path::PathBuf;
use std::time::Instant;

use anyhow::{Context, Result};
use clap::ValueEnum;
use spearfish::provenance::{InputInfo, file_xxh3};
use spearfish::{Index, IndexOptions, InferGenesOptions};

#[derive(Clone, Copy, Debug, PartialEq, Eq, ValueEnum)]
pub enum CollapseArg {
    /// One graph node per (label, gene).
    Gene,
    /// One graph node per label.
    Global,
}

#[derive(clap::Args, Debug)]
pub struct Args {
    /// Transcript FASTA (optionally compressed). GENCODE headers (`tx|gene|...`) give gene
    /// IDs; otherwise use --t2g or --infer-genes, or each transcript is its own gene. With
    /// --genome, the genome FASTA.
    #[arg(value_name = "FASTA")]
    transcripts: PathBuf,
    /// The FASTA is a genome: build an index for spliced mapping (`spearfish map-spliced`
    /// maps reads to it with introns). No annotation is needed, and none is stored: known
    /// transcripts are given when mapping (`map-spliced --annotation`).
    #[arg(
        short,
        long,
        help_heading = "Genome",
        conflicts_with_all = [
            "t2g", "infer_genes", "infer_span", "infer_attach_span", "infer_attach_max", "write_t2g",
            "scheme", "no_hpc", "collapse", "mask_genes", "no_rescue_tables", "allow_collisions",
        ]
    )]
    genome: bool,
    /// Genome: leave out seeds that occur more often than this (repeats).
    #[arg(
        long,
        value_name = "N",
        default_value_t = 1000,
        requires = "genome",
        hide_short_help = true,
        help_heading = "Genome"
    )]
    max_occ: u32,
    /// Genome: store seeds with up to this many occurrences for `map-dna`, which places reads
    /// from repeats by them (`map-spliced` uses those up to --max-occ).
    #[arg(
        long,
        value_name = "N",
        default_value_t = 5000,
        requires = "genome",
        hide_short_help = true,
        help_heading = "Genome"
    )]
    dna_max_occ: u32,
    /// Genome: seed the homopolymer-compressed sequence (a smaller index that finds fewer
    /// exons; not the default).
    #[arg(long, requires = "genome", hide = true, help_heading = "Genome")]
    genome_hpc: bool,
    /// Output index file (its manifest is also written as <FILE>.json).
    #[arg(short, long, value_name = "FILE")]
    output: PathBuf,
    /// Worker threads (0: every available CPU).
    #[arg(short, long, default_value_t = 0)]
    threads: usize,
    /// Transcript-to-gene table: whitespace-separated `transcript gene` per line (further
    /// columns ignored). Overrides gene IDs from the FASTA headers.
    #[arg(long, conflicts_with = "infer_genes", help_heading = "Genes")]
    t2g: Option<PathBuf>,
    /// Group transcripts into genes from their sequence, for transcriptomes without a gene
    /// annotation: transcripts sharing a run of --infer-span consecutive seeds are grouped,
    /// ignoring runs held by more than N transcripts (repeats).
    #[arg(
        long,
        value_name = "N",
        num_args = 0..=1,
        default_missing_value = "64",
        help_heading = "Genes"
    )]
    infer_genes: Option<u32>,
    /// Gene inference: consecutive seeds a shared run must span (12 level-3 seeds is about
    /// 300 bases of shared sequence).
    #[arg(long, default_value_t = 12, help_heading = "Genes")]
    infer_span: usize,
    /// Gene inference, attach pass: shorter runs (in seeds; 0 = off) by which small groups join
    /// the one larger group they point to.
    #[arg(long, default_value_t = 4, help_heading = "Genes")]
    infer_attach_span: usize,
    /// Gene inference, attach pass: largest group (in transcripts) that may attach.
    #[arg(long, default_value_t = 3, help_heading = "Genes")]
    infer_attach_max: usize,
    /// Write the transcript-to-gene grouping used (given or inferred) to this TSV.
    #[arg(long, value_name = "FILE", help_heading = "Genes")]
    write_t2g: Option<PathBuf>,
    /// Base seed scheme (its highest level is used).
    #[arg(short, long, default_value = "lcp:K=3", help_heading = "Index")]
    scheme: String,
    /// Don't homopolymer-compress transcripts (and reads at mapping time).
    #[arg(long, help_heading = "Index")]
    no_hpc: bool,
    /// Graph nodes: one per (label, gene) or one per label.
    #[arg(long, value_enum, default_value = "gene", help_heading = "Index")]
    collapse: CollapseArg,
    /// Mask unitigs whose color touches more than this many genes.
    #[arg(long, alias = "f-max", default_value_t = 20, help_heading = "Index")]
    mask_genes: u32,
    /// Don't keep the rescue tables in the index (the rescue seeds, the table of their runs
    /// and the transcripts' antisense mates: a little over half of the file). Mapping with
    /// the ont and drna presets then makes them, at every start and as reads need them. The
    /// hifi preset never reads them.
    #[arg(long, help_heading = "Index")]
    no_rescue_tables: bool,
    /// Build even if two different seed contents share a label (normally an error).
    #[arg(long, hide = true)]
    allow_collisions: bool,
}

impl Args {
    /// The library options these arguments select.
    fn options(&self) -> IndexOptions {
        IndexOptions::builder()
            .scheme(self.scheme.clone())
            .hpc(!self.no_hpc)
            .f_max(self.mask_genes)
            .per_gene(self.collapse == CollapseArg::Gene)
            .allow_collisions(self.allow_collisions)
            .rescue_tables(!self.no_rescue_tables)
            .maybe_infer_genes(self.infer_genes.map(|max_tx| {
                InferGenesOptions::builder()
                    .max_tx(max_tx)
                    .span(self.infer_span)
                    .attach_span(self.infer_attach_span)
                    .attach_max(self.infer_attach_max)
                    .build()
            }))
            .build()
    }
}

#[derive(clap::Args, Debug)]
pub struct InspectArgs {
    /// Index built by `spearfish index`.
    index: PathBuf,
    /// Print the manifest and summary as JSON.
    #[arg(long)]
    json: bool,
    /// Also list every section with its size and xxh3-64 checksum (reads the whole index).
    #[arg(long)]
    sections: bool,
}

pub fn run(args: Args) -> Result<()> {
    if args.genome {
        let opts = spearfish::genome::GenomeIndexOptions::builder()
            .max_occ(args.max_occ)
            .dna_max_occ(args.dna_max_occ)
            .hpc(args.genome_hpc)
            .build();
        return crate::genome_cmd::index(&args.transcripts, &args.output, args.threads, &opts);
    }
    let t0 = Instant::now();
    // The gene table is small: read it first, so a bad path fails before the FASTA is read.
    let t2g = match &args.t2g {
        Some(path) => {
            let reading = || format!("reading {}", path.display());
            let table = std::fs::read_to_string(path).with_context(reading)?;
            Some((path, table, file_xxh3(path).with_context(reading)?))
        }
        None => None,
    };
    let mut txs = spearfish::read_transcripts(&args.transcripts)
        .with_context(|| format!("reading {}", args.transcripts.display()))?;
    let mut input = InputInfo {
        path: spearfish::provenance::absolute(&args.transcripts),
        genes_from: "fasta".into(),
        ..Default::default()
    };
    let mut missing = 0usize;
    if let Some((path, table, hash)) = t2g {
        missing = spearfish::apply_t2g(&mut txs, &table);
        input.genes_from = "t2g".into();
        input.t2g = Some((spearfish::provenance::absolute(path), hash));
    }
    if args.infer_genes.is_some() {
        input.genes_from = "inferred".into();
    } else if txs.iter().all(|(n, g, _)| n == g) && args.t2g.is_none() {
        input.genes_from = "none".into();
    }
    let read_s = t0.elapsed().as_secs_f64();
    let opts = args.options();
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(crate::runinfo::threads(args.threads))
        .build()?;
    let names: Vec<String> = if args.write_t2g.is_some() {
        txs.iter().map(|t| t.0.clone()).collect()
    } else {
        Vec::new()
    };
    // Created before the build, so a bad path fails before the expensive part, and after every
    // input is read, since it may name one of them.
    let mut t2g_out = match &args.write_t2g {
        Some(path) => Some(std::io::BufWriter::new(
            std::fs::File::create(path).with_context(|| format!("creating {}", path.display()))?,
        )),
        None => None,
    };
    let t = Instant::now();
    let (bytes, rep, manifest) = pool.install(|| {
        Index::build_to_file_with(txs, &opts, &args.output, input, crate::runinfo::command_line())
    })?;
    let build_write_s = t.elapsed().as_secs_f64();
    if let Some(w) = &mut t2g_out {
        for (t, g) in names.iter().zip(&rep.tx_gene) {
            writeln!(w, "{t}\t{}", rep.gene_names[*g as usize])?;
        }
        w.flush()?;
    }
    let hpc = opts.hpc;
    let collapse_gene = opts.per_gene;

    // Shown under -q too, after the summary, so it is the last thing on the screen.
    let geneless = !spearfish::has_gene_groups(Some(&manifest.input.genes_from), rep.transcripts, rep.genes);
    let warn_geneless = || {
        if geneless {
            crate::logging::warn_always(format_args!(
                "{}",
                no_gene_groups_warning(&manifest.input.genes_from, None)
            ));
        }
    };

    let mut e = std::io::stderr().lock();
    if log::max_level() < log::LevelFilter::Info {
        drop(e);
        warn_geneless();
        return Ok(());
    }
    writeln!(
        e,
        "index: {} ({}, hpc={hpc}, id {})",
        args.output.display(),
        args.scheme,
        manifest.index_id
    )?;
    writeln!(
        e,
        "  transcripts {} ({} unseeded), genes {}",
        rep.transcripts, rep.unseeded_transcripts, rep.genes
    )?;
    if let Some(n) = args.infer_genes {
        writeln!(
            e,
            "  genes inferred from shared runs of {} seeds (in at most {n} transcripts); largest group {} transcripts",
            args.infer_span, rep.largest_group_tx
        )?;
    }
    if missing > 0 {
        writeln!(
            e,
            "  warning: {missing} transcripts not in --t2g; their gene IDs come from the FASTA"
        )?;
    }
    writeln!(
        e,
        "  seed occurrences {}, nodes {}",
        rep.seed_occurrences, rep.nodes
    )?;
    writeln!(
        e,
        "  unitigs {} ({} cyclic), N50 {} seeds; occurrences {}",
        rep.unitigs, rep.cyclic_unitigs, rep.unitig_n50_seeds, rep.occurrences
    )?;
    writeln!(
        e,
        "  colors {}, masked unitigs {}, families {} (largest {} tx, {} multi-gene)",
        rep.colors, rep.masked_unitigs, rep.families, rep.largest_family_tx, rep.multi_gene_families
    )?;
    writeln!(e, "  label collisions {}", rep.label_collisions)?;
    writeln!(
        e,
        "  unitig heads: transcript start only {}, several predecessors {}, predecessor branches {}",
        rep.heads_start, rep.heads_multi_pred, rep.heads_pred_branches
    )?;
    if rep.inconsistent_lengths > 0 {
        writeln!(
            e,
            "  warning: {} seeds share a label with a different span",
            rep.inconsistent_lengths
        )?;
    }
    let phases: Vec<String> = rep.seconds.iter().map(|(k, s)| format!("{k} {s:.1}s")).collect();
    writeln!(
        e,
        "  time: read {read_s:.1}s, {} (build and write {build_write_s:.1}s)",
        phases.join(", ")
    )?;
    writeln!(e, "  size {:.1} MB", bytes as f64 / 1e6)?;
    if geneless && collapse_gene {
        writeln!(e, "  isoforms not collapsed: every transcript is its own gene")?;
    }
    drop(e);
    warn_geneless();
    Ok(())
}

/// The warning for an index whose every transcript is its own gene, by where its genes came
/// from (the manifest's `genes_from`); `index` names the index file at map time (`None` when
/// building it).
pub fn no_gene_groups_warning(genes_from: &str, index: Option<&std::path::Path>) -> String {
    let (cause, fix) = match genes_from {
        "t2g" => (
            "the --t2g table puts each transcript in a gene of its own",
            "a --t2g table that groups isoforms, or --infer-genes",
        ),
        "inferred" => (
            "gene inference (--infer-genes) grouped no transcripts",
            "--t2g FILE (a transcript-to-gene table)",
        ),
        _ => (
            "the FASTA headers carry no gene IDs, and neither --t2g nor --infer-genes was given",
            "--t2g FILE (a transcript-to-gene table) or --infer-genes",
        ),
    };
    let (what, verb) = match index {
        Some(p) => (
            format!("the index {} has no gene groups", p.display()),
            "rebuild it with",
        ),
        None => ("the index has no gene groups".to_string(), "give"),
    };
    format!(
        "{what}: every transcript is its own gene ({cause}). spearfish keeps a few candidate genes \
         per read, so isoforms then compete for those places one by one and ties among them go \
         by FASTA order, which costs accuracy; {verb} {fix}"
    )
}

pub fn inspect(args: InspectArgs) -> Result<()> {
    if spearfish::index_kind(&args.index)? == spearfish::IndexKind::Genome {
        return crate::genome_cmd::inspect(&args.index, args.json);
    }
    let t = Instant::now();
    let idx = Index::open(&args.index)?;
    let load = t.elapsed().as_secs_f64();
    let raw = idx.raw();
    let meta: serde_json::Map<String, serde_json::Value> = raw
        .meta_text()
        .lines()
        .filter_map(|l| l.split_once('='))
        .map(|(k, v)| (k.to_string(), v.into()))
        .collect();
    let sizes = raw.sizes();
    let total: usize = sizes.iter().map(|(_, b)| b).sum();
    let compatible = raw.check_compatible();
    let mut j = serde_json::json!({
        "path": args.index.display().to_string(),
        "index_id": idx.id(),
        "format_version": index::store::FORMAT_VERSION,
        "compatible": compatible.is_ok(),
        "meta": meta,
        "transcripts": idx.n_transcripts(),
        "nodes": raw.n_nodes(),
        "unitigs": raw.n_unitigs(),
        "occurrences": raw.occ_tx().len(),
        "colors": raw.color_off().len() - 1,
        "raw_sequence": idx.has_raw_sequence(),
        "bytes": total,
        "load_seconds": load,
        "manifest": idx.manifest(),
    });
    if args.sections {
        j["sections"] = raw
            .section_checksums()
            .into_iter()
            .map(|(n, b, h)| serde_json::json!({"name": n, "bytes": b, "xxh3": format!("{h:016x}")}))
            .collect();
    }
    let mut out = std::io::stdout().lock();
    if args.json {
        writeln!(out, "{}", serde_json::to_string_pretty(&j)?)?;
        return Ok(());
    }
    writeln!(out, "index\t{}", args.index.display())?;
    writeln!(out, "index_id\t{}", idx.id())?;
    match &compatible {
        Ok(()) => writeln!(out, "compatible\tyes")?,
        Err(e) => writeln!(out, "compatible\tno: {e}")?,
    }
    for (k, v) in &meta {
        writeln!(out, "{k}\t{}", v.as_str().unwrap_or(""))?;
    }
    match idx.manifest() {
        Some(m) => {
            writeln!(out, "built_by\tspearfish {}", m.built_by.short())?;
            writeln!(out, "created_unix\t{}", m.created_unix)?;
            writeln!(out, "input\t{}", m.input.path)?;
            writeln!(out, "genes_from\t{}", m.input.genes_from)?;
            writeln!(out, "genes\t{}", m.input.genes)?;
        }
        None => writeln!(out, "manifest\t- (built before manifests were recorded)")?,
    }
    for k in [
        "transcripts",
        "nodes",
        "unitigs",
        "occurrences",
        "colors",
        "raw_sequence",
        "bytes",
    ] {
        writeln!(out, "{k}\t{}", j[k])?;
    }
    writeln!(out, "load_seconds\t{load:.4}")?;
    if args.sections {
        for (n, b, h) in raw.section_checksums() {
            writeln!(out, "section.{n}\t{b}\t{h:016x}")?;
        }
    } else {
        for (name, bytes) in sizes {
            writeln!(out, "bytes.{name}\t{bytes}")?;
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use clap::Parser;

    #[derive(Parser)]
    struct Cli {
        #[command(flatten)]
        a: Args,
    }

    fn options(extra: &[&str]) -> IndexOptions {
        Cli::try_parse_from(["x", "tx.fa", "-o", "o"].into_iter().chain(extra.iter().copied()))
            .unwrap()
            .a
            .options()
    }

    /// `spearfish index` without options builds what `Index::build` builds with the library's
    /// defaults (as doctor and library callers do).
    #[test]
    fn cli_defaults_are_library_defaults() {
        assert_eq!(options(&[]), IndexOptions::default());
        assert_eq!(
            options(&["--infer-genes"]).infer_genes,
            Some(InferGenesOptions::default())
        );
    }

    /// The old name of --mask-genes still works (a hidden alias).
    #[test]
    fn legacy_alias() {
        assert_eq!(options(&["--f-max", "7"]), options(&["--mask-genes", "7"]));
        assert_eq!(options(&["--f-max", "7"]).f_max, 7);
    }
}
