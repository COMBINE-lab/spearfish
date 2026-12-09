//! spearfish as a library: build or load an index and map long reads to the transcriptome.
//!
//! ```no_run
//! use std::sync::Arc;
//! use spearfish::{Index, MapSettings, Preset};
//!
//! let index = Arc::new(Index::build_from_fasta("transcripts.fa".as_ref(), &Default::default())?);
//! let mapper = MapSettings::builder(Preset::Ont).mapper(index.clone())?;
//! let read = mapper.map(b"ACGT...");
//! for hit in &read.hits {
//!     println!("{} {} {}", index.tx_name(hit.tx), hit.score, hit.reverse);
//! }
//! # Ok::<(), anyhow::Error>(())
//! ```
//!
//! [`Mapper`] is `Send + Sync`; share one across threads (scratch buffers are per thread).
//! Mapping works internally in homopolymer-compressed coordinates; [`Hit`] reports query
//! coordinates in raw read bases and transcript coordinates in raw transcript bases, both exact
//! (transcript coordinates fall back to scaling from compressed lengths for an index without
//! raw sequence). Spans run from where the read's alignment starts to where it ends, extended
//! past the outermost seeds (see [`Ends`]).
//!
//! Settings: [`MapSettings`] holds a [`Preset`] and the settings changed from it, and resolves
//! to the complete [`MapOptions`] (see [`settings`]). Index construction takes
//! [`IndexOptions`], also with a builder. Score differences between a read's hits convert to
//! probabilities as `exp(-d / SCORE_DENOM)` ([`SCORE_DENOM`]).
//!
//! Output: [`output`] formats mapped reads as `spearfish map` writes them (TSV, PAF and, with
//! the `rad` feature, RAD for oarfish).

#![warn(missing_docs)]

#[cfg(all(feature = "genome", feature = "fasta"))]
mod bam_input;
#[cfg(feature = "genome")]
pub mod dna;
#[cfg(feature = "genome")]
pub mod genome;
pub mod output;
pub mod provenance;
pub mod settings;

/// The RAD format crate (feature `rad`), as [`output`] writes it.
#[cfg(feature = "rad")]
pub use long_read_rad as rad;

use std::path::Path;
use std::sync::Arc;

use anyhow::Result;
use index::{BuildParams, Collapse, TxInput};
use map::{AnyChainer, OracleChainer, RefineChainer};
use serde::{Deserialize, Serialize};

pub use index::{BuildReport, InferGenes};
pub use map::align::Affine;
pub use map::{AnchorParams, ChainParams, Ends, MapParams, RescueParams, Strands, TailFirst, TieBreak};
pub use settings::{MapSettings, RescueWindow};

/// Scale of score differences: a hit scoring `d` below its read's best is `exp(-d /
/// SCORE_DENOM)` times as likely. RAD output records it, and oarfish reads it there. It was 1
/// until 0.1.0: that is a little better when every transcript is expressed, but in samples
/// where most are not, as in real ones, it gives transcripts without reads more of the reads
/// their expressed relatives share with them. A larger scale than 2 (oarfish gives minimap2's
/// alignment scores 3, and spearfish's scores are on that scale) helps a little more there,
/// and takes reads from an expressed isoform that is nearly contained in another.
pub const SCORE_DENOM: f32 = 2.0;

/// Read technology / protocol presets.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
#[non_exhaustive]
pub enum Preset {
    /// ONT cDNA: both orientations, minimap2 map-ont scores.
    #[default]
    Ont,
    /// ONT direct RNA: sense orientation only, cheaper tie-break.
    Drna,
    /// PacBio HiFi: both orientations (the poly(A) tail's first), minimap2 map-hifi scores.
    Hifi,
    /// ONT cDNA as 0.1.0 mapped it ([`Preset::fast`]).
    #[serde(rename = "ont-fast")]
    OntFast,
    /// ONT direct RNA as 0.1.0 mapped it ([`Preset::fast`]).
    #[serde(rename = "drna-fast")]
    DrnaFast,
    /// PacBio HiFi as 0.1.0 mapped it ([`Preset::fast`]).
    #[serde(rename = "hifi-fast")]
    HifiFast,
}

impl std::str::FromStr for Preset {
    type Err = anyhow::Error;
    fn from_str(s: &str) -> Result<Self> {
        Preset::ALL
            .into_iter()
            .find(|p| p.name() == s || p.protocol_name() == s)
            .ok_or_else(|| {
                anyhow::anyhow!(
                    "unknown preset {s:?} (ont or ont-cdna, drna or ont-drna, hifi, and each with -fast)"
                )
            })
    }
}

impl Preset {
    /// Every preset.
    pub const ALL: [Preset; 6] = [
        Preset::Ont,
        Preset::Drna,
        Preset::Hifi,
        Preset::OntFast,
        Preset::DrnaFast,
        Preset::HifiFast,
    ];

    /// The preset's name (as `spearfish map --preset` shows it, and as run records of the
    /// transcriptome mode hold it).
    pub fn name(self) -> &'static str {
        match self {
            Preset::Ont => "ont",
            Preset::Drna => "drna",
            Preset::Hifi => "hifi",
            Preset::OntFast => "ont-fast",
            Preset::DrnaFast => "drna-fast",
            Preset::HifiFast => "hifi-fast",
        }
    }

    /// The preset's name with the platform spelled out: `ont-cdna`, `ont-drna`, `hifi` (and
    /// each with `-fast`). `spearfish map-spliced --preset` shows these names, and
    /// [`Preset::from_str`](std::str::FromStr) reads either spelling.
    pub fn protocol_name(self) -> &'static str {
        match self {
            Preset::Ont => "ont-cdna",
            Preset::Drna => "ont-drna",
            Preset::Hifi => "hifi",
            Preset::OntFast => "ont-cdna-fast",
            Preset::DrnaFast => "ont-drna-fast",
            Preset::HifiFast => "hifi-fast",
        }
    }

    /// The preset of this one's technology that maps as accurately as spearfish can (itself,
    /// unless it is a `-fast` preset).
    pub fn accurate(self) -> Preset {
        match self {
            Preset::Ont | Preset::OntFast => Preset::Ont,
            Preset::Drna | Preset::DrnaFast => Preset::Drna,
            Preset::Hifi | Preset::HifiFast => Preset::Hifi,
        }
    }

    /// A `-fast` preset: the technology's preset as 0.1.0 mapped it. Faster on noisy reads (by
    /// a few percent to a third, the most on reads with many near-identical candidates) and
    /// without the stored rescue tables' memory, but it reports every read with a chain,
    /// however weak, which places reads from outside the annotation; it more often takes the
    /// wrong member of a gene family or the wrong orientation for a read with few seeds; and
    /// it reports fewer of the transcripts a read fits equally well.
    pub fn fast(self) -> bool {
        self != self.accurate()
    }

    /// The sequencing technology as oarfish's `--seq-tech` names it.
    pub fn seq_tech(self) -> &'static str {
        match self {
            Preset::Ont | Preset::OntFast => "ont-cdna",
            Preset::Drna | Preset::DrnaFast => "ont-drna",
            Preset::Hifi | Preset::HifiFast => "pac-bio-hifi",
        }
    }
}

/// Which chainer to run (both give identical scores with an unbounded beam).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum ChainerKind {
    /// Per-transcript DP with prefix sharing (fastest).
    #[default]
    Oracle,
    /// Multi-transcript state DP with lazy color refinement; `beam` bounds states per anchor.
    Refine {
        /// States kept per anchor (`None`: unbounded, exact).
        beam: Option<usize>,
    },
}

/// The complete mapping options: every value a mapper runs with. [`MapSettings::resolve`]
/// derives them from a preset and the settings changed; [`MapOptions::preset`] gives a
/// preset's.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct MapOptions {
    /// The preset these options started from.
    pub preset: Preset,
    /// Seeding, chaining, tie-break, rescue and reporting parameters.
    pub params: MapParams,
    /// The chainer.
    pub chainer: ChainerKind,
}

impl MapOptions {
    /// Turn on span extension (if it is off), scored as preset `p` scores. Prefer
    /// [`MapOptions::set_extend_ends`], which uses the options' own preset.
    ///
    /// Turning it on also turns the end fit's chain measurement off
    /// ([`map::TieBreak::end_fit_chain`], the drna preset's default): extended spans come with
    /// their right-end alignments, so the end fit measures every candidate from its alignment,
    /// as the presets that extend do. Set `end_fit_chain` after this call to keep the chain.
    pub fn extend_ends(&mut self, p: Preset) {
        if self.params.ends.is_none() {
            let sc = match p.accurate() {
                Preset::Hifi => Affine::HIFI,
                _ => Affine::ONT,
            };
            self.params.ends = Some(map::Ends {
                sc,
                ..Default::default()
            });
            if let Some(tb) = &mut self.params.tiebreak {
                tb.end_fit_chain = false;
            }
        }
    }

    /// Turn span extension on (scored as the preset scores; kept as is if already on) or off.
    pub fn set_extend_ends(&mut self, on: bool) {
        if on {
            self.extend_ends(self.preset);
        } else {
            self.params.ends = None;
        }
    }

    /// The scale of score differences ([`SCORE_DENOM`]).
    pub fn score_denom(&self) -> f32 {
        SCORE_DENOM
    }

    /// Whether quantification scores may differ from the scores: the end fit is on, or the
    /// orientation rules that go to the quantification score alone
    /// ([`map::TieBreak::orient_quant`]) are.
    pub fn quant_scores(&self) -> bool {
        self.params.tiebreak.as_ref().is_some_and(|tb| {
            tb.end_fit > 0.0
                || (tb.orient_quant
                    && (tb.orient_same_exact || tb.orient_tail_after > map::TAIL_AFTER as u32))
        })
    }

    /// A preset's options.
    pub fn preset(p: Preset) -> Self {
        let mut params = MapParams::default();
        let tb = params.tiebreak.as_mut().expect("tie-break on by default");
        match p.accurate() {
            Preset::Drna => {
                params.strands = Strands::Forward;
                tb.affine_within = Some(4);
                // No template-switch Gs at direct RNA read ends: raw ends cost 12% for nothing.
                tb.raw_ends = false;
                // Direct RNA reads end a few bases into their tail (basecalled poly(A) is short
                // and noisy): a 10-base run marks it, where cDNA's longer tails need 15 to stay
                // clear of A-runs near annotated 3' ends.
                tb.tail_run = 10;
                // Direct RNA spans extended to the read ends change no spike-in estimate under
                // the default model and cost 31% more instructions. Positional models
                // turn them back on.
                params.ends = None;
                // Without span extension, aligning each candidate's right end would be run for
                // the end fit alone: measure it from the chains instead.
                tb.end_fit_chain = true;
            }
            Preset::Hifi => {
                tb.affine = Some(Affine::HIFI);
                // Accurate reads: level-2 rescue finds nothing level-3 seeds missed, and read
                // ends align on the diagonal of the last shared anchor. Half the mapping work
                // at identical accuracy.
                tb.end_diagonal = true;
                params.rescue = None;
                // Raw comparison between shared anchors and exact orientation comparison
                // settle doubts that noisy reads leave: on HiFi reads they changed no
                // accuracy figure and cost 40% more instructions.
                tb.raw_mid = false;
                tb.orient_exact = 0.0;
                // HiFi anchors already end within a few bases of the read's ends: extending
                // spans changes no spike-in estimate. Positional models turn it on.
                params.ends = None;
                // A HiFi read with its poly(A) tail maps well in the tail's orientation almost
                // always, and the other orientation is then half the work for nothing. Noisier
                // reads fall below the span more often and then pay for both anyway.
                params.tail_first = Some(Default::default());
            }
            _ => {}
        }
        if p.fast() {
            // Everything that came after 0.1.0, off: read rejection and the wider reporting
            // margin; in candidate selection, credit for overlapping anchors; in the
            // tie-break, the comparisons added for reads the anchors leave in doubt; in the
            // rescue, the stored tables and all that nominates candidates beyond the first
            // pass's genes.
            params.min_score = None;
            params.rep_abs = 0.0;
            params.tail_first = None;
            params.anchor.overlap_credit = false;
            let tb = params.tiebreak.as_mut().expect("tie-break on by default");
            tb.group_fallback = p == Preset::HifiFast;
            tb.orient_same = false;
            tb.orient_same_exact = false;
            tb.orient_same_end_cut = false;
            tb.orient_quant = false;
            tb.orient_tail_after = map::TAIL_AFTER as u32;
            tb.orient_exact = 0.0;
            tb.raw_mid = false;
            tb.mid_inset = 0;
            tb.clip_pieces = false;
            tb.tail_templated = false;
            tb.end_bonus_cut = false;
            tb.end_fit = 0.0;
            if let Some(r) = &mut params.rescue {
                r.cap_window = false;
                r.store = false;
                r.band = 0.0;
                r.rechain = None;
                r.settled = None;
                r.antisense = 0;
                r.global = None;
            }
        }
        MapOptions {
            preset: p,
            params,
            chainer: ChainerKind::Oracle,
        }
    }
}

impl Default for MapOptions {
    fn default() -> Self {
        Self::preset(Preset::Ont)
    }
}

/// Index construction options.
///
/// ```
/// let opts = spearfish::IndexOptions::builder().scheme("lcp:K=3").f_max(20).build();
/// assert!(opts.hpc);
/// ```
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, bon::Builder)]
#[serde(default)]
#[non_exhaustive]
pub struct IndexOptions {
    /// Base seed scheme (its highest level is used), e.g. `lcp:K=3` or `minimizer:k=19,w=23`.
    #[builder(into, default = "lcp:K=3".to_string())]
    pub scheme: String,
    /// Homopolymer-compress transcripts (and reads at mapping time).
    #[builder(default = true)]
    pub hpc: bool,
    /// Mask unitigs whose color touches more than this many genes.
    #[builder(default = 20)]
    pub f_max: u32,
    /// Graph nodes per (label, gene) (true) or per label (false).
    #[builder(default = true)]
    pub per_gene: bool,
    /// Group transcripts into genes from their sequence (for transcriptomes without gene
    /// IDs) instead of using the given genes.
    pub infer_genes: Option<InferGenesOptions>,
    /// Build even if two different seed contents share a label (normally an error).
    #[builder(default)]
    pub allow_collisions: bool,
    /// Keep the rescue tables of the default rescue settings in the index: every
    /// transcript's rescue seeds, the table of their runs and each transcript's antisense
    /// mates, which the `ont` and `drna` presets map with. A mapper reads them in place;
    /// without them it makes the seeds and the table each time it is built, and a
    /// transcript's mates when a read first needs them. They are a little over half of the
    /// index file; the `hifi` preset never reads them.
    #[builder(default = true)]
    pub rescue_tables: bool,
}

impl Default for IndexOptions {
    fn default() -> Self {
        IndexOptions::builder().build()
    }
}

/// Gene inference from shared sequence (see [`InferGenes`]): transcripts sharing a run of
/// `span` consecutive seeds held by at most `max_tx` transcripts are grouped; then groups of
/// at most `attach_max` transcripts join the one larger group they share runs of
/// `attach_span` seeds with (0: no attach pass).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize, bon::Builder)]
#[serde(default)]
pub struct InferGenesOptions {
    /// Ignore runs held by more than this many transcripts (repeats).
    #[builder(default = 64)]
    pub max_tx: u32,
    /// Consecutive seeds a shared run must span.
    #[builder(default = 12)]
    pub span: usize,
    /// Attach pass: run length in seeds (0: off).
    #[builder(default = 4)]
    pub attach_span: usize,
    /// Attach pass: largest group that may attach.
    #[builder(default = 3)]
    pub attach_max: usize,
}

impl Default for InferGenesOptions {
    fn default() -> Self {
        InferGenesOptions::builder().build()
    }
}

impl IndexOptions {
    /// The index crate's build parameters.
    pub fn build_params(&self) -> BuildParams {
        BuildParams {
            spec: self.scheme.clone(),
            hpc: self.hpc,
            f_max: self.f_max,
            allow_collisions: self.allow_collisions,
            collapse: if self.per_gene {
                Collapse::Gene
            } else {
                Collapse::Global
            },
            infer_genes: self.infer_genes.map(|g| InferGenes {
                span: g.span,
                max_tx: g.max_tx,
                attach_span: g.attach_span,
                attach_max: g.attach_max,
            }),
        }
    }
}

/// What an index file holds.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
#[non_exhaustive]
pub enum IndexKind {
    /// Transcripts, for unspliced mapping ([`Index`]).
    Transcriptome,
    /// A genome, for spliced mapping (`genome::GenomeIndex`, feature `genome`).
    Genome,
}

/// Which kind of index the file at `path` is. An error if it is not a spearfish index.
pub fn index_kind(path: &Path) -> Result<IndexKind> {
    let store = index::store::Store::open(path)?;
    Ok(if store.has("g_meta") {
        IndexKind::Genome
    } else {
        IndexKind::Transcriptome
    })
}

/// A transcriptome index (memory-mapped when opened from a file).
pub struct Index {
    inner: Arc<index::Index>,
}

impl Index {
    /// Open an index written by `spearfish index` (memory-mapped).
    pub fn open(path: &Path) -> Result<Self> {
        if index_kind(path)? == IndexKind::Genome {
            anyhow::bail!(
                "{} is a genome index: open it with spearfish::genome::GenomeIndex (the command for it is `spearfish map-spliced`)",
                path.display()
            );
        }
        Ok(Index {
            inner: Arc::new(index::Index::open(path)?),
        })
    }

    /// Build an index in memory from transcripts given as (name, gene, sequence).
    pub fn build(txs: Vec<(String, String, Vec<u8>)>, opts: &IndexOptions) -> Result<(Self, BuildReport)> {
        Self::build_with(txs, opts, Default::default())
    }

    /// [`Index::build`], recording where the input came from in the manifest.
    pub fn build_with(
        txs: Vec<(String, String, Vec<u8>)>,
        opts: &IndexOptions,
        input: provenance::InputInfo,
    ) -> Result<(Self, BuildReport)> {
        let (data, rep, _) = Self::build_data(txs, opts, input, Vec::new())?;
        Ok((
            Index {
                inner: Arc::new(index::Index::from_data(&data)?),
            },
            rep,
        ))
    }

    /// Build an index and write it to `path`, with its manifest next to it as
    /// `<path>.json`; returns bytes written.
    pub fn build_to_file(
        txs: Vec<(String, String, Vec<u8>)>,
        opts: &IndexOptions,
        path: &Path,
    ) -> Result<(u64, BuildReport)> {
        let (n, rep, _) = Self::build_to_file_with(txs, opts, path, Default::default(), Vec::new())?;
        Ok((n, rep))
    }

    /// [`Index::build_to_file`], recording where the input came from and the command line in
    /// the manifest, which is also returned.
    pub fn build_to_file_with(
        txs: Vec<(String, String, Vec<u8>)>,
        opts: &IndexOptions,
        path: &Path,
        input: provenance::InputInfo,
        command_line: Vec<String>,
    ) -> Result<(u64, BuildReport, provenance::IndexManifest)> {
        let (data, rep, manifest) = Self::build_data(txs, opts, input, command_line)?;
        let n = data.write(path)?;
        std::fs::write(
            provenance::sidecar(path),
            serde_json::to_string_pretty(&manifest)? + "\n",
        )?;
        Ok((n, rep, manifest))
    }

    fn build_data(
        txs: Vec<(String, String, Vec<u8>)>,
        opts: &IndexOptions,
        input: provenance::InputInfo,
        command_line: Vec<String>,
    ) -> Result<(index::IndexData, BuildReport, provenance::IndexManifest)> {
        let txs: Vec<TxInput> = txs
            .into_iter()
            .map(|(name, gene, seq)| TxInput { name, gene, seq })
            .collect();
        let (mut data, mut rep) = index::build(txs, &opts.build_params())?;
        if opts.rescue_tables {
            let t = std::time::Instant::now();
            let rescue = map::rescue::RescueParams::default();
            let tuple = map::rescue::GlobalParams::default().tuple;
            map::tables::build_into(&mut data, &rescue.spec, tuple, index::build_threads())?;
            rep.seconds.push(("rescue tables", t.elapsed().as_secs_f64()));
            let t = std::time::Instant::now();
            let h_max = map::anchor::AnchorParams::default().h_max;
            map::mates::build_into(&mut data, h_max, index::build_threads())?;
            rep.seconds.push(("antisense mates", t.elapsed().as_secs_f64()));
        }
        let mut manifest = provenance::IndexManifest::new(&data, opts, &rep, input);
        manifest.command_line = command_line;
        manifest.working_directory = std::env::current_dir()
            .map(|d| d.display().to_string())
            .unwrap_or_default();
        data.manifest = Some(serde_json::to_string(&manifest)?);
        Ok((data, rep, manifest))
    }

    /// Build an index in memory from a (optionally compressed) transcript FASTA. GENCODE
    /// headers (`tx|gene|...`) give gene IDs; otherwise each transcript is its own gene.
    #[cfg(feature = "fasta")]
    pub fn build_from_fasta(path: &Path, opts: &IndexOptions) -> Result<Self> {
        Ok(Self::build(read_transcripts(path)?, opts)?.0)
    }

    /// Number of transcripts.
    pub fn n_transcripts(&self) -> usize {
        self.inner.n_transcripts()
    }

    /// Transcript name (the FASTA ID up to the first `|` or whitespace).
    pub fn tx_name(&self, t: u32) -> &str {
        self.inner.tx_name(t)
    }

    /// Transcript length in raw bases.
    pub fn tx_len(&self, t: u32) -> u32 {
        self.inner.tx_len()[t as usize]
    }

    /// The underlying index (for advanced use).
    pub fn raw(&self) -> &index::Index {
        &self.inner
    }

    /// The index holds raw (uncompressed) transcript sequence.
    pub fn has_raw_sequence(&self) -> bool {
        self.inner.has_raw()
    }

    /// What built the index and from what (see [`provenance::IndexManifest`]); `None` for
    /// an index written before manifests were recorded, or whose manifest can't be read.
    pub fn manifest(&self) -> Option<provenance::IndexManifest> {
        provenance::IndexManifest::of(&self.inner)
    }

    /// A short identifier of the index's contents: the hash of its input transcripts and
    /// build parameters (stable across rebuilds with the same inputs).
    pub fn id(&self) -> String {
        provenance::index_id(&self.inner)
    }

    /// Number of genes (the groups isoforms are collapsed and candidates are picked by).
    pub fn n_genes(&self) -> usize {
        self.inner.gene_name_off().len().saturating_sub(1)
    }

    /// Whether the index groups transcripts into genes. `false` when every transcript is its
    /// own gene: the FASTA headers carried no gene IDs and neither a transcript-to-gene table
    /// nor gene inference was used (the manifest's `genes_from` is `none`), or the grouping
    /// left every transcript alone. The per-gene candidate limits then act on isoforms, and
    /// ties among isoforms are broken by their order in the FASTA; a quantifier may want to
    /// warn. An index of one transcript counts as grouped.
    pub fn has_gene_groups(&self) -> bool {
        let genes_from = self.manifest().map(|m| m.input.genes_from);
        has_gene_groups(genes_from.as_deref(), self.n_transcripts(), self.n_genes())
    }
}

/// [`Index::has_gene_groups`] from an index's counts and its manifest's `genes_from` (`None`
/// for an index without a manifest), e.g. for a build report.
pub fn has_gene_groups(genes_from: Option<&str>, transcripts: usize, genes: usize) -> bool {
    transcripts <= 1 || (genes_from != Some("none") && genes < transcripts)
}

/// Name and gene from a FASTA ID, up to the first whitespace (a description is ignored):
/// GENCODE-style `tx|gene|...`; with no gene field, or an empty one, the name for both.
pub fn name_and_gene(id: &str) -> (String, String) {
    let id = id.split_whitespace().next().unwrap_or("");
    let mut f = id.split('|');
    let name = f.next().unwrap_or("").to_string();
    let gene = f
        .next()
        .filter(|g| !g.is_empty())
        .map_or_else(|| name.clone(), String::from);
    (name, gene)
}

/// Open a FASTA/FASTQ file for reading (`None` or `-`: standard input), plain or compressed
/// with gzip (BGZF included), bzip2 or zstd. `batch_size` sets the records per record set.
///
/// Compressed input is decompressed on a thread of its own, ahead of the reader, so that
/// decompression overlaps parsing and whatever consumes the records instead of running inside
/// the reader (where paraseq's parallel processor serializes it).
///
/// xz-compressed input is an error that says so: xz support was dropped, since it needed a C
/// library for a format reads rarely come in.
#[cfg(feature = "fasta")]
pub fn open_fastx(
    path: Option<&Path>,
    batch_size: Option<usize>,
) -> Result<paraseq::fastx::Reader<paraseq::BoxedReader>> {
    let src: paraseq::BoxedReader = match path.filter(|p| p.as_os_str() != "-") {
        Some(p) => Box::new(std::io::BufReader::new(std::fs::File::open(p)?)),
        None => Box::new(std::io::stdin()),
    };
    open_fastx_from(src, batch_size)
}

/// [`open_fastx`] on a reader.
#[cfg(feature = "fasta")]
pub(crate) fn open_fastx_from(
    src: paraseq::BoxedReader,
    batch_size: Option<usize>,
) -> Result<paraseq::fastx::Reader<paraseq::BoxedReader>> {
    use niffler::send::compression::Format;
    let (stream, format) = niffler::send::get_reader(src).map_err(|e| match e {
        // The one format spearfish's build leaves out.
        niffler::Error::FeatureDisabled => anyhow::anyhow!(
            "xz-compressed input is not supported: decompress it (xz -d), or recompress it with gzip or zstd"
        ),
        e => e.into(),
    })?;
    let stream: paraseq::BoxedReader = match format {
        Format::No => stream,
        _ => Box::new(ReadAhead::spawn(stream)?),
    };
    let mut reader = paraseq::fastx::Reader::new(stream)?;
    if let Some(n) = batch_size {
        reader.set_batch_size(n)?;
    }
    Ok(reader)
}

/// A reader fed by a thread that reads `inner` ahead in blocks (a bounded number in flight).
/// The thread stops at the end of `inner`, after an error (passed on), or when this is dropped.
#[cfg(feature = "fasta")]
struct ReadAhead {
    blocks: std::sync::mpsc::Receiver<std::io::Result<Vec<u8>>>,
    block: Vec<u8>,
    pos: usize,
    done: bool,
}

#[cfg(feature = "fasta")]
impl ReadAhead {
    /// Bytes per block.
    const BLOCK: usize = 1 << 20;
    /// Blocks read ahead.
    const AHEAD: usize = 4;

    fn spawn(mut inner: paraseq::BoxedReader) -> std::io::Result<Self> {
        let (tx, rx) = std::sync::mpsc::sync_channel(Self::AHEAD);
        std::thread::Builder::new()
            .name("spearfish-decompress".into())
            .spawn(move || {
                loop {
                    let mut block = vec![0u8; Self::BLOCK];
                    let mut n = 0;
                    let res = loop {
                        match inner.read(&mut block[n..]) {
                            Ok(0) => break Ok(()),
                            Ok(k) => {
                                n += k;
                                if n == block.len() {
                                    break Ok(());
                                }
                            }
                            Err(e) if e.kind() == std::io::ErrorKind::Interrupted => {}
                            Err(e) => break Err(e),
                        }
                    };
                    block.truncate(n);
                    let last = n < Self::BLOCK || res.is_err();
                    if n > 0 && tx.send(Ok(block)).is_err() {
                        return;
                    }
                    if let Err(e) = res {
                        let _ = tx.send(Err(e));
                    }
                    if last {
                        return;
                    }
                }
            })?;
        Ok(ReadAhead {
            blocks: rx,
            block: Vec::new(),
            pos: 0,
            done: false,
        })
    }
}

#[cfg(feature = "fasta")]
impl std::io::Read for ReadAhead {
    fn read(&mut self, out: &mut [u8]) -> std::io::Result<usize> {
        while self.pos == self.block.len() {
            if self.done {
                return Ok(0);
            }
            match self.blocks.recv() {
                Ok(Ok(b)) => {
                    self.block = b;
                    self.pos = 0;
                }
                Ok(Err(e)) => {
                    self.done = true;
                    return Err(e);
                }
                // The thread is done: the end of the input.
                Err(_) => self.done = true,
            }
        }
        let n = out.len().min(self.block.len() - self.pos);
        out[..n].copy_from_slice(&self.block[self.pos..self.pos + n]);
        self.pos += n;
        Ok(n)
    }
}

/// Read transcripts from a (optionally compressed) FASTA as (name, gene, sequence), names
/// and genes as [`name_and_gene`] splits the IDs (bytes that are not UTF-8 become U+FFFD).
#[cfg(feature = "fasta")]
pub fn read_transcripts(path: &Path) -> Result<Vec<(String, String, Vec<u8>)>> {
    use paraseq::Record;
    let mut txs = Vec::new();
    let mut reader = open_fastx(Some(path), None)?;
    let mut rset = reader.new_record_set();
    while rset.fill(&mut reader)? {
        for rec in rset.iter() {
            let rec = rec?;
            let (name, gene) = name_and_gene(&String::from_utf8_lossy(rec.id()));
            txs.push((name, gene, rec.seq().into_owned()));
        }
    }
    Ok(txs)
}

/// Replace genes from a transcript-to-gene table: whitespace-separated `transcript gene` per
/// line (further columns ignored). Returns how many transcripts the table lacks (they keep
/// their genes).
pub fn apply_t2g(txs: &mut [(String, String, Vec<u8>)], table: &str) -> usize {
    let map: std::collections::HashMap<&str, &str> = table
        .lines()
        .filter_map(|l| {
            let mut f = l.split_whitespace();
            Some((f.next()?, f.next()?))
        })
        .collect();
    let mut missing = 0;
    for (name, gene, _) in txs.iter_mut() {
        match map.get(name.as_str()) {
            Some(g) => *gene = g.to_string(),
            None => missing += 1,
        }
    }
    missing
}

/// One reported transcript for a read.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct Hit {
    /// Transcript id (index order, as in the FASTA the index was built from).
    pub tx: u32,
    /// The read's reverse complement matched the transcript.
    pub reverse: bool,
    /// Chain score after the tie-break; higher is better. Differences are on minimap2's
    /// alignment-score scale; see [`SCORE_DENOM`] for converting them to probabilities.
    pub score: f32,
    /// Query span on the read's forward strand, raw bases.
    pub query_start: u32,
    /// End of the query span (exclusive).
    pub query_end: u32,
    /// Transcript span, raw bases (exact if the index holds raw transcript sequence, else
    /// scaled from compressed coordinates).
    pub target_start: u32,
    /// End of the transcript span (exclusive).
    pub target_end: u32,
    /// Anchors in the chain.
    pub anchors: u32,
    /// Read bases the anchors cover (compressed).
    pub anchored: u32,
    /// Largest gap discrepancy |Δq − ρΔt| between consecutive anchors.
    pub max_discrepancy: f32,
    /// The span reaches the read's alignment ends; otherwise it runs from the first to the
    /// last anchor (hits scoring well below the best, or extension off).
    pub extended: bool,
    /// Quantification score: `score` plus the end-fit adjustment (the `end_fit` setting), for
    /// a quantifier's alignment weights. Equal to `score` unless the read has no poly(A) tail
    /// and its near-best candidates end at distinguishable places, some where the read ends.
    /// `score` alone decides the best hit, the best set and the orientation.
    pub quant_score: f32,
}

/// All hits of one read, best first.
#[derive(Clone, Debug, Default, PartialEq)]
#[non_exhaustive]
pub struct MappedRead {
    /// Read length (raw bases).
    pub len: u32,
    /// The reported hits, best first.
    pub hits: Vec<Hit>,
    /// The best chain spans less than half the read (`spearfish em` skips such reads).
    pub low_coverage: bool,
    /// Hits came from the lower-level rescue.
    pub rescued: bool,
    /// The best chain scored no better than a chance match (under the `min_score` setting):
    /// the read is reported unmapped, with no hits, unless `keep_low_score` is set.
    pub low_score: bool,
    /// The mapper computes quantification scores that may differ from the scores (the
    /// `end_fit` setting is on); the output formats then report them.
    pub quant_scores: bool,
}

/// A mapper over one index; `Send + Sync`.
pub struct Mapper {
    index: Arc<Index>,
    inner: map::Mapper<AnyChainer>,
    opts: MapOptions,
}

impl Mapper {
    /// A mapper over `index` with the complete options `opts` (see also
    /// [`MapSettings::mapper`]). Fails if the index can't serve the options.
    pub fn new(index: Arc<Index>, opts: &MapOptions) -> Result<Self> {
        if let Some(tb) = &opts.params.tiebreak
            && tb.raw_ends
            && index.raw().meta("hpc") == Some("true")
            && !index.has_raw_sequence()
        {
            log::warn!(
                "raw read ends need an index with raw transcript sequence; aligning read ends in compressed bases"
            );
        }
        let chain = opts.params.chain.clone();
        let chainer = match opts.chainer {
            ChainerKind::Oracle => AnyChainer::Oracle(OracleChainer { p: chain }),
            ChainerKind::Refine { beam } => AnyChainer::Refine(RefineChainer { p: chain, beam }),
        };
        let inner = map::Mapper::new(index.inner.clone(), chainer, opts.params.clone())?;
        if inner.made_rescue_tables() {
            log::info!(
                "the index keeps no rescue tables for these settings: made them (an index built with rescue tables saves this at every start)"
            );
        }
        Ok(Mapper {
            index,
            inner,
            opts: opts.clone(),
        })
    }

    /// The index mapped against.
    pub fn index(&self) -> &Arc<Index> {
        &self.index
    }

    /// The options the mapper runs with.
    pub fn options(&self) -> &MapOptions {
        &self.opts
    }

    /// The scale of score differences ([`SCORE_DENOM`]).
    pub fn score_denom(&self) -> f32 {
        SCORE_DENOM
    }

    /// Whether quantification scores may differ from the scores (see [`Hit::quant_score`]).
    pub fn quant_scores(&self) -> bool {
        self.opts.quant_scores()
    }

    /// Map one read (ASCII bases; `U` is read as `T`).
    pub fn map(&self, seq: &[u8]) -> MappedRead {
        let r = self.inner.map(seq);
        let len = seq.len() as u32;
        let plen = r.plen;
        // The read's runs as the mapper compressed it (U read as T).
        let hpc = r.hpc.as_ref();
        // Parsed query span in the hit's orientation -> raw span on the forward strand.
        let q_raw = |s: u32, e: u32, rev: bool| -> (u32, u32) {
            let (fs, fe) = if rev { (plen - e, plen - s) } else { (s, e) };
            match hpc {
                Some(h) => h.to_raw(fs, fe),
                None => (fs, fe),
            }
        };
        let idx = self.index.raw();
        // Every hit's two raw positions are known now: ask for their lines before the first
        // lookup waits on one.
        let q: Vec<(u32, u32)> = r
            .hits
            .iter()
            .flat_map(|h| [(h.tx, h.tstart), (h.tx, h.tend)])
            .collect();
        idx.prefetch_raw(&q);
        let hits = r
            .hits
            .iter()
            .enumerate()
            .map(|(i, h)| {
                let (qs, qe) = q_raw(h.qstart, h.qend, h.reverse);
                let (tl, tpl) = (
                    idx.tx_len()[h.tx as usize] as u64,
                    idx.tx_plen()[h.tx as usize].max(1) as u64,
                );
                let scale = |x: u32| idx.tx_raw_pos(h.tx, x).unwrap_or(((x as u64 * tl) / tpl) as u32);
                let ts = scale(h.tstart);
                let adj = r.end_fit.get(i).copied().unwrap_or(0.0);
                Hit {
                    tx: h.tx,
                    reverse: h.reverse,
                    score: h.score,
                    query_start: qs,
                    query_end: qe,
                    target_start: ts,
                    target_end: scale(h.tend).max(ts),
                    anchors: h.anchors,
                    anchored: h.anchored,
                    max_discrepancy: h.max_discrepancy,
                    extended: h.extended,
                    quant_score: h.score + adj,
                }
            })
            .collect();
        MappedRead {
            len,
            hits,
            low_coverage: r.low_coverage,
            rescued: r.rescued,
            low_score: r.low_score,
            quant_scores: self.quant_scores(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn names_and_genes_from_headers() {
        for (id, name, gene) in [
            ("ENST1.1|ENSG1.2|-|-|A-201|A|100|lncRNA|", "ENST1.1", "ENSG1.2"),
            ("tx1", "tx1", "tx1"),
            // A description is not part of the ID, even when it holds a '|'.
            ("tx1 desc", "tx1", "tx1"),
            ("tx1 product a|b", "tx1", "tx1"),
            ("tx1|g1 some desc", "tx1", "g1"),
            // An empty gene field is no gene field.
            ("tx1|", "tx1", "tx1"),
            ("tx1||x", "tx1", "tx1"),
        ] {
            assert_eq!(name_and_gene(id), (name.into(), gene.into()), "{id}");
        }
    }

    #[test]
    fn presets_parse_by_name() {
        for p in Preset::ALL {
            assert_eq!(p.name().parse::<Preset>().unwrap(), p);
        }
        assert!("clr".parse::<Preset>().is_err());
    }
}
