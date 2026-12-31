//! Mapping of genomic DNA reads to a genome index (in development): `spearfish map-dna`.
//!
//! Reads are placed by a vote of a few rare seeds and aligned base by base outward from a
//! seed. A read that does not follow one line in the genome gets a record for each part:
//! the first is the primary, the others are supplementary (flag 2048), and they name one
//! another in the `SA` tag.

#[cfg(feature = "fasta")]
use std::io::Write as _;
#[cfg(feature = "fasta")]
use std::path::Path;
#[cfg(feature = "fasta")]
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
#[cfg(feature = "fasta")]
use std::sync::{Arc, Mutex};

use anyhow::Result;
use serde::{Deserialize, Serialize};

use crate::genome::GenomeIndex;
#[cfg(feature = "fasta")]
use crate::genome::{FileOutputs, output};

pub use splice::dna::{DnaHit, DnaScratch};

/// The read type.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize)]
#[non_exhaustive]
pub enum DnaPreset {
    /// PacBio HiFi.
    #[default]
    Hifi,
    /// ONT of a recent chemistry (R10.4.1, about 98% identity or more).
    Ont,
    /// ONT of about 95% identity: extensions go on through noisier stretches.
    OntNoisy,
}

impl DnaPreset {
    /// The name the command line knows the preset by.
    pub fn name(self) -> &'static str {
        match self {
            DnaPreset::Hifi => "hifi",
            DnaPreset::Ont => "ont",
            DnaPreset::OntNoisy => "ont-noisy",
        }
    }
}

/// Settings of the DNA mapper.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[non_exhaustive]
pub struct DnaOptions {
    /// The longest insertion or deletion one record holds.
    pub max_gap: u32,
    /// Unaligned read stretches at least this long are placed on their own.
    pub min_rest: u32,
    /// Places tried per stretch of a read.
    pub candidates: usize,
    /// Seeds with more occurrences than this do not vote.
    pub seed_cap: u32,
    /// An extension gives up in sequence that differs by more than one base in this many.
    pub drop_cost: i32,
    /// Records per read, at most.
    pub max_records: usize,
    /// How indels are placed after the alignment of fewest edits (0 to 3; see the mapper).
    pub polish: u8,
    /// Mismatch, gap-open and gap-extension costs of the affine re-alignment (match 2).
    pub polish_costs: (i8, i8, i8),
    /// The share of wrong bases expected of a read without base qualities (or with the same
    /// quality at every base); the mapping quality compares a read's divergence with it.
    pub typical_error: f32,
    /// How far the sample differs from the reference beyond the errors of its reads, as a
    /// share of bases: the mapping quality doubts a place only for divergence beyond it. 0
    /// is a sample of the reference's own kind, such as a human sample against a human
    /// reference. `None`: [`map_file`] measures it on the first reads of the file (see
    /// [`SampleDivergence`]); reads mapped one at a time are mapped as for 0.
    #[serde(default)]
    pub divergence: Option<f32>,
}

impl DnaOptions {
    /// The settings of a read type.
    pub fn preset(p: DnaPreset) -> Self {
        let d = splice::dna::DnaOptions::default();
        DnaOptions {
            max_gap: d.max_gap,
            min_rest: d.min_rest,
            candidates: d.candidates,
            seed_cap: d.occ_cap,
            drop_cost: if p == DnaPreset::OntNoisy { 4 } else { d.drop_cost },
            max_records: d.max_records,
            polish: d.polish,
            polish_costs: d.polish_costs,
            typical_error: match p {
                DnaPreset::Hifi => d.typical_error,
                DnaPreset::Ont => 0.01,
                DnaPreset::OntNoisy => 0.05,
            },
            divergence: None,
        }
    }

    fn inner(&self) -> splice::dna::DnaOptions {
        splice::dna::DnaOptions {
            max_gap: self.max_gap,
            min_rest: self.min_rest,
            candidates: self.candidates,
            occ_cap: self.seed_cap,
            drop_cost: self.drop_cost,
            max_records: self.max_records,
            polish: self.polish,
            polish_costs: self.polish_costs,
            typical_error: self.typical_error,
            divergence: self.divergence.unwrap_or(0.0),
            ..Default::default()
        }
    }
}

impl Default for DnaOptions {
    fn default() -> Self {
        Self::preset(DnaPreset::default())
    }
}

/// A DNA mapper over a genome index.
pub struct DnaMapper {
    index: GenomeIndex,
    inner: splice::dna::DnaMapper,
    opts: DnaOptions,
}

impl DnaMapper {
    /// A mapper over `index`. Fails for an index of homopolymer-compressed sequence.
    pub fn new(index: GenomeIndex, opts: &DnaOptions) -> Result<Self> {
        anyhow::ensure!(
            !index.hpc(),
            "map-dna needs a genome index built without homopolymer compression"
        );
        let inner = splice::dna::DnaMapper::new(index.raw().clone(), opts.inner());
        Ok(DnaMapper {
            index,
            inner,
            opts: opts.clone(),
        })
    }

    /// The index the mapper maps to.
    pub fn index(&self) -> &GenomeIndex {
        &self.index
    }

    /// The settings in use.
    pub fn options(&self) -> &DnaOptions {
        &self.opts
    }

    /// The records of one read, the primary first (none: unmapped).
    pub fn map_with(&self, seq: &[u8], scratch: &mut DnaScratch) -> Vec<DnaHit> {
        self.inner.map(seq, scratch)
    }

    /// [`Self::map_with`] with the read's base qualities (Phred+33, as in FASTQ): a read they
    /// show to be noisy is aligned with more room for its errors.
    pub fn map_with_qualities(
        &self,
        seq: &[u8],
        qual: Option<&[u8]>,
        scratch: &mut DnaScratch,
    ) -> Vec<DnaHit> {
        self.inner.map_with_qualities(seq, qual, scratch)
    }

    /// Append the PAF lines of a read's records (`hits`, of a read of `len` bases), as
    /// `spearfish map-dna` writes them.
    pub fn paf_lines(&self, name: &str, len: u32, hits: &[DnaHit], out: &mut Vec<u8>) {
        for h in hits {
            splice::dna::paf_line(self.index.raw(), name, len, h, out);
        }
    }

    /// Append the SAM records of a read's records (`hits`), as `spearfish map-dna` writes them
    /// with the optional parts of `records` (its read group and copied tags left out).
    pub fn sam_lines(
        &self,
        name: &str,
        read: &[u8],
        qual: Option<&[u8]>,
        hits: &[DnaHit],
        records: &DnaRecordOptions,
        out: &mut Vec<u8>,
    ) {
        let x = splice::dna_tags::RecordExtras {
            md: records.md,
            cs: records.cs,
            hard_clip: records.hard_clip,
            ..Default::default()
        };
        splice::dna::sam_lines_with(self.index.raw(), name, read, qual, hits, &x, out);
    }

    /// Append the value of the `MD` tag of `hit`.
    pub fn md(&self, hit: &DnaHit, out: &mut Vec<u8>) {
        splice::dna_tags::md(self.index.raw(), hit, out);
    }

    /// Append the value of the `cs` tag of `hit`, a record of `read` (as sequenced).
    pub fn cs(&self, read: &[u8], hit: &DnaHit, form: CsForm, out: &mut Vec<u8>) {
        splice::dna_tags::cs(self.index.raw(), read, hit, form, out);
    }
}

pub use splice::dna_tags::CsForm;

/// Which tags of the input reads reach the records: the tags of a BAM input record, or SAM tags
/// (`XX:T:value`) in the comment of a FASTA/FASTQ header, as `samtools fastq -T` writes them.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum CopyTags {
    /// None.
    #[default]
    None,
    /// Every tag but those of an alignment (see [`DnaRecordOptions::copy_tags`]).
    All,
    /// These tags only.
    Only(Vec<[u8; 2]>),
}

/// Tags that describe an alignment: the mapper writes its own (`NM`, `AS`, `SA`, and `MD`, `cs`
/// on request), and those of an aligned input file would describe another alignment.
const ALIGNMENT_TAGS: [&[u8; 2]; 18] = [
    b"NM", b"MD", b"AS", b"SA", b"cs", b"cg", b"CG", b"MC", b"MQ", b"ms", b"nn", b"tp", b"cm", b"s1", b"s2",
    b"de", b"rl", b"XA",
];

/// What DNA records carry beyond the default fields, and how supplementary records are clipped.
#[derive(Clone, Debug, Default)]
#[non_exhaustive]
pub struct DnaRecordOptions {
    /// Write the `MD` tag (SAM, BAM and PAF).
    pub md: bool,
    /// Write the `cs` tag, in this form (SAM, BAM and PAF).
    pub cs: Option<CsForm>,
    /// Hard-clip supplementary records: their sequence and qualities hold only the aligned
    /// bases, and base modification tags are left out of them (they would no longer fit the
    /// sequence). By default every record is soft-clipped and carries the whole read.
    pub hard_clip: bool,
    /// A read group: its `@RG` header line (fields separated by tabs, or by the two characters
    /// `\t`, as minimap2's `-R` takes it), written to SAM and BAM headers, and its `ID` to every
    /// record as `RG:Z`.
    pub read_group: Option<String>,
    /// Tags of the input reads to copy to every record (SAM, BAM and PAF). Tags of an alignment
    /// (`NM`, `MD`, `AS`, `SA`, `cs`, `cg`, `CG`, `MC`, `MQ`, `ms`, `nn`, `tp`, `cm`, `s1`, `s2`,
    /// `de`, `rl`, `XA`) are never copied, nor `RG` when [`Self::read_group`] is set.
    pub copy_tags: CopyTags,
}

/// A read group line made whole (`\t` turned into tabs, a line break at the end) and its ID.
pub fn parse_read_group(line: &str) -> Result<(String, String)> {
    let l = line.replace("\\t", "\t");
    let l = l.trim_end_matches(['\n', '\r']);
    anyhow::ensure!(
        l.starts_with("@RG\t"),
        "a read group line starts with @RG and a tab (or \\t): {line:?}"
    );
    anyhow::ensure!(!l.contains('\n'), "a read group line is one line: {line:?}");
    let id = l
        .split('\t')
        .find_map(|f| f.strip_prefix("ID:"))
        .filter(|id| !id.is_empty())
        .ok_or_else(|| anyhow::anyhow!("a read group line needs an ID field: {line:?}"))?;
    Ok((format!("{l}\n"), id.to_string()))
}

impl DnaRecordOptions {
    /// Whether tag `t` of an input read is copied.
    fn keeps(&self, t: &[u8]) -> bool {
        let t = [t[0], t[1]];
        if ALIGNMENT_TAGS.contains(&&t) || (self.read_group.is_some() && &t == b"RG") {
            return false;
        }
        match &self.copy_tags {
            CopyTags::None => false,
            CopyTags::All => true,
            CopyTags::Only(v) => v.contains(&t),
        }
    }
}

/// Put the `@PG` lines of the input (`earlier`, each with its line break) before this
/// program's line in the SAM header `text`, and make this program the next in their chain:
/// its `PP` names the last program no other line names as its predecessor, and its `ID` gets
/// a number when the input has a line of that ID already.
fn chain_programs(text: &mut Vec<u8>, earlier: &[Vec<u8>]) {
    const OURS: &[u8] = b"@PG\tID:spearfish\tPN:spearfish";
    let Some(at) = text.windows(OURS.len()).position(|w| w == OURS) else {
        return;
    };
    if earlier.is_empty() {
        return;
    }
    let field = |l: &'_ [u8], key: &[u8]| -> Option<Vec<u8>> {
        l.strip_suffix(b"\n")
            .unwrap_or(l)
            .split(|&c| c == b'\t')
            .find_map(|f| f.strip_prefix(key).map(|v| v.to_vec()))
    };
    let ids: Vec<Vec<u8>> = earlier.iter().filter_map(|l| field(l, b"ID:")).collect();
    let named: Vec<Vec<u8>> = earlier.iter().filter_map(|l| field(l, b"PP:")).collect();
    let last = ids.iter().rev().find(|id| !named.contains(id));
    let mut id = b"spearfish".to_vec();
    let mut n = 0;
    while ids.contains(&id) {
        n += 1;
        id = format!("spearfish.{n}").into_bytes();
    }
    let tail = text.split_off(at);
    earlier.iter().for_each(|l| text.extend_from_slice(l));
    text.extend_from_slice(b"@PG\tID:");
    text.extend_from_slice(&id);
    text.extend_from_slice(b"\tPN:spearfish");
    if let Some(p) = last {
        text.extend_from_slice(b"\tPP:");
        text.extend_from_slice(p);
    }
    text.extend_from_slice(&tail[OURS.len()..]);
}

/// Read counts of a file mapped by [`map_file`], and how noisy its reads look.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize)]
#[non_exhaustive]
pub struct DnaCounts {
    /// Reads in the file.
    pub reads: u64,
    /// Reads with at least one record.
    pub mapped: u64,
    /// Reads with none.
    pub unmapped: u64,
    /// Mapped reads with more than one record.
    pub split: u64,
    /// Records written for mapped reads.
    pub alignments: u64,
    /// Read bases.
    pub bases: u64,
    /// Read bases in the primary records.
    pub aligned_bases: u64,
    /// How noisy the reads look (filled in at the end of the run).
    pub noise: NoiseSummary,
    /// The divergence of the sample that the mapping qualities allow for.
    pub divergence: SampleDivergence,
}

impl DnaCounts {
    fn add(&mut self, o: &DnaCounts) {
        self.reads += o.reads;
        self.mapped += o.mapped;
        self.unmapped += o.unmapped;
        self.split += o.split;
        self.alignments += o.alignments;
        self.bases += o.bases;
        self.aligned_bases += o.aligned_bases;
    }
}

// How noisy the reads of a run are, told from the reads themselves.
//
// The mapper is made for recent chemistries, whose reads differ from the genome at a few bases
// in a hundred or fewer. Reads of an older chemistry (ONT R9, PacBio CLR) map poorly, and
// nothing in the output says why, so a run measures two things on the way. The base qualities
// of a read claim an error rate. And a read placed with confidence shows how far it is from the
// genome in fact: its edits over its aligned bases. True variation and large insertions or
// deletions add edits too, so gaps of 50 bases or more are left out, and the statistic is the
// median over reads, which a minority of unusual reads does not move. Both are kept as
// histograms, which threads add together.

/// Bins of the noise histograms: each a twentieth of a percent wide, up to 30% (the last bin
/// holds 30% and more).
const NOISE_BIN: f64 = 0.0005;
const NOISE_BINS: usize = 600;
/// A primary record counts toward the observed divergence when its mapping quality and its
/// aligned read bases reach these: a read placed with doubt may be compared with the wrong copy
/// of a repeat, and a short alignment says little.
const CONFIDENT_MAPQ: u8 = 30;
const CONFIDENT_BASES: u32 = 1000;
/// Insertions and deletions this long are variation (or a join of two places), not errors.
const LONG_GAP: u64 = 50;
/// The median divergence from which reads are noisier than the supported chemistries. It lies
/// between the noisiest reads of recent chemistries and reads of about 95% identity, with room
/// on both sides.
const NOISY_DIVERGENCE: f64 = 0.03;
/// Reads of a sample far from the reference differ from it as much as noisy reads do, but their
/// qualities say they are clean. So where there are qualities, they must claim at least this
/// median error too before the reads are called noisy. It lies between what the noisiest reads
/// of recent chemistries claim and what reads of about 95% identity claim.
const NOISY_QUALITY_AGREES: f64 = 0.025;
/// Reads without qualities can say nothing of their own noise, but their differences from the
/// genome can: sequencing errors are mostly inserted and deleted bases, and the differences of a
/// sample from the reference are mostly substitutions. Of the differences of noisy reads
/// (each gap counted once), fewer than half are substitutions; of those of clean reads of a
/// divergent sample, well over half. Under this share the differences are taken for read
/// noise.
const NOISE_SUBSTITUTIONS: f64 = 0.55;
/// With too few reads placed with confidence to measure, the qualities alone call the reads
/// noisy from this median claimed error, far above what reads of recent chemistries claim.
const NOISY_QUALITY_ALONE: f64 = 0.05;
/// The shares reported beside the medians: reads claiming more than this error, and reads
/// placed with confidence that differ from the genome by this much or more.
const QUALITY_SHARE_FROM: f64 = 0.05;
/// Reads (placed with confidence, or with qualities) a verdict needs at the end of a run, and
/// early in it. The early verdict is given once this many reads are placed with confidence, or
/// once twenty times as many reads are in, whichever comes first.
const NOISE_MIN_READS: u64 = 100;
const NOISE_EARLY_READS: u64 = 1000;

#[derive(Clone, Debug)]
struct Hist(Vec<u64>);

impl Default for Hist {
    fn default() -> Self {
        Hist(vec![0; NOISE_BINS + 1])
    }
}

impl Hist {
    fn bin(x: f64) -> usize {
        ((x / NOISE_BIN + 1e-9) as usize).min(NOISE_BINS)
    }

    fn add(&mut self, x: f64) {
        self.0[Self::bin(x)] += 1;
    }

    fn n(&self) -> u64 {
        self.0.iter().sum()
    }

    fn merge(&mut self, o: &Hist) {
        for (a, b) in self.0.iter_mut().zip(&o.0) {
            *a += b;
        }
    }

    /// The median, as the middle of its bin (none for an empty histogram).
    fn median(&self) -> Option<f64> {
        let n = self.n();
        let mut seen = 0;
        for (i, &h) in self.0.iter().enumerate() {
            seen += h;
            if seen * 2 > n {
                return Some(if i == NOISE_BINS {
                    NOISE_BINS as f64 * NOISE_BIN
                } else {
                    (i as f64 + 0.5) * NOISE_BIN
                });
            }
        }
        None
    }

    /// The value below which the share `q` of the values lie, as the middle of its bin (none
    /// for an empty histogram).
    fn quantile(&self, q: f64) -> Option<f64> {
        let n = self.n();
        let mut seen = 0;
        for (i, &h) in self.0.iter().enumerate() {
            seen += h;
            if h > 0 && seen as f64 >= q * n as f64 {
                return Some(if i == NOISE_BINS {
                    NOISE_BINS as f64 * NOISE_BIN
                } else {
                    (i as f64 + 0.5) * NOISE_BIN
                });
            }
        }
        None
    }

    /// The share of values at `x` or more (`x` on a bin boundary).
    fn share_from(&self, x: f64) -> Option<f64> {
        let n = self.n();
        (n > 0).then(|| self.0[Self::bin(x)..].iter().sum::<u64>() as f64 / n as f64)
    }
}

/// The divergence from the genome of a read's primary record if it is placed with confidence:
/// its edits over its alignment columns, both without gaps of [`LONG_GAP`] bases or more.
fn divergence(h: &DnaHit) -> Option<f64> {
    if h.supplementary || h.mapq < CONFIDENT_MAPQ || h.qe - h.qs < CONFIDENT_BASES {
        return None;
    }
    let (mut cols, mut long) = (0u64, 0u64);
    for &c in &h.ops {
        let n = (c >> 4) as u64;
        cols += n;
        // (BAM operation codes: 0 is a match or mismatch, 1 and 2 an insertion and a deletion)
        if c & 15 != 0 && n >= LONG_GAP {
            long += n;
        }
    }
    let edits = (h.edits as u64).saturating_sub(long);
    (cols > long).then(|| edits as f64 / (cols - long) as f64)
}

/// The substitutions of a record and its insertions and deletions of under [`LONG_GAP`] bases,
/// each counted once.
fn differences(h: &DnaHit) -> (u64, u64) {
    let (mut gap_bases, mut gaps) = (0u64, 0u64);
    for &c in &h.ops {
        let (n, op) = ((c >> 4) as u64, c & 15);
        // (BAM operation codes: 1 and 2 are an insertion and a deletion)
        if op == 1 || op == 2 {
            gap_bases += n;
            gaps += (n < LONG_GAP) as u64;
        }
    }
    ((h.edits as u64).saturating_sub(gap_bases), gaps)
}

/// Noise statistics of reads, gathered while they are mapped (see [`NoiseSummary`]).
#[derive(Clone, Debug, Default)]
pub struct DnaNoise {
    reads: u64,
    qual: Hist,
    div: Hist,
    /// Substitutions and short gaps of the reads placed with confidence.
    substitutions: u64,
    gaps: u64,
}

impl DnaNoise {
    /// Count one read: its base qualities (Phred+33; none for FASTA), the error rate they claim
    /// (see [`DnaScratch::quality_error`]) and its records, the primary first.
    pub fn add_read(&mut self, qual: Option<&[u8]>, quality_error: Option<f64>, hits: &[DnaHit]) {
        self.reads += 1;
        // (qualities that are the same at every base, as made for reads converted from FASTA,
        // claim nothing; real ones differ within a few bases, so the check stops early)
        if let (Some(q), Some(e)) = (qual, quality_error)
            && q.iter().any(|&c| c != q[0])
        {
            self.qual.add(e);
        }
        if let Some(d) = hits.first().and_then(divergence) {
            self.div.add(d);
            let (x, g) = differences(&hits[0]);
            self.substitutions += x;
            self.gaps += g;
        }
    }

    /// Add the statistics of other reads.
    pub fn merge(&mut self, o: &DnaNoise) {
        self.reads += o.reads;
        self.qual.merge(&o.qual);
        self.div.merge(&o.div);
        self.substitutions += o.substitutions;
        self.gaps += o.gaps;
    }

    fn clear(&mut self) {
        self.reads = 0;
        self.qual.0.fill(0);
        self.div.0.fill(0);
        (self.substitutions, self.gaps) = (0, 0);
    }

    /// Reads placed with confidence so far.
    fn confident(&self) -> u64 {
        self.div.n()
    }

    /// The statistics, and a verdict if at least `min_reads` reads were placed with confidence
    /// (or, failing that, had qualities).
    pub fn summary(&self, min_reads: u64) -> NoiseSummary {
        let mut s = NoiseSummary {
            reads: self.reads,
            reads_with_qualities: self.qual.n(),
            quality_error_median: self.qual.median(),
            quality_error_over_5pct: self.qual.share_from(QUALITY_SHARE_FROM),
            confident_reads: self.div.n(),
            divergence_median: self.div.median(),
            divergence_from_3pct: self.div.share_from(NOISY_DIVERGENCE),
            substitution_share: (self.substitutions + self.gaps > 0)
                .then(|| self.substitutions as f64 / (self.substitutions + self.gaps) as f64),
            verdict: NoiseVerdict::Unknown,
        };
        s.verdict = s.decide(min_reads);
        s
    }
}

/// What the noise statistics say of a run's reads.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
#[non_exhaustive]
pub enum NoiseVerdict {
    /// Too few reads to tell.
    #[default]
    Unknown,
    /// As accurate as the supported chemistries (PacBio HiFi; ONT R10.4.1 or later).
    Recent,
    /// Noisier: an older chemistry (ONT R9, PacBio CLR) or a run of poor reads.
    Noisy,
}

/// How noisy the reads of a run look. Shares are fractions; error rates are per base.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize)]
#[non_exhaustive]
pub struct NoiseSummary {
    /// Reads counted.
    pub reads: u64,
    /// Reads whose base qualities vary along the read (constant qualities say nothing).
    pub reads_with_qualities: u64,
    /// The median over those reads of the error rate their qualities claim (the mean of
    /// 10^(-Q/10) over a read's bases).
    pub quality_error_median: Option<f64>,
    /// The share of those reads claiming more than 5%.
    pub quality_error_over_5pct: Option<f64>,
    /// Reads whose primary record has a mapping quality of 30 or more over 1,000 read bases or
    /// more.
    pub confident_reads: u64,
    /// The median over those reads of their divergence from the genome (edits over alignment
    /// columns, without gaps of 50 bases or more).
    pub divergence_median: Option<f64>,
    /// The share of those reads at 3% or more.
    pub divergence_from_3pct: Option<f64>,
    /// Of the differences of those reads from the genome (each insertion or deletion of under
    /// 50 bases counted once), the share that are substitutions. Sequencing errors are mostly
    /// insertions and deletions; the differences of a sample from the reference are mostly
    /// substitutions.
    pub substitution_share: Option<f64>,
    /// What the statistics say.
    pub verdict: NoiseVerdict,
}

impl NoiseSummary {
    /// The verdict, from at least `min_reads` reads. The divergence of reads placed with
    /// confidence is the direct evidence; qualities, where they vary, must agree with it (or,
    /// with too few reads placed with confidence, decide alone at a higher bar). Without
    /// qualities, the kind of the differences must agree: mostly insertions and deletions, as
    /// sequencing errors are, and not mostly substitutions, as a divergent sample shows.
    fn decide(&self, min_reads: u64) -> NoiseVerdict {
        let q = self
            .quality_error_median
            .filter(|_| self.reads_with_qualities >= min_reads.max(1));
        match self.divergence_median {
            Some(d) if self.confident_reads >= min_reads.max(1) => {
                let agrees = match q {
                    Some(q) => q >= NOISY_QUALITY_AGREES,
                    None => self.substitution_share.is_none_or(|s| s < NOISE_SUBSTITUTIONS),
                };
                if d >= NOISY_DIVERGENCE && agrees {
                    NoiseVerdict::Noisy
                } else {
                    NoiseVerdict::Recent
                }
            }
            _ if q.is_some_and(|q| q >= NOISY_QUALITY_ALONE) => NoiseVerdict::Noisy,
            _ => NoiseVerdict::Unknown,
        }
    }

    /// Whether the reads are clearly within the supported range, far from the bar for noisy
    /// ones: then a setting for noisy reads only costs time.
    pub fn clearly_recent(&self) -> bool {
        self.verdict == NoiseVerdict::Recent
            && self.divergence_median.is_some_and(|d| d < NOISY_DIVERGENCE / 2.0)
            && self
                .quality_error_median
                .is_none_or(|q| q < NOISY_QUALITY_AGREES / 2.0)
    }

    /// The evidence in words, for a log line: "median divergence 0.7% over 15837 confidently
    /// placed reads, 6.7% of them at 3% or more; base qualities claim a median error of 0.3%,
    /// 7.6% of reads over 5%".
    pub fn evidence(&self) -> String {
        let pct = |x: Option<f64>| x.map_or("-".to_string(), |x| format!("{:.1}%", 100.0 * x));
        let mut t = match self.divergence_median {
            Some(_) => format!(
                "median divergence {} over {} confidently placed reads, {} of them at 3% or more",
                pct(self.divergence_median),
                self.confident_reads,
                pct(self.divergence_from_3pct)
            ),
            None => "no confidently placed read".to_string(),
        };
        if self.reads_with_qualities > 0 {
            t += &format!(
                "; base qualities claim a median error of {}, {} of reads over 5%",
                pct(self.quality_error_median),
                pct(self.quality_error_over_5pct)
            );
        } else if let Some(s) = self.substitution_share {
            t += &format!(
                "; no base qualities; {:.0}% of the differences are substitutions",
                100.0 * s
            );
        }
        t
    }

    /// The warning for noisy reads; `early` while the run goes on.
    fn warning(&self, early: bool) -> String {
        format!(
            "map-dna is made for PacBio HiFi and ONT R10.4.1 or later (about 98% identity or \
             better), and these reads look noisier ({}): {}. For ONT R9 or PacBio CLR reads, use \
             another mapper (such as minimap2 -x map-ont or -x map-pb); for ONT reads of about 95% \
             identity, --preset ont-noisy is a setting to try. If the sample itself differs this \
             much from the reference, ignore this warning (the differences of such a sample are \
             mostly substitutions, those of noisy reads mostly insertions and deletions).",
            if early {
                format!("first {} reads; the run goes on", self.reads)
            } else {
                format!("all {} reads", self.reads)
            },
            self.evidence()
        )
    }
}

// How far the sample is from the reference, told from the first reads of a run.
//
// The mapping quality doubts a place where the read diverges by more than its own errors
// explain: among reads of a sample like the reference, that marks a wrong copy of a repeat. A
// sample of another strain or population diverges that much everywhere, and the same rule
// would doubt most of its reads. So a run measures the sample first. Reads whose place is
// beyond doubt on other grounds (see `splice::dna::sample_excess`) show how much divergence the
// sample has beyond read errors; nine in ten of them lie under the value taken. A sample of the
// reference's own kind has almost no such divergence, and for it the value is 0, so that
// nothing changes. Reads noisier than they claim (noisy reads without qualities) show such
// divergence too, but theirs is mostly insertions and deletions where a sample's is mostly
// substitutions: for them the value is 0 as well. The value must not depend on which thread maps which read, so it is fixed
// from the first reads in file order before any record is written, and holds for all reads.

/// The first reads of a file measure the sample's divergence: until this many are placed
/// beyond doubt, or this many reads or read bases are in, whichever comes first. (The reads are
/// kept in memory until then, hence the bound in bases.)
const SAMPLE_SURE_READS: u64 = 1000;
const SAMPLE_MOST_READS: u64 = 20_000;
const SAMPLE_MOST_BASES: u64 = 200_000_000;
/// With fewer reads placed beyond doubt than this, nothing is measured (the value is 0).
const SAMPLE_MIN_SURE: u64 = 100;
/// The share of those reads whose excess divergence lies under the value taken.
const SAMPLE_QUANTILE: f64 = 0.9;
/// A sample counts as divergent from this value on; under it the value is 0. Samples of the
/// reference's own kind measure far less.
const SAMPLE_DIVERGENT: f64 = 0.01;
/// Reads mapped at a time while the sample is measured, and their bases at most.
#[cfg(feature = "fasta")]
const SAMPLE_ROUND_READS: usize = 512;
#[cfg(feature = "fasta")]
const SAMPLE_ROUND_BASES: usize = 32_000_000;

/// The divergence of the sample from the reference that a run's mapping qualities allow for,
/// and where it comes from. Rates are per base.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize)]
#[non_exhaustive]
pub struct SampleDivergence {
    /// The value in use (see [`DnaOptions::divergence`]).
    pub value: f64,
    /// Whether the run measured it on its first reads (false: it was given).
    pub measured: bool,
    /// The first reads of the file that it was measured on.
    pub reads: u64,
    /// Those of them placed beyond doubt: no rival place, a clear lead in seeds, every
    /// supported place tried, and 1,000 bases or more aligned.
    pub sure_reads: u64,
    /// The divergence beyond read errors that nine in ten of those reads lie under. It is the
    /// value in use if it reaches 1%, there are 100 such reads, and their differences are
    /// mostly substitutions; otherwise the value is 0.
    pub excess: Option<f64>,
    /// Of the differences of those reads from the genome (each short insertion or deletion
    /// counted once), the share that are substitutions: under 55%, the differences are taken
    /// for read noise that the reads do not own up to, not for the sample's.
    pub substitution_share: Option<f64>,
}

/// The measurement of [`SampleDivergence`] over reads in file order.
#[derive(Default)]
struct SampleMeter {
    reads: u64,
    bases: u64,
    excess: Hist,
    /// Substitutions and short gaps of the reads placed beyond doubt.
    substitutions: u64,
    gaps: u64,
}

impl SampleMeter {
    /// Count one read (its records, the primary first); true once enough reads are in.
    fn add(&mut self, len: usize, hits: &[DnaHit]) -> bool {
        self.reads += 1;
        self.bases += len as u64;
        if let Some(x) = hits.first().and_then(splice::dna::sample_excess) {
            self.excess.add(x as f64);
            let (x, g) = differences(&hits[0]);
            self.substitutions += x;
            self.gaps += g;
        }
        self.done()
    }

    fn done(&self) -> bool {
        self.excess.n() >= SAMPLE_SURE_READS
            || self.reads >= SAMPLE_MOST_READS
            || self.bases >= SAMPLE_MOST_BASES
    }

    fn result(&self) -> SampleDivergence {
        let sure = self.excess.n();
        let excess = self.excess.quantile(SAMPLE_QUANTILE);
        let all = self.substitutions + self.gaps;
        let substitution_share = (all > 0).then_some(self.substitutions as f64 / all as f64);
        // (differences that are mostly insertions and deletions are read noise beyond what
        // the reads claim, as of noisy reads without qualities: not the sample's)
        let sample = substitution_share.is_none_or(|s| s >= NOISE_SUBSTITUTIONS);
        SampleDivergence {
            value: excess
                .filter(|&x| sample && sure >= SAMPLE_MIN_SURE && x >= SAMPLE_DIVERGENT)
                .unwrap_or(0.0),
            measured: true,
            reads: self.reads,
            sure_reads: sure,
            excess,
            substitution_share,
        }
    }
}

/// A read kept in memory while the sample is measured, with its records once mapped.
#[cfg(feature = "fasta")]
#[derive(Default)]
struct Held {
    id: Vec<u8>,
    seq: Vec<u8>,
    qual: Option<Vec<u8>>,
    /// The read's tags to copy (BAM form).
    tags: Vec<u8>,
    hits: Vec<DnaHit>,
    quality_error: Option<f64>,
}

/// Run `work` on `threads` threads, each with one of `states` (as many as threads), over
/// `items` in chunks.
#[cfg(feature = "fasta")]
fn spread<T: Send, S: Send>(
    items: &mut [T],
    states: &mut [S],
    work: impl Fn(&mut S, &mut [T]) -> Result<()> + Sync,
) -> Result<()> {
    let chunks = Mutex::new(items.chunks_mut(1));
    std::thread::scope(|sc| {
        let workers: Vec<_> = states
            .iter_mut()
            .map(|state| {
                let (chunks, work) = (&chunks, &work);
                sc.spawn(move || -> Result<()> {
                    loop {
                        let next = chunks.lock().unwrap().next();
                        let Some(chunk) = next else { return Ok(()) };
                        work(state, chunk)?;
                    }
                })
            })
            .collect();
        let mut res = Ok(());
        for w in workers {
            let r = w.join().expect("a mapping thread");
            if res.is_ok() {
                res = r;
            }
        }
        res
    })
}

#[cfg(feature = "fasta")]
type Out = Arc<Mutex<Box<dyn std::io::Write + Send>>>;

#[cfg(feature = "fasta")]
struct Processor {
    mapper: Arc<DnaMapper>,
    scratch: DnaScratch,
    paf: Option<(Out, Vec<u8>)>,
    sam: Option<(Out, Vec<u8>)>,
    bam: Option<(Out, Vec<u8>, Vec<u8>)>,
    bam_level: u8,
    unmapped: bool,
    qualities: bool,
    total: Arc<Mutex<DnaCounts>>,
    progress: Option<Arc<AtomicU64>>,
    local: DnaCounts,
    /// Noise statistics of this thread's reads not yet added to the total; until the early
    /// verdict is given, they are added after every batch.
    noise: DnaNoise,
    noise_total: Arc<Mutex<DnaNoise>>,
    early_done: Arc<AtomicBool>,
    batch_reads: u64,
    ops: Vec<u32>,
    sa: Vec<u8>,
    rec: Arc<Records>,
    /// The read's tags to copy (BAM form), and a record's optional tags.
    tags: Vec<u8>,
    aux: Vec<u8>,
    /// The sample's divergence as the run measured it (none: the mapper's setting holds).
    divergence: Option<f32>,
}

/// [`DnaRecordOptions`] as the writers use them.
#[cfg(feature = "fasta")]
#[derive(Default)]
struct Records {
    opts: DnaRecordOptions,
    rg_id: Option<Vec<u8>>,
    /// Anything asked beyond the default fields, other than the read group and copied tags.
    extra: bool,
    /// Anything to add to a PAF line.
    paf_extra: bool,
}

#[cfg(feature = "fasta")]
impl Clone for Processor {
    fn clone(&self) -> Self {
        Processor {
            mapper: self.mapper.clone(),
            scratch: self.new_scratch(),
            paf: self.paf.clone(),
            sam: self.sam.clone(),
            bam: self.bam.clone(),
            bam_level: self.bam_level,
            unmapped: self.unmapped,
            qualities: self.qualities,
            total: self.total.clone(),
            progress: self.progress.clone(),
            local: DnaCounts::default(),
            noise: DnaNoise::default(),
            noise_total: self.noise_total.clone(),
            early_done: self.early_done.clone(),
            batch_reads: 0,
            ops: Vec::new(),
            sa: Vec::new(),
            rec: self.rec.clone(),
            tags: Vec::new(),
            aux: Vec::new(),
            divergence: self.divergence,
        }
    }
}

#[cfg(feature = "fasta")]
impl<Rf: paraseq::Record> paraseq::prelude::ParallelProcessor<Rf> for Processor {
    fn process_record(&mut self, record: Rf) -> paraseq::Result<()> {
        let seq = record.seq();
        if self.rec.opts.copy_tags != CopyTags::None {
            self.tags.clear();
            comment_tags(record.id(), &self.rec.opts, &mut self.tags);
        }
        self.read(record.id(), &seq, record.qual())
    }

    fn on_batch_complete(&mut self) -> paraseq::Result<()> {
        self.batch_done()
    }

    fn on_thread_complete(&mut self) -> paraseq::Result<()> {
        self.thread_done();
        Ok(())
    }
}

/// Append the SAM tags in the comment of a FASTA/FASTQ header (`id`, after the name) that
/// `opts` copies, in BAM form. `samtools fastq -T` separates them with tabs; a comment without
/// tabs is split at spaces. Other words of the comment are left out.
#[cfg(feature = "fasta")]
fn comment_tags(id: &[u8], opts: &DnaRecordOptions, out: &mut Vec<u8>) {
    let Some(sp) = id.iter().position(|c| c.is_ascii_whitespace()) else {
        return;
    };
    let c = &id[sp + 1..];
    let sep = if c.contains(&b'\t') { b'\t' } else { b' ' };
    for f in c.split(|&b| b == sep) {
        let f = f.trim_ascii();
        if f.len() >= 5 && opts.keeps(f) {
            splice::dna_tags::parse_text_tag(f, out);
        }
    }
}

#[cfg(feature = "fasta")]
impl Processor {
    /// Working memory for this processor's reads.
    fn new_scratch(&self) -> DnaScratch {
        let mut s = DnaScratch::default();
        s.set_divergence(self.divergence);
        s
    }

    /// Map one read and write its records; `self.tags` holds its tags to copy.
    fn read(&mut self, id: &[u8], seq: &[u8], qual_in: Option<&[u8]>) -> paraseq::Result<()> {
        let hits = self.mapper.map_with_qualities(seq, qual_in, &mut self.scratch);
        let quality_error = self.scratch.quality_error();
        self.emit(id, seq, qual_in, quality_error, &hits)
    }

    /// Count one read mapped to `hits` and write its records; `self.tags` holds its tags to
    /// copy, `quality_error` is the error rate its qualities claim.
    fn emit(
        &mut self,
        id: &[u8],
        seq: &[u8],
        qual_in: Option<&[u8]>,
        quality_error: Option<f64>,
        hits: &[DnaHit],
    ) -> paraseq::Result<()> {
        self.noise.add_read(qual_in, quality_error, hits);
        self.batch_reads += 1;
        self.local.reads += 1;
        self.local.bases += seq.len() as u64;
        match hits.first() {
            None => self.local.unmapped += 1,
            Some(h) => {
                self.local.mapped += 1;
                self.local.split += (hits.len() > 1) as u64;
                self.local.alignments += hits.len() as u64;
                self.local.aligned_bases += (h.qe - h.qs) as u64;
            }
        }
        if hits.is_empty() && (!self.unmapped || (self.sam.is_none() && self.bam.is_none())) {
            return Ok(());
        }
        let id = String::from_utf8_lossy(id);
        let name = id.split_whitespace().next().unwrap_or("");
        let ix = self.mapper.index().raw();
        let qual = qual_in.filter(|_| self.qualities);
        let rec = &*self.rec;
        let x = splice::dna_tags::RecordExtras {
            md: rec.opts.md,
            cs: rec.opts.cs,
            hard_clip: rec.opts.hard_clip,
            rg: rec.rg_id.as_deref(),
            tags: &self.tags,
        };
        if hits.is_empty() {
            if let Some((_, buf)) = &mut self.sam {
                output::sam_unmapped(buf, name, seq, qual);
                if x.any() {
                    buf.pop();
                    splice::dna_tags::unmapped_sam_tags(&x, buf);
                    buf.push(b'\n');
                }
            }
            if let Some((_, raw, _)) = &mut self.bam {
                self.aux.clear();
                splice::dna_tags::unmapped_bam_tags(&x, &mut self.aux);
                splice::bam::unmapped_with_tags(name, seq, qual, &self.aux, raw);
            }
            return Ok(());
        }
        if let Some((_, buf)) = &mut self.paf {
            for h in hits {
                splice::dna::paf_line(ix, name, seq.len() as u32, h, buf);
                if rec.paf_extra {
                    buf.pop();
                    splice::dna_tags::paf_tags(ix, seq, h, &x, buf);
                    buf.push(b'\n');
                }
            }
        }
        if let Some((_, buf)) = &mut self.sam {
            splice::dna::sam_lines_with(ix, name, seq, qual, hits, &x, buf);
        }
        if let Some((_, raw, _)) = &mut self.bam {
            for (i, h) in hits.iter().enumerate() {
                self.sa.clear();
                if hits.len() > 1 {
                    splice::dna::sa_text(ix, seq.len() as u32, hits, i, &mut self.sa);
                }
                self.aux.clear();
                if rec.extra || x.rg.is_some() || !x.tags.is_empty() {
                    splice::dna_tags::bam_tags(ix, seq, h, &x, &mut self.aux);
                }
                splice::bam::record_dna(
                    ix,
                    name,
                    seq,
                    qual,
                    h,
                    &self.sa,
                    x.hard(h),
                    &self.aux,
                    &mut self.ops,
                    raw,
                );
            }
        }
        Ok(())
    }

    fn batch_done(&mut self) -> paraseq::Result<()> {
        for (out, buf) in [&mut self.paf, &mut self.sam].into_iter().flatten() {
            if !buf.is_empty() {
                out.lock().unwrap().write_all(buf)?;
                buf.clear();
            }
        }
        if let Some((out, raw, z)) = &mut self.bam
            && !raw.is_empty()
        {
            z.clear();
            output::bgzf(raw, self.bam_level, z);
            raw.clear();
            out.lock().unwrap().write_all(z)?;
        }
        if let Some(p) = &self.progress {
            p.fetch_add(self.batch_reads, Ordering::Relaxed);
        }
        self.batch_reads = 0;
        // (early in the run, the statistics are pooled after every batch, so that a run of
        // noisy reads is called out while the user can still stop it)
        if !self.early_done.load(Ordering::Relaxed) {
            let mut t = self.noise_total.lock().unwrap();
            t.merge(&self.noise);
            self.noise.clear();
            if !self.early_done.load(Ordering::Relaxed)
                && (t.confident() >= NOISE_EARLY_READS || t.reads >= 20 * NOISE_EARLY_READS)
            {
                self.early_done.store(true, Ordering::Relaxed);
                let s = t.summary(NOISE_EARLY_READS);
                drop(t);
                log::debug!("read noise, first {} reads: {}", s.reads, s.evidence());
                if s.verdict == NoiseVerdict::Noisy {
                    log::warn!("{}", s.warning(true));
                }
            }
        }
        Ok(())
    }

    fn thread_done(&mut self) {
        self.total.lock().unwrap().add(&self.local);
        self.local = DnaCounts::default();
        self.noise_total.lock().unwrap().merge(&self.noise);
        self.noise.clear();
    }
}

/// Map a FASTA/FASTQ file (optionally compressed; `None` reads stdin) on `threads` threads and
/// write the alignments to `out`, as [`crate::genome::map_file`] does for spliced reads: reads
/// are written as they finish, a read's records are adjacent, and BAM records are compressed
/// by the thread that mapped them.
#[cfg(feature = "fasta")]
pub fn map_file(
    mapper: &Arc<DnaMapper>,
    reads: Option<&Path>,
    out: FileOutputs,
    threads: usize,
    batch_size: usize,
    progress: Option<Arc<AtomicU64>>,
) -> Result<DnaCounts> {
    map_file_with(
        mapper,
        reads,
        out,
        &DnaRecordOptions::default(),
        threads,
        batch_size,
        progress,
    )
}

/// [`map_file`] with the optional parts of records in `records`. The reads may also be BAM
/// (unaligned, or aligned: then only primary records are read, and reverse-strand ones are
/// turned back to the read as sequenced); its read group header lines go to the SAM and BAM
/// headers.
#[cfg(feature = "fasta")]
pub fn map_file_with(
    mapper: &Arc<DnaMapper>,
    reads: Option<&Path>,
    out: FileOutputs,
    records: &DnaRecordOptions,
    threads: usize,
    batch_size: usize,
    progress: Option<Arc<AtomicU64>>,
) -> Result<DnaCounts> {
    use paraseq::prelude::*;
    let threads = threads.max(1);
    let (mut bam_in, input_other) = match crate::bam_input::sniff(reads)? {
        crate::bam_input::Sniffed::Bam(src) => (
            Some(crate::bam_input::BamInput::open(src, inflaters(threads))?),
            None,
        ),
        crate::bam_input::Sniffed::Other(o) => (None, o),
    };
    // Read group lines: the input's, then the one asked for (in place of an input line of the
    // same ID).
    let mut rg_lines: Vec<Vec<u8>> = bam_in
        .as_ref()
        .map(|b| crate::bam_input::read_group_lines(&b.text))
        .unwrap_or_default();
    let mut rg_id = None;
    if let Some(l) = &records.read_group {
        let (line, id) = parse_read_group(l)?;
        let field = format!("\tID:{id}\t");
        rg_lines.retain(|l| {
            let mut l = l.clone();
            l.pop();
            l.push(b'\t');
            !l.windows(field.len()).any(|w| w == field.as_bytes())
        });
        rg_lines.push(line.into_bytes());
        rg_id = Some(id.into_bytes());
    }
    let rec = Arc::new(Records {
        extra: records.md || records.cs.is_some() || records.hard_clip,
        paf_extra: records.md || records.cs.is_some() || records.copy_tags != CopyTags::None,
        opts: records.clone(),
        rg_id,
    });
    let share = |w: Option<Box<dyn std::io::Write + Send>>| -> Option<Out> {
        w.map(|w| {
            let w: Box<dyn std::io::Write + Send> = Box::new(std::io::BufWriter::with_capacity(1 << 20, w));
            Arc::new(Mutex::new(w))
        })
    };
    let (paf, sam, bam) = (share(out.paf), share(out.sam), share(out.bam));
    let mut text = Vec::new();
    output::sam_header(&mut text, mapper.index(), &out.command_line);
    if !rg_lines.is_empty() {
        // (read groups go before the program line, as samtools orders them)
        let at = text.windows(4).position(|w| w == b"@PG\t").unwrap_or(text.len());
        let tail = text.split_off(at);
        rg_lines.iter().for_each(|l| text.extend_from_slice(l));
        text.extend_from_slice(&tail);
    }
    // The programs that made a BAM input stay in the header, and this one follows the last.
    if let Some(b) = &bam_in {
        chain_programs(&mut text, &crate::bam_input::program_lines(&b.text));
    }
    if let Some(o) = &sam {
        o.lock().unwrap().write_all(&text)?;
    }
    if let Some(o) = &bam {
        let (mut h, mut z) = (Vec::new(), Vec::new());
        splice::bam::header_from_text(mapper.index().raw(), &text, &mut h);
        output::bgzf(&h, out.bam_level, &mut z);
        o.lock().unwrap().write_all(&z)?;
    }
    let total = Arc::new(Mutex::new(DnaCounts::default()));
    let noise_total = Arc::new(Mutex::new(DnaNoise::default()));
    let mut proc = Processor {
        mapper: mapper.clone(),
        scratch: DnaScratch::default(),
        paf: paf.clone().map(|o| (o, Vec::new())),
        sam: sam.clone().map(|o| (o, Vec::new())),
        bam: bam.clone().map(|o| (o, Vec::new(), Vec::new())),
        bam_level: out.bam_level,
        unmapped: out.unmapped,
        qualities: out.qualities,
        total: total.clone(),
        progress,
        local: DnaCounts::default(),
        noise: DnaNoise::default(),
        noise_total: noise_total.clone(),
        early_done: Arc::new(AtomicBool::new(false)),
        batch_reads: 0,
        ops: Vec::new(),
        sa: Vec::new(),
        rec,
        tags: Vec::new(),
        aux: Vec::new(),
        divergence: None,
    };
    // The sample's divergence: the setting, or measured on the first reads, which are mapped
    // and kept until the value is known and then written with it like all the others.
    let given = mapper.options().divergence;
    let mut meter = given.is_none().then(SampleMeter::default);
    let clipped = AtomicBool::new(false);
    match (bam_in.take(), input_other) {
        (Some(mut b), _) => {
            if let Some(m) = &mut meter {
                let mut batch = crate::bam_input::Batch::default();
                let (mut seq, mut qual) = (Vec::new(), Vec::new());
                let copy = proc.rec.opts.copy_tags != CopyTags::None;
                let rec = proc.rec.clone();
                measure(&mut proc, m, threads, |round: &mut Vec<Held>| {
                    if !b.next_batch(batch_size.max(1), &mut batch)? {
                        return Ok(false);
                    }
                    for r in batch.records() {
                        let Some(d) = bam_read(r, &mut seq, &mut qual, &clipped)? else {
                            continue;
                        };
                        let mut tags = Vec::new();
                        if copy {
                            for e in splice::dna_tags::aux_entries(d.aux) {
                                if rec.opts.keeps(e) {
                                    tags.extend_from_slice(e);
                                }
                            }
                        }
                        round.push(Held {
                            id: d.name.to_vec(),
                            seq: seq.clone(),
                            qual: d.has_qual.then(|| qual.clone()),
                            tags,
                            ..Default::default()
                        });
                    }
                    Ok(true)
                })?;
            }
            map_bam(b, &proc, threads, batch_size.max(1), &clipped)?
        }
        (None, src) => {
            let mut reader = match src {
                Some(src) => crate::open_fastx_from(src, Some(batch_size.max(1)))?,
                None => crate::open_fastx(reads, Some(batch_size.max(1)))?,
            };
            if let Some(m) = &mut meter {
                let mut set = reader.new_record_set();
                let rec = proc.rec.clone();
                measure(&mut proc, m, threads, |round: &mut Vec<Held>| {
                    if !set.fill(&mut reader)? {
                        return Ok(false);
                    }
                    for r in set.iter() {
                        let r = r?;
                        let mut tags = Vec::new();
                        if rec.opts.copy_tags != CopyTags::None {
                            comment_tags(r.id(), &rec.opts, &mut tags);
                        }
                        round.push(Held {
                            id: r.id().to_vec(),
                            seq: r.seq().into_owned(),
                            qual: r.qual().map(|q| q.to_vec()),
                            tags,
                            ..Default::default()
                        });
                    }
                    Ok(true)
                })?;
            }
            reader.process_parallel(&mut proc, threads)?;
        }
    }
    if let Some(o) = &bam {
        o.lock().unwrap().write_all(&output::BGZF_EOF)?;
    }
    for o in [&paf, &sam, &bam].into_iter().flatten() {
        o.lock().unwrap().flush()?;
    }
    let mut t = *total.lock().unwrap();
    t.divergence = match (&meter, given) {
        (Some(m), _) => m.result(),
        (None, d) => SampleDivergence {
            value: d.unwrap_or(0.0) as f64,
            ..Default::default()
        },
    };
    t.noise = noise_total.lock().unwrap().summary(NOISE_MIN_READS);
    if t.noise.verdict == NoiseVerdict::Noisy {
        log::warn!("{}", t.noise.warning(false));
    }
    Ok(t)
}

/// Measure the sample's divergence on the first reads (`more` appends the next reads of the
/// input to its argument; false at the end of the input): they are mapped a round at a time
/// and counted by `meter` in file order until it has enough; then the value is set in `proc`,
/// from which the threads of the rest of the run are made, and the reads kept are written
/// with their mapping qualities for that value.
#[cfg(feature = "fasta")]
fn measure(
    proc: &mut Processor,
    meter: &mut SampleMeter,
    threads: usize,
    mut more: impl FnMut(&mut Vec<Held>) -> Result<bool>,
) -> Result<()> {
    let mapper = proc.mapper.clone();
    let mut scratch: Vec<DnaScratch> = (0..threads)
        .map(|_| {
            let mut s = DnaScratch::default();
            s.set_pending(true);
            s
        })
        .collect();
    let mut held: Vec<Held> = Vec::new();
    let mut end = false;
    while !end && !meter.done() {
        let from = held.len();
        let mut bases = 0;
        while held.len() - from < SAMPLE_ROUND_READS && bases < SAMPLE_ROUND_BASES {
            let before = held.len();
            if !more(&mut held)? {
                end = true;
                break;
            }
            bases += held[before..].iter().map(|r| r.seq.len()).sum::<usize>();
        }
        spread(&mut held[from..], &mut scratch, |sc, reads| {
            for r in reads {
                r.hits = mapper.map_with_qualities(&r.seq, r.qual.as_deref(), sc);
                r.quality_error = sc.quality_error();
            }
            Ok(())
        })?;
        // (in file order, and only until enough are in: the reads of a round past that
        // point are mapped already, and do not count)
        for r in &held[from..] {
            if meter.add(r.seq.len(), &r.hits) {
                break;
            }
        }
    }
    drop(scratch);
    let d = meter.result();
    log::debug!(
        "sample divergence {:.4} (first {} reads, {} placed beyond doubt)",
        d.value,
        d.reads,
        d.sure_reads
    );
    proc.divergence = Some(d.value as f32);
    proc.scratch = proc.new_scratch();
    let mut writers: Vec<Processor> = (0..threads).map(|_| proc.clone()).collect();
    let value = d.value as f32;
    spread(&mut held, &mut writers, |p, reads| {
        for r in reads.iter_mut() {
            mapper.inner.requalify(&mut r.hits, r.seq.len() as u32, value);
            std::mem::swap(&mut p.tags, &mut r.tags);
            p.emit(&r.id, &r.seq, r.qual.as_deref(), r.quality_error, &r.hits)?;
        }
        p.batch_done()?;
        Ok(())
    })?;
    for p in &mut writers {
        p.thread_done();
    }
    Ok(())
}

/// A record of BAM input as a read to map: none for a record that is not the read's primary
/// one. A record with hard clips holds only part of its read, which is mapped as it is, with a
/// warning at the first.
#[cfg(feature = "fasta")]
fn bam_read<'a>(
    r: &'a [u8],
    seq: &mut Vec<u8>,
    qual: &mut Vec<u8>,
    clipped: &AtomicBool,
) -> Result<Option<crate::bam_input::Record<'a>>> {
    let Some(d) = crate::bam_input::decode(r, seq, qual) else {
        anyhow::bail!("a BAM record that is not valid");
    };
    if d.flag & 0x900 != 0 {
        return Ok(None);
    }
    if d.clipped && !clipped.swap(true, Ordering::Relaxed) {
        log::warn!(
            "the input has records with hard clips (the first: {}): only the bases they hold are mapped",
            String::from_utf8_lossy(d.name)
        );
    }
    Ok(Some(d))
}

/// Threads that inflate BAM input for `threads` mapping threads: inflating a read takes about a
/// tenth of the time mapping it does, and a quarter as many threads keep ahead with room to
/// spare (they wait when the mapping threads fall behind).
#[cfg(feature = "fasta")]
fn inflaters(threads: usize) -> usize {
    threads.div_ceil(4).clamp(1, 8)
}

/// Map the reads of a BAM file on `threads` threads, each with a copy of `proc`: one more thread
/// reads the file and hands out batches of records.
#[cfg(feature = "fasta")]
fn map_bam(
    mut input: crate::bam_input::BamInput,
    proc: &Processor,
    threads: usize,
    batch_size: usize,
    clipped: &AtomicBool,
) -> Result<()> {
    use crate::bam_input::Batch;
    let (to_workers, batches) = std::sync::mpsc::sync_channel::<Batch>(2 * threads);
    // (the workers alone hold the receiving end, so that once they all stop, the reader does)
    let batches = Arc::new(Mutex::new(batches));
    std::thread::scope(|s| -> Result<()> {
        let reader = s.spawn(move || -> Result<()> {
            loop {
                let mut b = Batch::default();
                if !input.next_batch(batch_size, &mut b)? {
                    return Ok(());
                }
                if to_workers.send(b).is_err() {
                    // (the workers stopped on an error, which they report)
                    return Ok(());
                }
            }
        });
        let workers: Vec<_> = (0..threads)
            .map(|_| {
                let mut p = proc.clone();
                let batches = batches.clone();
                s.spawn(move || -> Result<()> {
                    let (mut seq, mut qual) = (Vec::new(), Vec::new());
                    loop {
                        let next = batches.lock().unwrap().recv();
                        let Ok(b) = next else { break };
                        for r in b.records() {
                            let Some(d) = bam_read(r, &mut seq, &mut qual, clipped)? else {
                                continue;
                            };
                            p.tags.clear();
                            if p.rec.opts.copy_tags != CopyTags::None {
                                for e in splice::dna_tags::aux_entries(d.aux) {
                                    if p.rec.opts.keeps(e) {
                                        p.tags.extend_from_slice(e);
                                    }
                                }
                            }
                            p.read(d.name, &seq, d.has_qual.then_some(&qual[..]))?;
                        }
                        p.batch_done()?;
                    }
                    p.thread_done();
                    Ok(())
                })
            })
            .collect();
        drop(batches);
        let mut res = Ok(());
        for w in workers {
            let r = w.join().expect("a mapping thread");
            if res.is_ok() {
                res = r;
            }
        }
        let r = reader.join().expect("the reading thread");
        res.and(r)
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn this_program_follows_the_programs_of_the_input() {
        let ours = "@PG\tID:spearfish\tPN:spearfish\tVN:1\tCL:x\n";
        let head = format!("@HD\tVN:1.6\n@RG\tID:g\n{ours}");
        // no program in the input: the header stays as it is
        let mut text = head.clone().into_bytes();
        chain_programs(&mut text, &[]);
        assert_eq!(text, head.as_bytes());
        // a chain of two: ours names the second, and both come before it
        let earlier = [b"@PG\tID:a\tPN:a\n".to_vec(), b"@PG\tID:b\tPN:b\tPP:a\n".to_vec()];
        let mut text = head.clone().into_bytes();
        chain_programs(&mut text, &earlier);
        assert_eq!(
            String::from_utf8(text).unwrap(),
            "@HD\tVN:1.6\n@RG\tID:g\n@PG\tID:a\tPN:a\n@PG\tID:b\tPN:b\tPP:a\n\
             @PG\tID:spearfish\tPN:spearfish\tPP:b\tVN:1\tCL:x\n"
        );
        // reads mapped by this program before: another ID
        let earlier = [b"@PG\tID:spearfish\tPN:spearfish\n".to_vec()];
        let mut text = ours.as_bytes().to_vec();
        chain_programs(&mut text, &earlier);
        assert!(
            String::from_utf8(text)
                .unwrap()
                .ends_with("@PG\tID:spearfish.1\tPN:spearfish\tPP:spearfish\tVN:1\tCL:x\n")
        );
    }

    /// A primary record over `m` matched columns with `x` mismatches and the given gaps
    /// (insertions positive, deletions negative).
    fn hit(m: u32, x: u32, gaps: &[i32], mapq: u8) -> DnaHit {
        let mut ops = vec![m << 4];
        let mut edits = x;
        let mut qlen = m;
        for &g in gaps {
            let n = g.unsigned_abs();
            ops.push(n << 4 | if g > 0 { 1 } else { 2 });
            ops.push(10 << 4);
            edits += n;
            qlen += 10 + if g > 0 { n } else { 0 };
        }
        DnaHit {
            qs: 0,
            qe: qlen,
            ops,
            edits,
            mapq,
            ..Default::default()
        }
    }

    #[test]
    fn divergence_leaves_out_long_gaps_and_doubtful_records() {
        // 1,000 columns, 10 mismatches, a 2-base deletion: 12 edits in 1,012 columns (+10 matched
        // after the gap).
        let d = divergence(&hit(1000, 10, &[-2], 60)).unwrap();
        assert!((d - 12.0 / 1012.0).abs() < 1e-12, "{d}");
        // A 300-base insertion is variation: the same divergence as without it.
        let d2 = divergence(&hit(1000, 10, &[-2, 300], 60)).unwrap();
        assert!((d2 - 12.0 / 1022.0).abs() < 1e-12, "{d2}");
        // A 49-base insertion counts.
        let d3 = divergence(&hit(1000, 0, &[49], 60)).unwrap();
        assert!((d3 - 49.0 / 1059.0).abs() < 1e-12, "{d3}");
        assert!(divergence(&hit(1000, 10, &[], 29)).is_none());
        assert!(divergence(&hit(999, 10, &[], 60)).is_none());
        let mut s = hit(5000, 10, &[], 60);
        s.supplementary = true;
        assert!(divergence(&s).is_none());
    }

    #[test]
    fn histogram_median_and_shares() {
        let mut h = Hist::default();
        assert_eq!(h.median(), None);
        assert_eq!(h.share_from(0.03), None);
        for x in [0.001, 0.002, 0.0101, 0.03, 0.5] {
            h.add(x);
        }
        // (the middle of the bin of 1.01%)
        assert!((h.median().unwrap() - 0.01025).abs() < 1e-12);
        assert_eq!(h.share_from(0.03), Some(0.4));
        let mut g = Hist::default();
        g.add(0.4);
        g.add(0.4);
        h.merge(&g);
        assert_eq!(h.median(), Some(0.03 + NOISE_BIN / 2.0));
        g.add(0.4);
        assert_eq!(g.median(), Some(0.3));
    }

    fn summary(confident: u64, div: f64, quals: u64, q: f64) -> NoiseSummary {
        NoiseSummary {
            reads: confident.max(quals),
            reads_with_qualities: quals,
            quality_error_median: (quals > 0).then_some(q),
            confident_reads: confident,
            divergence_median: (confident > 0).then_some(div),
            ..Default::default()
        }
    }

    #[test]
    fn the_verdict() {
        use NoiseVerdict::*;
        let v = |c, d, n, q| summary(c, d, n, q).decide(NOISE_MIN_READS);
        // Recent reads, with or without qualities.
        assert_eq!(v(5000, 0.007, 5000, 0.003), Recent);
        assert_eq!(v(5000, 0.017, 5000, 0.017), Recent);
        assert_eq!(v(5000, 0.029, 0, 0.0), Recent);
        // Noisy reads: the divergence, and qualities that agree or are missing.
        assert_eq!(v(5000, 0.047, 5000, 0.036), Noisy);
        assert_eq!(v(5000, 0.03, 5000, 0.025), Noisy);
        assert_eq!(v(5000, 0.05, 5000, 0.02), Recent);
        assert_eq!(v(5000, 0.1, 0, 0.0), Noisy);
        // Clean qualities on reads far from the genome: a distant sample, not noisy reads.
        assert_eq!(v(5000, 0.05, 5000, 0.002), Recent);
        // A measured divergence overrules pessimistic qualities.
        assert_eq!(v(5000, 0.01, 5000, 0.08), Recent);
        // Too few reads placed with confidence: qualities alone, at the higher bar.
        assert_eq!(v(50, 0.1, 5000, 0.09), Noisy);
        assert_eq!(v(50, 0.1, 5000, 0.04), Unknown);
        assert_eq!(v(50, 0.1, 0, 0.0), Unknown);
        assert_eq!(v(0, 0.0, 50, 0.2), Unknown);
        assert_eq!(v(0, 0.0, 0, 0.0), Unknown);
        assert_eq!(summary(999, 0.1, 0, 0.0).decide(NOISE_EARLY_READS), Unknown);
        assert_eq!(summary(1000, 0.1, 0, 0.0).decide(NOISE_EARLY_READS), Noisy);
    }

    #[test]
    fn clearly_recent_reads() {
        let s = |c, d, n, q| {
            let mut s = summary(c, d, n, q);
            s.verdict = s.decide(NOISE_MIN_READS);
            s.clearly_recent()
        };
        assert!(s(5000, 0.007, 5000, 0.003));
        assert!(s(5000, 0.003, 0, 0.0));
        assert!(!s(5000, 0.016, 5000, 0.017));
        assert!(!s(5000, 0.007, 5000, 0.013));
        assert!(!s(5000, 0.05, 5000, 0.04));
        assert!(!s(50, 0.007, 5000, 0.003));
    }

    /// Reads as a recent run has them, a twelfth of them noisy, then a run of noisy reads.
    #[test]
    fn a_noisy_minority_does_not_make_a_noisy_run() {
        let mut noise = DnaNoise::default();
        let good = hit(10_000, 70, &[-3, 2], 60);
        let bad = hit(10_000, 600, &[-3, 2], 60);
        let (ok_q, bad_q): (&[u8], &[u8]) = (b"55?5+5", b"+++,++");
        for i in 0..1200 {
            let (h, q, e) = if i % 12 == 0 {
                (&bad, bad_q, 0.08)
            } else {
                (&good, ok_q, 0.004)
            };
            noise.add_read(Some(q), Some(e), std::slice::from_ref(h));
        }
        // (unmapped reads and reads without qualities count only as reads)
        noise.add_read(None, None, &[]);
        let s = noise.summary(NOISE_MIN_READS);
        assert_eq!(
            (s.reads, s.reads_with_qualities, s.confident_reads),
            (1201, 1200, 1200)
        );
        assert_eq!(s.verdict, NoiseVerdict::Recent);
        assert!((s.divergence_from_3pct.unwrap() - 0.1 / 1.2).abs() < 1e-9);
        assert!((s.quality_error_over_5pct.unwrap() - 0.1 / 1.2).abs() < 1e-9);
        assert!(
            s.evidence()
                .contains("1200 confidently placed reads, 8.3% of them at 3% or more")
        );

        let mut more = DnaNoise::default();
        for _ in 0..1300 {
            more.add_read(Some(bad_q), Some(0.08), std::slice::from_ref(&bad));
        }
        noise.merge(&more);
        let s = noise.summary(NOISE_MIN_READS);
        assert_eq!(s.verdict, NoiseVerdict::Noisy);
        assert!(s.warning(false).contains("all 2501 reads"));
        assert!(s.warning(true).contains("first 2501 reads; the run goes on"));
    }

    /// Qualities that are the same at every base claim nothing.
    #[test]
    fn constant_qualities_are_ignored() {
        let mut noise = DnaNoise::default();
        // (200 substitutions and 400 short gaps: the differences of noisy reads)
        let gaps: Vec<i32> = (0..400).map(|i| if i % 2 == 0 { 1 } else { -1 }).collect();
        let bad = hit(10_000, 200, &gaps, 60);
        for _ in 0..200 {
            noise.add_read(Some(b"IIIIII"), Some(1e-4), std::slice::from_ref(&bad));
        }
        let s = noise.summary(NOISE_MIN_READS);
        assert_eq!((s.reads_with_qualities, s.quality_error_median), (0, None));
        assert_eq!(s.verdict, NoiseVerdict::Noisy);
        assert!(
            s.evidence()
                .contains("no base qualities; 33% of the differences are substitutions")
        );
    }

    /// Without qualities, differences that are mostly substitutions are the sample's: the reads
    /// are not called noisy, and the same differences measure the sample's divergence.
    #[test]
    fn a_divergent_sample_without_qualities_is_not_noisy_reads() {
        let mut noise = DnaNoise::default();
        let gaps: Vec<i32> = (0..60).map(|i| if i % 2 == 0 { 1 } else { -1 }).collect();
        let far = hit(10_000, 300, &gaps, 60);
        for _ in 0..200 {
            noise.add_read(None, None, std::slice::from_ref(&far));
        }
        let s = noise.summary(NOISE_MIN_READS);
        assert!(s.divergence_median.unwrap() >= NOISY_DIVERGENCE);
        assert!((s.substitution_share.unwrap() - 300.0 / 360.0).abs() < 1e-9);
        assert_eq!(s.verdict, NoiseVerdict::Recent);
    }

    /// The sample's divergence: nine in ten of the reads placed beyond doubt lie under it; it is
    /// 0 for a sample of the reference's kind, for too few reads, and for differences that are
    /// mostly insertions and deletions.
    #[test]
    fn the_sample_divergence_is_measured_on_sure_reads() {
        // (as `hit`, with the mismatches as an operation of their own, as mapped reads have)
        let sure = |x: u32, gaps: &[i32]| {
            let mut h = hit(10_000, x, gaps, 60);
            h.ops[0] = (10_000 - x) << 4;
            h.ops.insert(1, x << 4 | 8);
            (h.votes, h.error) = (20, 0.001);
            h
        };
        let measure = |hits: &[DnaHit], n: usize| {
            let mut m = SampleMeter::default();
            for i in 0..n {
                m.add(10_000, std::slice::from_ref(&hits[i % hits.len()]));
            }
            m.result()
        };
        // nine reads in ten at 3%, one at 6%
        let mut reads: Vec<DnaHit> = (0..9).map(|_| sure(300, &[])).collect();
        reads.push(sure(600, &[]));
        let d = measure(&reads, 500);
        assert!(d.measured && d.sure_reads == 500);
        assert!((d.value - 0.028).abs() < 0.001, "{d:?}");
        // a sample of the reference's kind
        assert_eq!(measure(&[sure(20, &[])], 500).value, 0.0);
        // too few reads
        assert_eq!(measure(&reads, 50).value, 0.0);
        // reads noisier than they claim: mostly gaps
        let gaps: Vec<i32> = (0..400).map(|i| if i % 2 == 0 { 1 } else { -1 }).collect();
        let d = measure(&[sure(200, &gaps)], 500);
        assert!(d.excess.unwrap() > 0.03 && d.value == 0.0, "{d:?}");
        // a read with a rival, or under a thousand bases, is not counted
        let mut rival = sure(300, &[]);
        rival.rival = 5000;
        assert_eq!(measure(&[rival], 500).sure_reads, 0);
        // enough reads end the measurement
        let mut m = SampleMeter::default();
        let h = sure(300, &[]);
        assert!(
            (0..SAMPLE_SURE_READS)
                .all(|i| m.add(10_000, std::slice::from_ref(&h)) == (i + 1 == SAMPLE_SURE_READS))
        );
    }
}
