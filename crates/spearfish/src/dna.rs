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
use std::sync::atomic::{AtomicU64, Ordering};
#[cfg(feature = "fasta")]
use std::sync::{Arc, Mutex};

use anyhow::Result;
use serde::Serialize;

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
#[derive(Clone, Debug, PartialEq, Eq, Serialize)]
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
}

/// Read counts of a file mapped by [`map_file`].
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize)]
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
    batch_reads: u64,
    ops: Vec<u32>,
    sa: Vec<u8>,
}

#[cfg(feature = "fasta")]
impl Clone for Processor {
    fn clone(&self) -> Self {
        Processor {
            mapper: self.mapper.clone(),
            scratch: DnaScratch::default(),
            paf: self.paf.clone(),
            sam: self.sam.clone(),
            bam: self.bam.clone(),
            bam_level: self.bam_level,
            unmapped: self.unmapped,
            qualities: self.qualities,
            total: self.total.clone(),
            progress: self.progress.clone(),
            local: DnaCounts::default(),
            batch_reads: 0,
            ops: Vec::new(),
            sa: Vec::new(),
        }
    }
}

#[cfg(feature = "fasta")]
impl<Rf: paraseq::Record> paraseq::prelude::ParallelProcessor<Rf> for Processor {
    fn process_record(&mut self, record: Rf) -> paraseq::Result<()> {
        let seq = record.seq();
        let hits = self
            .mapper
            .map_with_qualities(&seq, record.qual(), &mut self.scratch);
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
        let id = String::from_utf8_lossy(record.id());
        let name = id.split_whitespace().next().unwrap_or("");
        let ix = self.mapper.index().raw();
        let qual = record.qual().filter(|_| self.qualities);
        if hits.is_empty() {
            if let Some((_, buf)) = &mut self.sam {
                output::sam_unmapped(buf, name, &seq, qual);
            }
            if let Some((_, raw, _)) = &mut self.bam {
                output::bam_unmapped(raw, name, &seq, qual);
            }
            return Ok(());
        }
        if let Some((_, buf)) = &mut self.paf {
            for h in &hits {
                splice::dna::paf_line(ix, name, seq.len() as u32, h, buf);
            }
        }
        if let Some((_, buf)) = &mut self.sam {
            splice::dna::sam_lines(ix, name, &seq, qual, &hits, buf);
        }
        if let Some((_, raw, _)) = &mut self.bam {
            for (i, h) in hits.iter().enumerate() {
                self.sa.clear();
                if hits.len() > 1 {
                    splice::dna::sa_text(ix, seq.len() as u32, &hits, i, &mut self.sa);
                }
                splice::bam::record_dna(ix, name, &seq, qual, h, &self.sa, &mut self.ops, raw);
            }
        }
        Ok(())
    }

    fn on_batch_complete(&mut self) -> paraseq::Result<()> {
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
        Ok(())
    }

    fn on_thread_complete(&mut self) -> paraseq::Result<()> {
        self.total.lock().unwrap().add(&self.local);
        self.local = DnaCounts::default();
        Ok(())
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
    use paraseq::prelude::*;
    let share = |w: Option<Box<dyn std::io::Write + Send>>| -> Option<Out> {
        w.map(|w| {
            let w: Box<dyn std::io::Write + Send> = Box::new(std::io::BufWriter::with_capacity(1 << 20, w));
            Arc::new(Mutex::new(w))
        })
    };
    let (paf, sam, bam) = (share(out.paf), share(out.sam), share(out.bam));
    if let Some(o) = &sam {
        let mut h = Vec::new();
        output::sam_header(&mut h, mapper.index(), &out.command_line);
        o.lock().unwrap().write_all(&h)?;
    }
    if let Some(o) = &bam {
        let (mut h, mut z) = (Vec::new(), Vec::new());
        output::bam_header(&mut h, mapper.index(), &out.command_line);
        output::bgzf(&h, out.bam_level, &mut z);
        o.lock().unwrap().write_all(&z)?;
    }
    let total = Arc::new(Mutex::new(DnaCounts::default()));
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
        batch_reads: 0,
        ops: Vec::new(),
        sa: Vec::new(),
    };
    let reader = crate::open_fastx(reads, Some(batch_size.max(1)))?;
    reader.process_parallel(&mut proc, threads.max(1))?;
    if let Some(o) = &bam {
        o.lock().unwrap().write_all(&output::BGZF_EOF)?;
    }
    for o in [&paf, &sam, &bam].into_iter().flatten() {
        o.lock().unwrap().flush()?;
    }
    let t = *total.lock().unwrap();
    Ok(t)
}
