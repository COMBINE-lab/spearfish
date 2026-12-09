//! Mapping of genomic DNA reads to a genome: `DnaMapper`, `DnaRead`, `DnaAlignment` (as
//! `spearfish map-dna`).

use std::path::PathBuf;
use std::sync::Arc;

use pyo3::exceptions::{PyIOError, PyTypeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyBytes, PyDict};
use rayon::prelude::*;

use spearfish::dna::{
    CopyTags, CsForm, DnaHit, DnaMapper, DnaOptions, DnaPreset, DnaRecordOptions, DnaScratch,
};
use spearfish::genome::FileOutputs;

use crate::genome::PyGenomeIndex;
use crate::{SIGNAL_CHECK_READS, io_err, pool, seq_bytes, value_err};

fn preset(name: &str) -> PyResult<DnaPreset> {
    match name {
        "hifi" => Ok(DnaPreset::Hifi),
        "ont" => Ok(DnaPreset::Ont),
        "ont-noisy" => Ok(DnaPreset::OntNoisy),
        _ => Err(PyValueError::new_err(format!(
            "unknown preset {name:?}: the presets are hifi, ont and ont-noisy"
        ))),
    }
}

fn cs_form(form: &str) -> PyResult<CsForm> {
    match form {
        "short" => Ok(CsForm::Short),
        "long" => Ok(CsForm::Long),
        _ => Err(PyValueError::new_err(format!(
            "the cs tag is \"short\" or \"long\", not {form:?}"
        ))),
    }
}

/// One record of a read's alignment to the genome: the primary, or a supplementary record for
/// another part of the read. Coordinates are 0-based and half-open.
#[pyclass(name = "DnaAlignment", module = "spearfish", frozen)]
pub struct PyDnaAlignment {
    /// Name of the reference sequence.
    #[pyo3(get)]
    sequence: String,
    /// Index of the reference sequence.
    #[pyo3(get)]
    sequence_id: u32,
    /// Start of the alignment on the sequence.
    #[pyo3(get)]
    start: u32,
    /// End of the alignment on the sequence (exclusive).
    #[pyo3(get)]
    end: u32,
    /// Start of the aligned part of the read as sequenced.
    #[pyo3(get)]
    query_start: u32,
    /// End of the aligned part of the read (exclusive).
    #[pyo3(get)]
    query_end: u32,
    /// ``"+"`` if the read maps as sequenced, ``"-"`` as its reverse complement.
    #[pyo3(get)]
    strand: &'static str,
    /// Mapping quality, 0 to 60.
    #[pyo3(get)]
    mapq: u8,
    /// Score: aligned read bases less a cost per mismatch and gap.
    #[pyo3(get)]
    score: i32,
    /// Mismatches, inserted and deleted bases (the ``NM`` tag).
    #[pyo3(get)]
    edits: u32,
    /// Whether this is a supplementary record (SAM flag 2048) rather than the primary.
    #[pyo3(get)]
    is_supplementary: bool,
    /// The CIGAR without clips, in the orientation of the reference (``M``, ``I``, ``D``; the
    /// ``cg`` tag of PAF).
    #[pyo3(get)]
    cigar: String,
    /// What the mapping quality is made from: seeds that voted for the place (``nv``), the best
    /// score of another place tried (``rv``, 0: none), seeds cast in this orientation
    /// (``nc``), votes of the strongest place not tried (``nu``), other places tried within a
    /// twentieth of the score (``nr``), votes of the strongest other place (``sb``), voting
    /// seeds that occur once (``u1``) and the fewest occurrences of a voting seed (``mo``).
    #[pyo3(get)]
    votes: u32,
    #[pyo3(get)]
    rival: i32,
    #[pyo3(get)]
    cast: u32,
    #[pyo3(get)]
    untried: u32,
    #[pyo3(get)]
    close: u32,
    #[pyo3(get)]
    second: u32,
    #[pyo3(get)]
    unique: u32,
    #[pyo3(get)]
    min_occ: u32,
    /// The share of the read's bases expected to be wrong (``er``): what its qualities say, or
    /// the preset's typical error when they say nothing.
    #[pyo3(get)]
    error: f32,
    hit: DnaHit,
    read: Arc<Vec<u8>>,
    mapper: Arc<DnaMapper>,
}

#[pymethods]
impl PyDnaAlignment {
    /// Whether this is the read's primary record.
    #[getter]
    fn is_primary(&self) -> bool {
        !self.is_supplementary
    }

    /// The CIGAR operations without clips, matches (``"="``) told from mismatches (``"X"``):
    /// a list of ``(length, letter)``.
    #[getter]
    fn operations(&self) -> Vec<(u32, char)> {
        self.hit
            .ops
            .iter()
            .map(|&c| {
                (
                    c >> 4,
                    ['=', 'I', 'D', '?', '?', '?', '?', '?', 'X'][(c & 15).min(8) as usize],
                )
            })
            .collect()
    }

    /// The value of the ``MD`` tag: matched bases counted, the reference base of each mismatch
    /// and ``^`` with the deleted reference bases.
    fn md(&self) -> String {
        let mut out = Vec::new();
        self.mapper.md(&self.hit, &mut out);
        String::from_utf8(out).expect("MD is ASCII")
    }

    /// The value of the ``cs`` tag, as minimap2 writes it.
    ///
    /// :param form: ``"short"`` (runs of matches as their length) or ``"long"`` (as their
    ///     bases).
    #[pyo3(signature = (form="short"))]
    fn cs(&self, form: &str) -> PyResult<String> {
        let mut out = Vec::new();
        self.mapper.cs(&self.read, &self.hit, cs_form(form)?, &mut out);
        Ok(String::from_utf8(out).expect("cs is ASCII"))
    }

    fn __repr__(&self) -> String {
        format!(
            "DnaAlignment({}:{}-{} {}, query={}-{}, mapq={}, score={}{})",
            self.sequence,
            self.start,
            self.end,
            self.strand,
            self.query_start,
            self.query_end,
            self.mapq,
            self.score,
            if self.is_supplementary {
                ", supplementary"
            } else {
                ""
            }
        )
    }
}

/// The records of one read, the primary first; none when the read does not map.
#[pyclass(name = "DnaRead", module = "spearfish", frozen)]
pub struct PyDnaRead {
    /// The read's name, if one was given.
    #[pyo3(get)]
    name: Option<String>,
    /// Read length in bases.
    #[pyo3(get)]
    length: u32,
    /// The :class:`DnaAlignment` objects: the primary, then the supplementary ones.
    #[pyo3(get)]
    alignments: Vec<Py<PyDnaAlignment>>,
    hits: Vec<DnaHit>,
    read: Arc<Vec<u8>>,
    qual: Option<Vec<u8>>,
    mapper: Arc<DnaMapper>,
}

#[pymethods]
impl PyDnaRead {
    /// Whether the read has a record.
    #[getter]
    fn is_mapped(&self) -> bool {
        !self.alignments.is_empty()
    }

    /// The primary record, or ``None``.
    #[getter]
    fn best(&self, py: Python<'_>) -> Option<Py<PyDnaAlignment>> {
        self.alignments.first().map(|a| a.clone_ref(py))
    }

    /// The read's PAF lines, as ``spearfish map-dna`` writes them (empty if unmapped).
    fn to_paf<'py>(&self, py: Python<'py>) -> Bound<'py, PyBytes> {
        let mut out = Vec::new();
        self.mapper.paf_lines(
            self.name.as_deref().unwrap_or("*"),
            self.length,
            &self.hits,
            &mut out,
        );
        PyBytes::new(py, &out)
    }

    /// The read's SAM records, as ``spearfish map-dna`` writes them (empty if unmapped).
    ///
    /// :param md: Write the ``MD`` tag.
    /// :param cs: Write the ``cs`` tag, ``"short"`` or ``"long"``.
    /// :param hard_clip: Hard-clip supplementary records.
    #[pyo3(signature = (*, md=false, cs=None, hard_clip=false))]
    fn to_sam<'py>(
        &self,
        py: Python<'py>,
        md: bool,
        cs: Option<&str>,
        hard_clip: bool,
    ) -> PyResult<Bound<'py, PyBytes>> {
        let mut rec = DnaRecordOptions::default();
        rec.md = md;
        rec.cs = cs.map(cs_form).transpose()?;
        rec.hard_clip = hard_clip;
        let mut out = Vec::new();
        self.mapper.sam_lines(
            self.name.as_deref().unwrap_or("*"),
            &self.read,
            self.qual.as_deref(),
            &self.hits,
            &rec,
            &mut out,
        );
        Ok(PyBytes::new(py, &out))
    }

    fn __len__(&self) -> usize {
        self.alignments.len()
    }

    fn __repr__(&self) -> String {
        format!(
            "DnaRead(name={:?}, length={}, alignments={})",
            self.name.as_deref().unwrap_or(""),
            self.length,
            self.alignments.len()
        )
    }
}

/// The CIGAR of operations without clips, matches and mismatches as one `M` run.
fn cigar(ops: &[u32]) -> String {
    let mut out = String::new();
    let mut run = 0;
    for (i, &c) in ops.iter().enumerate() {
        let (l, op) = (c >> 4, c & 15);
        // (BAM operation codes: 0 a match, 8 a mismatch, 1 an insertion, 2 a deletion)
        if op == 0 || op == 8 {
            run += l;
            if ops.get(i + 1).is_some_and(|n| matches!(n & 15, 0 | 8)) {
                continue;
            }
            out += &format!("{run}M");
            run = 0;
        } else {
            out += &format!("{l}{}", if op == 1 { 'I' } else { 'D' });
        }
    }
    out
}

fn to_py(
    py: Python<'_>,
    mapper: &Arc<DnaMapper>,
    name: Option<String>,
    read: Vec<u8>,
    qual: Option<Vec<u8>>,
    hits: Vec<DnaHit>,
) -> PyResult<PyDnaRead> {
    let read = Arc::new(read);
    let index = mapper.index();
    let alignments = hits
        .iter()
        .map(|h| {
            let cigar = cigar(&h.ops);
            Py::new(
                py,
                PyDnaAlignment {
                    sequence: index.seq_name(h.rid).to_string(),
                    sequence_id: h.rid,
                    start: h.ts,
                    end: h.te,
                    query_start: h.qs,
                    query_end: h.qe,
                    strand: if h.reverse { "-" } else { "+" },
                    mapq: h.mapq,
                    score: h.score,
                    edits: h.edits,
                    is_supplementary: h.supplementary,
                    cigar,
                    votes: h.votes,
                    rival: h.rival,
                    cast: h.cast,
                    untried: h.untried,
                    close: h.close,
                    second: h.second,
                    unique: h.unique,
                    min_occ: h.min_occ,
                    error: h.error,
                    hit: h.clone(),
                    read: read.clone(),
                    mapper: mapper.clone(),
                },
            )
        })
        .collect::<PyResult<_>>()?;
    Ok(PyDnaRead {
        name,
        length: read.len() as u32,
        alignments,
        hits,
        read,
        qual,
        mapper: mapper.clone(),
    })
}

/// The bases and qualities of a read from Python objects, checked against each other.
fn read_and_qual(
    seq: &Bound<'_, PyAny>,
    qual: Option<&Bound<'_, PyAny>>,
) -> PyResult<(Vec<u8>, Option<Vec<u8>>)> {
    let s = seq_bytes(seq)?.as_bytes().to_vec();
    let q = match qual {
        Some(q) if !q.is_none() => {
            let q = seq_bytes(q)?.as_bytes().to_vec();
            if q.len() != s.len() {
                return Err(PyValueError::new_err(format!(
                    "{} qualities for {} bases",
                    q.len(),
                    s.len()
                )));
            }
            Some(q)
        }
        _ => None,
    };
    Ok((s, q))
}

/// Maps long genomic DNA reads (PacBio HiFi, ONT R10.4.1 or later) to a :class:`GenomeIndex`,
/// as ``spearfish map-dna`` does: base-level alignments, supplementary records for the parts
/// of a read that map elsewhere, and a mapping quality.
///
/// ``DnaMapper(index, "ont")``. A mapper is immutable and thread-safe: :meth:`map` releases the
/// GIL, and :meth:`map_batch` and :meth:`map_file` map on the mapper's own pool of ``threads``
/// threads. The index must be built without homopolymer compression (the default).
#[pyclass(name = "DnaMapper", module = "spearfish", frozen)]
pub struct PyDnaMapper {
    inner: Arc<DnaMapper>,
    index: Py<PyGenomeIndex>,
    pool: Arc<rayon::ThreadPool>,
    threads: usize,
    preset: DnaPreset,
}

#[pymethods]
impl PyDnaMapper {
    /// :param index: The :class:`GenomeIndex` to map against.
    /// :param preset: ``"hifi"`` (PacBio HiFi, the default), ``"ont"`` (ONT R10.4.1 or later)
    ///     or ``"ont-noisy"`` (ONT reads of about 95% identity).
    /// :param threads: Threads for :meth:`map_batch` and :meth:`map_file` (0: every
    ///     available CPU).
    /// :param settings: Settings changed from the preset, by name (:data:`DNA_SETTINGS` lists
    ///     them; :attr:`options` shows their values), such as ``max_gap`` (the longest
    ///     insertion or deletion one record holds).
    /// :raises TypeError: For an unknown setting.
    /// :raises ValueError: For an unknown preset, an invalid value, or an index built with
    ///     homopolymer compression.
    #[new]
    #[pyo3(signature = (index, preset="hifi", *, threads=0, **settings))]
    fn new(
        index: &Bound<'_, PyGenomeIndex>,
        preset: &str,
        threads: usize,
        settings: Option<&Bound<'_, PyDict>>,
    ) -> PyResult<Self> {
        let preset = self::preset(preset)?;
        let mut opts = serde_json::to_value(DnaOptions::preset(preset)).map_err(value_err)?;
        let fields = opts.as_object_mut().expect("options are a map");
        for (k, v) in settings.into_iter().flat_map(|d| d.iter()) {
            let key: String = k.extract()?;
            if v.is_none() {
                continue;
            }
            if !fields.contains_key(&key) {
                return Err(PyTypeError::new_err(format!(
                    "unknown setting {key:?}; the settings are {}",
                    fields.keys().cloned().collect::<Vec<_>>().join(", ")
                )));
            }
            let value: serde_json::Value = pythonize::depythonize(&v).map_err(value_err)?;
            fields.insert(key, value);
        }
        let opts: DnaOptions = serde_json::from_value(opts)
            .map_err(|e| PyValueError::new_err(format!("invalid setting: {e}")))?;
        let n = crate::threads(threads);
        let inner = DnaMapper::new(index.get().inner.clone(), &opts).map_err(value_err)?;
        Ok(PyDnaMapper {
            inner: Arc::new(inner),
            index: index.clone().unbind(),
            pool: Arc::new(pool(n)?),
            threads: n,
            preset,
        })
    }

    /// Map one read.
    ///
    /// :param seq: The read's bases (``str`` or ``bytes``).
    /// :param name: A name to carry on the result (and in its PAF and SAM lines).
    /// :param qualities: Its base qualities, Phred+33 as in FASTQ (``str`` or ``bytes``): reads
    ///     they show to be noisy are aligned with more room for errors.
    /// :returns: A :class:`DnaRead`.
    #[pyo3(signature = (seq, name=None, qualities=None))]
    fn map(
        &self,
        py: Python<'_>,
        seq: &Bound<'_, PyAny>,
        name: Option<String>,
        qualities: Option<&Bound<'_, PyAny>>,
    ) -> PyResult<PyDnaRead> {
        let (s, q) = read_and_qual(seq, qualities)?;
        let mapper = &self.inner;
        let hits = py.detach(|| mapper.map_with_qualities(&s, q.as_deref(), &mut DnaScratch::default()));
        to_py(py, mapper, name, s, q, hits)
    }

    /// Map a batch of reads in parallel, results in input order.
    ///
    /// :param seqs: The reads' bases (an iterable of ``str`` or ``bytes``).
    /// :param names: Their names, as many as there are reads (optional).
    /// :param qualities: Their base qualities, as many as there are reads (optional).
    /// :returns: A list of :class:`DnaRead`.
    #[pyo3(signature = (seqs, names=None, qualities=None))]
    fn map_batch(
        &self,
        py: Python<'_>,
        seqs: &Bound<'_, PyAny>,
        names: Option<&Bound<'_, PyAny>>,
        qualities: Option<&Bound<'_, PyAny>>,
    ) -> PyResult<Vec<PyDnaRead>> {
        let seqs: Vec<Bound<'_, PyAny>> = seqs.try_iter()?.collect::<PyResult<_>>()?;
        let quals: Vec<Option<Bound<'_, PyAny>>> = match qualities {
            Some(q) if !q.is_none() => q.try_iter()?.map(|x| x.map(Some)).collect::<PyResult<_>>()?,
            _ => vec![None; seqs.len()],
        };
        let mut names: Vec<Option<String>> = match names {
            Some(n) if !n.is_none() => n
                .try_iter()?
                .map(|x| x?.extract::<String>().map(Some))
                .collect::<PyResult<_>>()?,
            _ => vec![None; seqs.len()],
        };
        if names.len() != seqs.len() || quals.len() != seqs.len() {
            return Err(PyValueError::new_err(format!(
                "{} names and {} qualities for {} reads",
                names.len(),
                quals.len(),
                seqs.len()
            )));
        }
        let mut reads: Vec<(Vec<u8>, Option<Vec<u8>>)> = seqs
            .iter()
            .zip(&quals)
            .map(|(s, q)| read_and_qual(s, q.as_ref()))
            .collect::<PyResult<_>>()?;
        let (mapper, pool) = (&self.inner, &self.pool);
        let mut out = Vec::with_capacity(reads.len());
        let mut done = 0;
        // In parts, so Ctrl-C (and other signals) can interrupt a large batch.
        while done < reads.len() {
            let part = &reads[done..(done + SIGNAL_CHECK_READS).min(reads.len())];
            let hits: Vec<Vec<DnaHit>> = py.detach(|| {
                pool.install(|| {
                    part.par_iter()
                        .map_init(DnaScratch::default, |sc, (s, q)| {
                            mapper.map_with_qualities(s, q.as_deref(), sc)
                        })
                        .collect()
                })
            });
            py.check_signals()?;
            let n = hits.len();
            for (i, h) in hits.into_iter().enumerate() {
                let (s, q) = std::mem::take(&mut reads[done + i]);
                out.push(to_py(py, mapper, names[done + i].take(), s, q, h)?);
            }
            done += n;
        }
        Ok(out)
    }

    /// Map a file of reads straight to alignment files, read, mapped and written in Rust, as
    /// ``spearfish map-dna`` does. Reads are written as they finish, not in input order.
    ///
    /// :param reads: The reads: FASTA/FASTQ (optionally gzip/bzip2/zstd-compressed) or BAM
    ///     (unaligned, or aligned: then its primary records).
    /// :param paf: PAF file to write.
    /// :param sam: SAM file to write.
    /// :param bam: BAM file to write (unsorted).
    /// :param bam_level: BAM compression level, 0 to 9.
    /// :param unmapped: Write a record for each read that does not map (SAM and BAM).
    /// :param qualities: Write base qualities when the reads have them (SAM and BAM).
    /// :param md: Write the ``MD`` tag.
    /// :param cs: Write the ``cs`` tag, ``"short"`` or ``"long"``.
    /// :param hard_clip: Hard-clip supplementary records (as minimap2 does without ``-Y``).
    /// :param read_group: A read group header line (``"@RG\tID:x\tSM:y"``); its ID goes to
    ///     every SAM and BAM record.
    /// :param copy_tags: Copy the input reads' tags to every record: ``True`` for all but those
    ///     of an alignment, or a list of tag names (as ``map-dna -y``).
    /// :returns: A ``dict`` of counts (``reads``, ``mapped``, ``unmapped``, ``split``,
    ///     ``alignments``, ``bases``, ``aligned_bases``), ``noise``, how noisy the reads
    ///     look, and ``divergence``, how far the sample is from the reference (measured on
    ///     the first reads unless the ``divergence`` setting gives it).
    /// :raises ValueError: If no output is named, or for an invalid option.
    #[pyo3(signature = (reads, *, paf=None, sam=None, bam=None, bam_level=1, unmapped=true, qualities=true,
                        md=false, cs=None, hard_clip=false, read_group=None, copy_tags=None))]
    #[allow(clippy::too_many_arguments)]
    fn map_file<'py>(
        &self,
        py: Python<'py>,
        reads: PathBuf,
        paf: Option<PathBuf>,
        sam: Option<PathBuf>,
        bam: Option<PathBuf>,
        bam_level: u8,
        unmapped: bool,
        qualities: bool,
        md: bool,
        cs: Option<&str>,
        hard_clip: bool,
        read_group: Option<String>,
        copy_tags: Option<&Bound<'py, PyAny>>,
    ) -> PyResult<Bound<'py, PyAny>> {
        if paf.is_none() && sam.is_none() && bam.is_none() {
            return Err(PyValueError::new_err("name at least one of paf, sam and bam"));
        }
        if bam_level > 9 {
            return Err(PyValueError::new_err("bam_level is 0 to 9"));
        }
        let mut rec = DnaRecordOptions::default();
        rec.md = md;
        rec.cs = cs.map(cs_form).transpose()?;
        rec.hard_clip = hard_clip;
        if let Some(l) = &read_group {
            spearfish::dna::parse_read_group(l).map_err(value_err)?;
        }
        rec.read_group = read_group;
        rec.copy_tags = match copy_tags {
            None => CopyTags::None,
            Some(c) if c.is_none() => CopyTags::None,
            Some(c) if c.extract::<bool>().is_ok() => {
                if c.extract::<bool>()? {
                    CopyTags::All
                } else {
                    CopyTags::None
                }
            }
            Some(c) => CopyTags::Only(
                c.try_iter()?
                    .map(|t| {
                        let t: String = t?.extract()?;
                        match t.as_bytes() {
                            &[a, b] if a.is_ascii_alphabetic() && b.is_ascii_alphanumeric() => Ok([a, b]),
                            _ => Err(PyValueError::new_err(format!("{t:?} is not a tag name"))),
                        }
                    })
                    .collect::<PyResult<_>>()?,
            ),
        };
        let create = |p: &Option<PathBuf>| -> PyResult<Option<Box<dyn std::io::Write + Send>>> {
            match p {
                Some(p) => {
                    let f = std::fs::File::create(p)
                        .map_err(|e| PyIOError::new_err(format!("creating {}: {e}", p.display())))?;
                    Ok(Some(Box::new(f)))
                }
                None => Ok(None),
            }
        };
        let outputs = FileOutputs {
            paf: create(&paf)?,
            sam: create(&sam)?,
            bam: create(&bam)?,
            bam_level,
            unmapped,
            qualities,
            command_line: String::new(),
        };
        let (mapper, threads) = (&self.inner, self.threads);
        let counts = py
            .detach(|| spearfish::dna::map_file_with(mapper, Some(&reads), outputs, &rec, threads, 32, None))
            .map_err(|e| io_err(&format!("mapping {}", reads.display()), e))?;
        pythonize::pythonize(py, &counts).map_err(value_err)
    }

    /// The :class:`GenomeIndex` mapped against.
    #[getter]
    fn index(&self, py: Python<'_>) -> Py<PyGenomeIndex> {
        self.index.clone_ref(py)
    }

    /// The preset's name (``"hifi"``, ``"ont"`` or ``"ont-noisy"``).
    #[getter]
    fn preset(&self) -> &'static str {
        self.preset.name()
    }

    /// Threads :meth:`map_batch` and :meth:`map_file` use.
    #[getter]
    fn threads(&self) -> usize {
        self.threads
    }

    /// Every parameter the mapper runs with (a ``dict``).
    #[getter]
    fn options<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        pythonize::pythonize(py, self.inner.options()).map_err(value_err)
    }

    fn __repr__(&self) -> String {
        format!(
            "DnaMapper(preset='{}', threads={})",
            self.preset.name(),
            self.threads
        )
    }
}

pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    let opts = serde_json::to_value(DnaOptions::default()).map_err(value_err)?;
    let names: Vec<String> = opts
        .as_object()
        .expect("options are a map")
        .keys()
        .cloned()
        .collect();
    m.add("DNA_SETTINGS", pyo3::types::PyTuple::new(m.py(), names)?)?;
    m.add_class::<PyDnaMapper>()?;
    m.add_class::<PyDnaRead>()?;
    m.add_class::<PyDnaAlignment>()?;
    Ok(())
}
