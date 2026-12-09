---
title: Using the library
description: Build an index, set up a mapper and map reads from Rust or Python, in either mode.
---

The `spearfish` crate is the library behind the command line (`spearfish = "0.4"` in
`Cargo.toml`). Its default features read FASTA/FASTQ (`fasta`), write RAD files (`rad`) and
include spliced mapping to a genome (`genome`); an embedding can turn off the ones it does
not need. Both modes are also in the [Python package](#python).

## Mapping to a transcriptome

```rust
use std::sync::Arc;
use spearfish::{Index, IndexOptions, MapSettings, Preset};

// Build an index in memory (or open one written by `spearfish index`).
let txs = spearfish::read_transcripts("transcripts.fa.gz".as_ref())?;
let opts = IndexOptions::builder().scheme("lcp:K=3").build();
let (index, report) = Index::build(txs, &opts)?;
let index = Arc::new(index);

// A preset, and the settings to change from it.
let mapper = MapSettings::builder(Preset::Hifi)
    .extend_ends(true)
    .tie_kappa(5.0)
    .mapper(index.clone())?;

let read = mapper.map(b"ACGT...");
for hit in &read.hits {
    println!("{} {} {}", index.tx_name(hit.tx), hit.score, hit.reverse);
}
```

- `MapSettings` holds a preset and one optional field per setting; unset fields keep the
  preset's value. `resolve()` gives the complete `MapOptions` (which serialize to JSON), and
  rejects settings that contradict each other.
- `Mapper` is `Send + Sync`: share one across threads.
- `Preset`, `Hit`, `MappedRead`, `IndexOptions` and `MapSettings` are `#[non_exhaustive]`, so
  that a release can add a preset or a field without breaking callers: match a `Preset` with
  a wildcard arm, and build `IndexOptions` and `MapSettings` with their builders.
- `Hit` coordinates are raw bases: query spans on the read's forward strand, transcript spans
  on the transcript. Score differences convert to probabilities with
  `exp(-d / spearfish::SCORE_DENOM)`.
- `Index::manifest()` and `Index::id()` give an index's provenance and identifier;
  `spearfish::provenance::BuildInfo::current()` the library's version and git revision.
- `spearfish::output` writes mapped reads as `spearfish map` does: TSV (`TSV_HEADER`,
  `tsv_lines`), PAF (`paf_lines`) and, with the default `rad` feature, RAD records for oarfish
  (`rad_writer`, `rad_record`). The text writers append to a byte buffer, so each thread can
  format its own batch.
- The allocator behind `spearfish map`'s per-thread arenas (`--bump-alloc`, on by default in
  the binary) is a crate of its own, [`nudgy`](https://crates.io/crates/nudgy) (`crates/nudgy`
  in the repository): `nudgy::Bump` wraps a program's global allocator and serves small
  blocks from per-thread arenas. The library never turns them on, and the Python package
  does without them. Only a program can choose its global allocator, so an embedding opts in
  itself: it
  depends on `nudgy`, declares `Bump` around the allocator it uses, and calls
  `nudgy::enable()` before mapping. Until that call every allocation goes to the wrapped
  allocator. Afterwards `nudgy::stats()` says how many arenas were in use and how often a
  thread went without one. An arena serves blocks of up to 8 KB, the best limit for
  `spearfish map`; `nudgy::enable_with(nudgy::Config::new().with_max_block(bytes))` turns the
  arenas on with another, for a program whose other allocations make another one better.

  ```rust
  use nudgy::Bump;

  #[global_allocator]
  static GLOBAL: Bump<std::alloc::System> = Bump::new(std::alloc::System);

  fn main() {
      nudgy::enable();
      // build a Mapper and map reads
  }
  ```

## Spliced mapping to a genome

The `genome` module (feature `genome`, on by default) is what `spearfish map-spliced` runs.

```rust
use spearfish::{Preset, genome::{GenomeIndex, SpliceOptions, SplicedMapper}};

// Open an index written by `spearfish index --genome` (or build one with
// `GenomeIndex::build_from_fasta` / `build_to_file`).
let mut index = GenomeIndex::open("genome.sfg".as_ref())?;
index.load_annotation("annotation.gtf".as_ref())?;      // optional

// A preset, and the settings to change from it.
let mut opts = SpliceOptions::preset(Preset::Ont);      // Preset::Drna for direct RNA
opts.max_hits = 5;                                      // the primary and four secondaries
let mapper = SplicedMapper::new(index, &opts);

let read = mapper.map(b"ACGT...");
if let Some(best) = read.alignments.first() {
    let name = mapper.index().seq_name(best.seq);
    println!("{name}:{}-{} mapq {}", best.target_start, best.target_end, best.mapq);
    for exon in best.blocks() {
        println!("  exon {}-{}", exon.target_start, exon.target_end);
    }
}
```

- `GenomeIndex` holds the genome index and, once loaded, the annotation: known transcripts
  belong to the index object, not to the file, so one index file serves any annotation.
  `load_annotation` reads GTF, GFF3, BED12 or a BED list of introns.
- `SpliceOptions` has one field per setting of `map-spliced`, under the option's name with
  underscores ([Options reference](/spearfish/guide/genome-options/#the-same-settings-in-the-library-and-in-python)).
  `SpliceOptions::preset` gives a preset's values and `SpliceOptions::builder()` builds from
  the defaults.
- `SplicedMapper` is `Send + Sync`: share one across threads.
- `SplicedRead::alignments` is best first. A `SplicedAlignment` has the sequence (`seq`, an
  index into the genome's sequences), the spans on the genome and on the read (0-based,
  half-open), `reverse`, `transcript_strand`, `mapq`, `score`, `primary`, and `blocks()`,
  `introns()`, `spliced()` and `cigar(read_len)`.
- `genome::map_file` maps a FASTA/FASTQ file on several threads and writes PAF, SAM and/or
  BAM as the command does; `genome::output` has the record writers for callers that map
  reads themselves.

## Mapping genomic DNA reads

The `dna` module is what `spearfish map-dna` runs. It reads the same genome index.

```rust
use spearfish::dna::{DnaMapper, DnaOptions, DnaPreset, DnaScratch};
use spearfish::genome::GenomeIndex;

let index = GenomeIndex::open("genome.sfg".as_ref())?;
let opts = DnaOptions::preset(DnaPreset::Hifi);         // or Ont, OntNoisy
let mapper = DnaMapper::new(index, &opts)?;

let read = b"ACGT...";
let mut scratch = DnaScratch::default();                // one per thread, reused across reads
let hits = mapper.map_with(read, &mut scratch);         // the primary first, then supplementary

let mut paf = Vec::new();
mapper.paf_lines("read1", read.len() as u32, &hits, &mut paf);
```

- `DnaMapper` is `Send + Sync`: share one across threads, each with its own `DnaScratch`.
- `map_with_qualities` also takes the read's base qualities, which the mapping quality uses.
- `sam_lines`, `md` and `cs` write SAM records and the `MD` and `cs` tags of a hit.
- `dna::map_file` maps a FASTA, FASTQ or BAM file on several threads and writes PAF, SAM
  and/or BAM as the command does.

## Python

The `spearfish` package on PyPI (`pip install spearfish`) wraps the same library.

```python
import spearfish

# Transcriptome
index = spearfish.Index.load("transcripts.sfi")
mapper = spearfish.Mapper(index, "ont")                 # "ont", "drna" or "hifi"
for hit in mapper.map(seq).hits:
    ...

# Genome
genome = spearfish.GenomeIndex.load("genome.sfg", annotation="genes.gtf")   # annotation optional
smapper = spearfish.SplicedMapper(genome, "ont-cdna", threads=16, secondary=4)
read = smapper.map(seq, name="read1")
if read.is_mapped:
    a = read.best
    a.sequence, a.start, a.end, a.strand, a.mapq        # locus, 0-based and half-open
    a.exons, a.introns, a.transcript_strand, a.cigar
counts = smapper.map_file("reads.fq.gz", bam="reads.bam")   # read, mapped and written in Rust

# Genomic DNA
dmapper = spearfish.DnaMapper(genome, "hifi", threads=16)   # "hifi", "ont" or "ont-noisy"
read = dmapper.map(seq, name="read1", qualities=qual)      # qualities (Phred+33) optional
for a in read.alignments:                                   # the primary first
    a.sequence, a.start, a.end, a.strand, a.mapq, a.is_supplementary, a.cigar
counts = dmapper.map_file("reads.bam", bam="aligned.bam", copy_tags=True)
```

Settings are keywords, under the names of the command-line options with underscores;
`spearfish.SETTINGS`, `spearfish.SPLICE_SETTINGS` and `spearfish.DNA_SETTINGS` list them. The package's
[README](https://github.com/COMBINE-lab/spearfish/tree/main/crates/py-spearfish) has the
full interface.

## API documentation

`cargo doc -p spearfish --open`, or [docs.rs/spearfish](https://docs.rs/spearfish).
