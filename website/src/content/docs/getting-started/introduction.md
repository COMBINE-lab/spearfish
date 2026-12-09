---
title: Introduction
description: What spearfish computes in each of its modes, and where to read on.
---

spearfish maps long RNA-seq reads: Oxford Nanopore cDNA and direct RNA, and PacBio HiFi. It
has two modes for them, one for each kind of reference. A third mode, new in 0.5, maps long
reads of genomic DNA to a genome: see [Genomic DNA mapping](#genomic-dna-mapping) below.

| | Transcriptome mapping | Genome mapping |
| --- | --- | --- |
| Reference | a transcript FASTA | a genome FASTA |
| Alignments | unspliced | spliced (introns) |
| Commands | `spearfish index`, `spearfish map` | `spearfish index --genome`, `spearfish map-spliced` |
| Reports, per read | every compatible transcript, with position and score | the locus, strand and exon blocks, with a mapping quality |
| Output | TSV, PAF, RAD | PAF, SAM, BAM |
| Annotation | defines the reference | optional, given when mapping |
| Start here | [Quick start](/spearfish/getting-started/quick-start/) | [Quick start](/spearfish/guide/genome-quick-start/) |

The two modes share the seeds, the presets for read types and the command-line conventions.
Their indexes are different files, and each mapping command refuses the other's index and
names the command to use. [Choosing a mode](/spearfish/getting-started/modes/) says which one
fits which task.

## Transcriptome mapping

A transcriptome is an unusual reference. Human GENCODE v50 has 670,670 transcripts, but they are
assembled from a shared pool of exons, and a seed from a typical read occurs in about 24 candidate
transcripts. A genome mapper treats each transcript as a separate target, as it would treat
chromosomes, so it finds, chains and aligns the same exon once for every isoform that contains it.
Faster genome mappers make each of those alignments cheaper; spearfish avoids repeating them.

spearfish performs **delta mapping (Δ-mapping)**. For each read, it computes:

- every transcript the read is compatible with,
- the read's position on each,
- each transcript's score difference from the best candidate.

It gives up only the part of each score that every candidate shares. Sequence common to all
candidates adds the same amount to every score, so it never needs to be aligned. Compare
pseudoalignment, which gives up positions and scores, and quasi-mapping, which gives up scores.
[Delta mapping](/spearfish/concepts/delta-mapping/) explains the idea in more detail. These
scored sets are the input that transcript-quantification methods resolve by
expectation-maximization (EM).

## Genome mapping

A read from a spliced transcript matches the genome in pieces, one per exon, with introns of a
hundred to hundreds of thousands of bases between them. The tools that read such alignments
(transcript assemblers, quantifiers that project onto an annotation, genome browsers) use the
locus, the strand and the coordinates of the exon blocks. spearfish computes those directly.
Sparse seeds anchor the exons, the few read bases beside each junction settle where it lies,
and an exon the seeds missed is searched for only where read bases are left over. No base is
aligned across an intron, and by default none inside an exon; `--base-level` adds that
alignment when a tool needs it.

An annotation is optional. With one, known splice sites are preferred where a read fits them,
and junctions that are not in it are still found.
[Spliced mapping](/spearfish/concepts/spliced-mapping/) describes the method.

## What spearfish does not do

- Short reads. Both modes are built for long reads.
- Transcriptome mode reports positions and scores, not base-level alignments (CIGAR strings),
  and it maps to the transcripts it is given, so it finds no new isoforms. Genome mode does
  both: map there when you need either.
- Genome mode places a read at one locus. Chimeric reads, fusion transcripts and circular RNA
  are not reported as such.

## Genomic DNA mapping

`spearfish map-dna` maps long reads of genomic DNA (PacBio HiFi, ONT R10.4.1 or later) to the
genome index that `spearfish index --genome` builds. The tools that come after a DNA mapper
(variant callers, structural variant callers, methylation tools, genome browsers) read every
base of an alignment, so this mode aligns base by base and writes a full CIGAR, a mapping
quality and the usual tags, as PAF, SAM or BAM. A read that spans a structural variant, or
joins two places in the genome, gets a supplementary record for each further part. The mode
is in development: its options and output may still change.
[Mapping DNA reads](/spearfish/guide/dna-mapping/) has the presets, the output and the options.
