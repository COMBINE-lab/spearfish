---
title: Choosing a mode
description: When to map to the transcriptome and when to map, spliced, to the genome.
---

The question that decides it is what the next tool reads.

## Map to the transcriptome when

- **You want the abundance of annotated transcripts.** This is the shorter and faster route:
  the reference is the transcripts themselves, every compatible isoform is reported with its
  score, and [oarfish](https://github.com/COMBINE-lab/oarfish) turns those into abundances,
  either from a RAD file or with spearfish as its mapper in process
  ([Quantification](/spearfish/guide/quantification/)).
- **You want to know which transcripts a read could have come from**, with positions, and do
  not need base-level alignments.

```sh
spearfish index transcripts.fa.gz -o transcripts.sfi
spearfish map transcripts.sfi reads.fastq.gz --preset ont --rad sample.rad
```

Continue with the [transcriptome quick start](/spearfish/getting-started/quick-start/).

## Map to the genome when

- **You want transcripts that are not annotated.** Transcript assemblers and discovery tools
  (IsoQuant, StringTie, Bambu and others) read spliced genome alignments in BAM.
- **There is no annotation**, or only a draft. Genome mode needs none.
- **The next tool works in genome coordinates**: a genome browser, a variant caller (with
  `--base-level affine`), a splice-junction counter, or a quantifier that projects genome
  alignments onto transcripts
  ([Quantification from genome alignments](/spearfish/guide/genome-quantification/)).
- **Reads from unannotated or intergenic transcription matter**, since a transcriptome has
  no place for them.

```sh
spearfish index --genome genome.fa.gz -o genome.sfg
spearfish map-spliced genome.sfg reads.fastq.gz --preset ont-cdna -a annotation.gtf.gz --bam reads.bam
```

Continue with the [genome quick start](/spearfish/guide/genome-quick-start/).

## Genomic DNA reads

The two modes above are for RNA. Long reads of genomic DNA (PacBio HiFi, ONT R10.4.1 or
later) map to the same genome index with `spearfish map-dna`, in development: see
[Mapping genomic DNA reads](/spearfish/guide/dna-mapping/).

## Side by side

| | Transcriptome mode | Genome mode |
| --- | --- | --- |
| Index command | `spearfish index transcripts.fa` | `spearfish index --genome genome.fa` |
| Index file (by convention) | `.sfi` | `.sfg` |
| Mapping command | `spearfish map` | `spearfish map-spliced` |
| Presets | `ont`, `drna`, `hifi` (and `-fast` variants) | `ont-cdna`, `ont-drna`, `hifi` |
| Per read | all compatible transcripts, ranked | one primary locus; secondaries with `--secondary N` |
| Mapping quality | not computed (ties are reported as hits) | 0 to 60 |
| Base-level alignment | no | optional (`--base-level edits` or `affine`) |
| Output | TSV, PAF, RAD | PAF, SAM, BAM |
| New isoforms and junctions | no | yes |
| Library | `spearfish::{Index, Mapper}` | `spearfish::genome::{GenomeIndex, SplicedMapper}` |
| Python | `Index`, `Mapper` | `GenomeIndex`, `SplicedMapper` |

The preset names differ only in spelling: `ont` and `ont-cdna` are the same read type, as are
`drna` and `ont-drna`, and each command accepts both spellings.

## Using both

The two are independent, so a project can use both: the transcriptome for quantifying known
transcripts, the genome for finding new ones. If the new transcripts are then added to the
transcript FASTA, a second transcriptome index quantifies old and new together.
