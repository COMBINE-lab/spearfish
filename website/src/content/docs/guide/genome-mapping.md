---
title: Mapping reads to a genome
description: Map long reads, spliced, with spearfish map-spliced. Presets, annotations, base-level alignment, secondary alignments and sensitivity.
---

```sh
spearfish map-spliced genome.sfg reads.fastq.gz --preset ont-cdna -t 16 --bam reads.bam
```

The first argument is a genome index
([Building a genome index](/spearfish/guide/genome-indexing/)), the second the reads. Reads
can be FASTA or FASTQ, plain or compressed (gzip, bzip2, zstd); `-` reads standard input.
Direct RNA reads that spell uracil as `U` are handled directly.

This page covers the choices most runs involve. Every option is listed in the
[options reference](/spearfish/guide/genome-options/).

## Outputs

Any combination of:

| Option | Output |
| --- | --- |
| `--paf FILE` | PAF with a `cg:Z` CIGAR. The default, to standard output, when no output is given. |
| `--sam FILE` | SAM. |
| `--bam FILE` | BAM, unsorted, compressed at `--bam-level` (0 to 9, default 1). |

`-` sends an output to standard output. Reads are written as they finish, not in input order,
and the records of a read are adjacent. Each run also writes a run record,
`<first output file>.meta.json`, or where `--meta` says.
[Output format](/spearfish/guide/genome-output/) describes the records.

## Presets

Choose the preset that matches how the reads were made.

| Preset | Reads | What it sets |
| --- | --- | --- |
| `ont-cdna` (default) | ONT cDNA (PCR-cDNA and direct cDNA) | A read may be either strand of its transcript, so both orientations are considered and the transcript strand is taken from the splice sites. |
| `ont-drna` | ONT direct RNA | A read is the transcript's sense strand, so splice sites are sought on one strand only and the transcript strand is the read's. |
| `hifi` | PacBio HiFi, Kinnex, Iso-Seq | As `ont-cdna`. |

Direct RNA is an ONT protocol too, so the names say which ONT protocol made the reads. `map`
calls the same two presets `ont` and `drna`; each command accepts both spellings.

Use `ont-drna` only for direct RNA. With cDNA reads it would look for splice sites on the
read's own strand alone and miss the junctions of every read sequenced from the other strand.

## Using an annotation

Known transcripts are optional and are given when mapping:

```sh
spearfish map-spliced genome.sfg reads.fastq.gz -a annotation.gtf.gz --bam reads.bam
```

`-a` (`--annotation`) takes GTF, GFF3 or BED12, plain or compressed; the format is told from
the content. From the file spearfish takes the exons of each transcript, and uses them in two
ways. A known splice site costs nothing where an unknown one pays for its motif, so a read
that fits a known junction is placed on it. And where read bases are left unexplained, known
exons and junctions are tried first. Junctions that are not in the file are still found, at
the cost their motif gives them.

The file may also be a list of known introns: a BED file of fewer than twelve columns, one
intron per line (sequence, intron start, intron end, and the strand in column 6). This is the
form minimap2 takes with `--junc-bed` and writes with `--write-junc`. An intron with no strand
is taken as known on both strands. Such a list holds no exons, so known exons are not tried.

Sequence names in the annotation must be those of the genome (`chr1` is not `1`). Records on
other sequences are counted and reported; if no transcript or intron is on a sequence of the
index, the run stops with an error.

### With or without?

- **With an annotation**, more reads have every junction right, most of all noisy reads and
  reads with short exons, because a known site a few bases from a chance motif wins the tie.
  Use one for quantification and whenever a trustworthy annotation exists.
- **Without one**, every junction is placed from the read and the genome alone. Use this for
  a genome with no annotation, or when you do not want known transcripts to influence where
  new ones are found.
- **How much the annotation is trusted** is a setting.
  [`--novel-site-cost`](/spearfish/guide/genome-tuning/#--novel-site-cost) is the extra cost
  of a site that is not in it: raise it to hold reads to known sites, lower it for a draft
  annotation.

## Base-level alignment

By default an alignment is its exon blocks: where each exon lies on the read and on the
genome. No base inside an exon is aligned, which is why the default is fast, and it is what
quantification and transcript discovery read.

| `--base-level` | Each exon block is reported as | Extra tags | Cost |
| --- | --- | --- | --- |
| `blocks` (default) | one `M` run, with one `I` or `D` if the read and genome lengths differ | | none |
| `edits` | the alignment with the fewest edits | `NM:i` | small |
| `affine` | an alignment with affine gap costs, as minimap2 places indels | `NM:i` | somewhat more |

The locus, the strand and the junctions are the same at all three
levels: the base-level alignment is computed inside the blocks after they are settled. Choose
`edits` to count mismatches or to filter on identity, and `affine` for variant calling or any
tool that reads where indels lie.

## Secondary alignments

By default each read gets one record, its primary alignment. `--secondary N` adds up to N
secondary alignments: other loci where the read aligns nearly as well, such as paralogs and
processed pseudogenes. They are marked `tp:A:S` in PAF and with flag 256 in SAM and BAM, and
carry no sequence.

A quantifier that resolves multi-mapping reads itself wants them (`--secondary 4` is what
the [quantification route](/spearfish/guide/genome-quantification/) uses). Transcript
assemblers usually ignore them.

## Sensitivity

`--sensitive` builds more candidate chains per read, keeps weak candidates longer and gives
weakly anchored reads a second, wider look. It places a few more reads and misplaces fewer,
most of all where the genome has many near-identical copies of a gene, and takes noticeably
more time. Use it when the placement among paralogs matters more than speed.

## Settings that describe your genome

The defaults need no change for human, mouse, fly or zebrafish reads, or for most other
runs. A few settings say something about your genome or annotation that the mapper cannot
know:

| Option | Default | Change it when |
| --- | --- | --- |
| `--max-intron BASES` | 200000 | the genome's introns are much longer or much shorter |
| `--min-splice-score SCORE` | 100 | short alignments should be kept (lower) or dropped (higher) |
| `--noncanonical-cost COST` | 26 | introns with unusual splice sites are common (lower) |
| `--novel-site-cost CLEAN,NOISY` | 5,20 | the annotation deserves more trust (higher) or less (lower) |
| `--short-introns auto\|always\|never` | auto | a short-intron genome has a sparse annotation (`always`) |

Some starting points:

| Genome | Suggested change |
| --- | --- |
| Human, mouse and other mammals | none |
| *Drosophila*, zebrafish | none (`--short-introns auto` handles fly's short introns) |
| Yeast and other compact fungi | `--max-intron 20000` |
| A genome with many introns over 200 kb that you want followed | raise `--max-intron` |
| A short-intron genome with a sparse or draft annotation | `--short-introns always` |
| A genome with large families of near-identical genes | `--sensitive`, then `--max-loci 16` |

[Tuning the thresholds](/spearfish/guide/genome-tuning/) explains each of these, and the
further thresholds listed under "Tuning" in `spearfish map-spliced --help`.

## Threads, memory and speed

`-t N` sets the worker threads (default: every CPU). Mapping scales with threads until
reading the input is the limit: a compressed file is decompressed on one thread, so with
many threads an uncompressed file can be read faster.

Memory is mostly the index (memory-mapped, about 10 GB for a human genome); the working
memory of the threads is small beside it. Several runs on one machine share the index's
pages.

Things that make a run faster, in order of effect: writing less (`--no-qualities` halves a
BAM file; `--no-unmapped`), the default `--base-level blocks`, `--bam-level 1` (the default)
or `0` when piping, and `--no-pair-seeds` for accurate reads such as HiFi.

## Reads that do not map

A read is left unmapped when no alignment passes the hit filter: its best alignment scores
under `--min-splice-score` and rests on too few seed matches to be told from chance
([weak best hits](/spearfish/guide/genome-tuning/#weak-best-hits---chance-anchors---few-anchors)),
or it lies in low-complexity or simple-repeat sequence. Reads shorter than 30 bases are not
mapped. SAM and BAM hold a record with flag 4 for each such read unless `--no-unmapped` is
given; PAF has mapped reads only. The run record counts them.
