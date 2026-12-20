---
title: Output format (genome)
description: The PAF, SAM and BAM records of spearfish map-spliced, their tags, the mapping quality, and the run record.
---

`spearfish map-spliced` writes PAF, SAM and BAM, in any combination:

| Option | Output |
| --- | --- |
| `--paf FILE` | PAF with a `cg:Z` CIGAR in which introns are `N`. To standard output when no output is named. |
| `--sam FILE` | SAM |
| `--bam FILE` | BAM, unsorted (`--bam-level 0` to `9`, default 1) |

`-` is standard output. Reads are written as they finish, not in input order, and the records
of a read are adjacent (the header says `SO:unsorted GO:query`). Sort with `samtools sort`
for tools that need coordinate order.

Coordinates follow each format: 0-based and half-open in PAF, 1-based in SAM and BAM.

## What an alignment holds

An alignment is a list of exon blocks on one strand of one sequence, with introns between
them. In the CIGAR:

| Operation | Meaning |
| --- | --- |
| `M` | read bases aligned to genome bases (matches and mismatches) |
| `N` | an intron |
| `I`, `D` | read bases with no genome bases, and the reverse |
| `S` | read bases at an end that are not part of the alignment: adapters, a poly(A) tail, or bases that fit nowhere nearby |

How much detail `M`, `I` and `D` carry depends on `--base-level`:

- `blocks` (default): each exon block is one `M` run. If the block is longer on the read than
  on the genome, or the reverse, the difference is one `I` or `D` at the block's end. Where
  exactly the indels lie inside the block has not been computed.
- `edits`, `affine`: each block is aligned base by base, so `I` and `D` are where the
  alignment places them, and `NM:i` counts the edits.

A skip on the genome is written `N` when it is an intron and `D` when it is a deletion.
Skips under 30 bases are always deletions, and skips of 60 or more always introns; between
the two, [`--short-introns`](/spearfish/guide/genome-tuning/#--short-introns) decides.

## PAF

One line per alignment, the primary first.

| Column | Value |
| --- | --- |
| 1–4 | Read name, read length, start and end of the alignment on the read. |
| 5 | Strand of the genome the read aligns to: `+` or `-`. |
| 6–9 | Sequence name, sequence length, start and end of the alignment on the genome. |
| 10 | Bases in the `M` runs. With `--base-level edits` or `affine`, the aligned bases less the edits. |
| 11 | Length of the alignment on the genome, introns included. |
| 12 | Mapping quality, 0 to 60. |

Unmapped reads are left out of PAF.

## SAM and BAM

The header has an `@SQ` line for every sequence of the index, in index order, and a `@PG`
line with the spearfish version and command line.

| Field | Value |
| --- | --- |
| `FLAG` | `0` forward, `16` reverse; `256` added on secondary alignments; `4` for an unmapped read. No supplementary records are written. |
| `MAPQ` | Mapping quality of the read's primary alignment, 0 to 60. Secondary records carry the same value. |
| `SEQ`, `QUAL` | On primary and unmapped records: the read, reverse-complemented when it aligns to the reverse strand, and its base qualities for FASTQ input (`*` for FASTA). Secondary records have `*` for both. |

The primary record of a read carries its sequence and, for FASTQ input, its base qualities.
SAM and BAM also get a record (flag 4) for each read that does not map, so the file holds
every read.

Qualities nearly double the size of a BAM file. A tool that does not read them, such as a
quantifier, loses nothing with `--no-qualities`, and `--no-unmapped` leaves out the reads
that did not map.

`--bam-level` is the DEFLATE level. Level 1, the default, favors speed; higher levels give
smaller files for more time. Level 0 writes uncompressed BAM, the cheapest thing to pipe into
`samtools sort`. Records are compressed by the thread that mapped them, so writing BAM scales
with `-t`.

## Tags

| Tag | In | Meaning |
| --- | --- | --- |
| `AS:i` | all | Score. Comparable between the alignments of one read, not between reads. |
| `cm:i` | all | Seed matches in the chain. |
| `cq:i` | primary records | The estimated mapping quality before it is compressed (see below). |
| `ts:A` | PAF | Transcript strand from the splice sites: `+`, `-`, or `.` when unknown. |
| `XS:A` | SAM, BAM | Genomic transcript strand (`+` or `-`); left out when unknown. |
| `ts:A` | SAM, BAM | Transcript strand relative to the read's alignment orientation (`+` same strand, `-` opposite, matching minimap2); left out when unknown. |
| `NM:i` | all | Edits, with `--base-level edits` or `affine`. |
| `tp:A` | PAF | `P` primary, `S` secondary. |
| `jo:Z` | PAF | One letter per junction for how it was found, for diagnosis. |
| `cg:Z` | PAF | The CIGAR. |

### The transcript strand

The strand in column 5 (or the SAM flag) says which strand of the genome the read's bases
match. The transcript strand says which strand the gene is on, and it comes from the splice
sites: an intron reads GT..AG on the transcript's strand. For a cDNA read the two are
independent, since either strand of the molecule may be sequenced. With `--preset ont-drna`
the read is the transcript, so the two agree. An unspliced read has no splice sites, and its
transcript strand is unknown unless the preset gives it.

Transcript assemblers read `XS:A` (or `ts:A`) to put a read on the right strand.

## Mapping quality

Mapping quality runs from 0 to 60 and says how sure the locus is. It comes from a model of
the chance that the hit is misplaced, fitted on simulated reads of three species. For a read
with one candidate locus the model uses the seed matches (the `cm` tag) and the bases the hit
covers; with a second candidate it also uses the lead of the best score over the second and
the number of candidates. A tie is 0.

The `cq` tag holds the model's own estimate: 20 means about 99 such hits in 100 are right, 30
means 999 in 1000. The mapping quality field equals `cq` from 26 up. Below that it is
compressed (a `cq` of 16 is reported as 5, 19 as 10, 23 as 20), so that a filter at 5, 10 or
20 keeps about what the same filter keeps with other spliced mappers.

A hit on four seed matches or fewer that covers under a quarter of the read and under 200
bases has at most 3. Such hits are what a read that is not from this genome produces when it
maps at all, so a filter on mapping quality removes them.

To filter as you would with another spliced mapper, use the mapping quality field (5, 10 and
20 are the usual thresholds). To choose a threshold by the chance of a wrong locus, use `cq`.

The model was fitted with the default settings. After a change to the costs or to the hit
filter ([Tuning](/spearfish/guide/genome-tuning/)), a mapping quality no longer means exactly
this.

## Secondary alignments

With `--secondary N`, up to N further loci are reported for a read, best first after the
primary. A secondary alignment is a locus where the read scores close to its best, typically
another copy of the gene. Compare the `AS` values of a read's records to see how close.

## Run records

Every run writes a JSON record next to its first output file (`reads.paf.meta.json`,
`reads.sam.meta.json` or `reads.bam.meta.json`, in that order of preference; `--meta FILE` to
choose; none if `--meta` is not given and no output is a regular file, as when everything
goes to standard output). Its `kind` is `spearfish-genome-map-run`. It holds:

- `spearfish`: version, git revision, target and build profile; `simd`: the kernels used;
- `command_line`, `working_directory`, start and finish times, threads and CPUs available;
- `index`: its path, kind (`genome`), identifier, sequences and bases, and its manifest (what
  built it, from which FASTA, with which `--max-occ`);
- `annotation`, when one was given: its path and format, and the transcripts, introns and
  exons taken from it (`skipped_records` counts records on sequences the index does not
  have);
- `reads` and `outputs`;
- `preset`, and `parameters`: every setting of the run, under the option's name with
  underscores (`max_intron`, `novel_site_cost`, ...), so a run with changed settings says so;
- `bam_deflate`: the DEFLATE engine BAM was written with;
- `stats`: reads, mapped and unmapped reads, spliced reads, junctions, reads with more than
  one alignment (`multi_mapped`), mapped reads on the forward strand, alignments, bases, mean
  read length, index load and mapping time, reads and megabases per second, CPU time and
  peak memory.

The summary line on standard error gives the headline numbers:

```text
map: 1000 reads (100.0% mapped, 100.0% of them spliced), 1.0 Mbp in 0.01 s (...)
```
