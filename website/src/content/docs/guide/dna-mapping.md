---
title: Mapping genomic DNA reads
description: Map long genomic DNA reads (PacBio HiFi, ONT R10.4.1 or later) to a genome with spearfish map-dna. Presets, inputs, outputs, tags and options.
---

```sh
spearfish index --genome genome.fa.gz -o genome.sfg -t 16
spearfish map-dna genome.sfg reads.fastq.gz --preset hifi -t 16 --bam reads.bam
```

`spearfish map-dna` maps long reads of genomic DNA to a genome, base by base, for the tools
that come after a DNA mapper: variant callers, methylation tools, structural variant callers,
genome browsers. It is in development; its options and output may still change.

A read that follows one line in the genome gets one record. A read that does not (it spans a
structural variant, or joins two places in the genome) gets a record for each part: the first
is the primary, the others are supplementary (flag 2048), and each names the others in its
`SA` tag. Long insertions and deletions, up to `--max-gap` bases (20,000 by default), stay
inside one record.

## The index

`map-dna` reads the same genome index as `map-spliced`
([Building a genome index](/spearfish/guide/genome-indexing/)), built without homopolymer
compression (the default).

Reads from repeats are placed by seeds that occur many times in the genome, so the index keeps
seeds with up to 5,000 occurrences for `map-dna` (`map-spliced` uses those up to `--max-occ`,
1,000 by default). `index --genome --dna-max-occ N` changes that limit: a lower one makes a
smaller index and places fewer reads in repeats.

An index built by spearfish 0.4 holds only the seeds of `map-spliced`. `map-dna` reads it, warns,
and places reads in repeats less well: build the index again with this version.

## Presets

| Preset | Reads |
| --- | --- |
| `hifi` (default) | PacBio HiFi. |
| `ont` | ONT of a recent chemistry (R10.4.1 or later, about 98% identity or more). |
| `ont-noisy` | ONT reads of about 95% identity: extensions go on through noisier stretches, at some cost in time. |

### Reads that are too noisy

`map-dna` is made for reads of about 98% identity or better. Reads of an older chemistry
(ONT R9, PacBio CLR) map poorly, so every run measures how noisy its reads are, from the base
qualities and from how far the confidently placed reads are from the genome. When the reads
look noisier than the supported chemistries, a warning says so, early in the run and again at
its end, with the evidence. For such reads use another mapper (minimap2 with `-x map-ont` or
`-x map-pb`); for ONT reads of about 95% identity, `--preset ont-noisy` is a setting to try.
`--preset ont-noisy` on reads that are clearly not noisy also gets a warning, since it only
costs time there.

A sample that itself differs from the reference is not taken for noisy reads: its base
qualities say that the reads are clean, and where there are no qualities (FASTA), the kind of
the differences tells the two apart. Sequencing errors are mostly inserted and deleted bases;
the differences of a sample from its reference are mostly substitutions.

The measurements are in the run record (`stats.noise`).

### Samples that differ from the reference

A read placed at a wrong copy of a repeat differs from the genome by more than its own errors
explain, and the mapping quality counts that against a place. A sample of another strain,
population or species than the reference differs that much everywhere, at the right places
too. So every run first measures how far its sample is from the reference: on the first reads
of the file (about a thousand that have one clear place), it takes the divergence beyond read
errors that nine in ten of them stay under. For a sample of the reference's own kind, such as
a human sample against a human reference, that is next to nothing and counts as 0. From 1% on,
the sample counts as divergent: mapping qualities then count divergence only beyond the
measured value, and do not hold long insertions and deletions, or parts of a read that lie
elsewhere or nowhere in the reference, against the place of the rest.

The value is fixed before any record is written and holds for every read, so the output does
not depend on the number of threads. The log names it when it is above 0, and the run record
has it (`stats.divergence`). `--divergence` sets it instead: `--divergence 0` for no
allowance, `--divergence 0.03` for a sample known to be 3% away (the value to give when files
of one sample are mapped apart, or when a file starts with reads that are not typical of it).
Alignments do not depend on the value; mapping qualities do.

## Input

Reads can be FASTA or FASTQ, plain or compressed (gzip, bzip2, zstd), or BAM; `-` reads
standard input. The format is told from the content.

BAM is what PacBio and ONT instruments deliver: unaligned records that carry the base
modifications (`MM`, `ML`) and other tags of each read. `map-dna` reads such a file directly.
An aligned BAM works too: its primary records are read, and reverse-strand records are turned
back into the read as sequenced. The `@RG` lines of a BAM input go to the header of the
output.

Base qualities are used: a read whose qualities say it is noisy is aligned with more room for
its errors.

## Output

Any combination of:

| Option | Output |
| --- | --- |
| `--paf FILE` | PAF with a `cg:Z` CIGAR. The default, to standard output, when no output is given. |
| `--sam FILE` | SAM. |
| `--bam FILE` | BAM, unsorted, compressed at `--bam-level` (0 to 9, default 1). |

`-` sends an output to standard output. Reads are written as they finish, not in input order,
and the records of a read are adjacent (the header says `SO:unsorted GO:query`). Sort with
`samtools sort` for tools that need coordinate order. Each run also writes a run record,
`<first output file>.meta.json`, or where `--meta` says; its `kind` is
`spearfish-dna-map-run`, and it holds the preset, every setting (`parameters`), the optional
parts of records asked for (`records`), the read counts and the noise measurements.

### SAM and BAM

| Field | Value |
| --- | --- |
| `FLAG` | `0` forward, `16` reverse; `2048` added on supplementary records; `4` for an unmapped read. No secondary records are written. |
| `CIGAR` | `M`, `I`, `D` base by base, and `S` for the read bases outside the record (`H` on supplementary records with `--hard-clip`). |
| `SEQ`, `QUAL` | The whole read on every record, reverse-complemented on the reverse strand, and its base qualities for FASTQ or BAM input (`*` for FASTA). With `--hard-clip`, supplementary records hold only their aligned bases. |

SAM and BAM also get a record (flag 4) for each read that does not map, unless
`--no-unmapped`; `--no-qualities` leaves base qualities out.

A BAM record holds at most 65,535 CIGAR operations. A longer CIGAR, as an ultra-long noisy read
can have, is stored in the `CG:B:I` tag, with `<sequence length>S<reference span>N` in the
CIGAR field, as the BAM format prescribes; samtools and htslib restore it.

### Clipping of supplementary records

By default every record is soft-clipped and carries the whole read, as minimap2 does with
`-Y`. A tool can then read any record of a read without looking for its primary, and tags
that describe the read base by base, such as the base modifications in `MM` and `ML`, stay
valid on every record.

`--hard-clip` hard-clips supplementary records, as minimap2 does by default: they hold only
the aligned bases and their qualities, which makes files with many split reads smaller.
Base modification tags (`MM`, `ML`, `Mm`, `Ml`, `MN`) are then left out of the supplementary
records, since they would no longer fit the sequence. The `SA` tag is the same either way: it
describes the other records against the whole read, with `S` for their clips.

### Tags

| Tag | In | Meaning |
| --- | --- | --- |
| `NM:i` | all | Mismatches, inserted and deleted bases. A reference base other than A, C, G or T counts as a mismatch. |
| `AS:i` | all | Score: aligned read bases less a cost for each mismatch and gap. |
| `SA:Z` | SAM, BAM | The read's other records, when it has more than one: `sequence,position,strand,CIGAR,mapping quality,NM;` each, as minimap2 writes them. |
| `tp:A` | PAF | `P`. |
| `nv:i`, `rv:i`, `nc:i`, `nu:i`, `nr:i`, `sb:i`, `u1:i`, `mo:i` | PAF | What the mapping quality is made from: seeds that voted for the place, the best score of another place tried (0: none), seeds cast in this orientation, votes of the strongest place not tried, other places tried whose score came within a twentieth of this one's, votes of the strongest other place, voting seeds that occur once in the genome, and the fewest occurrences of a voting seed. |
| `de:f` | PAF | Divergence from the genome, with each gap counted once. |
| `er:f` | PAF | The share of the read's bases its qualities claim to be wrong (or the preset's typical error when they claim nothing). |
| `cg:Z` | PAF | The CIGAR, without clips. |
| `MD:Z` | all, with `--md` | The reference bases of mismatches and deletions, as `samtools calmd` writes them. |
| `cs:Z` | all, with `--cs` | The differences from the reference, as minimap2 writes them: `:n` for `n` matching bases, `*` with the reference and the read base of a mismatch, `+` and `-` with the inserted and deleted bases. `--cs=long` writes matching bases as `=` and the bases. |
| `RG:Z` | SAM, BAM, with `--rg` | The read group. |
| `CG:B:I` | BAM | The CIGAR, when it has more than 65,535 operations. |

Tags copied from the input with `-y` follow these.

## Copying tags from the input

`-y` (`--copy-tags`) copies the tags of each input read to every record of it, in SAM, BAM and
PAF:

```sh
spearfish map-dna genome.sfg reads.unaligned.bam -y --bam reads.bam
```

From BAM input the tags are those of the read's record. From FASTA or FASTQ they are the SAM
tags (`XX:T:value`) in the header's comment, as `samtools fastq -T '*'` writes them; other
words of the comment are left out. So these two give the same records:

```sh
spearfish map-dna genome.sfg reads.unaligned.bam -y --bam a.bam
samtools fastq -T '*' reads.unaligned.bam | spearfish map-dna genome.sfg - -y --bam b.bam
```

All tags are copied except those of an alignment (`NM`, `MD`, `AS`, `SA`, `cs`, `cg`, `CG`,
`MC`, `MQ`, `ms`, `nn`, `tp`, `cm`, `s1`, `s2`, `de`, `rl`, `XA`), which the mapper writes
itself or which an aligned input would hold for another alignment. `-y=MM,ML` copies only
the tags listed. With `--rg`, the input's `RG` tags give way to the new read group.

Base modifications stay valid on reverse-strand records: `MM` and `ML` are defined on the read
as sequenced, and tools such as modkit and samtools read them that way. They stay valid on
supplementary records too, unless `--hard-clip` is given (then they are left out of those).

## Read groups

`-R` (`--rg`) adds a read group: its line goes to the SAM or BAM header and its ID to every
record, as with minimap2's `-R`.

```sh
spearfish map-dna genome.sfg reads.fq.gz -R '@RG\tID:run1\tSM:sample1' --bam reads.bam
```

Fields are separated by tabs, written `\t`. The line must have an `ID`. Read groups of a BAM
input are kept in the header; one with the same ID as `--rg` gives way to it.

## Program lines

The header's `@PG` line for `spearfish` holds the version and the command line. The `@PG`
lines of a BAM input are kept before it, and the `spearfish` line names the last of them as the
program before it (`PP`), so the chain of programs that made a file stays whole. When the input
was itself written by `spearfish`, the new line gets the ID `spearfish.1` (and so on).

## Options

| Option | Default | Meaning |
| --- | --- | --- |
| `--preset` | `hifi` | Read type: `hifi`, `ont`, `ont-noisy`. |
| `-t`, `--threads` | all CPUs | Worker threads. |
| `--paf`, `--sam`, `--bam` | PAF to stdout | Outputs (see above). |
| `--bam-level` | `1` | BAM compression level, 0 to 9. |
| `--no-unmapped` | | Leave reads that do not map out of SAM and BAM. |
| `--no-qualities` | | Leave base qualities out of SAM and BAM. |
| `--md` | | Write the `MD` tag. |
| `--cs[=short\|long]` | | Write the `cs` tag. |
| `-y`, `--copy-tags[=TAGS]` | | Copy the input reads' tags (all, or those listed). |
| `--hard-clip` | | Hard-clip supplementary records. |
| `-R`, `--rg LINE` | | Read group header line. |
| `--max-gap` | `20000` | The longest insertion or deletion one record holds; parts of a read further apart get records of their own. |
| `--divergence` | `auto` | How far the sample is from the reference beyond read errors, as a share of bases (`0.03` for 3%); `auto` measures it on the first reads. See [Samples that differ from the reference](#samples-that-differ-from-the-reference). |
| `--meta FILE` | `<first output>.meta.json` | Run record. |
| `--batch-size N` | `32` | Reads per work batch. |
| `-q`, `-v` | | Less or more on standard error. |

The same mapper is in the library (`spearfish::dna`) and in Python (`spearfish.DnaMapper`).
