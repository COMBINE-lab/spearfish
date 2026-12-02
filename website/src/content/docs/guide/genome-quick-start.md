---
title: Quick start (genome)
description: Index a genome, map reads to it with introns, and pass the alignments on, on the toy example and on real data.
---

## On the toy example

The repository includes a toy genome of 18 kb with four genes, an exon skip, an alternative
3′ splice site and a pair of paralogs, its annotation, and the transcripts spliced from it.
Simulate reads from the transcripts (with `simulate`, a developer command not listed in
`--help`), then index the genome and map the reads to it:

```sh
spearfish simulate fixtures/toy/transcripts.fa -n 1000 -o reads.fa --truth truth.tsv
spearfish index --genome fixtures/toy/genome.fa -o toy.sfg
spearfish map-spliced toy.sfg reads.fa --paf reads.paf
```

Each command reports what it did:

```text
index: toy.sfg (genome, hpc=false, id c2cec1497d21ed3b)
  sequences 1, bases 18090, build 0.0s, size 0.1 MB
map: 1000 reads (100.0% mapped, 100.0% of them spliced), 1.0 Mbp in 0.01 s (...)
```

`reads.paf` has one line per read. The simulated read names carry their origin: this one
comes from transcript `TOYT0000003`, whose three exons the CIGAR (`cg:Z`) shows as three
blocks with two introns (`N`) between them:

```
r0|TOYT0000003|-|91|1100  997  0  997  -  toy  18090  6386  9346  997  2960  54  tp:A:P  AS:i:440  cm:i:44  ts:A:+  jo:Z:pd  cq:i:54  cg:Z:258M1D754N294M6D1194N445M8D
```

The read maps to the reverse strand of the genome (column 5), and the splice sites say that
the transcript is on the forward strand (`ts:A:+`): a cDNA read can be either strand of its
transcript. The mapping quality is 54 (column 12).
[Output format](/spearfish/guide/genome-output/) explains every field.

Each block is one `M` run with one `D` or `I`, because the default reports exon blocks and
aligns no base inside them. Ask for the bases with `--base-level`:

```sh
spearfish map-spliced toy.sfg reads.fa --base-level affine --paf reads.affine.paf
```

Now give the mapper the annotation. Nothing is rebuilt: the index is the same, and the
annotation is read at the start of the run.

```sh
spearfish map-spliced toy.sfg reads.fa -a fixtures/toy/annotation.gtf --sam reads.sam
```

```text
annotation: 6 transcripts, 11 introns, 14 exons (gtf)
```

Next to the first output file, `reads.sam.meta.json` records the run: the build, the command
line, the index, the annotation, every parameter and the read counts
([Run records](/spearfish/guide/genome-output/#run-records)).

## On real data

Index the genome once. The index serves every read type and every annotation.

```sh
spearfish index --genome GRCh38.primary_assembly.genome.fa.gz -o GRCh38.sfg -t 16
```

Map each sample with the preset for its read type, and write BAM:

```sh
spearfish map-spliced GRCh38.sfg sample.fastq.gz --preset ont-cdna -t 16 \
    -a gencode.v50.annotation.gtf.gz --bam sample.bam
```

Use `--preset ont-drna` for ONT direct RNA and `--preset hifi` for PacBio HiFi, Kinnex and
Iso-Seq ([Mapping reads](/spearfish/guide/genome-mapping/#presets)). Leave `-a` out if there
is no annotation or you do not want it used.

The BAM file is unsorted, with each read's records together. Most genome tools want it
sorted by coordinate and indexed:

```sh
samtools sort -@ 8 -o sample.sorted.bam sample.bam
samtools index sample.sorted.bam
```

Or in one step, with no intermediate file (`--bam-level 0` writes uncompressed BAM, which is
the cheapest thing to pipe):

```sh
spearfish map-spliced GRCh38.sfg sample.fastq.gz --preset ont-cdna -t 16 \
    -a gencode.v50.annotation.gtf.gz --bam - --bam-level 0 \
  | samtools sort -@ 8 -o sample.sorted.bam -
```

From here:

- **Transcript discovery.** Give the sorted BAM to a transcript assembler. Such tools read
  the exon blocks and the strand tag, so the default `--base-level blocks` is enough for
  most; check the tool's requirements if it reads mismatches.
- **Quantification of annotated transcripts.** See
  [Quantification from genome alignments](/spearfish/guide/genome-quantification/).
- **A genome browser.** Load the sorted BAM. With the default output, an exon is drawn as a
  block with at most one indel at its end; map with `--base-level affine` to see each
  mismatch and indel in place.
