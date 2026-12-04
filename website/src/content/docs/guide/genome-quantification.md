---
title: Quantification from genome alignments
description: Estimate transcript abundances from spearfish's spliced genome alignments with oarfish, in one command or from a BAM file.
---

Genome alignments say where each read lies on the genome. To get the abundance of annotated
transcripts from them, a quantifier projects each alignment onto the transcripts whose exons
it fits and resolves the reads that fit several.
[oarfish](https://github.com/COMBINE-lab/oarfish) does this in two ways. From oarfish 0.14.0
it maps the reads to the genome with spearfish in process and quantifies them in one command.
It also takes a BAM file of spliced alignments that `spearfish map-spliced` wrote (oarfish
0.10 and newer).

:::tip
If all you want is the abundance of annotated transcripts, mapping to the transcriptome is the
shorter route: [Quantification](/spearfish/guide/quantification/). Use the genome route when
you are mapping to the genome anyway, for instance to discover transcripts from the same
alignments.
:::

## In one step: oarfish maps with spearfish

```sh
oarfish --reads reads.fastq.gz --genome genome.sfg --annotation annotation.gtf \
    --genome-fasta genome.fa --seq-tech ont-cdna -j 16 -o sample
```

oarfish opens the genome index, maps each read spliced with the preset that `--seq-tech`
names (`ont-cdna`, `ont-drna` or `pac-bio-hifi`), projects the exon blocks onto the
annotation's transcripts and quantifies, writing `sample.quant` and `sample.meta_info.json`.
No SAM or BAM record is written in between. The annotation's splice sites and introns are
given to the mapper as known, as `-a annotation.gtf` does for `map-spliced`, and up to four
further loci are kept for a read. The estimates are those of the two-step route below.

`--genome` is an index written by `spearfish index --genome`, or a genome FASTA, which
oarfish indexes at the start of every run; build the index once if you have several samples.
oarfish realigns the soft-clipped ends of reads against the genome sequence, and an index
does not hand that sequence over, so give `--genome-fasta` with an index. A FASTA given as
`--genome` serves for both.

Three of the mapper's settings describe the genome and are options of oarfish too:
`--max-intron`, `--sensitive` and `--short-introns` ([Options](/spearfish/guide/genome-options/)). For
any other setting of `map-spliced`, use the two-step route. This is the recommended route
when quantification is all you want from the genome alignments.

## In two steps: map, then quantify

```sh
spearfish map-spliced genome.sfg reads.fastq.gz --preset ont-cdna -t 16 \
    -a annotation.gtf --secondary 4 --no-qualities --no-unmapped --bam reads.bam
oarfish --genome-alignments reads.bam --annotation annotation.gtf \
    --genome-fasta genome.fa -j 16 -o sample
```

This writes oarfish's estimates to `sample.quant`. Use this route to keep the alignments,
to change a mapping threshold, or with an oarfish older than 0.14.0.

Why these options:

| Option | Reason |
| --- | --- |
| `-a annotation.gtf` | Reads are placed on known junctions where they fit them, so more reads project cleanly onto annotated transcripts. Use the same annotation for mapping and for quantifying. |
| `--secondary 4` | A read that fits several loci (paralogs, a gene and its processed pseudogene) is reported at each, and the quantifier weighs them. With primaries only, such a read counts for one locus whatever the others' scores. |
| `--no-qualities` | The quantifier does not read base qualities, and they nearly double the BAM file. |
| `--no-unmapped` | Unmapped reads carry no information for the quantifier. |
| `--bam` | oarfish reads BAM. The file is unsorted with a read's records together, which is the order oarfish needs: do not sort it by coordinate first. |
| default `--base-level blocks` | The projection reads exon blocks. A base-level alignment adds time and changes nothing here. |

Use the preset for your read type (`ont-drna` for direct RNA, `hifi` for PacBio).

## One set of alignments for discovery and quantification

The alignments that feed a transcript assembler can feed the quantifier too, with one caveat:
an assembler wants a coordinate-sorted BAM and the quantifier wants a read's records together.
Write the unsorted BAM once and sort a copy:

```sh
spearfish map-spliced genome.sfg reads.fastq.gz -a annotation.gtf --secondary 4 \
    --no-qualities --bam reads.bam
samtools sort -@ 8 -o reads.sorted.bam reads.bam && samtools index reads.sorted.bam
```

If the assembler reports new transcripts, add them to the annotation (or to a transcript
FASTA for transcriptome mode) and quantify against the extended set.

## Genome route or transcriptome route?

| | Transcriptome route | Genome route |
| --- | --- | --- |
| Commands | `oarfish --reads --annotated`, or `spearfish map --rad` + `oarfish -a` | `oarfish --reads --genome --annotation`, or `spearfish map-spliced --bam` + `oarfish --genome-alignments` |
| Reference | transcript FASTA | genome FASTA + annotation |
| Time | faster | slower: spliced mapping, then projection |
| Reads from unannotated loci | have no place in the reference | are placed on the genome, where they project onto no transcript |
| Also gives | scored transcript sets | genome alignments for discovery and browsing |
