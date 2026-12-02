---
title: Quantification from genome alignments
description: Estimate transcript abundances from spearfish's spliced genome alignments with oarfish.
---

Genome alignments say where each read lies on the genome. To get the abundance of annotated
transcripts from them, a quantifier projects each alignment onto the transcripts whose exons
it fits and resolves the reads that fit several.
[oarfish](https://github.com/COMBINE-lab/oarfish) does this from a BAM file of spliced
alignments and the annotation (oarfish 0.10 and newer).

:::tip
If all you want is the abundance of annotated transcripts, mapping to the transcriptome is the
shorter route: [Quantification](/spearfish/guide/quantification/). Use the genome route when
you are mapping to the genome anyway, for instance to discover transcripts from the same
alignments.
:::

## Map, then quantify

```sh
spearfish map-spliced genome.sfg reads.fastq.gz --preset ont-cdna -t 16 \
    -a annotation.gtf --secondary 4 --no-qualities --no-unmapped --bam reads.bam
oarfish --genome-alignments reads.bam --annotation annotation.gtf \
    --genome-fasta genome.fa -j 16 -o sample
```

This writes oarfish's estimates to `sample.quant`.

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
| Commands | `spearfish map --rad` + `oarfish -a`, or `oarfish --mapper spearfish` | `spearfish map-spliced --bam` + `oarfish --genome-alignments` |
| Reference | transcript FASTA | genome FASTA + annotation |
| Steps and time | fewer, faster | more: spliced mapping, then projection |
| Reads from unannotated loci | have no place in the reference | are placed on the genome, where they project onto no transcript |
| Also gives | scored transcript sets | genome alignments for discovery and browsing |
