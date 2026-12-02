---
title: Spliced mapping to a genome
description: What spearfish map-spliced computes, how it differs from other spliced mappers, and where each part is documented.
---

spearfish maps long RNA-seq reads to a transcriptome, and it can also map them, spliced, to a
genome. Use the genome when you want to find transcripts that are not annotated, or when the
tool that reads the alignments works in genome coordinates
([Choosing a mode](/spearfish/getting-started/modes/)).

```sh
spearfish index --genome genome.fa.gz -o genome.sfg
spearfish map-spliced genome.sfg reads.fastq.gz --preset ont-cdna -t 16 --bam reads.bam
```

`index --genome` says that the FASTA is a genome, and `map-spliced` maps reads to the index it
builds. Mapping to a transcriptome stays with `index` and `map`.

## In this section

| Page | What it covers |
| --- | --- |
| [Quick start](/spearfish/guide/genome-quick-start/) | the toy example and a real run, end to end |
| [Building a genome index](/spearfish/guide/genome-indexing/) | `spearfish index --genome`: input, options, size, inspecting an index |
| [Mapping reads](/spearfish/guide/genome-mapping/) | `spearfish map-spliced`: presets, annotation, base-level alignment, secondary alignments, sensitivity |
| [Output format](/spearfish/guide/genome-output/) | PAF, SAM and BAM records, tags, mapping quality, run records |
| [Options reference](/spearfish/guide/genome-options/) | every option of both commands in one place |
| [Tuning the thresholds](/spearfish/guide/genome-tuning/) | what each cost and threshold does, when to change it, and which constants are fixed |
| [Quantification](/spearfish/guide/genome-quantification/) | transcript abundances from genome alignments with oarfish |
| [Spliced mapping](/spearfish/concepts/spliced-mapping/) | how the method works |

## What is computed

A downstream tool reads three things from a spliced alignment: the locus, the strand, and the
coordinates of the exon blocks. spearfish computes those and, by default, nothing else. It
anchors exons with sparse seeds, then settles each junction from the few read bases beside
it. It looks for an exon between two anchored ones when read bases are left over, and extends
the read ends. No base is aligned across an intron, and by default no base is aligned inside
an exon either. That is why the mapping is fast.

If you need a base-level alignment, ask for it with `--base-level`:

| `--base-level` | Each exon block is reported as | Use it for |
| --- | --- | --- |
| `blocks` (default) | one `M` run, with one `I` or `D` if the read and genome lengths differ | quantification, transcript discovery, anything that reads exon structure |
| `edits` | the alignment with the fewest edits | counting mismatches, `NM` |
| `affine` | an alignment with affine gap costs, as minimap2 places indels | variant calling and other tools that read indels |

:::note[Coming from minimap2?]
minimap2 aligns every base, so its CIGARs hold each mismatch run, insertion and deletion.
spearfish's default CIGAR holds the exon blocks and the introns between them. For a CIGAR like
minimap2's, add `--base-level affine`; `--base-level edits` is cheaper and places indels by
edit count. The locus, strand and junctions are the same at all three levels.

Other differences to know about:

| minimap2 | spearfish |
| --- | --- |
| `-x splice`, `-x splice:hq`, `-x splice -uf -k14` | `--preset ont-cdna`, `--preset hifi`, `--preset ont-drna` |
| `--junc-bed introns.bed` or `-j annotation.bed` | `-a FILE` (GTF, GFF3, BED12, or the same intron BED) |
| `-a` writes SAM | `--sam FILE`, `--bam FILE` (BAM is written directly; no `samtools view` step) |
| secondary alignments on by default | off by default; `--secondary N` |
| index per preset (`-d`) | one index for every preset and every annotation |
| `-G` longest intron | `--max-intron` |
:::

## Limits

- Long reads only: ONT cDNA, ONT direct RNA, PacBio.
- Genomes up to 4.29 Gbp in total.
- A read is placed at one locus with introns up to `--max-intron` (200,000 bases by default).
  Chimeric reads, fusion transcripts and circular RNA are not reported as such.
- SAM and BAM are written unsorted, with the records of a read together. Sort with
  `samtools sort` for tools that need coordinate order.
