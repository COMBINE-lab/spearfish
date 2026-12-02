---
title: Options reference (genome)
description: Every option of spearfish index --genome and spearfish map-spliced, with its default, its meaning and its name in the library and in Python.
---

This page lists every option of the two genome commands. The options that are thresholds of
the method have a short entry here and a full explanation, with advice on when to change
them, in [Tuning the thresholds](/spearfish/guide/genome-tuning/).

`spearfish map-spliced -h` shows the main options, and `--help` shows all of them with the
tuning options under their own heading.

## `spearfish index --genome`

```
spearfish index --genome [OPTIONS] --output <FILE> <FASTA>
```

| Option | Default | Meaning |
| --- | --- | --- |
| `<FASTA>` | required | The genome, plain or compressed (gzip, bzip2, zstd). |
| `-g`, `--genome` | | Build a genome index for `map-spliced`. Without it the FASTA is taken for transcripts. |
| `-o`, `--output FILE` | required | The index file; its manifest is also written as `FILE.json`. |
| `-t`, `--threads N` | 0 | Worker threads; 0 is every available CPU. |
| `--max-occ N` | 1000 | Leave out seeds that occur more often than this in the genome (repeats). Mapping never uses a seed with more copies than `--seed-cap-retry`, 1000 by default. |
| `-q`, `--quiet` | | Only report errors. |
| `-v`, `--verbose` | | More detail on standard error; repeat for more. |

See [Building a genome index](/spearfish/guide/genome-indexing/).

## `spearfish map-spliced`

```
spearfish map-spliced [OPTIONS] <INDEX> <READS>
```

| Argument | Meaning |
| --- | --- |
| `<INDEX>` | A genome index built by `spearfish index --genome`. |
| `<READS>` | FASTA or FASTQ, plain or compressed (gzip, bzip2, zstd); `-` reads standard input. |

### Input and output

| Option | Default | Meaning |
| --- | --- | --- |
| `-t`, `--threads N` | 0 | Worker threads; 0 is every available CPU. |
| `--paf FILE` | standard output, when no output is named | PAF output; `-` is standard output. |
| `--sam FILE` | | SAM output; `-` is standard output. |
| `--bam FILE` | | BAM output, unsorted, with a read's records together; `-` is standard output. |
| `--bam-level N` | 1 | BAM compression level, 0 (none) to 9. |
| `--no-unmapped` | off | Leave reads that do not map out of SAM and BAM. PAF never has them. |
| `--no-qualities` | off | Leave base qualities out of SAM and BAM: smaller files, written faster. FASTA reads have none. |
| `--meta FILE` | `<first output file>.meta.json` | Where to write the run record. Without it, no record is written when no output is a regular file. |
| `--batch-size N` | 32 | Reads handed to a worker thread at a time. Output is the same for any value; there is rarely a reason to change it. |
| `--bump-alloc[=SIZE]` | on | Take the mapper's small allocations from per-thread arenas: less CPU time for a few megabytes of memory per thread, and the same output. A size is the largest allocation the arenas serve (8KB without one, at most 32KB). |
| `--no-bump-alloc` | | Take every allocation from the general allocator: a lower peak memory, for more CPU time. |
| `-q`, `--quiet` | | Only report errors. |
| `-v`, `--verbose` | | More detail on standard error; repeat for more. |

Any combination of `--paf`, `--sam` and `--bam` can be given; at most one of them can be
standard output. See [Output format](/spearfish/guide/genome-output/).

### Mapping

| Option | Default | Meaning |
| --- | --- | --- |
| `--preset NAME` | `ont-cdna` | Read type: `ont-cdna` (ONT cDNA, either strand of the transcript), `ont-drna` (ONT direct RNA, the transcript's sense strand) or `hifi` (PacBio; as `ont-cdna`). `ont` and `drna` are accepted for the first two. |
| `-a`, `--annotation FILE` | none | Known transcripts (GTF, GFF3 or BED12) or known introns (a BED file with one intron per line and the strand in column 6), plain or compressed. Their splice sites, junctions and exons are preferred where a read fits them; junctions outside them are still found. |
| `--secondary N` | 0 | Report up to N secondary alignments per read. |
| `--base-level LEVEL` | `blocks` | How much of an alignment to compute: `blocks` (exon blocks only), `edits` (each block aligned with the fewest edits), `affine` (each block aligned with affine gap costs). |
| `--sensitive` | off | Search wider for each read's place: more chains per read and weak candidates kept longer. More reads placed and fewer misplaced, most of all among near-identical copies; slower. |
| `--max-intron BASES` | 200000 | Longest intron. Seed matches further apart on the genome are not joined. |
| `--min-splice-score SCORE` | 100 | An aligned hit scoring below this is dropped, unless it rests on enough seed matches (see `--chance-anchors`, `--few-anchors`). A matched base scores 2. |
| `--noncanonical-cost COST` | 26 | Cost of a splice site that is none of GT, GC or AT at the start with AG or AC at the end, and not in the annotation. A mismatch costs 6. |
| `--novel-site-cost CLEAN,NOISY` | 5,20 | With an annotation: the extra cost of a splice site that is not in it, on a clean read and on a noisy one. One value sets both. Higher holds reads to known sites. |
| `--short-introns WHEN` | `auto` | Whether a skip of `--min-intron` to `--sure-intron` bases that is not a known intron can be reported as an intron: `auto` (yes without an annotation; with one, only if 1% or more of its introns are that short), `always`, `never`. |

See [Mapping reads](/spearfish/guide/genome-mapping/) for presets, annotations, base-level
alignment and secondary alignments, and
[Tuning: main settings](/spearfish/guide/genome-tuning/#main-settings) for the last five.

### Tuning

These are thresholds of the method. Their defaults were fitted together to data; change one
when you have a way to measure the effect.

| Option | Default | Meaning |
| --- | --- | --- |
| `--min-intron BASES` | 40 | A skip on the genome shorter than this between two seed matches is a deletion, not an intron. No effect below 30. |
| `--sure-intron BASES` | 60 | A skip of at least this many bases is always an intron. A shorter one is an intron only if it is a known intron or `--short-introns` allows it. |
| `--gc-ag-cost COST` | 11 | Cost of the GC end of a GC..AG intron. |
| `--at-ac-cost COST` | 14 | Cost of each end of an AT..AC intron. |
| `--splice-flank-cost COST` | 5 | Cost of a GT not followed by A or G, and of an AG not preceded by C or T. Breaks ties between sites a base or two apart. |
| `--known-site-flank-cost COST` | 5 | With an annotation: the cost, on a noisy read, of a known site with unusual bases that has another known site of the same kind within 30 bases. 0 makes every known site free. |
| `--seed-cap N` | 64 | Seeds with more copies in the genome than this are not used. |
| `--repeat-seed-cap N` | 256 | The seed cap for a read from a repeat (a third or more of its seeds over `--seed-cap`). |
| `--seed-cap-retry N` | 1000 | The seed cap of a last attempt on a read that got no hit. |
| `--max-loci N` | 8 | Regions of the genome chained per read. |
| `--max-chains N` | 12 (32 with `--sensitive`) | Chains built into alignments per read. |
| `--chance-anchors N` | 4 | A best hit under `--min-splice-score` on at most this many seed matches must score more than a chance match would. 0 turns the test off. |
| `--few-anchors N` | 8 | Such a hit on more seed matches than `--chance-anchors` and at most this many must score above zero; on more it is kept. |
| `--exon-search-trigger N` | 16 | Junction cost per read base, in 64ths, from which unexplained read bases are searched for a missed exon. Lower searches more often and is slower. |
| `--no-pair-seeds` | off | Use pairs of shorter seeds only for reads the main seeds anchor weakly: faster on accurate reads, loses a little on noisy ones. |

Each has a section in [Tuning the thresholds](/spearfish/guide/genome-tuning/#tuning-settings),
which also lists the [constants that have no option](/spearfish/guide/genome-tuning/#what-stays-fixed).

## Units

Costs and scores share one scale. A matched base scores 2. Relative to a match, a mismatch
costs 6, opening a gap costs 4 and each gap base costs 2. All costs are whole numbers from 0
to 255.

## The same settings in the library and in Python

Every mapping setting is a field of `spearfish::genome::SpliceOptions` in Rust and a keyword
of `spearfish.SplicedMapper` in Python, under the option's name with underscores. A few
differ in form:

| Command line | Library field, Python keyword |
| --- | --- |
| `--preset ont-drna` | `SpliceOptions::preset(Preset::Drna)`; in Python the second argument, `"ont-drna"`. It sets `sense_reads`. |
| `-a FILE` | `GenomeIndex::load_annotation(path)`; in Python `GenomeIndex.load(path, annotation=FILE)`. The annotation belongs to the loaded index, not to the mapper. |
| `--secondary N` | `max_hits` = N + 1; Python also takes `secondary=N`. |
| `--min-splice-score S` | `min_score` |
| `--novel-site-cost A,B` | `novel_site_cost` = A and `novel_site_cost_noisy` = B |
| `--no-pair-seeds` | `pair_seeds = false` |
| `--base-level affine` | `base_level`; in Python `base_level="affine"` |
| `--no-qualities`, `--no-unmapped` | arguments of the file writers; in Python `map_file(..., qualities=False, unmapped=False)` |
| every other option | the option's name with underscores: `--max-intron` is `max_intron` |

In Python, `spearfish.SPLICE_SETTINGS` lists the keywords and `mapper.options` shows the
values in use. The run record (`*.meta.json`) holds the value of every setting under the same
names, in `parameters`.
