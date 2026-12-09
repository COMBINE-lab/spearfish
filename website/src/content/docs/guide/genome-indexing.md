---
title: Building a genome index
description: Index a genome for spliced mapping with spearfish index --genome.
---

```sh
spearfish index --genome genome.fa.gz -o genome.sfg -t 16
```

`--genome` (`-g`) says that the FASTA is a genome. Without it, `spearfish index` takes the
FASTA for transcripts and builds a transcriptome index
([Building an index](/spearfish/guide/indexing/)). The two kinds of index are different
files: `map-spliced` reads a genome index, `map` a transcriptome index, and each refuses the
other's and names the command to use. The extension is yours to choose; these pages write
`.sfg` for a genome index and `.sfi` for a transcriptome index.

## Input

The FASTA can be plain or compressed (gzip, bzip2, zstd). A sequence's name is its header up
to the first white space, and these are the names that appear in the output and that an
annotation must use. Runs of `N` are kept as positions and hold no seeds. Lower-case
(soft-masked) sequence is indexed like any other.

Include what you want reads to be able to map to. For human, the primary assembly with its
unplaced scaffolds is the usual choice. Alternate haplotypes and patches add near-identical
copies of genes, which lower mapping qualities there. If the sample has spike-ins, add their
sequences to the FASTA before indexing.

The total length may be up to 4.29 Gbp.

## No annotation in the index

The index needs no annotation and stores none. Known transcripts are given when mapping
(`map-spliced -a`), so one index serves every annotation, every preset and every run.

## Options

| Option | Default | Meaning |
| --- | --- | --- |
| `-g`, `--genome` | | The FASTA is a genome: build a genome index. |
| `-o`, `--output FILE` | required | The index file. Its manifest is also written as `FILE.json`. |
| `-t`, `--threads N` | 0 (every CPU) | Worker threads. |
| `--max-occ N` | 1000 | Leave out seeds that occur more often than this in the genome. |
| `--dna-max-occ N` | 5000 | Keep seeds with up to this many occurrences for `map-dna`, which places reads from repeats by them (`map-spliced` uses those up to `--max-occ`). A lower value makes a smaller index. |
| `-q`, `-v` | | Less or more on standard error. |

The other options of `spearfish index` (`--t2g`, `--infer-genes`, `--scheme` and so on)
belong to transcriptome indexes and do not apply with `--genome`.

### `--max-occ`

A seed with thousands of copies comes from a repeat. It says almost nothing about where a
read is from, and storing every copy would make the index larger. Seeds with more than
`--max-occ` copies are left out. Mapping uses seeds with at most 64 copies for most reads
and up to 1000 for a read that would otherwise go unmapped
([`--seed-cap-retry`](/spearfish/guide/genome-tuning/#seeds-from-repeats---seed-cap---repeat-seed-cap---seed-cap-retry)),
so the default keeps everything mapping can use. Lower it for a smaller index of a
repeat-rich genome when reads from repeat families do not matter. Raise it, together with
`--seed-cap-retry`, only if such reads matter enough to pay for.

## Size and time

A human genome index is about 10 GB and builds in a few minutes at most on a multi-core
machine; peak memory while building is close to the size of the index. The index is
memory-mapped when mapping, so several runs on one machine share one copy in memory.

## What is in an index

```sh
spearfish inspect genome.sfg
```

prints what the file holds and what built it: the kind (`genome`), an identifier
(`index_id`), the spearfish version and command line that built it, the input FASTA, the
number of sequences and bases, `--max-occ`, and the size of each section. The same manifest
is in `genome.sfg.json`. Every `map-spliced` run copies the index's identifier and manifest
into its run record, so an output file can be traced to the index and the genome behind it.

`spearfish doctor --index genome.sfg` checks that this build can read the index.

An index is tied to the index format, not to the spearfish version: a newer spearfish reads
it as long as the format version is the same, and says so clearly when it is not.

## From the library and from Python

```rust
use spearfish::genome::GenomeIndex;
let index = GenomeIndex::open("genome.sfg".as_ref())?;
```

```python
import spearfish
genome = spearfish.GenomeIndex.build("genome.fa.gz", output="genome.sfg")
genome = spearfish.GenomeIndex.load("genome.sfg")
```

See [Using the library](/spearfish/guide/library/#spliced-mapping-to-a-genome).
