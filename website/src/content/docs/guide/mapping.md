---
title: Mapping reads
description: Map long reads with spearfish map, choose the preset for your read type, and change settings.
---

```sh
spearfish map transcripts.sfi reads.fastq.gz --preset ont -t 16 -o reads.tsv
```

`spearfish map` maps reads, unspliced, to a transcriptome index. To map to a genome with
introns, use `spearfish map-spliced` ([Mapping reads to a genome](/spearfish/guide/genome-mapping/)).

Reads can be FASTA or FASTQ, plain or compressed (gzip, bzip2, zstd); `-` reads standard
input. Direct RNA reads that spell uracil as `U` are handled directly.

## Outputs

Any combination of:

| Option | Output |
| --- | --- |
| `-o FILE` | TSV, one line per reported transcript ([Output](/spearfish/guide/output/)). The default, to standard output, when no output is given. |
| `--paf FILE` | PAF, the same hits ([PAF](/spearfish/guide/output/#paf-output)). |
| `--rad FILE` | RAD records for oarfish ([RAD](/spearfish/guide/output/#rad-output)). |

`-` sends the TSV or the PAF to standard output. Each run also writes a run record,
`<first output file>.meta.json`, or where `--meta` says ([Run records](/spearfish/guide/output/#run-records)).

## Presets

Choose the preset that matches how the reads were made. It sets the defaults of every other
setting. `ont` and `drna` can also be written `ont-cdna` and `ont-drna`, the names
`map-spliced` shows.

| Preset | Reads | What it sets |
| --- | --- | --- |
| `ont` (default) | ONT cDNA (PCR-cDNA and direct cDNA) | Both orientations; minimap2 `map-ont` scores; read ends aligned in uncompressed sequence; spans extended to the read ends; low-coverage rescue and rescue-level work for doubtful reads (see [Doubtful reads](#doubtful-reads)). |
| `drna` | ONT direct RNA | Sense orientation only; read ends in compressed sequence (no template-switch Gs to correct); shorter poly(A) tails recognized (10 bases); spans end at the outermost anchors. |
| `hifi` | PacBio HiFi (Kinnex, Iso-Seq) | Both orientations, the one ending in a poly(A) tail first; minimap2 `map-hifi` scores; read-end bands kept on the anchor diagonal; no rescue and no raw-base or exact-alignment comparisons of near ties (`--raw-mid`, `--orient-exact`), since accurate reads rarely need them; spans end at the outermost anchors. |
| `ont-fast`, `drna-fast`, `hifi-fast` | As the preset each is named for | That preset as spearfish 0.1.0 mapped it: every read with a chain is reported ([no read is rejected](/spearfish/guide/output/#mapped-or-not)), doubtful reads get no extra work, and near ties are compared as they were then. ONT cDNA reads map in about a fifth to a quarter less CPU time and 1.5 to 2 GB less memory, less accurately when reads have many errors; for direct RNA and HiFi reads the time is about the same. |

With every preset, a poly(A) tail at a read's 3′ end is found (a run of A's with at most one
other base) and trimmed before the read end is aligned, and isoforms whose annotated 3′ end lies
where the tail starts gain a few points (`--tail-bonus`). A read end also earns a few points
for aligning through to the read's end (`--end-bonus`); where one candidate's transcript ends
inside the read end and another's goes on, those points count only for reaching the read's end
within the shorter one, so a couple of unaligned bases after the read's true end do not favour
an isoform that continues (`--end-bonus-cut`, off in the `-fast` presets). When a read's two orientations align
almost equally well (sequence shared antisense, as with antisense isoforms or a pseudogene inside
another gene), the orientation that ends in the poly(A) tail is preferred (`--orient-tail`).
A tail counts with at most 80 read bases after it, or with up to 120 where it starts at the
hit transcript's 3′ end, as when a cDNA read kept its primer and sequencing adapter after the
tail (`--orient-tail-after`). Where the two orientations' best hits are one sequence on
opposite strands under the read, as with a short antisense isoform inside a longer one, they
are compared by exact local alignments of the whole read, so that what the read holds beyond
the shared sequence decides: bases one transcript has of its own, and the tail
(`--orient-same-exact`); a read end earns the end bonus there only where both transcripts reach
it (`--orient-same-end-cut`). By default the long-adapter tail and the exact comparison of such
pairs move only the quantification score, not the orientation or the mapping score
(`--orient-quant`; see [Mapping and quantification scores](/spearfish/concepts/scores/)). All
four are off in the `-fast` presets.
LCP parsing is not strand-symmetric, so a read's two orientations draw different seeds; both are
compared whenever the other orientation's best chain scores within 35% of the chosen one's
(`--orient-margin-rel`).

The `hifi` preset also uses the tail to save work (`--tail-first`). A read that ends in a
poly(A) tail of 20 bases or more in one orientation, and not in the other, is mapped in that
orientation first, and the other orientation is mapped only if the first one's best hit spans
less than 80% of the read. Most reads of a library that keeps its tails then need one
orientation, which is about a fifth less mapping work, and well under 1% of reads report a
different set of transcripts. Reads without such a tail are mapped in both orientations as
before, so a library whose tails were trimmed loses nothing and gains nothing.
`--no-tail-first` always maps both.

### Oriented reads

Some reads are oriented before they are mapped, so that every read is its transcript's sense
strand: Iso-Seq FLNC reads (`isoseq refine` orients them, and usually trims their tails), cDNA
reads turned by a tool that finds their primers, and direct RNA reads. For these,
`--strands fwd` is the setting to use with any preset (`drna` has it already): it maps one
orientation of every read, with or without a tail, where `--tail-first` saves the second
orientation only for reads that kept theirs. `--strands fwd` or `rev` takes precedence:
with one orientation mapped there is nothing for `--tail-first` to order, and it is off.

Use it only for reads that are oriented. A read of the other strand is not simply left
unmapped: if part of it matches some transcript in the mapped orientation (a gene on the
opposite strand, a repeat), that weak, partial hit is all the read has, and it is reported
when it passes `--min-score`. In a human cDNA library of both strands, about a third of the
reads of the other orientation are reported this way, each to a transcript it did not come
from.

A FASTA or FASTQ file does not say whether its reads were oriented, and a trimmed tail leaves
no trace, so spearfish does not guess. The mapping shows it: reads of both strands split about
evenly between `+` and `-`, and oriented reads map `+` nearly always. When both orientations
were mapped and at least 99% of the mapped reads map to one strand, the summary says so and
names the `--strands` value to use; the run record has the count (`forward` in
[`stats`](/spearfish/guide/output/#run-records)). Mapping the first hundred thousand reads of
a library is enough to find out:

```sh
head -n 400000 reads.fastq | spearfish map transcripts.sfi - --preset hifi -o /dev/null
```

## Doubtful reads

Most reads are settled by their base-level chain: it covers the read well, and the other
orientation has nothing close. The rest are mostly reads with many errors (10% and more), on
which few base-level seeds survive, so that the chain covers a small part of the read and a
paralog, a pseudogene or the other orientation can win by one seed. With the `ont` and `drna`
presets these reads get more work at the rescue level, whose seeds are shorter and denser:

- their best transcripts are chained again with rescue seeds (`--rescue-rechain`);
- they are seeded against the whole transcriptome, through a table of every transcript's runs
  of three consecutive rescue seeds, which names transcripts the base-level seeds never
  reached (`--rescue-global`);
- the other orientation is chained in the transcripts that share seeds, reverse-complemented,
  with the best hit (`--rescue-antisense`).

`--rescue-settled` sets how well a chain must cover its read for the read to skip all this.
The table, every transcript's rescue seeds (`--rescue-store`) and the transcripts' antisense
mates are read in place from the index, where `spearfish index` keeps them: about 1.5 GB of the
file for a human transcriptome, which is the memory these presets take over the `-fast` ones.
It is the file's own pages, which processes mapping against the same index share. With an
index that lacks them (built with `--no-rescue-tables`, or by spearfish 0.1.0) the table and
the seeds are made when mapping starts, which takes about half a second on 32 threads, and a
transcript's mates when a read first needs them; the peak is then about 1.4 GB higher.
`--no-rescue-global --no-rescue-store` gives most of the memory back, at some cost in
accuracy on high-error reads; `--no-rescue` turns the rescue off altogether, tables included.

## Changing settings

Every setting has a flag, and a flag you leave out keeps the preset's value; a preset's choices
are never overwritten by a generic default. On/off settings come in pairs, `--x` and `--no-x`
(`--rescue` turns the rescue on for HiFi reads, `--no-extend-ends` turns span extension off for
ONT reads). To see what a run will use:

```sh
spearfish map --preset hifi --extend-ends --print-params
```

prints every parameter as JSON. `spearfish map -h` lists the common settings; `--help` lists
all of them, with their defaults and a table of the settings that differ between presets.

Settings you may want to change:

| Option | Default | Meaning |
| --- | --- | --- |
| `-t, --threads` | all CPUs | Worker threads. |
| `--report-within` | `0.3` | Report transcripts scoring within this fraction of the read's best. Quantifiers usually keep a tighter set (95% of the best), so the default is generous. |
| `--min-score` | `36` | Report a read unmapped when its best chain scores under this for a 1,000-base read: no better than a chance match (see [Mapped or not](/spearfish/guide/output/#mapped-or-not)). `0` maps every read with a chain. |
| `--extend-ends`, `--no-extend-ends` | preset | Extend each reported span past its outermost anchors to where the read's alignment ends. Needed by models that use read positions, such as oarfish's truncation model. |
| `--extend-within` | `0.05` | Extend only hits within this fraction of the best score. |
| `--strands` | preset | Orientations mapped: `both`, `fwd` or `rev`. `fwd` for [oriented reads](#oriented-reads). |
| `--tail-first`, `--no-tail-first` | preset | Map the orientation that ends in a poly(A) tail first, and the other only when the first one's best hit spans less than `--tail-first-span` (0.8) of the read. Only with `--strands both`. |
| `--rescue`, `--no-rescue` | preset | Re-seed reads whose best chain covers less than half the read at a lower LCP level. Reads shorter than `--rescue-genes-len` (350 compressed bases) re-seed proportionally more candidate genes. |
| `--tail-trim`, `--no-tail-trim` | on | Trim poly(A) tails before aligning read ends. |
| `--tail-run` | preset | Shortest poly(A) tail recognized. |
| `--clip-ends`, `--no-clip-ends` | on | Clip read ends that don't align (adapters, primers). |

The remaining settings tune gene selection, chaining, the tie-break and the rescue; they are
listed under their headings in `--help`.

Where Linux has transparent huge pages always on, the allocator's memory uses them, and each
2 MB stretch that mapping touches is resident whole. If memory is tight, `MIMALLOC_ALLOW_THP=0`
in the environment turns that off, which lowers the peak by several hundred megabytes.

The general allocator is mimalloc, which spearfish starts with three of its settings changed
so that memory no thread is using does not stay resident: arena memory is committed when it is
first used, freed pages go back to the system at once, and a page's memory is committed as the
page fills. With 32 threads this lowers the peak by a few hundred megabytes and costs no
mapping time. mimalloc's environment variables take precedence, and
`MIMALLOC_ARENA_EAGER_COMMIT=2 MIMALLOC_PURGE_DELAY=10 MIMALLOC_PAGE_COMMIT_ON_DEMAND=0` gives
its own defaults back. This applies on Linux and macOS, to `map` and `map-spliced` alike.

`spearfish map` takes the mapper's small allocations (up to 8 KB) from memory that belongs to
each thread, instead of from the general allocator. Mapping a read makes a few hundred of
them and frees nearly all before the next read, so a thread stays in the same few pages.
Mapping takes about 3% less CPU time this way, and the output is the same. The cost is
memory: each thread's arena is 64 chunks of 64 KB, so the arenas hold at most 4 MB a thread
(and at most 1 GB, since up to 256 threads have an arena at a time; a thread whose arena is
full of live blocks, or that finds none free, goes to the general allocator). Where
transparent huge pages are always on, the general allocator's peak can rise by a few
megabytes a thread more; `MIMALLOC_ALLOW_THP=0` leaves only the arenas' share. The arenas
are there on 64-bit Linux and macOS; elsewhere mapping goes without them. With `-v`, the
summary says how many threads had an arena and how often a thread went without, and the run
record has the same counts (`bump_alloc`).

`--no-bump-alloc` turns the arenas off, for the lowest peak memory, on a small machine or
with many threads. `--bump-alloc` takes the largest allocation to serve this way as a value,
joined by `=`: `--bump-alloc=1KB`, or a number of bytes, up to 32 KB. 8 KB, the default and
what the option means without a value, was the best of the limits measured, so a value is
for trying another. `--bump-alloc=off` (or `none`) is the same as `--no-bump-alloc`. Of the
two options, the last one given counts.

## Messages

Progress and a summary go to standard error. `-q` shows errors only, plus the warning for an
index without gene groups ([Gene membership](/spearfish/guide/indexing/#gene-membership));
`-v` adds detail. On a terminal, a progress line shows the reads mapped so far.
