---
title: Tuning the thresholds
description: The settings of spearfish map-spliced that a user can change, what each one does, when to change it, and which constants stay fixed.
---

`spearfish map-spliced` needs no tuning for human, mouse, fly or zebrafish reads from current
ONT and PacBio chemistries: its thresholds were fitted to such data and the defaults are the
values the published benchmarks used. This page is for the cases the defaults were not fitted
to, such as a genome with unusual introns, an annotation you trust more or less than usual, or
a run where you would trade time for sensitivity.

The settings come in three groups.

- **Main settings** appear in `spearfish map-spliced -h`. They express something about your
  genome, your annotation or your goal that the mapper cannot know.
- **Tuning settings** appear only in `spearfish map-spliced --help`, under their own heading.
  They are thresholds of the method. Change them when you have a way to measure the effect.
- **Fixed constants** have no option. They are listed at the end with the reason.

Every setting is also a field of `SpliceOptions` in the Rust library and a keyword of
`SplicedMapper` in Python, under the option's name with underscores (`--sure-intron` is
`sure_intron`). The run record (`*.meta.json`) holds the value of every one of them, so a run
with changed settings says so.

:::caution
The defaults were fitted together. The mapping-quality model in particular was fitted to
alignments made with the default settings, so after a change to the costs or to the hit
filter a mapping quality no longer means exactly what
[Output format](/spearfish/guide/genome-output/#mapping-quality) says. Check a changed setting on reads whose origin you know before relying on it.
:::

## Units

Costs and scores share one scale. A matched base scores 2. Relative to a match, a mismatch
costs 6, opening a gap costs 4 and each gap base costs 2. A splice-site cost of 26 is thus
worth about four mismatches: the read must fit the genome that much better through an unusual
site than through the best usual one for the unusual site to win. All costs are whole numbers
from 0 to 255.

## Main settings

| Option | Default | In one line |
| --- | --- | --- |
| `--max-intron BASES` | 200000 | longest intron |
| `--min-splice-score SCORE` | 100 | least score of a reported alignment |
| `--sensitive` | off | wider search for each read's place |
| `--noncanonical-cost COST` | 26 | cost of a splice site with unusual bases |
| `--novel-site-cost CLEAN,NOISY` | 5,20 | with an annotation, extra cost of a site that is not in it |
| `--short-introns WHEN` | auto | whether an unannotated skip of 40 to 59 bases can be an intron |

### `--max-intron`

Two seed matches further apart on the genome than this are never joined into one alignment.
The default covers nearly all introns of mammals. Raise it for a genome with longer introns
or to follow a few very long ones; the search then has more candidate regions per read and
takes somewhat longer. Lower it for a compact genome (20,000 is plenty for yeast and most
fungi): fewer chance joins across neighbouring genes, and a little less time.

### `--min-splice-score`

An alignment that was scored and scores below this is dropped. At 2 per matched base, 100 is
about 50 matched bases net of errors. A read's best alignment below it can still be reported
when it rests on enough seed matches (see `--chance-anchors` and `--few-anchors` below). Raise
it to drop short and poor alignments, for instance when reads from another species
contaminate the sample. Lower it to keep alignments of short reads or fragments; expect more
reads placed by chance, with low mapping quality.

### `--sensitive`

Builds more candidate chains per read (32 in place of 12), keeps weak candidates longer, and
gives weakly anchored reads a second, wider look. It places a few more reads and misplaces
fewer, most of all where a genome has many near-identical copies of a gene, and takes
noticeably more time. Use it when the placement among paralogs matters more than speed.

### `--noncanonical-cost`

An intron starts with GT and ends with AG in about 99% of cases in most eukaryotes. The
mapper prices a splice site by its bases: GT and AG are free, the GC of a GC..AG intron and
the ends of an AT..AC intron cost a little (see the tuning settings), and any other site
costs `--noncanonical-cost`. The cost stops sequencing errors beside a junction from moving it
onto bases that are no splice site. A site of the annotation is free whatever its bases.

Lower it (to 10 or 15) when unusual introns are of interest and common: some protists and
fungi, viral transcripts, or samples where editing or structural variants create them. Expect
more wrong junctions on noisy reads. Raise it to make the mapper report unusual sites only
when the read leaves no doubt. Independently of this cost, a new junction at the very end of
a read is refused when a site is of no known kind, since those are right too rarely.

### `--novel-site-cost`

With an annotation (`-a`), a known splice site costs nothing (but see
`--known-site-flank-cost` below) and any other site costs its bases plus this. Two values are given because the right amount depends on the read. On a
read that matches the genome well, a new site a few bases from a known one is plain to see,
and the cost must stay low for it to be found (the first value). On a noisy read, errors
beside the junction make a wrong site a few bases away fit as well as the known one, so the
cost rises to the second value as fewer of the read's bases are covered by seed matches. One
value sets both.

Raise both (for example `15,40`) when you trust the annotation and want reads held to it, as
for quantification against a well-annotated genome. Lower both (`0,5`, or `0`) when the
annotation is a rough guide, as for a draft annotation or one lifted over from another
species, or when finding new splice sites is the point of the run. At `0` the annotation
still makes its own sites free and still supplies known exons and introns to the searches for
missed exons.

### `--short-introns`

A skip of a few dozen bases on the genome is either a short intron or a deletion in the
read, and the read's bases cannot tell which. In human and mouse almost no intron is under
60 bases, so such a skip is a deletion. In fly a sixth of all introns are that short. A
known intron is always reported as one. For a skip from `--min-intron` (40) up to
`--sure-intron` (60) that is not a known intron, this setting decides:

- `auto` (default): without an annotation, report it as an intron when it has GT or GC at one
  end and AG at the other. With an annotation, do so only if at least 1% of the annotated
  introns are that short; otherwise it is a deletion.
- `always`: report it as an intron when it has those ends, whatever the annotation says.
- `never`: it is a deletion.

Use `always` when an annotation of a short-intron genome is too sparse to reach the 1%.
Use `never` when you know the genome has no such introns and a tool downstream would be
misled by the few that `auto` reports without an annotation. On simulated human reads the
two give nearly the same result, so `auto` is safe there.

## Tuning settings

| Option | Default | In one line |
| --- | --- | --- |
| `--min-intron BASES` | 40 | shortest skip that can be an intron |
| `--sure-intron BASES` | 60 | from here on a skip is always an intron |
| `--gc-ag-cost COST` | 11 | cost of the GC end of a GC..AG intron |
| `--at-ac-cost COST` | 14 | cost of each end of an AT..AC intron |
| `--splice-flank-cost COST` | 5 | cost of a GT or AG with an unusual neighbouring base |
| `--known-site-flank-cost COST` | 5 | with an annotation, cost on a noisy read of a known site with unusual bases beside another known site |
| `--seed-cap N` | 64 | seeds with more copies in the genome are not used |
| `--repeat-seed-cap N` | 256 | the same for a read from a repeat |
| `--seed-cap-retry N` | 1000 | the same for a last attempt on an unmapped read |
| `--max-loci N` | 8 | regions of the genome chained per read |
| `--max-chains N` | 12 (32 with `--sensitive`) | chains built into alignments per read |
| `--chance-anchors N` | 4 | weak best hits on this many seed matches or fewer must beat chance |
| `--few-anchors N` | 8 | weak best hits on this many or fewer must score above zero |
| `--exon-search-trigger N` | 16 | how poor a junction must be before a missed exon is sought |
| `--no-pair-seeds` | off | pairs of short seeds only for weakly anchored reads |

### Intron length: `--min-intron`, `--sure-intron`

`--min-intron` is the shortest skip between two seed matches that is treated as a junction
while a read is mapped. `--sure-intron` is the length from which a skip is reported as an
intron without further evidence; between the two, `--short-introns` applies. For a genome
whose introns are mostly shorter than 60 bases you can lower `--sure-intron` to the length
at which its introns become common. Skips under 30 bases are always written as deletions,
so `--min-intron` has no effect below 30.

### Splice-site costs: `--gc-ag-cost`, `--at-ac-cost`, `--splice-flank-cost`

GC..AG introns are about 1% of introns, and AT..AC introns (spliced by the minor
spliceosome) are rarer. Each costs less than an arbitrary site and more than GT..AG. The
ends of an AT..AC intron are priced one at a time, so a low `--at-ac-cost` also makes GT..AC
and AT..AG cheap, which are not introns; keep it well above `--gc-ag-cost`. The flank cost
is small and applies to a GT not followed by A or G and to an AG not preceded by C or T,
which are less common at real sites; it breaks ties between sites a base or two apart. Set
it to 0 for a genome whose sites do not show that preference.

The code that recognizes kinds of site (for `--short-introns` and for junctions at read
ends) does not depend on these costs, so changing them changes prices and nothing else.

### Neighbouring known sites: `--known-site-flank-cost`

Many genes have two annotated splice sites a few bases apart, each used by a different
isoform. Both are known, so both would be free, and only the read's bases next to the
junction would choose between them. On a noisy read one error there is enough to move the
junction onto the neighbour, and the read then fits an isoform it did not come from. A
quantifier downstream gives such reads to transcripts that are not expressed.

The site with the usual bases (GT followed by A or G, AG preceded by C or T) is the right
one much more often. So a known site whose bases would cost something at an unknown site
keeps that cost, up to this value, in one case only: another known site of the same side
(left or right end of an intron) lies within 30 bases. The cost grows from nothing on a
clean read to the full value on a noisy one (88% and 75% of the read's bases under seed
matches), and it does not apply past the last seed match at a read end, where a known intron
that costs more would lose to clipping the end.

On simulated human and mouse nanopore reads this raises the share of reads with every
junction right by a few tenths of a point to nearly a point; on accurate reads and on fly
and zebrafish reads it changes next to nothing. Set it to `0` to make every known site
free. Raising it past `--splice-flank-cost` changes little, since no site pays more than its
bases would cost.

### Seeds from repeats: `--seed-cap`, `--repeat-seed-cap`, `--seed-cap-retry`

A seed that occurs many times in the genome says little about where a read is from and
costs time for every copy. Seeds with more than `--seed-cap` copies are left out. Three
kinds of read get a higher cap. A read with a third or more of its seeds over the cap comes
from a repeat family, and it is mapped with `--repeat-seed-cap` so that every copy keeps its
seeds on both strands. A read that the first pass anchors weakly is seeded again with pairs
of shorter seeds, under the higher of the two caps. A read with no hit at all gets a last
attempt with `--seed-cap-retry`.

Raise the caps for a genome that is mostly repeats (many plants) if reads from repeat
families matter to you; time rises with the caps, steeply for such reads. Lower them to save
time when only unique genes matter.

### Search breadth: `--max-loci`, `--max-chains`

A read's seeds point to regions of the genome. The `--max-loci` heaviest regions are
chained, and the best `--max-chains` chains are built into alignments, which is where most
of the time goes. A read from a gene with more near-identical copies than these limits may
have its true copy left out. Raising `--max-loci` to 12 or 16 is the first thing to try for
a genome with large gene families when `--sensitive` is not enough; time grows mostly for
the reads that have that many candidates. `--max-chains` replaces the value that
`--sensitive` would choose.

### Weak best hits: `--chance-anchors`, `--few-anchors`

A noisy read at its true place can score under `--min-splice-score`, and so can a read that
is not from this genome at a place it matches by chance. When a read's best alignment
scores under the minimum, the number of seed matches it rests on decides.

- On three or fewer it is dropped.
- On more than three and at most `--chance-anchors`, it must score what a chance match
  would: the number of bits it takes to name a place in the genome and a place in the read,
  plus 24 for each intron. For a 1,000-base read and the human genome that is about 42.
- On more, up to `--few-anchors`, it must score above zero.
- On more than `--few-anchors` it is kept whatever its score.

Raise both to be stricter with poor alignments, for instance when reads of another species
are in the sample. Set `--chance-anchors 0` to drop the chance test. These rules apply only
to hits under the minimum score, so they do not touch well-mapped reads.

### Missed exons: `--exon-search-trigger`

When the read bases between two anchored exons fit a single junction poorly, the mapper
searches the intron for an exon that the seeds missed. The trigger is the junction's cost
per read base, in 64ths, above which it searches. Lower it to search more often (more short
exons found, more time); raise it to search less. A read whose junctions all cost more than
the trigger is noisy throughout, and the bar rises with it.

### `--no-pair-seeds`

By default every read is seeded with pairs of shorter seeds as well as the main ones, which
reads with many errors need. With this option only reads the main seeds anchor weakly get
them. It saves time on accurate reads (HiFi) and loses a little on noisy ones.

## What stays fixed

These have no option. Changing one alone would break something that was fitted or built
around it.

| Constant | Value | Why it is fixed |
| --- | --- | --- |
| Alignment costs | match 2, mismatch 6, gap 4 + 2 per base | every threshold on this page is in these units, and the fast kernels hold them in 16 bits |
| Seeds | LCP cores of levels 2 and 3 | fixed when the index is built |
| Mapping-quality model | fitted coefficients | fitted to simulated reads of three species with the defaults above |
| Poly(A) tail | a run scoring 12 at +1 per A, −3 per other base | tails vary little between protocols |
| Read-end junction margins | 2 to 32 by kind of site and intron length | fitted so that a junction past the last seed is right more often than not |
| Clean and noisy reads | 88% and 63% of read bases under seed matches | the two ends of the `--novel-site-cost` scale |
| Neighbouring known sites | within 30 bases; full cost at 75% of read bases under seed matches | when `--known-site-flank-cost` applies |
| Short-intron share | 1% of annotated introns | what `--short-introns auto` tests; the option overrides it |
| Share of repeat seeds | a third | what makes a read "from a repeat"; `--repeat-seed-cap` sets what follows |
| Cuts on weak candidates | fractions of the best region's weight and the best chain's score | set as a group by `--sensitive` |
| Low-complexity filter | 35% of possible 3-mers | removes hits on simple sequence; not dependent on the genome |
| Simple-repeat filter | two bases make up 70% of a weak, partial hit | removes hits of unrelated reads on microsatellites; a read from a repeat aligns well and is kept |
| Missed-exon searches | word length, edits allowed, span searched | internal to the searches; `--exon-search-trigger` decides when they run |
| Shortest reported intron | 30 bases | below this a skip cannot be told from a deletion by any rule here |

If a fixed constant stands in the way of your data, that is worth an
[issue](https://github.com/COMBINE-lab/spearfish/issues): it may mean the constant should
depend on something it does not yet.
