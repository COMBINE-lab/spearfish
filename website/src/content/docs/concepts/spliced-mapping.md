---
title: Spliced mapping
description: How spearfish maps a read to a genome with introns, stage by stage, and the intuition behind each stage.
---

A read from a spliced transcript matches the genome in pieces. Each exon matches one stretch,
and between two stretches the genome holds an intron the read does not: a hundred bases, or
several hundred thousand. Spliced mappers usually handle this with a base-level dynamic
program that is allowed a long, cheap gap, run between seed matches and often once for each
strand the transcript might be on.

spearfish starts from what the alignment is for. The tools that read spliced alignments use
the locus, the strand and the coordinates of the exon blocks. Most of a read's bases lie
inside exons, where nothing is in question once the exon has been found. What needs care is
small: the few bases around each junction, an occasional exon too short or too damaged to be
seeded, and the two ends of the read. So spearfish spends its time there, and aligns no base
across an intron.

## Seeds

The genome index holds **locally consistent parsing (LCP)** cores, the same seeds the
transcriptome mode uses ([Inside spearfish](/spearfish/concepts/inside/)). A core's
boundaries and label depend only on a small neighborhood of sequence, so a core inside an
exon is the same in the read and in the genome, and cores are sparse: a few per hundred
bases. That sparseness is what keeps a whole-genome index small and lookups few.

Two levels of core are used. The longer cores (level 3) are specific enough to point to a
place in a genome on their own. The shorter ones (level 2) survive more sequencing errors but
occur too often alone, so they are used in pairs of neighbors, and they recover reads and
exons whose longer cores were all broken by errors.

Seeds that occur very often come from repeats. They are left out of the index above one
count, and ignored while mapping above a lower one, with higher limits for reads that come
from a repeat family or would otherwise not map
([seed caps](/spearfish/guide/genome-tuning/#seeds-from-repeats---seed-cap---repeat-seed-cap---seed-cap-retry)).

## Candidate loci

A read's seed matches point to places in the genome. Matches from the same gene fall within
one stretch no longer than the gene; matches by chance are scattered. spearfish groups the
matches by region and strand and weighs each region by the read's seeds that hit it, each
counted once, so that a region with several copies of a repeat does not outweigh the place
the read came from. Only the heaviest regions go on
([`--max-loci`](/spearfish/guide/genome-tuning/#search-breadth---max-loci---max-chains)).

## Chains with introns

Within a region, the matches are chained: put in an order consistent on the read and on the
genome. Neighboring matches that lie on one diagonal belong to one exon and merge into a
block. Between blocks, a jump on the genome with almost no jump on the read is an intron, and
the chain's cost treats it as one: cheap, and nearly independent of its length up to
`--max-intron`. A jump on the read with none on the genome is not an intron, and is charged
like the insertion it would be.

The result is a short list of blocks, about one per exon, in the right order. The best chains
of a read are taken further
([`--max-chains`](/spearfish/guide/genome-tuning/#search-breadth---max-loci---max-chains)).

## Settling each junction

Two neighboring blocks tell roughly where an intron is: somewhere between the last seed of one
exon and the first seed of the next, a few dozen read bases at most. The exact boundary is
found from those bases alone. The read's bases after the left block are compared with the
genome going right from it, and the bases before the right block with the genome going left
from it. Every position where the read could switch from one side to the other is a
candidate junction, and each is charged its mismatches plus the cost of its splice site.

The splice-site cost is what makes the answer exact. Sequencing errors next to a junction
often leave several positions that fit the read equally well, a base or two apart. Real
introns almost always begin with GT and end with AG, so a candidate with those bases is free,
the rarer real kinds (GC..AG, AT..AC) cost a little, and anything else costs as much as
several mismatches. With an annotation, a known site is free whatever its bases, and a site
that is not known pays a little extra, more on a noisy read than on a clean one.

This work is proportional to the few read bases between two blocks. It does not depend on
the length of the intron.

## The transcript strand

The same costs give the strand. An intron reads GT..AG on the strand its gene is on, and
CT..AC on the other. A cDNA read may be either strand of its transcript, so spearfish prices
a chain's junctions both ways and keeps the cheaper reading: one pass, with no second
alignment for the other strand. A direct RNA read is the transcript itself, so only its own
strand is priced (`--preset ont-drna`).

## Exons the seeds missed

Sometimes the read has more bases between two blocks than a single junction explains. An
exon lies between them that no seed anchored, because it is short or because errors broke
its cores. spearfish notices this by the cost of the junction and searches the intron between
the two blocks for the missing exon. With an annotation, known exons and junctions there are
tried first. Otherwise the leftover read bases are looked up in the intron by short words and
checked against the genome there. The search is confined
to one intron and to a known number of read bases, which keeps it cheap and its false hits
rare ([`--exon-search-trigger`](/spearfish/guide/genome-tuning/#missed-exons---exon-search-trigger)).

## Read ends

Past the outermost seed, a read end either continues in the same exon, crosses one more
junction into a short terminal piece of exon, or is not part of the transcript at all: an
adapter, a primer or a poly(A) tail. spearfish extends the alignment while the read keeps
matching, recognizes a poly(A) tail and leaves it out, and accepts a junction beyond the last
seed only when enough bases support it for it to be right more often than not; the bar
depends on the kind of site and on whether the junction is known. What does not fit is
soft-clipped.

## Choosing among loci

A read from a gene with paralogs or a processed pseudogene produces a good chain at each
copy. To separate them, the exon blocks of each candidate are scored against the genome
(match 2, mismatch 6, gap 4 plus 2 per base) together with their junction costs, and the best
is the primary alignment. A processed pseudogene has the exons with no introns between them,
so a spliced read can match it end to end; the junction evidence and the base-level score
together decide.

Weak hits are filtered: a best hit that scores low and rests on a handful of seed matches is
kept only if it scores more than a chance match in a genome of that size would, and hits in
low-complexity or simple-repeat sequence are dropped
([weak best hits](/spearfish/guide/genome-tuning/#weak-best-hits---chance-anchors---few-anchors)).

## Mapping quality

The mapping quality is a fitted estimate of the chance that the locus is wrong, from the
number of seed matches, the bases covered, the lead of the best candidate over the second and
the number of candidates ([Output format](/spearfish/guide/genome-output/#mapping-quality)).

## Base-level alignment, when asked for

Everything above yields exon blocks. `--base-level edits` or `affine` then aligns the read
bases of each block to the genome bases of that block, one block at a time. The introns are
already settled, so this alignment never has to consider one.

## More detail

A manuscript describing the spliced mapper is in preparation. The thresholds named on this
page, and the constants that have no option, are listed in
[Tuning the thresholds](/spearfish/guide/genome-tuning/).
