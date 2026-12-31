//! Spliced mapping of one read: seed, pick loci, chain across introns, place junctions.
//!
//! Nothing here aligns across an intron or through an exon's interior. Level-3 cores give
//! anchors; anchors are grouped into loci and chained with a cost that lets the reference
//! skip ahead cheaply; consecutive chain anchors that the reference separates by more than
//! `min_intron` become a junction, and each junction is placed by a small banded edit
//! distance from both sides of the read bases between the two anchors.

#[cfg_attr(
    not(any(target_arch = "x86_64", target_arch = "aarch64")),
    allow(unused_imports)
)]
use lcp_core::simd::Level;
use seeds::BaseSeeder;

use crate::gap::{self, CLIP, Hop, ReadView, Solved, View};
use crate::index::{GenomeIndex, L2_SPEC, L3_SPEC, code};
#[cfg_attr(
    not(any(target_arch = "x86_64", target_arch = "aarch64")),
    allow(unused_imports)
)]
use crate::rows;

#[derive(Clone, Debug)]
pub struct MapOptions {
    /// Seeds with more occurrences than this are not used.
    pub cap: usize,
    /// The cap for a second attempt when a read gets no hit.
    pub cap_retry: usize,
    pub max_intron: u32,
    /// A reference skip of at least this many bases between two chained anchors is a junction.
    pub min_intron: u32,
    /// Loci chained per read (best seed weight first).
    pub max_loci: usize,
    /// Only forward-strand transcripts (direct RNA): the read is the transcript's sense strand.
    pub forward_only: bool,
    /// Seed noisy reads with pairs of level-2 cores as well as level-3 cores from the start
    /// (otherwise only reads that level 3 anchors weakly get them, in a second pass).
    pub pairs: bool,
    /// Junction cost per read base (times 64) above which the solver looks for missed exons,
    /// unless the read's own junctions usually cost more.
    pub trigger_x64: u32,
    /// Hits that were aligned and score below this are dropped.
    pub min_score: i32,
    /// Keep each hit's chained seed matches (for the base-level alignment, which then only has
    /// to align between them).
    pub keep_seeds: bool,
    /// A wider search: more chains per read, lower cuts for weak candidates. Slower.
    pub sensitive: bool,
    /// What a splice site costs by its bases, when it is not a known one: a GT or AG whose
    /// neighbouring base is not the usual one, the GC of a GC..AG intron, either end of an
    /// AT..AC intron, and any other site. GT and AG with the usual neighbour are free.
    pub flank_cost: u16,
    pub gc_ag_cost: u16,
    pub at_ac_cost: u16,
    pub noncanonical_cost: u16,
    /// Cost of a splice site unknown to the annotation, when one was given (on top of its
    /// bases): on a clean read, and the most on a noisy one. Errors next to a junction make an
    /// unknown site a few bases from a known one fit as well as it, the more often the noisier
    /// the read; on a clean read a new site next to a known one is plain to see and must stay
    /// cheap.
    pub novel_site_cost: u16,
    pub novel_site_cost_noisy: u16,
    /// Cost, on a noisy read, of a known site whose bases would cost something were it unknown
    /// (at most this, and never more than they would), when another known site of the same
    /// side lies within `KNOWN_RIVAL_REACH` bases; nothing on a clean read, and nothing
    /// at a read end. Between two known sites a few bases apart only the read's edits decide
    /// otherwise, and an error next to the junction then moves it onto the neighbour: the
    /// site with the usual neighbouring bases is the right one far more often. 0: every
    /// known site is free.
    pub known_site_flank_cost: u16,
    /// Skips shorter than this are reported as deletions in the end, unless their ends are
    /// those of an intron: among real human and mouse reads' skips of 30 to 59 bases next to
    /// none is a known intron (they are bases the read lacks). Until a hit is chosen they
    /// stay junctions, priced as such.
    pub sure_intron: u32,
    /// Whether a skip under `sure_intron` with intron ends (GT or GC, and AG) is taken for an
    /// intron when it is not a known one. `None`: yes without an annotation, and with one
    /// when at least 1% of its introns are that short.
    pub short_introns: Option<bool>,
    /// Chains built into hits per read, at most (`None`: 12, or 32 in a sensitive search).
    pub max_chains: Option<usize>,
    /// Seed cap for a read a third or more of whose seeds are over `cap`.
    pub repeat_cap: usize,
    /// A best hit under `min_score` is kept only on evidence that it is no chance match. On
    /// this many anchors at most, its alignment must score what a chance match of the read
    /// in the genome scores (0: no such floor) ...
    pub chance_anchors: u32,
    /// ... and on this many at most, more than nothing. A hit on more anchors is kept
    /// whatever its score: a noisy read at its own locus can score below zero.
    pub few_anchors: u32,
}

impl Default for MapOptions {
    fn default() -> Self {
        MapOptions {
            cap: 64,
            cap_retry: 1000,
            max_intron: 200_000,
            min_intron: 40,
            max_loci: 8,
            forward_only: false,
            pairs: true,
            trigger_x64: 16,
            min_score: 100,
            keep_seeds: false,
            sensitive: false,
            flank_cost: FLANK,
            gc_ag_cost: SEMI,
            at_ac_cost: ATAC,
            noncanonical_cost: NONCANON,
            novel_site_cost: 5,
            novel_site_cost_noisy: 20,
            known_site_flank_cost: FLANK,
            sure_intron: 60,
            short_introns: None,
            max_chains: None,
            repeat_cap: 256,
            chance_anchors: 4,
            few_anchors: 8,
        }
    }
}

/// One aligned block: read `[qs, qe)` (in the mapped orientation) against genome `[ts, te)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Block {
    pub qs: u32,
    pub qe: u32,
    pub ts: u32,
    pub te: u32,
}

#[derive(Clone, Debug)]
pub struct SplicedHit {
    /// The read maps as its reverse complement.
    pub reverse: bool,
    /// Blocks in genome order, on the concatenated axis; read coordinates are those of the
    /// mapped orientation.
    pub blocks: Vec<Block>,
    /// Transcript strand from the splice sites: `+`, `-`, or `.` when there is no evidence.
    pub tx_strand: u8,
    pub score: i32,
    pub anchors: u32,
    /// Alignment cost summed over the placed junctions and read ends.
    pub edits: u32,
    pub primary: bool,
    /// One letter per junction, in genome order, saying how it was made (for diagnosis).
    pub origins: Vec<u8>,
    /// The chained seed matches as (read position, genome position, length), in chain order;
    /// empty unless [`MapOptions::keep_seeds`]. They are where the chain was built from, not
    /// part of the result: a block need not hold them, nor they match base for base.
    pub seeds: Vec<(u32, u32, u16)>,
    /// On a read's best hit: the places that passed the cuts for a candidate but were not
    /// looked at, because of the limits on loci and chains per read. One of them may be where
    /// the read came from.
    pub unseen: u32,
    /// The model's own estimate of the mapping quality (-10 log10 of the chance that the hit
    /// is misplaced), set on the best hit of a read; the reported quality is this value
    /// compressed below 26.
    pub calibrated: u8,
}

#[derive(Clone, Copy, Debug)]
struct Anchor {
    t: u32,
    q: u32,
    ql: u16,
    tl: u16,
    /// Read offsets, from `q`, of the end of the core's first homopolymer run and of the start
    /// of its last one. A run at a core's edge can continue into the next exon in the read but
    /// not in the genome, so only the points inside these runs correspond exactly.
    q_in: u16,
    q_out: u16,
    w: f32,
}

/// Per-thread working memory.
#[derive(Default)]
pub struct Scratch {
    codes: [Vec<u8>; 2],
    hits: Vec<Anchor>,
    /// Scratch of the hit sort: keys, and the hits in their new order.
    hit_keys: Vec<u64>,
    /// Pairs of level-2 cores as seeds, per orientation, once they were asked for.
    pair_seeds: [Vec<L2Seed>; 2],
    pairs_done: [bool; 2],
    hits_sorted: Vec<Anchor>,
    templates: Vec<Anchor>,
    /// Scratch of the listing of loci.
    runs: Vec<(u64, u32)>,
    chaining: ChainBufs,
    chain: Vec<u32>,
    g1: Vec<u8>,
    e1: Vec<u16>,
    e2: Vec<u16>,
    etmp: Vec<u16>,
    gap: crate::gap::Bufs,
    /// Level-2 cores of the read, per orientation, in read order.
    l2: [Vec<L2Seed>; 2],
    /// Level-3 cores of the read, per orientation.
    l3: [Vec<L2Seed>; 2],
    /// Level-3 cores of the read found in the genome, and their number, in the better orientation
    /// (from the last mapping pass).
    found_best: usize,
    l3_best: usize,
    /// Whether the last mapping pass had any seed hit to chain.
    had_hits: bool,
    /// The hits of the last pass carry scores from aligning their blocks.
    scored: bool,
    /// Marks the level-2 label ids wanted by the rescue under way (indexed by id).
    want: Vec<u32>,
    want_bits: Vec<u64>,
    want_next: Vec<u32>,
    /// Short-word search of a gap: per word, the last read offset with it (plus one); per
    /// read offset, the one before with the same word (plus one); the matches found.
    kfirst: Vec<u16>,
    knext: Vec<u16>,
    khits: Vec<(u32, u16)>,
    /// Counters for reports.
    pub stats: Stats,
}

#[derive(Clone, Copy, Debug)]
struct L2Seed {
    q: u32,
    ql: u16,
    q_in: u16,
    q_out: u16,
    /// Homopolymer runs in the core.
    runs: u16,
    id: u16,
    label: u64,
    /// Where the label's occurrences are in the index (level-3 cores only).
    occ: (u32, u32),
}

#[derive(Default, Clone, Copy, Debug)]
pub struct Stats {
    pub junctions: u64,
    pub rescues_tried: u64,
    pub rescues_kept: u64,
    pub window_bases: u64,
    /// Rescues between anchors: nothing found; found but not cheaper; cheaper but a junction
    /// along the new path is poor; not tried because the junction was too costly to place at all.
    pub empty: u64,
    pub not_cheaper: u64,
    pub poor_junction: u64,
    pub unplaced: u64,
    pub end_tried: u64,
    pub end_kept: u64,
    /// Hits scored by aligning their blocks.
    pub scored: u64,
    /// Reads with a hit scored that way, and the read bases in the blocks so aligned.
    pub scored_reads: u64,
    pub scored_bases: u64,
    pub retried: u64,
    /// Spliced hits ranked above an unspliced rival of slightly higher score.
    pub spliced_preferred: u64,
    /// Reads mapped with the higher seed cap for repeats.
    pub repeat_reads: u64,
    /// Hits whose blocks had to be made consistent (a defect upstream when not zero).
    pub tidied: u64,
    /// Splice-site searches: tried, kept, genome bases scanned.
    pub site_tried: u64,
    pub site_kept: u64,
    pub site_bases: u64,
    /// Junctions placed without a table (an exact match from both sides, canonical sites).
    pub fast_placed: u64,
    /// Gap solver work: solves, prefix-table cells, window cells; and cells of other tables.
    pub solves: u64,
    pub prefix_cells: u64,
    pub window_cells: u64,
    /// Window cells filled as narrow cells (of `window_cells`).
    pub narrow_cells: u64,
}

impl Stats {
    pub fn add(&mut self, o: &Stats) {
        self.junctions += o.junctions;
        self.rescues_tried += o.rescues_tried;
        self.rescues_kept += o.rescues_kept;
        self.window_bases += o.window_bases;
        self.empty += o.empty;
        self.not_cheaper += o.not_cheaper;
        self.poor_junction += o.poor_junction;
        self.unplaced += o.unplaced;
        self.end_tried += o.end_tried;
        self.end_kept += o.end_kept;
        self.scored += o.scored;
        self.scored_reads += o.scored_reads;
        self.scored_bases += o.scored_bases;
        self.retried += o.retried;
        self.spliced_preferred += o.spliced_preferred;
        self.repeat_reads += o.repeat_reads;
        self.tidied += o.tidied;
        self.site_tried += o.site_tried;
        self.site_kept += o.site_kept;
        self.site_bases += o.site_bases;
        self.fast_placed += o.fast_placed;
        self.solves += o.solves;
        self.prefix_cells += o.prefix_cells;
        self.window_cells += o.window_cells;
        self.narrow_cells += o.narrow_cells;
    }
}

/// A spliced mapper over one index; `Send + Sync` (working memory is per thread, in [`Scratch`]).
pub struct Mapper {
    pub index: std::sync::Arc<GenomeIndex>,
    pub opt: MapOptions,
    seeder: BaseSeeder,
    seeder2: BaseSeeder,
    /// Parts of the method that are switched off, for measuring what each contributes
    /// ([`ablation`]).
    ablate: u32,
    /// Whether a skip under `sure_intron` with intron ends is taken for an intron
    /// when it is not a known one.
    short_introns: bool,
    /// The settings of the search ([`knobs`], with the options that replace some).
    kn: Knobs,
    /// Level-3 labels with more occurrences than this are not seeds here (the index may
    /// hold them for the DNA mode).
    l3_cap: u32,
    /// What a site costs by its bases, indexed by its kind ([`donor_motif`]).
    prices: Prices,
    /// Print what is tried for each chain and junction (the environment variable `GMAP_DEBUG`,
    /// read once: looking it up at every junction cost more than it seems).
    debug: bool,
}

/// Parts of the method that the environment variable `SPEARFISH_ABLATE` (names separated by
/// commas) switches off, for experiments that measure what each part contributes. Nothing
/// else reads it, and results with it set are not those of the mapper.
pub mod ablation {
    /// The positional level-2 table: seed hits between two anchors and past a read end.
    pub const L2: u32 = 1;
    /// Exons sought between a pair of splice sites, without a seed.
    pub const SITES: u32 = 2;
    /// Short words and the approximate scan.
    pub const SCAN: u32 = 4;
    /// Junctions past the outermost anchor of a read.
    pub const ENDS: u32 = 8;
    /// The preference for a spliced hit over an unspliced rival of slightly higher score.
    pub const COPY: u32 = 16;
    /// The seed table of pairs of level-2 cores.
    pub const PAIRS: u32 = 32;
    /// What reads from repeats get: the higher seed cap, and loci weighed by distinct seeds.
    pub const REPEATS: u32 = 64;
    /// A junction of two known sites that no known intron joins, moved onto a known intron
    /// a few bases away.
    pub const KNOWN_PAIRS: u32 = 128;
    /// Further chains of a locus: the hits to either side of its best chain, chained too.
    pub const SECOND: u32 = 256;
    /// The wider cut on which chains are built when the best one has few anchors.
    pub const CUT: u32 = 512;
    /// The two seeding passes ranked together by aligned score where they disagree (off: the
    /// pass that covers more of the read is taken).
    pub const MERGE: u32 = 1024;

    pub(super) fn from_env() -> u32 {
        let Ok(v) = std::env::var("SPEARFISH_ABLATE") else {
            return 0;
        };
        v.split(',').filter(|x| !x.is_empty()).fold(0, |m, name| {
            m | match name {
                "l2" => L2,
                "sites" => SITES,
                "scan" => SCAN,
                "ends" => ENDS,
                "copy" => COPY,
                "pairs" => PAIRS,
                "repeats" => REPEATS,
                "knownpairs" => KNOWN_PAIRS,
                "second" => SECOND,
                "cut" => CUT,
                "merge" => MERGE,
                _ => panic!(
                    "SPEARFISH_ABLATE: unknown part `{name}` (l2, sites, scan, ends, copy, pairs, repeats, knownpairs, second, cut, merge)"
                ),
            }
        })
    }
}

pub(crate) const INF: u16 = u16::MAX / 4;

/// Alignment costs, relative to a match: a mismatch, opening a gap, each gap base. With
/// affine gaps one long insertion in a read is cheaper than the scattered matches a junction
/// placed after it would collect, which unit costs get wrong.
pub(crate) const MISMATCH: u16 = 6;
pub(crate) const GAP_OPEN: u16 = 4;
pub(crate) const GAP_EXT: u16 = 2;
/// Each read base in a gap also forfeits the match it would have scored.
pub(crate) const INS_EXT: u16 = GAP_EXT + 2;
/// Cells of a banded table that is cheap whatever the band (a quarter of a megabyte).
const SMALL_TABLE: usize = 1 << 17;
/// Splice-site costs per site: GT and AG are free, a GC left end costs `SEMI` (GC..AG), any
/// other `NONCANON`. The two ends of an AT..AC intron cost `ATAC` each: sites are priced one
/// at a time, so a cheap AT or AC would also make GT..AC and AT..AG cheap, which are not
/// introns, and AT..AC itself is rare.
/// Per-read trace to stderr (`SF_TRACE=1`, one thread), for the analysis scripts.
fn trace() -> bool {
    static T: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *T.get_or_init(|| std::env::var_os("SF_TRACE").is_some())
}

/// Prototype knobs, read once from the environment (`SF_<NAME>`), for experiments only.
#[derive(Clone)]
struct Knobs {
    max_chains: usize,
    further: usize,
    split: f32,
    extra: usize,
    max_loci: usize,
    wcut: f32,
    wcut_few: f32,
    cut_few: f32,
    cut_many: f32,
    /// Rank the candidate chains by matched bases along their anchors' diagonals when more
    /// than this many pass the build cut (0: never).
    cheap: usize,
    /// Read bases looked at past the outermost anchors by that count.
    cheap_end: u32,
    cheap_dp: bool,
    cheap_mix: f32,
    cheap_any: bool,
    /// A lone hit on fewer anchors than this is scored by aligning its blocks.
    lone_align: u32,
    /// ... and dropped when that score is under this many 16ths per covered read base.
    lone_min_x16: i32,
    lone_spliced: bool,
    /// A lone hit on this many anchors at most whose chain scores under the least score is
    /// checked by aligning its blocks even where the rules above would leave it unaligned
    /// (0: never).
    lone_low_anchors: u32,
    /// A best hit on four anchors or fewer is dropped when the read bases it covers hold
    /// fewer than this share (in 100ths) of the 3-mers they could.
    simple_x100: u32,
    /// A best hit on `two_anchors` anchors or fewer that covers under a quarter of the read
    /// and scores under `two_score_x10` tenths per read base it spans is dropped when two of
    /// the four bases make up this share (in 100ths) of those bases (0: never).
    two_x100: u32,
    two_anchors: u32,
    two_score_x10: usize,
    /// Mapping quality cap for a hit on 3-4 anchors that covers under a quarter of the read
    /// and under 200 bases (0: no cap).
    short_cap: u32,
    screen_m: u32,
    screen_one: u32,
    screen_far: u32,
    screen_keep: usize,
    tags: bool,
    /// The screen of thin candidates in a pass seeded with pairs as well (0: as in the first
    /// pass): that pass is the last look at a read, and only a read the first pass left
    /// weakly mapped gets it.
    screen2_m: u32,
    screen2_one: u32,
    screen2_far: u32,
    screen2_keep: usize,
    /// In a first pass, a read whose best locus weighs less than this (one or two seeds)
    /// keeps the weight cut of well-seeded reads: the screen ranks its candidates, not their
    /// weights, and the pass with pairs looks at it again.
    wcut_thin: f32,
    /// A candidate whose chain scores under this share of the best chain's (with few
    /// anchors in the best chain, and with many; 0: none) is built without the searches
    /// past its read ends, and built again in full only when that hit scores at least
    /// `light_redo` of the best hit.
    light_cut_few: f32,
    light_cut_many: f32,
    light_redo: f32,
    /// Of the screened candidates that only the wider screen of a pass with pairs lets
    /// through, this many are built in full (the ones the read runs furthest along), the
    /// others without the searches past their read ends (0: all in full).
    screen2_full: usize,
}
/// The settings of a search: those of `--sensitive` when `s`, else the default ones (the
/// `SF_*` environment variables are for experiments and override either).
///
/// A wider setting was measured and left out: 12 loci per read in the sensitive search
/// (`SF_MAXLOCI=12`) places nearly all the reads that 16 loci place, most of them in genomes
/// with many near-identical copies, for about a fifth more time there. It is the first
/// thing to try should a still more sensitive level be wanted.
fn knobs(s: bool) -> &'static Knobs {
    static K: [std::sync::OnceLock<Knobs>; 2] = [std::sync::OnceLock::new(), std::sync::OnceLock::new()];
    fn get<T: std::str::FromStr>(n: &str, d: T) -> T {
        std::env::var(n).ok().and_then(|v| v.parse().ok()).unwrap_or(d)
    }
    K[s as usize].get_or_init(|| Knobs {
        max_chains: get("SF_MAXCHAINS", if s { 32 } else { 12 }),
        further: get("SF_FURTHER", 8),
        split: get("SF_SPLIT", 0.8),
        extra: get("SF_EXTRA", 16),
        max_loci: get("SF_MAXLOCI", 0),
        wcut: get("SF_WCUT", 0.4),
        wcut_few: get("SF_WCUT_FEW", if s { 0.2 } else { 0.4 }),
        cut_few: get("SF_CUT_FEW", if s { 0.3 } else { 0.5 }),
        cut_many: get("SF_CUT_MANY", if s { 0.5 } else { 0.7 }),
        cheap: get("SF_CHEAP", 8),
        cheap_end: get("SF_CHEAP_END", 300),
        cheap_dp: get("SF_CHEAP_DP", 0) > 0,
        cheap_mix: get("SF_CHEAP_MIX", 0.0),
        cheap_any: get("SF_CHEAP_ANY", 0) > 0,
        lone_align: get("SF_LONE_ALIGN", 25),
        lone_min_x16: get("SF_LONE_MIN_X16", 4),
        lone_spliced: get("SF_LONE_SPLICED", 1) > 0,
        lone_low_anchors: get("SF_LONE_LOW_ANCHORS", 8),
        simple_x100: get("SF_SIMPLE", 35),
        two_x100: get("SF_TWO", 70),
        two_anchors: get("SF_TWO_ANCHORS", 8),
        two_score_x10: get("SF_TWO_SCORE", 8),
        short_cap: get("SF_SHORT_CAP", 3),
        screen_m: get("SF_SCREEN_M", 24),
        screen_one: get("SF_SCREEN_ONE", 14),
        screen_far: get("SF_FAR", 30),
        screen_keep: get("SF_SCREEN_KEEP", 16),
        tags: get("SF_TAGS", 0) > 0,
        screen2_m: get("SF_SCREEN2_M", if s { 20 } else { 0 }),
        screen2_one: get("SF_SCREEN2_ONE", if s { 12 } else { 0 }),
        screen2_far: get("SF_FAR2", if s { 20 } else { 0 }),
        screen2_keep: get("SF_SCREEN2_KEEP", if s { 64 } else { 0 }),
        wcut_thin: get("SF_WCUT_THIN", if s { 50.0 } else { 0.0 }),
        light_cut_few: get("SF_LIGHT_CUT_FEW", if s { 0.5 } else { 0.0 }),
        light_cut_many: get("SF_LIGHT_CUT_MANY", if s { 0.7 } else { 0.0 }),
        light_redo: get("SF_LIGHT_REDO", 0.9),
        screen2_full: get("SF_SCREEN2_FULL", if s { 1 } else { 0 }),
    })
}

const SEMI: u16 = 11;
const NONCANON: u16 = 26;
const ATAC: u16 = 14;
/// Sort hits by genome position, then read position. The keys (position and index in one
/// word) are sorted, not the hits themselves, which are then moved once.
fn sort_hits(hits: &mut Vec<Anchor>, keys: &mut Vec<u64>, sorted: &mut Vec<Anchor>) {
    if hits.len() < 32 {
        hits.sort_unstable_by_key(|a| (a.t, a.q));
        return;
    }
    keys.clear();
    keys.extend(
        hits.iter()
            .enumerate()
            .map(|(i, a)| ((a.t as u64) << 32) | i as u64),
    );
    sort_positions(keys);
    sorted.clear();
    sorted.extend(keys.iter().map(|&k| hits[(k & 0xffff_ffff) as usize]));
    // hits at one genome position (few): by read position
    let mut s = 0;
    for i in 1..=sorted.len() {
        if i == sorted.len() || sorted[i].t != sorted[s].t {
            if i - s > 1 {
                sorted[s..i].sort_unstable_by_key(|a| a.q);
            }
            s = i;
        }
    }
    std::mem::swap(hits, sorted);
}

// The high word is the genomic position. Equal positions retain insertion order.
fn sort_positions(keys: &mut Vec<u64>) {
    if keys.len() < 512 {
        keys.sort_unstable();
    } else {
        // by position in three counting passes of 11, 11 and 10 bits (the index in the low
        // half keeps its order)
        const BITS: [u32; 3] = [11, 11, 10];
        let n = keys.len();
        let mut counts = [[0u32; 2048]; 3];
        for &k in keys.iter() {
            let t = (k >> 32) as usize;
            counts[0][t & 2047] += 1;
            counts[1][(t >> 11) & 2047] += 1;
            counts[2][t >> 22] += 1;
        }
        keys.resize(2 * n, 0);
        let (mut a, mut b) = keys.split_at_mut(n);
        let mut shift = 32;
        for (p, c) in counts.iter_mut().enumerate() {
            let mask = (1u64 << BITS[p]) - 1;
            let mut at = 0u32;
            for x in c.iter_mut() {
                let here = *x;
                *x = at;
                at += here;
            }
            for &k in a.iter() {
                let d = ((k >> shift) & mask) as usize;
                b[c[d] as usize] = k;
                c[d] += 1;
            }
            std::mem::swap(&mut a, &mut b);
            shift += BITS[p];
        }
        // (three passes: the sorted keys are in the second half)
        keys.copy_within(n.., 0);
        keys.truncate(n);
    }
}

/// Seed weights are also added up as whole numbers of this fraction of one, see
/// [`loci_by_position`].
const WEIGHT_UNIT: f32 = 65536.0;

/// A seed weight in whole units, never under the weight: cut off below the unit, and one
/// added. (A seed weighs 40 at most.)
#[inline]
fn weight_units(w: f32) -> u32 {
    (w * WEIGHT_UNIT) as u32 + 1
}

/// The loci of a read's hits, which are in genome order (`position(i)` is where hit `i` lies,
/// `seed(i)` its read position and weight): a locus is a run of hits with no step longer
/// than `max_intron`, and it weighs what its hits weigh, each read position counted once
/// (`single`: every hit counted). Returns the loci as (weight, first hit, end), the weight
/// of the heaviest (0 at least) and how many there are. A locus that weighs less than `cut`
/// times the heaviest before it is counted but not returned. `units(i)` is the weight of
/// hit `i` as [`weight_units`] gives it.
///
/// Most loci of a read with many hits are one or two chance hits, far too light to be
/// returned, and where one ends and the next begins is anybody's guess for the processor.
/// So the hits are gone through twice. First without a branch ([`locus_runs`]): where each
/// locus ends and what all its hits weigh together, which is the most it can weigh. Then
/// locus by locus ([`loci_weighed`]): one that all its hits together do not bring to `cut`
/// times the heaviest so far, nor to the heaviest itself, is passed over, and only the
/// others are weighed read position by read position. `runs` is working memory.
#[allow(clippy::too_many_arguments)]
fn loci_by_position(
    len: usize,
    position: impl Fn(usize) -> u32,
    seed: impl Fn(usize) -> (u32, f32),
    units: impl Fn(usize) -> u32,
    max_intron: u32,
    single: bool,
    cut: f32,
    seen: &mut [u32],
    runs: &mut Vec<(u64, u32)>,
) -> (Vec<(f32, usize, usize)>, f32, u32) {
    if !RUN_HITS.contains(&len) {
        return loci_plain(len, position, seed, max_intron, single, cut, seen);
    }
    let (loci, _) = locus_runs(len, position, units, max_intron, runs);
    loci_weighed(len, &runs[..loci], seed, single, cut, seen)
}

/// The numbers of hits [`locus_runs`] and [`loci_weighed`] are for (the margin for rounding
/// in the latter covers no more).
const RUN_HITS: std::ops::RangeInclusive<usize> = 1..=1 << 22;

/// The loci of `len` hits in genome order ([`RUN_HITS`] says how many it can be), for
/// [`loci_weighed`]: per locus, in `runs`, the weight in units of all hits up to its end
/// and the end. (The sum is of whole numbers and never starts again: what the hits of a
/// locus weigh together is the difference of two sums.) Returns how many loci there are (the
/// entries of `runs` past them are leftovers) and whether two hits lie at one position.
///
/// (Not inlined: its loop is short, and in the middle of a large function its values did not
/// all get a register.)
#[inline(never)]
fn locus_runs(
    len: usize,
    position: impl Fn(usize) -> u32,
    units: impl Fn(usize) -> u32,
    max_intron: u32,
    runs: &mut Vec<(u64, u32)>,
) -> (usize, bool) {
    // Both values are written at every hit, to the entry of the locus the hit is in, and
    // stand when the next locus begins.
    if runs.len() < len {
        runs.resize(len, (0, 0));
    }
    let runs = &mut runs[..len];
    let (mut last, mut sum, mut before) = (0usize, units(0) as u64, position(0));
    runs[0] = (sum, 1);
    let mut ties = false;
    for i in 1..len {
        let here = position(i);
        last += (here - before > max_intron) as usize;
        ties |= here == before;
        before = here;
        sum += units(i) as u64;
        runs[last] = (sum, i as u32 + 1);
    }
    (last + 1, ties)
}

/// The loci that [`locus_runs`] found among `len` hits, weighed: see [`loci_by_position`].
///
/// A locus weighs no more than all its hits together, but its weight is a float sum, which
/// rounding can bring above the true sum by one part in 2^24 per term, and the units of the
/// hits are whole numbers that are never under the true weights. So the bound a locus has
/// to stay under to be passed over is lowered by more than that rounding for all the hits
/// there are.
fn loci_weighed(
    len: usize,
    runs: &[(u64, u32)],
    seed: impl Fn(usize) -> (u32, f32),
    single: bool,
    cut: f32,
    seen: &mut [u32],
) -> (Vec<(f32, usize, usize)>, f32, u32) {
    // What all the hits of a locus must weigh together, in units, for the locus to be
    // weighed: the lower of `cut` times the heaviest so far and the heaviest (a product that
    // is no number weighs every locus), less the rounding.
    let slack = 1.0 + len as f64 / (1u64 << 22) as f64;
    let least = |best: f32| {
        let share = cut * best;
        let lower = if share < best { share } else { best };
        if share.is_nan() {
            0
        } else {
            (lower as f64 * WEIGHT_UNIT as f64 / slack) as u64
        }
    };
    let mut loci = Vec::new();
    let (mut best, mut count) = (0.0f32, 0u32);
    let (mut start, mut sum_before) = (0, 0);
    let mut floor = least(best);
    for &(sum, end) in runs {
        let i = end as usize;
        count += 1;
        if sum - sum_before >= floor {
            let id = count;
            let mut weight = 0.0;
            if i - start == 1 {
                // (one hit: nothing to tell it from, and no mark to leave)
                weight += seed(start).1;
            } else {
                for j in start..i {
                    let (q, w) = seed(j);
                    let mark = &mut seen[q as usize];
                    if *mark != id || single {
                        *mark = id;
                        weight += w;
                    }
                }
            }
            if weight > best {
                best = weight;
                floor = least(best);
            }
            // (asked this way round so that a product that is no number keeps the locus)
            let light = weight < cut * best;
            if !light {
                loci.push((weight, start, i));
            }
        }
        (start, sum_before) = (i, sum);
    }
    (loci, best, count)
}

/// [`loci_by_position`] hit by hit, weighing every locus: for more hits than [`RUN_HITS`], and
/// what the tests compare with.
fn loci_plain(
    len: usize,
    position: impl Fn(usize) -> u32,
    seed: impl Fn(usize) -> (u32, f32),
    max_intron: u32,
    single: bool,
    cut: f32,
    seen: &mut [u32],
) -> (Vec<(f32, usize, usize)>, f32, u32) {
    let mut loci = Vec::new();
    let (mut best, mut count) = (0.0f32, 0u32);
    let mut start = 0;
    for i in 1..=len {
        if i == len || position(i) - position(i - 1) > max_intron {
            count += 1;
            let id = count;
            let mut weight = 0.0;
            if i - start == 1 {
                // (one hit: nothing to tell it from, and no mark to leave)
                weight += seed(start).1;
            } else {
                for j in start..i {
                    let (q, w) = seed(j);
                    let mark = &mut seen[q as usize];
                    if *mark != id || single {
                        *mark = id;
                        weight += w;
                    }
                }
            }
            best = best.max(weight);
            // (asked this way round so that a product that is no number keeps the locus)
            let light = weight < cut * best;
            if !light {
                loci.push((weight, start, i));
            }
            start = i;
        }
    }
    (loci, best, count)
}

/// Banded affine-gap costs of every prefix of `a` against prefixes of `b`.
/// `e[i * w + k]` is the cost of `a[..i]` against `b[..j]` with `j = i + k - band`,
/// `w = 2 * band + 1`. `tmp` holds the gap states. With `drop > 0` the rows stop once the best
/// score of a row (two per base of `a`, minus its cost) falls `drop` below the best seen;
/// returns the number of rows of `a` computed.
#[allow(clippy::too_many_arguments)]
pub(crate) fn band_prefix(
    a: impl Fn(usize) -> u8,
    m: usize,
    b: impl Fn(usize) -> u8,
    n: usize,
    band: usize,
    e: &mut Vec<u16>,
    tmp: &mut Vec<u16>,
    drop: i32,
) -> usize {
    if 2 * band + 1 < ROWS_MAX {
        #[allow(clippy::match_single_binding)]
        match crate::simd_level() {
            // SAFETY: the level says the processor has AVX-512 F and BW.
            #[cfg(target_arch = "x86_64")]
            Level::Avx512 => return unsafe { band_rows_avx512::<true>(a, m, b, n, band, e, tmp, drop).0 },
            // SAFETY: the level says the processor has AVX2.
            #[cfg(target_arch = "x86_64")]
            Level::Avx2 => return unsafe { rows::band_rows_avx2::<true>(a, m, b, n, band, e, tmp, drop).0 },
            #[cfg(target_arch = "aarch64")]
            Level::Neon => return rows::band_rows_neon::<true>(a, m, b, n, band, e, tmp, drop).0,
            _ => {}
        }
    }
    band_prefix_plain(a, m, b, n, band, e, tmp, drop)
}

/// The cost in the last cell of [`band_prefix`]'s table (all of `a` against all of `b`),
/// without the table where the processor allows; `e` and `tmp` are working memory.
pub(crate) fn band_cost(
    a: impl Fn(usize) -> u8,
    m: usize,
    b: impl Fn(usize) -> u8,
    n: usize,
    band: usize,
    e: &mut Vec<u16>,
    tmp: &mut Vec<u16>,
) -> u16 {
    debug_assert!(m <= n + band && n <= m + band);
    if 2 * band + 1 < ROWS_MAX {
        #[allow(clippy::match_single_binding)]
        match crate::simd_level() {
            // SAFETY: the level says the processor has AVX-512 F and BW.
            #[cfg(target_arch = "x86_64")]
            Level::Avx512 => return unsafe { band_rows_avx512::<false>(a, m, b, n, band, e, tmp, 0).1 },
            // SAFETY: the level says the processor has AVX2.
            #[cfg(target_arch = "x86_64")]
            Level::Avx2 => return unsafe { rows::band_rows_avx2::<false>(a, m, b, n, band, e, tmp, 0).1 },
            #[cfg(target_arch = "aarch64")]
            Level::Neon => return rows::band_rows_neon::<false>(a, m, b, n, band, e, tmp, 0).1,
            _ => {}
        }
    }
    band_prefix_plain(a, m, b, n, band, e, tmp, 0);
    e[m * (2 * band + 1) + (n + band - m)]
}

/// The widest row the 16-bit arithmetic of the row kernels is good for.
const ROWS_MAX: usize = 20_000;

/// [`band_prefix`], 32 cells at a time, and with `TABLE` unset only its last cell (the
/// second value returned; `e` is then left alone).
///
/// The row above is kept apart from the table, padded with unreachable cells to whole 32s
/// and one 32 more. Cells of a row that do not exist then read as INF and need no case of
/// their own (the first column has no diagonal neighbour, the band's last cell none above),
/// and every load is of 32 cells that one store wrote. Each 32 is computed in registers from
/// the row above (its own cells and, for the cell above, the next one's first), gets its gaps
/// along the row as in `prefix_left_avx512`, and is written once. Filling a row in one pass
/// and reading it back in the next with loads of another width, as `band_prefix_plain` does,
/// makes each such load wait for the store buffer, and that wait was most of the time spent
/// in these tables.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx512f,avx512bw")]
#[allow(clippy::too_many_arguments)]
unsafe fn band_rows_avx512<const TABLE: bool>(
    a: impl Fn(usize) -> u8,
    m: usize,
    b: impl Fn(usize) -> u8,
    n: usize,
    band: usize,
    e: &mut Vec<u16>,
    tmp: &mut Vec<u16>,
    drop: i32,
) -> (usize, u16) {
    use std::arch::x86_64::*;
    static IOTA: [u16; 32] = {
        let mut a = [0u16; 32];
        let mut i = 0;
        while i < 32 {
            a[i] = i as u16;
            i += 1;
        }
        a
    };
    debug_assert!(band >= 1);
    let w = 2 * band + 1;
    if TABLE {
        e.clear();
        e.resize((m + 1) * w, INF);
    }
    // the row's cells in whole 32s
    let wp = w.div_ceil(32) * 32;
    // The row above (costs, then gap states), and the bases of `b` a word each: the base
    // that cell k of row i compares with is b[i + k - band - 1], which with band + 1 words
    // in front is word i + k, for every cell of the padded row. (A word that is no base
    // differs from every base.)
    let rows_to = n.min(m + band);
    tmp.clear();
    tmp.resize(2 * (wp + 32), INF);
    tmp.resize(2 * (wp + 32) + band + 1 + rows_to.max(m) + wp + 32, 4);
    let (h, rest) = tmp.split_at_mut(wp + 32);
    let (g, bb) = rest.split_at_mut(wp + 32);
    let mut fetched = 0;
    // row 0: the corner, and a gap along the row from it
    let open_del = GAP_OPEN + GAP_EXT;
    let mut hi_prev = (n + band).min(w - 1);
    h[band] = 0;
    for (gap, cell) in h[band + 1..=hi_prev].iter_mut().enumerate() {
        *cell = (open_del as usize + gap * GAP_EXT as usize).min(INF as usize) as u16;
    }
    if TABLE {
        e[..w].copy_from_slice(&h[..w]);
    }
    let mut best = 0i32;
    // SAFETY (all of it): every load and store is of 32 cells of a slice that was just
    // taken with its bounds checked, or masked to the cells that remain in it.
    unsafe {
        let iota = _mm512_loadu_si512(IOTA.as_ptr() as *const _);
        let ramp = _mm512_mullo_epi16(iota, _mm512_set1_epi16(GAP_EXT as i16));
        let next = _mm512_add_epi16(iota, _mm512_set1_epi16(1));
        let none = _mm512_set1_epi16(-1);
        let zero = _mm512_setzero_si512();
        let inf = _mm512_set1_epi16(INF as i16);
        let ins_ext = _mm512_set1_epi16(INS_EXT as i16);
        let open_ins = _mm512_set1_epi16((GAP_OPEN + INS_EXT) as i16);
        let mismatch = _mm512_set1_epi16(MISMATCH as i16);
        let tops = _mm512_set1_epi16(0x0f0e);
        let last = _mm512_set1_epi16(31);
        // the cells of a 32 from `x0` on that lie in lo..=hi
        let within = |x0: usize, lo: usize, hi: usize| -> __mmask32 {
            let from: u32 = if lo <= x0 {
                !0
            } else if lo >= x0 + 32 {
                0
            } else {
                !0 << (lo - x0)
            };
            let to: u32 = if hi >= x0 + 31 {
                !0
            } else if hi < x0 {
                0
            } else {
                !0 >> (x0 + 31 - hi)
            };
            from & to
        };
        for i in 1..=m {
            if i > n + band {
                // past the end of `b`: nothing reachable in this or any later row
                if drop > 0 {
                    return (i, INF);
                }
                h.fill(INF);
                break;
            }
            let k_lo = band.saturating_sub(i);
            let k_hi = (n + band - i).min(w - 1);
            while fetched < (i + band).min(n) {
                bb[band + 1 + fetched] = b(fetched) as u16;
                fetched += 1;
            }
            let ai = _mm512_set1_epi16(a(i - 1) as i16);
            let row = if TABLE {
                &mut e[i * w..(i + 1) * w]
            } else {
                &mut [][..]
            };
            let mut x = k_lo / 32 * 32;
            let mut carry = _mm512_set1_epi16((INF + wp as u16 * GAP_EXT) as i16);
            let mut low = inf;
            let mut p = _mm512_loadu_si512(h[x..x + 32].as_ptr() as *const _);
            let mut gp = _mm512_loadu_si512(g[x..x + 32].as_ptr() as *const _);
            // (as far as the row above reached: its cells past this row's end are cleared)
            while x <= hi_prev {
                let pn = _mm512_loadu_si512(h[x + 32..x + 64].as_ptr() as *const _);
                let gn = _mm512_loadu_si512(g[x + 32..x + 64].as_ptr() as *const _);
                let bases = _mm512_loadu_si512(bb[i + x..i + x + 32].as_ptr() as *const _);
                let k = within(x, k_lo, k_hi);
                // the cell above is k + 1 in the row above, the diagonal one the same k
                let above = _mm512_permutex2var_epi16(p, next, pn);
                let gap = _mm512_permutex2var_epi16(gp, next, gn);
                let up = _mm512_min_epu16(
                    _mm512_min_epu16(_mm512_add_epi16(gap, ins_ext), _mm512_add_epi16(above, open_ins)),
                    inf,
                );
                let d = _mm512_mask_add_epi16(p, _mm512_cmpneq_epi16_mask(bases, ai), p, mismatch);
                let up = _mm512_mask_blend_epi16(k, inf, up);
                let c = _mm512_mask_blend_epi16(k, inf, _mm512_min_epu16(d, up));
                // along the row (see `prefix_left_avx512`; here over the padded row)
                let a0 = open_del + (wp - 1 - x) as u16 * GAP_EXT;
                let pm = _mm512_sub_epi16(_mm512_add_epi16(c, _mm512_set1_epi16(a0 as i16)), ramp);
                let mut q = _mm512_xor_si512(pm, none);
                q = _mm512_max_epu16(q, _mm512_bslli_epi128::<2>(q));
                q = _mm512_max_epu16(q, _mm512_bslli_epi128::<4>(q));
                q = _mm512_max_epu16(q, _mm512_bslli_epi128::<8>(q));
                let t = _mm512_shuffle_epi8(q, tops);
                let far = _mm512_max_epu16(
                    _mm512_max_epu16(
                        _mm512_alignr_epi64::<6>(t, zero),
                        _mm512_alignr_epi64::<4>(t, zero),
                    ),
                    _mm512_alignr_epi64::<2>(t, zero),
                );
                let run = _mm512_xor_si512(_mm512_max_epu16(q, far), none);
                let back = _mm512_set1_epi16(((wp - x) as u16 * GAP_EXT) as i16);
                let left = _mm512_add_epi16(_mm512_sub_epi16(_mm512_min_epu16(carry, run), back), ramp);
                let v = _mm512_mask_blend_epi16(k, inf, _mm512_min_epu16(c, left));
                carry = _mm512_min_epu16(carry, _mm512_permutexvar_epi16(last, run));
                low = _mm512_min_epu16(low, v);
                _mm512_storeu_si512(h[x..x + 32].as_mut_ptr() as *mut _, v);
                _mm512_storeu_si512(g[x..x + 32].as_mut_ptr() as *mut _, up);
                if TABLE {
                    // (the table's rows are not padded: the last cells of a row go in masked)
                    let cells = &mut row[x..];
                    if cells.len() >= 32 {
                        _mm512_storeu_si512(cells.as_mut_ptr() as *mut _, v);
                    } else {
                        _mm512_mask_storeu_epi16(cells.as_mut_ptr() as *mut _, (1u32 << cells.len()) - 1, v);
                    }
                }
                (p, gp) = (pn, gn);
                x += 32;
            }
            hi_prev = k_hi;
            if drop > 0 {
                let l = _mm256_min_epu16(_mm512_castsi512_si256(low), _mm512_extracti64x4_epi64::<1>(low));
                let l = _mm_min_epu16(_mm256_castsi256_si128(l), _mm256_extracti128_si256::<1>(l));
                let row = _mm_extract_epi16::<0>(_mm_minpos_epu16(l)) as u16;
                let s = 2 * i as i32 - row as i32;
                best = best.max(s);
                if s + drop < best {
                    return (i, INF);
                }
            }
        }
    }
    let end = if m <= n + band && n <= m + band {
        h[n + band - m]
    } else {
        INF
    };
    (m, end)
}

/// [`band_prefix`] a row in two passes, for any processor.
#[allow(clippy::too_many_arguments)]
fn band_prefix_plain(
    a: impl Fn(usize) -> u8,
    m: usize,
    b: impl Fn(usize) -> u8,
    n: usize,
    band: usize,
    e: &mut Vec<u16>,
    tmp: &mut Vec<u16>,
    drop: i32,
) -> usize {
    debug_assert!(band >= 1);
    let w = 2 * band + 1;
    e.clear();
    e.resize((m + 1) * w, INF);
    // gap states of the row above (a gap that consumes `a`), per k, and those of the row being
    // filled; each with one spare cell
    tmp.clear();
    tmp.resize(2 * (w + 1), INF);
    let (mut cur, mut new) = tmp.split_at_mut(w + 1);
    // the bases of `b` once each, not once per cell, and only as far as the rows get
    let mut bb: Vec<u8> = Vec::with_capacity(n.min(m + band));
    let open_ins = GAP_OPEN + INS_EXT;
    let mut best = 0i32;
    for i in 0..=m {
        // the row's cells: j = i + k - band within 0..=n
        let k_lo = band.saturating_sub(i);
        if i > n + band {
            // past the end of `b`: nothing reachable in this or any later row
            if drop > 0 {
                return i;
            }
            cur.fill(INF);
            continue;
        }
        let k_hi = (n + band - i).min(w - 1);
        while bb.len() < (i + band).min(n) {
            bb.push(b(bb.len()));
        }
        let (above, here) = e.split_at_mut(i * w);
        let here = &mut here[..w];
        if i == 0 {
            here[band] = 0;
        } else {
            let above = &above[(i - 1) * w..];
            let ai = a(i - 1);
            // Every way into a cell but along the row. The cell above (i - 1, j) is k + 1 in
            // the previous row, the diagonal one the same k. The first cell of the row when
            // it is column 0, and the band's last cell, lack one of them.
            let (mut lo, mut hi) = (k_lo, k_hi);
            if i + k_lo == band {
                let up = (cur[k_lo + 1] + INS_EXT).min(above[k_lo + 1] + open_ins).min(INF);
                here[k_lo] = up;
                new[k_lo] = up;
                lo += 1;
            }
            if k_hi == w - 1 && hi >= lo {
                let j = i + hi - band;
                here[hi] = (above[hi] + if ai != bb[j - 1] { MISMATCH } else { 0 }).min(INF);
                new[hi] = INF;
                hi -= 1;
            }
            if lo <= hi {
                prefix_cells(
                    &above[lo..=hi],
                    &above[lo + 1..=hi + 1],
                    &cur[lo + 1..=hi + 1],
                    &mut here[lo..=hi],
                    &mut new[lo..=hi],
                    &bb[i + lo - band - 1..],
                    ai,
                );
            }
        }
        new[..k_lo].fill(INF);
        new[k_hi + 1..].fill(INF);
        if i == 0 {
            new.fill(INF);
        }
        // along the row: a gap that consumes `b`
        let row = prefix_left(&mut here[k_lo..=k_hi]);
        std::mem::swap(&mut cur, &mut new);
        if drop > 0 {
            let s = 2 * i as i32 - row as i32;
            best = best.max(s);
            if s + drop < best {
                return i;
            }
        }
    }
    m
}

/// The cells of one row of [`band_prefix`] that have both a cell above and a diagonal one:
/// the cheaper of the two ways in, and the gap state for the next row.
#[inline(always)]
fn prefix_cells_body(
    diag: &[u16],
    above: &[u16],
    gap: &[u16],
    here: &mut [u16],
    new: &mut [u16],
    bb: &[u8],
    ai: u8,
) {
    let len = here.len();
    let (diag, above, gap, new, bb) = (
        &diag[..len],
        &above[..len],
        &gap[..len],
        &mut new[..len],
        &bb[..len],
    );
    let open_ins = GAP_OPEN + INS_EXT;
    for x in 0..len {
        let up = (gap[x] + INS_EXT).min(above[x] + open_ins).min(INF);
        let d = diag[x] + ((ai != bb[x]) as u16) * MISMATCH;
        new[x] = up;
        here[x] = d.min(up);
    }
}
avx2_variant! {
    fn prefix_cells = prefix_cells_body, prefix_cells_avx2(
        diag: &[u16], above: &[u16], gap: &[u16], here: &mut [u16], new: &mut [u16], bb: &[u8], ai: u8,
    ) -> ()
}

/// Gaps along one row of [`band_prefix`], over cells that hold every other way in; returns
/// the row's lowest cost. (A gap is never opened from a cell that a gap reached, so the gap
/// state follows from the cells as they were.)
#[inline]
fn prefix_left(here: &mut [u16]) -> u16 {
    #[cfg(target_arch = "x86_64")]
    if here.len() >= 16 && crate::simd_level() == Level::Avx512 {
        // SAFETY: the level says the processor has AVX-512 F and BW.
        return unsafe { prefix_left_avx512(here) };
    }
    prefix_left_plain(here)
}

#[inline]
fn prefix_left_plain(here: &mut [u16]) -> u16 {
    let open_del = GAP_OPEN + GAP_EXT;
    let (mut left, mut row) = (INF, INF);
    for c in here.iter_mut() {
        let t = *c;
        let v = t.min(left);
        *c = v;
        left = (left + GAP_EXT).min(t + open_del);
        row = row.min(v);
    }
    row
}

/// `prefix_left_plain`, 32 cells at a time, with the same results. The gap that reaches cell
/// x from cell y < x costs open + (x - 1 - y) * ext, so with a[y] = cell y + open +
/// (len - 1 - y) * ext the cheapest gap into x is the least a[y] before x, less
/// (len - x) * ext: a running minimum, taken inside the 32 by doubling steps and one
/// value carried between them. (Cells are at most INF, so nothing overflows for any row
/// that fits a band.)
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx512f,avx512bw")]
unsafe fn prefix_left_avx512(here: &mut [u16]) -> u16 {
    use std::arch::x86_64::*;
    static IOTA: [u16; 32] = {
        let mut a = [0u16; 32];
        let mut i = 0;
        while i < 32 {
            a[i] = i as u16;
            i += 1;
        }
        a
    };
    let open_del = GAP_OPEN + GAP_EXT;
    let len = here.len();
    debug_assert!(len < 20_000);
    // SAFETY (all of it): loads and stores are masked to the cells that remain in `here`;
    // IOTA is 32 words.
    unsafe {
        let iota = _mm512_loadu_si512(IOTA.as_ptr() as *const _);
        let ramp = _mm512_mullo_epi16(iota, _mm512_set1_epi16(GAP_EXT as i16));
        let none = _mm512_set1_epi16(-1);
        let zero = _mm512_setzero_si512();
        // (bytes 14 and 15 of each 128 bits: its last cell, to all eight of its cells)
        let tops = _mm512_set1_epi16(0x0f0e);
        let last = _mm512_set1_epi16(31);
        let mut carry = _mm512_set1_epi16((INF + len as u16 * GAP_EXT) as i16);
        let mut low = none;
        let mut x = 0;
        while x < len {
            let rem = len - x;
            let k: __mmask32 = if rem >= 32 { !0 } else { (1u32 << rem) - 1 };
            let at = here.as_mut_ptr().add(x) as *mut i16;
            // (cells past the end read as "none"; what they turn into is never stored and
            // never reaches a cell before them)
            let c = _mm512_mask_loadu_epi16(none, k, at);
            let a0 = open_del + (len - 1 - x) as u16 * GAP_EXT;
            let p = _mm512_sub_epi16(_mm512_add_epi16(c, _mm512_set1_epi16(a0 as i16)), ramp);
            // The running minimum of p, as the running maximum of its complement (so that
            // the zeros a shift brings in change nothing): first inside each eight cells,
            // then each eight takes the last cell of the eights before it.
            let mut q = _mm512_xor_si512(p, none);
            q = _mm512_max_epu16(q, _mm512_bslli_epi128::<2>(q));
            q = _mm512_max_epu16(q, _mm512_bslli_epi128::<4>(q));
            q = _mm512_max_epu16(q, _mm512_bslli_epi128::<8>(q));
            let t = _mm512_shuffle_epi8(q, tops);
            let e = _mm512_max_epu16(
                _mm512_max_epu16(
                    _mm512_alignr_epi64::<6>(t, zero),
                    _mm512_alignr_epi64::<4>(t, zero),
                ),
                _mm512_alignr_epi64::<2>(t, zero),
            );
            let run = _mm512_xor_si512(_mm512_max_epu16(q, e), none);
            // (the running minimum includes the cell itself, as a gap of no length that
            // costs GAP_OPEN: never cheaper than the cell)
            let back = _mm512_set1_epi16(((len - x) as u16 * GAP_EXT) as i16);
            let left = _mm512_add_epi16(_mm512_sub_epi16(_mm512_min_epu16(carry, run), back), ramp);
            let v = _mm512_min_epu16(c, left);
            _mm512_mask_storeu_epi16(at, k, v);
            low = _mm512_mask_min_epu16(low, k, low, v);
            carry = _mm512_min_epu16(carry, _mm512_permutexvar_epi16(last, run));
            x += 32;
        }
        let l = _mm256_min_epu16(_mm512_castsi512_si256(low), _mm512_extracti64x4_epi64::<1>(low));
        let l = _mm_min_epu16(_mm256_castsi256_si128(l), _mm256_extracti128_si256::<1>(l));
        (_mm_extract_epi16::<0>(_mm_minpos_epu16(l)) as u16).min(INF)
    }
}

/// Calls `f` with every index of `ids` whose value is one of `want` (at most eight values), in order.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx512f,avx512bw")]
unsafe fn ids_among_avx512(ids: &[u16], want: &[u16], mut f: impl FnMut(usize)) {
    use std::arch::x86_64::*;
    let mut w = [_mm512_setzero_si512(); 8];
    for (k, &x) in want.iter().enumerate() {
        w[k] = _mm512_set1_epi16(x as i16);
    }
    let w = &w[..want.len()];
    let mut i = 0;
    while i + 32 <= ids.len() {
        // SAFETY: 32 values from `i` on lie in `ids`.
        let v = unsafe { _mm512_loadu_si512(ids.as_ptr().add(i).cast()) };
        let mut m: u32 = 0;
        for x in w {
            m |= _mm512_cmpeq_epi16_mask(v, *x);
        }
        while m != 0 {
            f(i + m.trailing_zeros() as usize);
            m &= m - 1;
        }
        i += 32;
    }
    for (j, id) in ids.iter().enumerate().skip(i) {
        if want.contains(id) {
            f(j);
        }
    }
}

/// What following hit `p` with hit `a` adds to a chain's score: the bases of `a` that are new,
/// less the price of the step (an intron of `min_intron` bases or more: a flat price, slightly
/// more for a long one; otherwise the bases the two diagonals differ by).
#[inline]
fn step(min_intron: u32, p: Anchor, a: Anchor) -> f32 {
    let (dq, dt) = ((a.q - p.q) as i64, (a.t - p.t) as i64);
    let d = dt - dq;
    let cost = if d >= min_intron as i64 {
        // an intron: a flat price, slightly more for long ones
        6.0 + 0.5 * (d as f32).log2()
    } else {
        0.5 * d.abs() as f32 + if dq > 3000 { 0.01 * dq as f32 } else { 0.0 }
    };
    (a.ql as i64).min(dq).min(dt.max(0)) as f32 - cost
}

/// A value that [`step`] never exceeds, from integer work alone. An intron costs 6 and half
/// the logarithm of its length; that logarithm is at least the exponent of the length as a
/// float, and it is counted here as one less than the exponent, so that the bound holds
/// whatever the last bits of the library's logarithm are. Every operation here is exact and
/// rounding keeps order, so a predecessor with `f + step_most <= best` also has
/// `f + step <= best`: leaving it out changes no score and no tie.
#[inline]
fn step_most(min_intron: u32, p: Anchor, a: Anchor) -> f32 {
    let (dq, dt) = ((a.q - p.q) as i64, (a.t - p.t) as i64);
    let d = dt - dq;
    let gain = (a.ql as i64).min(dq).min(dt.max(0)) as f32;
    if d >= (min_intron as i64).max(2) {
        let exponent = ((d as f32).to_bits() >> 23) as i32 - 127;
        gain - (5.5 + 0.5 * exponent as f32)
    } else if d >= min_intron as i64 {
        // (an intron of no base or one, when `min_intron` allows it: the logarithm of its
        // length is not positive, and for no base the price has no lower end)
        f32::INFINITY
    } else {
        gain
    }
}

/// How many earlier hits the chaining looks at together.
const CHAIN_BLOCK: usize = 8;

/// Which of eight earlier hits of a locus (read positions `q`, genome positions `t`, chain
/// scores `f`) can still give the hit `a` = (read position, genome position, length) a score
/// above `fj`: bit `x` for hit `x`. A hit can when `a` follows it in the read and in the
/// genome and its score with the bound of [`step_most`] is above `fj` (the exponent of an
/// intron of 2^31 bases or more is counted as 31, which is no more than it is). `intron_from`
/// is the shortest intron, 2 at least. The eight are looked at together and without a
/// branch: of the 40 earlier hits a hit looks at, about half do not precede it in the read,
/// and nearly all the others lie across an intron and cannot win.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[inline]
unsafe fn chain_block_avx2(
    q: &[u32; CHAIN_BLOCK],
    t: &[u32; CHAIN_BLOCK],
    f: &[f32; CHAIN_BLOCK],
    a: (u32, u32, u32),
    intron_from: u32,
    fj: f32,
) -> u32 {
    use std::arch::x86_64::*;
    // SAFETY: each array holds eight values.
    let (vq, vt, vf) = unsafe {
        (
            _mm256_loadu_si256(q.as_ptr().cast()),
            _mm256_loadu_si256(t.as_ptr().cast()),
            _mm256_loadu_ps(f.as_ptr()),
        )
    };
    let (aq, at, ql) = (
        _mm256_set1_epi32(a.0 as i32),
        _mm256_set1_epi32(a.1 as i32),
        _mm256_set1_epi32(a.2 as i32),
    );
    // (x < y for unsigned values: the signed comparison after the top bit is flipped)
    let top = _mm256_set1_epi32(i32::MIN);
    let below =
        |x: __m256i, y: __m256i| _mm256_cmpgt_epi32(_mm256_xor_si256(y, top), _mm256_xor_si256(x, top));
    let follows = _mm256_and_si256(below(vq, aq), below(vt, at));
    let (dq, dt) = (_mm256_sub_epi32(aq, vq), _mm256_sub_epi32(at, vt));
    let gain = _mm256_cvtepi32_ps(_mm256_min_epu32(_mm256_min_epu32(ql, dq), dt));
    let d = _mm256_sub_epi32(dt, dq);
    let no_intron = _mm256_or_si256(below(dt, dq), below(d, _mm256_set1_epi32(intron_from as i32)));
    let as_float = _mm256_cvtepi32_ps(_mm256_min_epu32(d, _mm256_set1_epi32(i32::MAX)));
    let exponent = _mm256_sub_epi32(
        _mm256_srli_epi32::<23>(_mm256_castps_si256(as_float)),
        _mm256_set1_epi32(127),
    );
    let least = _mm256_add_ps(
        _mm256_set1_ps(5.5),
        _mm256_mul_ps(_mm256_set1_ps(0.5), _mm256_cvtepi32_ps(exponent)),
    );
    let least = _mm256_andnot_ps(_mm256_castsi256_ps(no_intron), least);
    let most = _mm256_add_ps(vf, _mm256_sub_ps(gain, least));
    let above = _mm256_cmp_ps::<_CMP_GT_OQ>(most, _mm256_set1_ps(fj));
    _mm256_movemask_ps(_mm256_and_ps(above, _mm256_castsi256_ps(follows))) as u32
}

/// [`chain_block_avx2`] with NEON, four hits at a time.
#[cfg(target_arch = "aarch64")]
#[inline]
fn chain_block_neon(
    q: &[u32; CHAIN_BLOCK],
    t: &[u32; CHAIN_BLOCK],
    f: &[f32; CHAIN_BLOCK],
    a: (u32, u32, u32),
    intron_from: u32,
    fj: f32,
) -> u32 {
    use std::arch::aarch64::*;
    // SAFETY: NEON is part of every aarch64 target, and each array holds eight values.
    unsafe {
        let (aq, at, ql) = (vdupq_n_u32(a.0), vdupq_n_u32(a.1), vdupq_n_u32(a.2));
        let bits = vld1q_u32([1u32, 2, 4, 8].as_ptr());
        let mut can = 0u32;
        for half in 0..2 {
            let (vq, vt, vf) = (
                vld1q_u32(q.as_ptr().add(4 * half)),
                vld1q_u32(t.as_ptr().add(4 * half)),
                vld1q_f32(f.as_ptr().add(4 * half)),
            );
            let follows = vandq_u32(vcltq_u32(vq, aq), vcltq_u32(vt, at));
            let (dq, dt) = (vsubq_u32(aq, vq), vsubq_u32(at, vt));
            let gain = vcvtq_f32_u32(vminq_u32(vminq_u32(ql, dq), dt));
            let d = vsubq_u32(dt, dq);
            let intron = vandq_u32(vcgeq_u32(dt, dq), vcgeq_u32(d, vdupq_n_u32(intron_from)));
            let as_float = vcvtq_f32_u32(vminq_u32(d, vdupq_n_u32(i32::MAX as u32)));
            let exponent = vsubq_s32(
                vreinterpretq_s32_u32(vshrq_n_u32::<23>(vreinterpretq_u32_f32(as_float))),
                vdupq_n_s32(127),
            );
            let least = vaddq_f32(
                vdupq_n_f32(5.5),
                vmulq_f32(vdupq_n_f32(0.5), vcvtq_f32_s32(exponent)),
            );
            let least = vreinterpretq_f32_u32(vandq_u32(vreinterpretq_u32_f32(least), intron));
            let most = vaddq_f32(vf, vsubq_f32(gain, least));
            let ok = vandq_u32(vcgtq_f32(most, vdupq_n_f32(fj)), follows);
            can |= vaddvq_u32(vandq_u32(ok, bits)) << (4 * half);
        }
        can
    }
}

/// Working memory of [`chain_scores`].
#[derive(Default)]
struct ChainBufs {
    /// The best score of a chain that ends with each hit (after `CHAIN_BLOCK` unused values,
    /// when the block kernels ran).
    f: Vec<f32>,
    /// The highest of each eight scores in `f`.
    fmax: Vec<f32>,
    /// The hit before each hit in its best chain (`u32::MAX`: none).
    back: Vec<u32>,
    /// Read and genome positions of the hits, in whole groups of `CHAIN_BLOCK` after one
    /// group that no hit follows.
    q: Vec<u32>,
    t: Vec<u32>,
}

/// How far back in genome order a hit looks for the hit before it in a chain.
const CHAIN_BACK: usize = 40;

/// The chaining scores of the hits of a locus, in genome order: the best score of a chain
/// that ends with each hit, and the hit before it in that chain, into `bufs.back`. Returns
/// the best score and its hit. Each hit looks back over the `CHAIN_BACK` before it, from the
/// nearest; among predecessors that give the same score the nearest is kept.
fn chain_scores(min_intron: u32, hits: &[Anchor], bufs: &mut ChainBufs) -> (f32, usize) {
    // (with `min_intron` 0 two hits on one diagonal are an intron of no base, whose price has
    // no lower end: the bound of the block kernels does not hold, and the one-by-one pass,
    // which is the definition, is run)
    // (and a locus of a few hits is done one by one before the rows for the kernels are laid out)
    #[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
    if min_intron >= 1 && hits.len() >= CHAIN_SMALL && crate::simd_level() != Level::Scalar {
        const B: usize = CHAIN_BLOCK;
        let m = hits.len();
        let ChainBufs { f, fmax, back, q, t } = bufs;
        // (the hits in groups of `B`, after one group that no hit follows; the last group is
        // filled up the same way)
        let len = B + m.next_multiple_of(B);
        for (row, of) in [
            (&mut *q, &(|h: &Anchor| h.q) as &dyn Fn(&Anchor) -> u32),
            (&mut *t, &|h: &Anchor| h.t),
        ] {
            row.clear();
            row.resize(B, u32::MAX);
            row.extend(hits.iter().map(of));
            row.resize(len, u32::MAX);
        }
        f.clear();
        f.resize(len, 0.0);
        fmax.clear();
        back.clear();
        back.resize(m, u32::MAX);
        #[cfg(target_arch = "x86_64")]
        // SAFETY: every level above the scalar one says the processor has AVX2.
        let best = unsafe { chain_scores_avx2(min_intron, hits, q, t, f, fmax, back) };
        #[cfg(target_arch = "aarch64")]
        let best = chain_scores_blocks(min_intron, hits, q, t, f, fmax, back, chain_block_neon);
        f.truncate(B + m);
        return best;
    }
    chain_scores_plain(min_intron, hits, bufs)
}

/// [`chain_scores`], one earlier hit at a time.
fn chain_scores_plain(min_intron: u32, hits: &[Anchor], bufs: &mut ChainBufs) -> (f32, usize) {
    // (the best score among each `G` hits in a row, to pass over them together)
    const G: usize = 8;
    let ChainBufs { f, fmax, back, .. } = bufs;
    f.clear();
    back.clear();
    fmax.clear();
    let (mut best, mut best_i) = (f32::MIN, 0usize);
    for j in 0..hits.len() {
        let a = hits[j];
        let mut fj = a.ql as f32;
        let mut bj = u32::MAX;
        let first = j.saturating_sub(CHAIN_BACK);
        let mut i = j;
        while i > first {
            i -= 1;
            // (a step adds at most the anchor's own length, so a predecessor whose score
            // plus that length is no better than what is in hand cannot win; and when
            // the best of its group of `G` cannot, none of the group can. Once a good
            // predecessor is found, most of the others go this way.)
            if i % G == G - 1 && fmax[i / G] + a.ql as f32 <= fj {
                i -= G - 1;
                continue;
            }
            let p = hits[i];
            if p.q >= a.q || p.t >= a.t || f[i] + a.ql as f32 <= fj {
                continue;
            }
            // (most predecessors that get here lie across an intron, and nearly all of
            // those cannot win either once the least an intron costs is counted: they
            // are passed over before the logarithm in the price is taken)
            if f[i] + step_most(min_intron, p, a) <= fj {
                continue;
            }
            let v = f[i] + step(min_intron, p, a);
            if v > fj {
                fj = v;
                bj = i as u32;
            }
        }
        f.push(fj);
        back.push(bj);
        if j % G == 0 {
            fmax.push(fj);
        } else {
            let g = &mut fmax[j / G];
            *g = g.max(fj);
        }
        if fj > best {
            best = fj;
            best_i = j;
        }
    }
    (best, best_i)
}

/// The fewest hits of a locus that the block kernels of [`chain_scores`] are used for.
const CHAIN_SMALL: usize = 16;

/// [`chain_scores`] with the earlier hits looked at eight at a time, in the groups of eight
/// the hits fall into by their number: `block` (see [`chain_block_avx2`]) says which of a
/// group can still win, and those are scored one by one. A group whose best score cannot win
/// with all of the hit's bases is passed over without a look, as in the pass that goes one
/// hit at a time. `q`, `t` and `f` hold `CHAIN_BLOCK` values ahead of those of the hits and
/// are filled up to whole groups after them, with `u32::MAX` in `q`; `fmax` is empty and
/// `back` all `u32::MAX`; `min_intron` is 1 at least. A hit that is left out cannot score
/// above what is in hand, so the scores and the predecessors are those of
/// [`chain_scores_plain`].
#[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn chain_scores_blocks(
    min_intron: u32,
    hits: &[Anchor],
    q: &[u32],
    t: &[u32],
    f: &mut [f32],
    fmax: &mut Vec<f32>,
    back: &mut [u32],
    block: impl Fn(
        &[u32; CHAIN_BLOCK],
        &[u32; CHAIN_BLOCK],
        &[f32; CHAIN_BLOCK],
        (u32, u32, u32),
        u32,
        f32,
    ) -> u32,
) -> (f32, usize) {
    const B: usize = CHAIN_BLOCK;
    let m = hits.len();
    let len = B + m.next_multiple_of(B);
    let (q, t, f, back) = (&q[..len], &t[..len], &mut f[..len], &mut back[..m]);
    let intron_from = min_intron.max(2);
    let (mut best, mut best_i) = (f32::MIN, 0usize);
    for j in 0..m {
        let a = hits[j];
        let key = (a.q, a.t, a.ql as u32);
        let mut fj = a.ql as f32;
        let mut bj = u32::MAX;
        let first = j.saturating_sub(CHAIN_BACK);
        // (group `g` holds the hits `B * g..B * g + B`, at `B * g + B..` in the three rows)
        let mut g = j.div_ceil(B);
        while g > first / B {
            g -= 1;
            if fmax[g] + a.ql as f32 <= fj {
                continue;
            }
            let at = B * g + B;
            let bq: &[u32; B] = q[at..at + B].try_into().unwrap();
            let bt: &[u32; B] = t[at..at + B].try_into().unwrap();
            let bf: &[f32; B] = f[at..at + B].try_into().unwrap();
            let mut can = block(bq, bt, bf, key, intron_from, fj);
            // (only the hits before this one, and no further back than it looks)
            if j < B * g + B {
                can &= (1 << (j - B * g)) - 1;
            }
            if first > B * g {
                can &= !0 << (first - B * g);
            }
            while can != 0 {
                let x = 31 - can.leading_zeros() as usize;
                can ^= 1 << x;
                let i = B * g + x;
                let p = hits[i];
                // (the score in hand may have risen since the block was looked at)
                if f[i + B] + step_most(min_intron, p, a) <= fj {
                    continue;
                }
                let v = f[i + B] + step(min_intron, p, a);
                if v > fj {
                    fj = v;
                    bj = i as u32;
                }
            }
        }
        f[j + B] = fj;
        back[j] = bj;
        if j % B == 0 {
            fmax.push(fj);
        } else {
            let top = &mut fmax[j / B];
            *top = top.max(fj);
        }
        if fj > best {
            best = fj;
            best_i = j;
        }
    }
    (best, best_i)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn chain_scores_avx2(
    min_intron: u32,
    hits: &[Anchor],
    q: &[u32],
    t: &[u32],
    f: &mut [f32],
    fmax: &mut Vec<f32>,
    back: &mut [u32],
) -> (f32, usize) {
    // SAFETY: this function is built with AVX2 as well.
    chain_scores_blocks(
        min_intron,
        hits,
        q,
        t,
        f,
        fmax,
        back,
        |q, t, f, a, from, fj| unsafe { chain_block_avx2(q, t, f, a, from, fj) },
    )
}

/// The longest stretch of read bases [`site_matches`] takes, and the most exon lengths.
const SITE_BASES: usize = 256;
const SITE_LENGTHS: usize = 64;

/// The exons between two splice sites that match the read bases `mid`, for
/// [`Mapper::site_windows`] (`word(p)` gives the 32 genome bases from `p` on): for every start in `starts` (ascending) and every length in
/// `lens` = (shortest, longest), ascending, such that bit `start + length - lo` of `ends` is
/// set (an exon can end there), the exon is compared with `mid` at every offset it can have
/// in it, and with one difference per eight bases or fewer at the best offset,
/// (differences per 64 bases, start, end) is added to `found`. A read base that is none of
/// the four differs from every base.
fn site_matches(
    word: &impl Fn(u32) -> u64,
    mid: &[u8],
    starts: &[u32],
    ends: &[u64],
    lo: u32,
    lens: (usize, usize),
    found: &mut Vec<(usize, u32, u32)>,
) {
    #[cfg(target_arch = "x86_64")]
    if crate::simd_level() != Level::Scalar {
        // SAFETY: every level above the scalar one says the processor counts bits.
        return unsafe { site_matches_popcnt(word, mid, starts, ends, lo, lens, found) };
    }
    site_matches_body(word, mid, starts, ends, lo, lens, found)
}

/// [`site_matches_body`] built with the instructions that count the bits of a word.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "popcnt,bmi1,bmi2,lzcnt")]
unsafe fn site_matches_popcnt(
    word: &impl Fn(u32) -> u64,
    mid: &[u8],
    starts: &[u32],
    ends: &[u64],
    lo: u32,
    lens: (usize, usize),
    found: &mut Vec<(usize, u32, u32)>,
) {
    site_matches_body(word, mid, starts, ends, lo, lens, found)
}

#[inline(always)]
fn site_matches_body(
    word: &impl Fn(u32) -> u64,
    mid: &[u8],
    starts: &[u32],
    ends: &[u64],
    lo: u32,
    (len_lo, len_hi): (usize, usize),
    found: &mut Vec<(usize, u32, u32)>,
) {
    const LOW: u64 = 0x5555_5555_5555_5555;
    let k = mid.len();
    let span = len_hi + 1 - len_lo;
    assert!(k <= SITE_BASES && span <= SITE_LENGTHS);
    // The 32 read bases from each offset of the stretch, two bits each, to compare 32 bases
    // with the genome at once; and, the same way, which of them are none of the four bases.
    let mut packed = vec![0u64; k + 1];
    let mut other = vec![0u64; k + 1];
    for o in (0..k).rev() {
        packed[o] = (packed[o + 1] << 2) | (mid[o] as u64 & 3);
        other[o] = (other[o + 1] << 2) | (mid[o] >= 4) as u64;
    }
    let all = if span == 64 { !0 } else { (1u64 << span) - 1 };
    let mut genome = [0u64; SITE_BASES / 32];
    for &p in starts {
        if p < lo {
            continue;
        }
        // the lengths at which an exon from `p` can end, as bits
        let at = (p - lo) as usize + len_lo;
        let (i, shift) = (at >> 6, at & 63);
        let mut lens = ends.get(i).copied().unwrap_or(0) >> shift;
        if shift != 0 {
            lens |= ends.get(i + 1).copied().unwrap_or(0) << (64 - shift);
        }
        lens &= all;
        if lens == 0 {
            continue;
        }
        let longest = (len_lo + 63 - lens.leading_zeros() as usize).min(k);
        for (w, g) in genome.iter_mut().enumerate().take(longest.div_ceil(32)) {
            *g = word(p + 32 * w as u32);
        }
        while lens != 0 {
            let len = len_lo + lens.trailing_zeros() as usize;
            lens &= lens - 1;
            // the exon against the stretch at every offset it can have in it
            let allowed = len / 8;
            let n = len.min(k);
            let words = n.div_ceil(32);
            let last = if n.is_multiple_of(32) {
                !0
            } else {
                (1u64 << (2 * (n % 32))) - 1
            };
            let first = if words == 1 { last } else { !0 };
            let offsets = k.saturating_sub(len) + 1;
            let mut best = usize::MAX;
            for (o, (&r, &none)) in packed[..offsets].iter().zip(&other[..offsets]).enumerate() {
                // the first 32 bases: most offsets fail here
                let x = genome[0] ^ r;
                let mut d = ((((x | (x >> 1)) & LOW) | none) & first).count_ones() as usize;
                if d > allowed {
                    continue;
                }
                for w in 1..words {
                    let x = genome[w] ^ packed[o + 32 * w];
                    let mut x = ((x | (x >> 1)) & LOW) | other[o + 32 * w];
                    if w + 1 == words {
                        x &= last;
                    }
                    d += x.count_ones() as usize;
                    if d > allowed {
                        break;
                    }
                }
                best = best.min(d);
            }
            if best <= allowed {
                found.push((best * 64 / len.max(1), p, p + len as u32));
            }
        }
    }
}

/// How far back in genome order a hit of [`fill_scores`] looks, and how close two diagonals
/// are for one hit to continue the other.
const FILL_BACK: usize = 64;
const FILL_NEAR: u32 = 16;

/// Working memory of [`fill_scores`].
#[derive(Default)]
struct FillBufs {
    /// The best score of a chain that ends with each hit (after `CHAIN_BLOCK` unused values,
    /// when the block kernels ran).
    f: Vec<f32>,
    /// The hit before each hit in its best chain (`u32::MAX`: none).
    back: Vec<u32>,
    /// Where each hit starts and ends in the read and in the genome, after `CHAIN_BLOCK`
    /// places that no hit follows.
    q: Vec<u32>,
    t: Vec<u32>,
    qe: Vec<u32>,
    te: Vec<u32>,
}

/// Chaining scores of the level-2 hits inside one gap of a chain, in genome order, for
/// [`Mapper::refine`]: a hit can follow one of the `FILL_BACK` before it that ends before it
/// in the read and in the genome, across an intron (a flat price) or nearly on its diagonal
/// (half a base per base off). The hit before each hit goes into `bufs.back`; returns the
/// hit the best chain ends with. Among predecessors that give the same score the nearest is
/// kept.
fn fill_scores(min_intron: u32, hits: &[Anchor], bufs: &mut FillBufs) -> usize {
    #[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
    if crate::simd_level() != Level::Scalar {
        let m = hits.len();
        let FillBufs {
            f,
            back,
            q,
            t,
            qe,
            te,
        } = bufs;
        for (row, of) in [
            (&mut *q, &(|h: &Anchor| h.q) as &dyn Fn(&Anchor) -> u32),
            (&mut *t, &|h: &Anchor| h.t),
            (&mut *qe, &|h: &Anchor| h.q + h.ql as u32),
            (&mut *te, &|h: &Anchor| h.t + h.tl as u32),
        ] {
            row.clear();
            row.resize(CHAIN_BLOCK, u32::MAX);
            row.extend(hits.iter().map(of));
        }
        f.clear();
        f.resize(CHAIN_BLOCK + m, 0.0);
        back.clear();
        back.resize(m, u32::MAX);
        #[cfg(target_arch = "x86_64")]
        // SAFETY: every level above the scalar one says the processor has AVX2.
        return unsafe { fill_scores_avx2(min_intron, hits, [q, t, qe, te], f, back) };
        #[cfg(target_arch = "aarch64")]
        return fill_scores_blocks(min_intron, hits, [q, t, qe, te], f, back, fill_block_neon);
    }
    fill_scores_plain(min_intron, hits, bufs)
}

/// [`fill_scores`], one earlier hit at a time.
fn fill_scores_plain(min_intron: u32, hits: &[Anchor], bufs: &mut FillBufs) -> usize {
    let FillBufs { f, back, .. } = bufs;
    let min_intron = min_intron as i64;
    let diag = |x: Anchor, y: Anchor| (y.t as i64 - x.t as i64) - (y.q as i64 - x.q as i64);
    f.clear();
    back.clear();
    let (mut best, mut best_j) = (f32::MIN, 0usize);
    for j in 0..hits.len() {
        let h = hits[j];
        let (mut fj, mut bj) = (h.ql as f32, u32::MAX);
        for i in (j.saturating_sub(FILL_BACK)..j).rev() {
            let p = hits[i];
            if p.q + p.ql as u32 > h.q || p.t + p.tl as u32 > h.t {
                continue;
            }
            let d = diag(p, h);
            let cost = if d >= min_intron {
                8.0
            } else if d.abs() <= FILL_NEAR as i64 + (h.q - p.q) as i64 / 8 {
                0.5 * d.abs() as f32
            } else {
                continue;
            };
            if f[i] + h.ql as f32 - cost > fj {
                fj = f[i] + h.ql as f32 - cost;
                bj = i as u32;
            }
        }
        f.push(fj);
        back.push(bj);
        if fj > best {
            (best, best_j) = (fj, j);
        }
    }
    best_j
}

/// The scores that following each of eight earlier hits gives the hit `h` = (read position,
/// genome position), whose length is `ql`, into `v`; returns as bits which of them are
/// above `fj` (a hit that `h` cannot follow is never). `rows` are the starts of the eight in
/// the read and in the genome and their ends in the read and in the genome, `f` their
/// scores. The operations on the scores are those of [`fill_scores_plain`], in its order.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[inline]
unsafe fn fill_block_avx2(
    rows: [&[u32; CHAIN_BLOCK]; 4],
    f: &[f32; CHAIN_BLOCK],
    h: (u32, u32),
    ql: f32,
    min_intron: u32,
    fj: f32,
    v: &mut [f32; CHAIN_BLOCK],
) -> u32 {
    use std::arch::x86_64::*;
    // SAFETY: each array holds eight values.
    let (vq, vt, vqe, vte, vf) = unsafe {
        (
            _mm256_loadu_si256(rows[0].as_ptr().cast()),
            _mm256_loadu_si256(rows[1].as_ptr().cast()),
            _mm256_loadu_si256(rows[2].as_ptr().cast()),
            _mm256_loadu_si256(rows[3].as_ptr().cast()),
            _mm256_loadu_ps(f.as_ptr()),
        )
    };
    let (hq, ht) = (_mm256_set1_epi32(h.0 as i32), _mm256_set1_epi32(h.1 as i32));
    // (x < y for unsigned values: the signed comparison after the top bit is flipped)
    let top = _mm256_set1_epi32(i32::MIN);
    let below =
        |x: __m256i, y: __m256i| _mm256_cmpgt_epi32(_mm256_xor_si256(y, top), _mm256_xor_si256(x, top));
    let not_before = _mm256_or_si256(below(hq, vqe), below(ht, vte));
    let (dq, dt) = (_mm256_sub_epi32(hq, vq), _mm256_sub_epi32(ht, vt));
    // how far apart the two diagonals are, and whether the genome is the one ahead
    let off = _mm256_sub_epi32(_mm256_max_epu32(dt, dq), _mm256_min_epu32(dt, dq));
    let no_intron = _mm256_or_si256(below(dt, dq), below(off, _mm256_set1_epi32(min_intron as i32)));
    let reach = _mm256_add_epi32(_mm256_set1_epi32(FILL_NEAR as i32), _mm256_srli_epi32::<3>(dq));
    let far = below(reach, off);
    let cost = _mm256_blendv_ps(
        _mm256_set1_ps(8.0),
        _mm256_mul_ps(_mm256_set1_ps(0.5), _mm256_cvtepi32_ps(off)),
        _mm256_castsi256_ps(no_intron),
    );
    let value = _mm256_sub_ps(_mm256_add_ps(vf, _mm256_set1_ps(ql)), cost);
    // SAFETY: `v` holds eight values.
    unsafe { _mm256_storeu_ps(v.as_mut_ptr(), value) };
    let never = _mm256_or_si256(not_before, _mm256_and_si256(no_intron, far));
    let above = _mm256_cmp_ps::<_CMP_GT_OQ>(value, _mm256_set1_ps(fj));
    _mm256_movemask_ps(_mm256_andnot_ps(_mm256_castsi256_ps(never), above)) as u32
}

/// [`fill_block_avx2`] with NEON, four hits at a time.
#[cfg(target_arch = "aarch64")]
#[inline]
fn fill_block_neon(
    rows: [&[u32; CHAIN_BLOCK]; 4],
    f: &[f32; CHAIN_BLOCK],
    h: (u32, u32),
    ql: f32,
    min_intron: u32,
    fj: f32,
    v: &mut [f32; CHAIN_BLOCK],
) -> u32 {
    use std::arch::aarch64::*;
    // SAFETY: NEON is part of every aarch64 target, and each array holds eight values.
    unsafe {
        let (hq, ht) = (vdupq_n_u32(h.0), vdupq_n_u32(h.1));
        let bits = vld1q_u32([1u32, 2, 4, 8].as_ptr());
        let mut can = 0u32;
        for half in 0..2 {
            let at = 4 * half;
            let (vq, vt, vqe, vte, vf) = (
                vld1q_u32(rows[0].as_ptr().add(at)),
                vld1q_u32(rows[1].as_ptr().add(at)),
                vld1q_u32(rows[2].as_ptr().add(at)),
                vld1q_u32(rows[3].as_ptr().add(at)),
                vld1q_f32(f.as_ptr().add(at)),
            );
            let before = vandq_u32(vcleq_u32(vqe, hq), vcleq_u32(vte, ht));
            let (dq, dt) = (vsubq_u32(hq, vq), vsubq_u32(ht, vt));
            let off = vsubq_u32(vmaxq_u32(dt, dq), vminq_u32(dt, dq));
            let intron = vandq_u32(vcgeq_u32(dt, dq), vcgeq_u32(off, vdupq_n_u32(min_intron)));
            let reach = vaddq_u32(vdupq_n_u32(FILL_NEAR), vshrq_n_u32::<3>(dq));
            let near = vcleq_u32(off, reach);
            let cost = vbslq_f32(
                intron,
                vdupq_n_f32(8.0),
                vmulq_f32(vdupq_n_f32(0.5), vcvtq_f32_u32(off)),
            );
            let value = vsubq_f32(vaddq_f32(vf, vdupq_n_f32(ql)), cost);
            vst1q_f32(v.as_mut_ptr().add(at), value);
            let ok = vandq_u32(
                vandq_u32(before, vorrq_u32(intron, near)),
                vcgtq_f32(value, vdupq_n_f32(fj)),
            );
            can |= vaddvq_u32(vandq_u32(ok, bits)) << at;
        }
        can
    }
}

/// [`fill_scores`] with the earlier hits scored eight at a time by `block` (see
/// [`fill_block_avx2`]). `rows` and `f` hold `CHAIN_BLOCK` values ahead of those of the hits,
/// with `u32::MAX` in the rows; `back` is all `u32::MAX`.
#[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
#[inline(always)]
fn fill_scores_blocks(
    min_intron: u32,
    hits: &[Anchor],
    rows: [&[u32]; 4],
    f: &mut [f32],
    back: &mut [u32],
    block: impl Fn(
        [&[u32; CHAIN_BLOCK]; 4],
        &[f32; CHAIN_BLOCK],
        (u32, u32),
        f32,
        u32,
        f32,
        &mut [f32; CHAIN_BLOCK],
    ) -> u32,
) -> usize {
    const B: usize = CHAIN_BLOCK;
    let m = hits.len();
    let rows = rows.map(|r| &r[..m + B]);
    let (f, back) = (&mut f[..m + B], &mut back[..m]);
    let mut v = [0.0f32; B];
    let (mut best, mut best_j) = (f32::MIN, 0usize);
    for j in 0..m {
        let h = hits[j];
        let (mut fj, mut bj) = (h.ql as f32, u32::MAX);
        let first = j.saturating_sub(FILL_BACK);
        // (the hits `end - B..end`; they are at `end..end + B` in the rows, and where the
        // block starts before the first hit the places ahead of the hits fill it)
        let mut end = j;
        while end > first {
            let part = rows.map(|r| -> &[u32; B] { r[end..end + B].try_into().unwrap() });
            let bf: &[f32; B] = f[end..end + B].try_into().unwrap();
            let mut can = block(part, bf, (h.q, h.t), h.ql as f32, min_intron, fj, &mut v);
            while can != 0 {
                let x = 31 - can.leading_zeros() as usize;
                can ^= 1 << x;
                if v[x] > fj {
                    fj = v[x];
                    bj = (end + x - B) as u32;
                }
            }
            end = end.saturating_sub(B);
        }
        f[j + B] = fj;
        back[j] = bj;
        if fj > best {
            (best, best_j) = (fj, j);
        }
    }
    best_j
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn fill_scores_avx2(
    min_intron: u32,
    hits: &[Anchor],
    rows: [&[u32]; 4],
    f: &mut [f32],
    back: &mut [u32],
) -> usize {
    // SAFETY: this function is built with AVX2 as well.
    fill_scores_blocks(
        min_intron,
        hits,
        rows,
        f,
        back,
        |rows, f, h, ql, from, fj, v| unsafe { fill_block_avx2(rows, f, h, ql, from, fj, v) },
    )
}

/// Calls `f` with every index of `ids` whose value has its bit set in `marks`, in order: bit
/// `v % 512` for the value `v` (bit `b` is bit `b % 16` of `marks[b / 16]`). Many values share
/// a bit, so `f` gets some indices whose value was not marked; it gets every one whose
/// value was.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx512f,avx512bw")]
unsafe fn ids_marked_avx512(ids: &[u16], marks: &[u16; 32], mut f: impl FnMut(usize)) {
    use std::arch::x86_64::*;
    // SAFETY: `marks` holds 32 values.
    let table = unsafe { _mm512_loadu_si512(marks.as_ptr().cast()) };
    let (one, low) = (_mm512_set1_epi16(1), _mm512_set1_epi16(15));
    let mut i = 0;
    while i + 32 <= ids.len() {
        // SAFETY: 32 values from `i` on lie in `ids`.
        let v = unsafe { _mm512_loadu_si512(ids.as_ptr().add(i).cast()) };
        // (the word of the table is chosen by the low five bits of the index it is given)
        let words = _mm512_permutexvar_epi16(_mm512_srli_epi16::<4>(v), table);
        let bits = _mm512_srlv_epi16(words, _mm512_and_si512(v, low));
        let mut m: u32 = _mm512_test_epi16_mask(bits, one);
        while m != 0 {
            f(i + m.trailing_zeros() as usize);
            m &= m - 1;
        }
        i += 32;
    }
    for (j, &id) in ids.iter().enumerate().skip(i) {
        if marks[(id as usize % 512) / 16] >> (id % 16) & 1 == 1 {
            f(j);
        }
    }
}

/// The most pieces of a gap's read bases looked for in one approximate search.
const SCAN_PIECES: usize = 16;

/// Approximate search of the genome `[lo, hi)` (`word(p)` gives the 32 bases from `p` on) for pieces of a read (Myers' bit-vector
/// method): `pieces` gives each piece's length and the edits allowed (second and third
/// field), `peq[k][c]` the positions of piece `k` that hold base `c`. For every run of genome
/// positions where a piece ends within its allowed edits, the run's best position is added
/// to `found` as (edits per 64 bases, piece, position after the match).
fn scan(
    word: &impl Fn(u32) -> u64,
    lo: u32,
    hi: u32,
    pieces: &[(usize, usize, u32)],
    peq: &[[u64; 4]; SCAN_PIECES],
    found: &mut Vec<(u32, usize, u32)>,
) {
    #[cfg(target_arch = "x86_64")]
    if crate::simd_level() == Level::Avx512 {
        // SAFETY: the level says the processor has AVX-512 F.
        unsafe {
            match pieces.len().div_ceil(8) {
                0 => {}
                1 => scan_avx512::<1>(word, lo, hi, pieces, peq, found),
                _ => scan_avx512::<2>(word, lo, hi, pieces, peq, found),
            }
        }
        return;
    }
    #[cfg(target_arch = "x86_64")]
    if crate::simd_level() == Level::Avx2 {
        // SAFETY: the level says the processor has AVX2.
        unsafe {
            match pieces.len().div_ceil(4) {
                0 => {}
                1 => scan_avx2::<1>(word, lo, hi, pieces, peq, found),
                2 => scan_avx2::<2>(word, lo, hi, pieces, peq, found),
                3 => scan_avx2::<3>(word, lo, hi, pieces, peq, found),
                _ => scan_avx2::<4>(word, lo, hi, pieces, peq, found),
            }
        }
        return;
    }
    #[cfg(target_arch = "aarch64")]
    if crate::simd_level() == Level::Neon {
        match pieces.len().div_ceil(2) {
            0 => {}
            1 => scan_neon::<1>(word, lo, hi, pieces, peq, found),
            2 => scan_neon::<2>(word, lo, hi, pieces, peq, found),
            3 => scan_neon::<3>(word, lo, hi, pieces, peq, found),
            4 => scan_neon::<4>(word, lo, hi, pieces, peq, found),
            5 => scan_neon::<5>(word, lo, hi, pieces, peq, found),
            6 => scan_neon::<6>(word, lo, hi, pieces, peq, found),
            7 => scan_neon::<7>(word, lo, hi, pieces, peq, found),
            _ => scan_neon::<8>(word, lo, hi, pieces, peq, found),
        }
        return;
    }
    scan_plain(word, lo, hi, pieces, peq, found)
}

fn scan_plain(
    word: &impl Fn(u32) -> u64,
    lo: u32,
    hi: u32,
    pieces: &[(usize, usize, u32)],
    peq: &[[u64; 4]; SCAN_PIECES],
    found: &mut Vec<(u32, usize, u32)>,
) {
    let n = pieces.len();
    let mut top = [0u64; SCAN_PIECES];
    let (mut pv, mut mv) = ([0u64; SCAN_PIECES], [0u64; SCAN_PIECES]);
    let mut score = [0u32; SCAN_PIECES];
    // the best end of the run of matching positions each piece is in: (edits, position)
    let mut run = [(u32::MAX, 0u32); SCAN_PIECES];
    for (k, &(_, len, _)) in pieces.iter().enumerate() {
        top[k] = 1 << (len - 1);
        pv[k] = if len == 64 { !0 } else { (1u64 << len) - 1 };
        score[k] = len as u32;
    }
    let mut p = lo;
    while p < hi {
        let w = word(p);
        let cnt = (hi - p).min(32);
        for j in 0..cnt {
            let c = ((w >> (2 * j)) & 3) as usize;
            for k in 0..n {
                let eq = peq[k][c];
                let xv = eq | mv[k];
                let xh = (((eq & pv[k]).wrapping_add(pv[k])) ^ pv[k]) | eq;
                let mut ph = mv[k] | !(xh | pv[k]);
                let mut mh = pv[k] & xh;
                score[k] += (ph & top[k] != 0) as u32;
                score[k] -= (mh & top[k] != 0) as u32;
                ph <<= 1;
                mh <<= 1;
                pv[k] = mh | !(xv | ph);
                mv[k] = ph & xv;
                if score[k] <= pieces[k].2 {
                    if score[k] < run[k].0 {
                        run[k] = (score[k], p + j + 1);
                    }
                } else if run[k].0 != u32::MAX {
                    found.push((run[k].0 * 64 / pieces[k].1 as u32, k, run[k].1));
                    run[k].0 = u32::MAX;
                }
            }
        }
        p += cnt;
    }
    for k in 0..n {
        if run[k].0 != u32::MAX {
            found.push((run[k].0 * 64 / pieces[k].1 as u32, k, run[k].1));
        }
    }
}

/// [`scan_plain`] for up to `2 * V` pieces, one piece per 64-bit lane of `V` NEON vectors,
/// with the same results in the same order. A step of a piece waits for the step before it
/// and the vectors do not wait for one another, so all of them go through the genome in one
/// pass. With two lanes a vector the pass must take few operations a vector to be worth it,
/// and the steps are written for that:
///
/// * every piece lies at the top of its lane, so the bit that moves the score is the sign
///   bit whatever the piece's length, and the score takes it by two shifts that add (the
///   bits below a piece are kept set in `pv`, where they start no carry and change nothing
///   above them);
/// * `xh | pv` is the sum, `pv` and the matches together, and `pv & xh` the bits of `pv`
///   that the sum cleared with those that match, so neither waits for `xh` itself, which is
///   never made;
/// * whether any piece is within its limit is one comparison a vector and one test a base;
///   the pieces are looked at one by one only then, or to close the runs that were open.
#[cfg(target_arch = "aarch64")]
fn scan_neon<const V: usize>(
    word: &impl Fn(u32) -> u64,
    lo: u32,
    hi: u32,
    pieces: &[(usize, usize, u32)],
    peq: &[[u64; 4]; SCAN_PIECES],
    found: &mut Vec<(u32, usize, u32)>,
) {
    use std::arch::aarch64::*;
    let n = pieces.len().min(2 * V);
    // (a lane with no piece: nothing matches, its score never moves and is never within its
    // limit)
    let mut eqs = [[[0u64; 2]; V]; 4];
    let (mut scores, mut limits) = ([[1u64 << 32; 2]; V], [[0u64; 2]; V]);
    for k in 0..n {
        let (_, len, allowed) = pieces[k];
        assert!((1..=64).contains(&len));
        let (v, l) = (k / 2, k % 2);
        for c in 0..4 {
            eqs[c][v][l] = peq[k][c] << (64 - len);
        }
        scores[v][l] = len as u64;
        limits[v][l] = allowed as u64;
    }
    // SAFETY (all loads and stores below): the arrays hold two 64-bit values.
    unsafe {
        let load = |x: &[u64; 2]| vld1q_u64(x.as_ptr());
        let eq: [[uint64x2_t; V]; 4] = std::array::from_fn(|c| std::array::from_fn(|v| load(&eqs[c][v])));
        let limit: [uint64x2_t; V] = std::array::from_fn(|v| load(&limits[v]));
        let mut pv = [vdupq_n_u64(!0); V];
        let mut mv = [vdupq_n_u64(0); V];
        let mut score: [uint64x2_t; V] = std::array::from_fn(|v| load(&scores[v]));
        let mut run = [(u32::MAX, 0u32); SCAN_PIECES];
        let mut open = false;
        let mut p = lo;
        while p < hi {
            let w = word(p);
            let cnt = (hi - p).min(32);
            for j in 0..cnt {
                let e = &eq[((w >> (2 * j)) & 3) as usize];
                let mut within = vdupq_n_u64(0);
                for v in 0..V {
                    let (e, pv0, mv0) = (e[v], pv[v], mv[v]);
                    let both = vandq_u64(e, pv0);
                    let sum = vaddq_u64(both, pv0);
                    let ph = vornq_u64(mv0, vorrq_u64(sum, vorrq_u64(pv0, e)));
                    let mh = vorrq_u64(vbicq_u64(pv0, sum), both);
                    let xv = vorrq_u64(e, mv0);
                    // (up by one where `ph` has the top bit, down by one where `mh` has it)
                    let s = vsraq_n_u64::<63>(score[v], ph);
                    let s = vreinterpretq_u64_s64(vsraq_n_s64::<63>(
                        vreinterpretq_s64_u64(s),
                        vreinterpretq_s64_u64(mh),
                    ));
                    score[v] = s;
                    let ph = vshlq_n_u64::<1>(ph);
                    let mh = vshlq_n_u64::<1>(mh);
                    pv[v] = vornq_u64(mh, vorrq_u64(xv, ph));
                    mv[v] = vandq_u64(ph, xv);
                    within = vorrq_u64(within, vcleq_u64(s, limit[v]));
                }
                if open | (vmaxvq_u32(vreinterpretq_u32_u64(within)) != 0) {
                    let mut sv = [[0u64; 2]; V];
                    for v in 0..V {
                        vst1q_u64(sv[v].as_mut_ptr(), score[v]);
                    }
                    open = false;
                    for k in 0..n {
                        let s = sv[k / 2][k % 2] as u32;
                        if s <= pieces[k].2 {
                            open = true;
                            if s < run[k].0 {
                                run[k] = (s, p + j + 1);
                            }
                        } else if run[k].0 != u32::MAX {
                            found.push((run[k].0 * 64 / pieces[k].1 as u32, k, run[k].1));
                            run[k].0 = u32::MAX;
                        }
                    }
                }
            }
            p += cnt;
        }
        for k in 0..n {
            if run[k].0 != u32::MAX {
                found.push((run[k].0 * 64 / pieces[k].1 as u32, k, run[k].1));
            }
        }
    }
}

/// [`scan_plain`] for up to `4 * V` pieces, one piece per 64-bit lane of `V` vectors, with the
/// same results (in another order: the callers sort them). Each step of a piece waits for the
/// step before it, and the vectors do not wait for one another: all of them go through the
/// genome in one pass, in about the time one alone takes.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn scan_avx2<const V: usize>(
    word: &impl Fn(u32) -> u64,
    lo: u32,
    hi: u32,
    pieces: &[(usize, usize, u32)],
    peq: &[[u64; 4]; SCAN_PIECES],
    found: &mut Vec<(u32, usize, u32)>,
) {
    use std::arch::x86_64::*;
    let n = pieces.len().min(4 * V);
    // (a lane with no piece: its score never moves and is never within its limit)
    let mut eqs = [[[0u64; 4]; V]; 4];
    let (mut tops, mut pvs, mut scores, mut limits) = (
        [[0u64; 4]; V],
        [[0u64; 4]; V],
        [[1u64 << 32; 4]; V],
        [[0u64; 4]; V],
    );
    for k in 0..n {
        let (_, len, allowed) = pieces[k];
        let (v, l) = (k / 4, k % 4);
        for c in 0..4 {
            eqs[c][v][l] = peq[k][c];
        }
        tops[v][l] = 1 << (len - 1);
        pvs[v][l] = if len == 64 { !0 } else { (1u64 << len) - 1 };
        scores[v][l] = len as u64;
        limits[v][l] = allowed as u64;
    }
    // SAFETY (all loads and stores below): the arrays hold four 64-bit values.
    unsafe {
        let load = |x: &[u64; 4]| _mm256_loadu_si256(x.as_ptr().cast());
        let eq: [[__m256i; V]; 4] = std::array::from_fn(|c| std::array::from_fn(|v| load(&eqs[c][v])));
        let top: [__m256i; V] = std::array::from_fn(|v| load(&tops[v]));
        let limit: [__m256i; V] = std::array::from_fn(|v| load(&limits[v]));
        let mut pv: [__m256i; V] = std::array::from_fn(|v| load(&pvs[v]));
        let mut mv = [_mm256_setzero_si256(); V];
        let mut score: [__m256i; V] = std::array::from_fn(|v| load(&scores[v]));
        let (zero, ones) = (_mm256_setzero_si256(), _mm256_set1_epi64x(-1));
        let mut run = [(u32::MAX, 0u32); SCAN_PIECES];
        let mut open = 0u32;
        let mut p = lo;
        while p < hi {
            let w = word(p);
            let cnt = (hi - p).min(32);
            for j in 0..cnt {
                let e = &eq[((w >> (2 * j)) & 3) as usize];
                let mut within = 0u32;
                for v in 0..V {
                    let (e, pv0, mv0) = (e[v], pv[v], mv[v]);
                    let xv = _mm256_or_si256(e, mv0);
                    let xh = _mm256_or_si256(
                        _mm256_xor_si256(_mm256_add_epi64(_mm256_and_si256(e, pv0), pv0), pv0),
                        e,
                    );
                    let ph = _mm256_or_si256(mv0, _mm256_andnot_si256(_mm256_or_si256(xh, pv0), ones));
                    let mh = _mm256_and_si256(pv0, xh);
                    // (the score goes up by one where `ph` has the top bit and down by one
                    // where `mh` has it. A comparison gives -1 where the bit is not set, so
                    // the two steps together are the first comparison less the second.)
                    let no_up = _mm256_cmpeq_epi64(_mm256_and_si256(ph, top[v]), zero);
                    let no_down = _mm256_cmpeq_epi64(_mm256_and_si256(mh, top[v]), zero);
                    score[v] = _mm256_add_epi64(score[v], _mm256_sub_epi64(no_up, no_down));
                    let ph = _mm256_slli_epi64::<1>(ph);
                    let mh = _mm256_slli_epi64::<1>(mh);
                    pv[v] = _mm256_or_si256(mh, _mm256_andnot_si256(_mm256_or_si256(xv, ph), ones));
                    mv[v] = _mm256_and_si256(ph, xv);
                    // (scores and limits are far below 2^63: the signed comparison serves)
                    let over = _mm256_cmpgt_epi64(score[v], limit[v]);
                    within |= (!_mm256_movemask_pd(_mm256_castsi256_pd(over)) as u32 & 15) << (4 * v);
                }
                if within | open != 0 {
                    let mut sv = [[0u64; 4]; V];
                    for v in 0..V {
                        _mm256_storeu_si256(sv[v].as_mut_ptr().cast(), score[v]);
                    }
                    for k in 0..n {
                        let s = sv[k / 4][k % 4] as u32;
                        if within >> k & 1 == 1 {
                            if s < run[k].0 {
                                run[k] = (s, p + j + 1);
                            }
                        } else if run[k].0 != u32::MAX {
                            found.push((run[k].0 * 64 / pieces[k].1 as u32, k, run[k].1));
                            run[k].0 = u32::MAX;
                        }
                    }
                    open = within;
                }
            }
            p += cnt;
        }
        for k in 0..n {
            if run[k].0 != u32::MAX {
                found.push((run[k].0 * 64 / pieces[k].1 as u32, k, run[k].1));
            }
        }
    }
}

/// [`scan_avx2`] with eight pieces to a vector: up to `8 * V` pieces in one pass.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx512f")]
unsafe fn scan_avx512<const V: usize>(
    word: &impl Fn(u32) -> u64,
    lo: u32,
    hi: u32,
    pieces: &[(usize, usize, u32)],
    peq: &[[u64; 4]; SCAN_PIECES],
    found: &mut Vec<(u32, usize, u32)>,
) {
    use std::arch::x86_64::*;
    let n = pieces.len().min(8 * V);
    // (a lane with no piece: its score never moves and is never within its limit)
    let mut eqs = [[[0u64; 8]; V]; 4];
    let (mut tops, mut pvs, mut scores, mut limits) = (
        [[0u64; 8]; V],
        [[0u64; 8]; V],
        [[1u64 << 32; 8]; V],
        [[0u64; 8]; V],
    );
    for k in 0..n {
        let (_, len, allowed) = pieces[k];
        let (v, l) = (k / 8, k % 8);
        for c in 0..4 {
            eqs[c][v][l] = peq[k][c];
        }
        tops[v][l] = 1 << (len - 1);
        pvs[v][l] = if len == 64 { !0 } else { (1u64 << len) - 1 };
        scores[v][l] = len as u64;
        limits[v][l] = allowed as u64;
    }
    // SAFETY (all loads and stores below): the arrays hold eight 64-bit values.
    unsafe {
        let load = |x: &[u64; 8]| _mm512_loadu_si512(x.as_ptr().cast());
        let eq: [[__m512i; V]; 4] = std::array::from_fn(|c| std::array::from_fn(|v| load(&eqs[c][v])));
        let top: [__m512i; V] = std::array::from_fn(|v| load(&tops[v]));
        let limit: [__m512i; V] = std::array::from_fn(|v| load(&limits[v]));
        let mut pv: [__m512i; V] = std::array::from_fn(|v| load(&pvs[v]));
        let mut mv = [_mm512_setzero_si512(); V];
        let mut score: [__m512i; V] = std::array::from_fn(|v| load(&scores[v]));
        let (one, ones) = (_mm512_set1_epi64(1), _mm512_set1_epi64(-1));
        let mut run = [(u32::MAX, 0u32); SCAN_PIECES];
        let mut open = 0u32;
        let mut p = lo;
        while p < hi {
            let w = word(p);
            let cnt = (hi - p).min(32);
            for j in 0..cnt {
                let e = &eq[((w >> (2 * j)) & 3) as usize];
                let mut within = 0u32;
                for v in 0..V {
                    let (e, pv0, mv0) = (e[v], pv[v], mv[v]);
                    let xv = _mm512_or_si512(e, mv0);
                    let xh = _mm512_or_si512(
                        _mm512_xor_si512(_mm512_add_epi64(_mm512_and_si512(e, pv0), pv0), pv0),
                        e,
                    );
                    let ph = _mm512_or_si512(mv0, _mm512_andnot_si512(_mm512_or_si512(xh, pv0), ones));
                    let mh = _mm512_and_si512(pv0, xh);
                    let s = score[v];
                    let s = _mm512_mask_add_epi64(s, _mm512_test_epi64_mask(ph, top[v]), s, one);
                    let s = _mm512_mask_sub_epi64(s, _mm512_test_epi64_mask(mh, top[v]), s, one);
                    score[v] = s;
                    let ph = _mm512_slli_epi64::<1>(ph);
                    let mh = _mm512_slli_epi64::<1>(mh);
                    pv[v] = _mm512_or_si512(mh, _mm512_andnot_si512(_mm512_or_si512(xv, ph), ones));
                    mv[v] = _mm512_and_si512(ph, xv);
                    within |= (_mm512_cmple_epu64_mask(s, limit[v]) as u32) << (8 * v);
                }
                if within | open != 0 {
                    let mut sv = [[0u64; 8]; V];
                    for v in 0..V {
                        _mm512_storeu_si512(sv[v].as_mut_ptr().cast(), score[v]);
                    }
                    for k in 0..n {
                        let s = sv[k / 8][k % 8] as u32;
                        if within >> k & 1 == 1 {
                            if s < run[k].0 {
                                run[k] = (s, p + j + 1);
                            }
                        } else if run[k].0 != u32::MAX {
                            found.push((run[k].0 * 64 / pieces[k].1 as u32, k, run[k].1));
                            run[k].0 = u32::MAX;
                        }
                    }
                    open = within;
                }
            }
            p += cnt;
        }
        for k in 0..n {
            if run[k].0 != u32::MAX {
                found.push((run[k].0 * 64 / pieces[k].1 as u32, k, run[k].1));
            }
        }
    }
}

/// The most a read's usual junction cost per base (times 64) may raise the bar for a doubtful
/// junction.
const USUAL_CAP: u32 = 40;
/// The share of a read's seeds (numerator, denominator) over the usual cap from which it is
/// mapped with the cap for repeats ([`MapOptions::repeat_cap`]).
const REPEAT_SHARE: (usize, usize) = (1, 3);

/// Short-word search of a gap: the longest intron searched, and the read bases the matches on
/// one diagonal must cover.
const WORD_SPAN: u32 = 100_000;
const WORD_COVER: u32 = 14;
/// Approximate search of a gap: the edits allowed in a piece of 32 and of 48 read bases.
const SCAN_EDITS: [u32; 2] = [11, 17];
/// The same at a read end, where what remains of the read may not belong to the transcript.
const SCAN_EDITS_END: [u32; 2] = [11, 17];
/// How far from a read end's last aligned base the approximate search looks.
const SCAN_END_SPAN: u32 = 6_000;
/// By how much a read-end solution through an exon found that way must beat clipping.
const SCAN_END_MARGIN: u32 = 20;

/// By how much a read-end solution with an unknown junction must beat clipping: for usual
/// sites and a short intron, usual sites and a long one, other sites and a short intron,
/// other sites and a long one. `END_NEAR` divides short from long.
const END_MARGIN: [u32; 4] = [2, 16, 16, 32];
/// The margin that no read-end solution meets: for an unknown junction with a site that is of
/// none of the kinds of splice site.
const END_REFUSE: u32 = u32::MAX / 4;
const END_NEAR: u32 = 20_000;

/// The cost of a site unknown to the annotation ([`MapOptions::novel_site_cost`]) grows from
/// its value on a clean read to that on a noisy one. A read counts as clean when its chain's anchors cover this share of the read bases the
/// chain spans (in percent), and as fully noisy when they cover no more than the second.
const CLEAN_COVER: u32 = 88;
const NOISY_COVER: u32 = 63;

thread_local! {
    /// The cost of an unknown site on the read being mapped, and whether it was set for it yet
    /// (the first chain built sets it, so that all of a read's hits are priced alike).
    static UNKNOWN: std::cell::Cell<(u16, bool)> = const { std::cell::Cell::new((5, false)) };
    /// The most a known site with a known neighbour costs on the read being mapped
    /// ([`MapOptions::known_site_flank_cost`], by how noisy the read is; 0 during the search
    /// past a read end).
    static KNOWN_FLANK: std::cell::Cell<u16> = const { std::cell::Cell::new(0) };
    /// What a site costs by its bases on the read being mapped ([`Prices`]).
    static PRICES: std::cell::Cell<Prices> = const { std::cell::Cell::new(Prices::DEFAULT) };
}

/// The cost of a splice site of each kind, indexed by the kind's code: the codes are the
/// default costs (`0`, `FLANK`, `SEMI`, `ATAC`, `NONCANON`), which the code that tells kinds of
/// site apart compares with, whatever the costs in use.
#[derive(Clone, Copy)]
struct Prices([u16; NONCANON as usize + 1]);

impl Prices {
    const DEFAULT: Prices = Prices::new(FLANK, SEMI, ATAC, NONCANON);

    const fn new(flank: u16, gc_ag: u16, at_ac: u16, other: u16) -> Prices {
        let mut t = [0; NONCANON as usize + 1];
        t[FLANK as usize] = flank;
        t[SEMI as usize] = gc_ag;
        t[ATAC as usize] = at_ac;
        t[NONCANON as usize] = other;
        Prices(t)
    }

    #[inline]
    fn of(&self, kind: u16) -> u16 {
        self.0[kind as usize]
    }
}

/// Motif cost of an intron's left end at `p` (its first base) and of its right end at `p` (the
/// first exon base after it), for a transcript on the forward or reverse strand. On the
/// reverse strand the left end is the reverse complement of the acceptor.
/// Small cost of a canonical site whose neighbouring base is not the usual one: GT is mostly
/// followed by A or G, and AG mostly preceded by C or T (as minimap2's `--splice-flank`).
const FLANK: u16 = 5;

/// Motif cost of a left end whose first three intron bases are `b0`, `b1`, `b2`.
const fn donor_code(minus: bool, b0: u8, b1: u8, b2: u8) -> u16 {
    match (minus, b0, b1) {
        // GT, then A or G; CT (= AG on the other strand), then A or G (= C or T before the AG)
        (false, 2, 3) | (true, 1, 3) => {
            if matches!(b2, 0 | 2) {
                0
            } else {
                FLANK
            }
        }
        (false, 2, 1) => SEMI,                // GC
        (false, 0, 3) | (true, 2, 3) => ATAC, // AT; GT (= AC)
        _ => NONCANON,
    }
}

/// Motif cost of a right end whose last three intron bases are `b3`, `b2`, `b1` (in genome
/// order).
const fn acceptor_code(minus: bool, b3: u8, b2: u8, b1: u8) -> u16 {
    match (minus, b2, b1) {
        // C or T, then AG; C or T, then AC (= GT on the other strand, followed by A or G)
        (false, 0, 2) | (true, 0, 1) => {
            if matches!(b3, 1 | 3) {
                0
            } else {
                FLANK
            }
        }
        (true, 2, 1) => SEMI,                 // GC (= a GC donor)
        (false, 0, 1) | (true, 0, 3) => ATAC, // AC; AT (= an AT donor)
        _ => NONCANON,
    }
}

/// The two functions above for every three bases (the first lowest, two bits each), per
/// strand.
const fn motif_table(donor: bool) -> [[u16; 64]; 2] {
    let mut t = [[0u16; 64]; 2];
    let mut s = 0;
    while s < 2 {
        let mut c = 0;
        while c < 64 {
            let (x, y, z) = ((c & 3) as u8, ((c >> 2) & 3) as u8, ((c >> 4) & 3) as u8);
            t[s][c] = if donor {
                donor_code(s == 1, x, y, z)
            } else {
                acceptor_code(s == 1, x, y, z)
            };
            c += 1;
        }
        s += 1;
    }
    t
}
static DONOR: [[u16; 64]; 2] = motif_table(true);
static ACCEPTOR: [[u16; 64]; 2] = motif_table(false);

#[inline]
pub(crate) fn donor_motif(ix: &GenomeIndex, p: u32, minus: bool) -> u16 {
    if p + 3 > ix.total_len() || p < 1 {
        return NONCANON;
    }
    donor_code(minus, ix.base(p), ix.base(p + 1), ix.base(p + 2))
}

#[inline]
pub(crate) fn acceptor_motif(ix: &GenomeIndex, p: u32, minus: bool) -> u16 {
    if p < 3 {
        return NONCANON;
    }
    acceptor_code(minus, ix.base(p - 3), ix.base(p - 2), ix.base(p - 1))
}

/// [`donor_pen`] and [`acceptor_pen`] at each of `lo..=hi`, from the bases read once:
/// `bases` receives those of `[lo - 3, hi + 3)`. Returns false, with nothing filled, when
/// the range is too near an end of the genome for that (the caller
/// then asks site by site).
pub(crate) fn site_pens(
    ix: &GenomeIndex,
    lo: u32,
    hi: u32,
    minus: bool,
    bases: &mut Vec<u8>,
    donors: &mut Vec<u32>,
    acceptors: &mut Vec<u32>,
) -> bool {
    if lo < 3 || hi as u64 + 3 > ix.total_len() as u64 {
        return false;
    }
    ix.bases(lo - 3, hi + 3, bases);
    let n = (hi - lo) as usize + 1;
    let (dt, at) = (&DONOR[minus as usize], &ACCEPTOR[minus as usize]);
    let prices = PRICES.get();
    donors.clear();
    acceptors.clear();
    // (the three bases before position lo + k are bases[k..k + 3], the three from it on
    // bases[k + 3..k + 6])
    let mut c = (bases[0] | (bases[1] << 2) | (bases[2] << 4)) as usize;
    for k in 0..n {
        acceptors.push(prices.of(at[c]) as u32);
        let d = (bases[k + 3] | (bases[k + 4] << 2) | (bases[k + 5] << 4)) as usize;
        donors.push(prices.of(dt[d]) as u32);
        c = (c >> 2) | ((bases[k + 3] as usize) << 4);
    }
    // With known junctions: a known site costs nothing, any other its motif and the price of
    // an unknown site (as `donor_pen` and `acceptor_pen`).
    if let Some(j) = &ix.junctions {
        let unknown = UNKNOWN.get().0 as u32;
        donors.iter_mut().for_each(|c| *c += unknown);
        acceptors.iter_mut().for_each(|c| *c += unknown);
        for &p in j.sites_in(lo, hi, minus, false) {
            let k = (p - lo) as usize;
            let d = (bases[k + 3] | (bases[k + 4] << 2) | (bases[k + 5] << 4)) as usize;
            donors[k] = known_price(j, p, minus, false, dt[d]) as u32;
        }
        for &p in j.sites_in(lo, hi, minus, true) {
            let k = (p - lo) as usize;
            let c = (bases[k] | (bases[k + 1] << 2) | (bases[k + 2] << 4)) as usize;
            acceptors[k] = known_price(j, p, minus, true, at[c]) as u32;
        }
    }
    true
}

/// Another known site of the same side this close to a known site makes the two rivals:
/// the read's edits alone tell them apart poorly ([`MapOptions::known_site_flank_cost`]).
const KNOWN_RIVAL_REACH: u32 = 30;
/// A known site with a rival costs the most from this anchor cover of the read down (in
/// percent, as `NOISY_COVER`), and nothing from `CLEAN_COVER` up.
const KNOWN_FULL_COVER: u32 = 75;

/// What the known site `p` costs: nothing, unless the read is noisy and another known site of
/// the same side lies within reach; then what its bases (of kind `kind`) would cost, up to
/// the limit set for the read.
#[inline]
fn known_price(j: &crate::junctions::Junctions, p: u32, minus: bool, right: bool, kind: u16) -> u16 {
    let top = KNOWN_FLANK.get();
    if top == 0 || kind == 0 {
        return 0;
    }
    let r = KNOWN_RIVAL_REACH;
    if j.sites_in(p.saturating_sub(r), p.saturating_add(r), minus, right)
        .len()
        > 1
    {
        PRICES.get().of(kind).min(top)
    } else {
        0
    }
}

/// Cost of an intron's left end at `p`: for a known site nothing, or [`known_price`]; otherwise the motif cost,
/// and a little more when junctions were given and this is not one of them.
#[inline]
pub(crate) fn donor_pen(ix: &GenomeIndex, p: u32, minus: bool) -> u16 {
    match &ix.junctions {
        Some(j) if j.left_site(p, minus) => {
            if KNOWN_FLANK.get() == 0 {
                0
            } else {
                known_price(j, p, minus, false, donor_motif(ix, p, minus))
            }
        }
        Some(_) => PRICES.get().of(donor_motif(ix, p, minus)) + UNKNOWN.get().0,
        None => PRICES.get().of(donor_motif(ix, p, minus)),
    }
}

/// Cost of an intron's right end at `p`, as [`donor_pen`].
#[inline]
pub(crate) fn acceptor_pen(ix: &GenomeIndex, p: u32, minus: bool) -> u16 {
    match &ix.junctions {
        Some(j) if j.right_site(p, minus) => {
            if KNOWN_FLANK.get() == 0 {
                0
            } else {
                known_price(j, p, minus, true, acceptor_motif(ix, p, minus))
            }
        }
        Some(_) => PRICES.get().of(acceptor_motif(ix, p, minus)) + UNKNOWN.get().0,
        None => PRICES.get().of(acceptor_motif(ix, p, minus)),
    }
}

/// A junction placed between two fixed points.
#[derive(Clone, Copy, Debug, Default)]
struct Placed {
    /// Read position where the downstream exon starts.
    q: u32,
    /// Last-exon end (first intron base) and next-exon start on the genome.
    donor: u32,
    acceptor: u32,
    cost: u16,
    /// How the junction was made: `d` placed directly, `p` placed directly although the fit
    /// was poor, `w` by the gap solver through an exon that level-2 cores pointed to, `s` through
    /// one found between splice sites, `e` at a read end.
    origin: u8,
}

/// Known exons shorter than this are tried inside any junction that did not fit exactly.
/// Read ends of up to this many unaligned bases are aligned to the genome next to the hit.
const END_CLOSE: u32 = 16;
/// Past a read end, seed hits of one candidate exon lie at most this many read bases apart, and
/// a single hit counts only this close to where the alignment stopped.
const END_HIT_GAP: u32 = 64;
/// The splice-site search past a read end is for fewer unexplained bases than this.
const SITE_END_MAX: u32 = 25;
/// How far back, at most, a further round of the read-end search starts from where the round
/// before it stopped.
const END_BACK: u32 = 12;
/// The approximate search past a read end is for at least this many unexplained bases.
const SCAN_END_MIN: u32 = 40;
/// Price of a known intron at a read end (besides its sites, which cost nothing).
const KNOWN_END: u32 = 8;
/// The most unexplained read bases at an end for which the known introns are tried on their own
/// (more than that is another exon or more, and the seeds find those).
const KNOWN_END_SPAN: u32 = 60;
/// A run of A at the end of a read (of T at its start), scored +1 per base of the run and -3 per
/// other base, is a poly(A) tail from this score on.
const TAIL_RUN: i32 = 12;
const MICRO_EXON: u32 = 20;

/// Reference skips shorter than this are written as deletions, not introns.
const MIN_INTRON_OUT: u32 = 30;
/// How far, at each end, a known intron may lie from a junction of two known sites that no
/// known intron joins, to be tried in its place ([`Mapper::known_pairs`]).
const PAIR_REACH: u32 = 10;
/// Edits by which the read may fit such a junction better than the known intron and still be
/// moved onto the intron.
const PAIR_EDITS: u32 = 2;
/// The share of an annotation's introns (numerator, denominator) under [`MapOptions::sure_intron`]
/// from which a skip that short, not among them, can be a new intron.
const SHORT_INTRON_SHARE: (usize, usize) = (1, 100);

/// Make blocks consistent for output: in genome order without overlap, each starting on the
/// read where the previous one ends. Returns whether anything had to change.
fn tidy(blocks: &mut Vec<Block>, qlen: u32) -> bool {
    let mut out: Vec<Block> = Vec::with_capacity(blocks.len());
    let mut changed = false;
    for &b in blocks.iter() {
        let mut b = b;
        if b.te <= b.ts {
            changed = true;
            if let Some(p) = out.last_mut() {
                p.qe = p.qe.max(b.qe.min(qlen));
            }
            continue;
        }
        if let Some(p) = out.last_mut() {
            if b.ts < p.te + MIN_INTRON_OUT {
                // overlap on the genome, or a skip too short to be an intron (a deletion in
                // the read): one block
                changed |= b.ts < p.te;
                p.te = p.te.max(b.te);
                p.qe = p.qe.max(b.qe.min(qlen));
                continue;
            }
            if b.qs != p.qe {
                changed = true;
                b.qs = p.qe;
            }
        }
        if b.qe < b.qs {
            changed = true;
            b.qe = b.qs;
        }
        if b.qe > qlen {
            changed = true;
            b.qe = qlen;
            b.qs = b.qs.min(qlen);
        }
        out.push(b);
    }
    *blocks = out;
    changed
}

/// Cut every block that runs over the end of a sequence (`offsets`: the sequences' starts on
/// the concatenated axis, then the total length) into one piece per sequence. A piece that
/// holds the block's start keeps the read bases on the start's diagonal, one that holds its
/// end those on the end's, and one between keeps those in between; a piece left without read
/// bases is dropped. Returns whether any block was cut.
fn cut_at_ends(blocks: &mut Vec<Block>, offsets: &[u32]) -> bool {
    let seq_end = |p: u32| offsets[offsets.partition_point(|&x| x <= p)];
    if blocks.iter().all(|b| b.te <= seq_end(b.ts)) {
        return false;
    }
    let mut out = Vec::with_capacity(blocks.len() + 1);
    for &b in blocks.iter() {
        let end = seq_end(b.ts);
        if b.te <= end {
            out.push(b);
            continue;
        }
        let mut ts = b.ts;
        while ts < b.te {
            let te = seq_end(ts).min(b.te);
            let qs = if ts == b.ts {
                b.qs
            } else {
                b.qe.saturating_sub(b.te - ts).max(b.qs)
            };
            let qe = if te == b.te {
                b.qe
            } else {
                (b.qs + (te - b.ts)).min(b.qe)
            };
            if qe > qs {
                out.push(Block { qs, qe, ts, te });
            }
            ts = te;
        }
    }
    *blocks = out;
    true
}

struct EndSolved {
    cost: u32,
    /// Junctions in the direction of travel (away from the chain).
    hops: Vec<Hop>,
    /// Where the alignment stops (read boundary, genome boundary).
    end: (u32, u32),
    /// The transcript strand, when it was chosen at this end.
    minus: Option<bool>,
}

/// A window as the gap solver takes it: position and length in the solver's view, the read
/// offset that goes with the window's start, and the band's half-width (0 for the usual one).
type SolverWindow = (u32, u32, i64, i64);

/// A candidate exon: genome interval and the first and last seed hit it was built from.
#[derive(Clone, Copy, Debug)]
struct Window {
    s: u32,
    e: u32,
    f: Anchor,
    l: Anchor,
    /// Seed hits behind the window (0 for a window that did not come from seeds).
    hits: u32,
}

impl Window {
    /// For the gap solver travelling forwards from read `q`, genome `t`: (position, length,
    /// read offset that goes with the window's start, 0 for the usual band).
    fn forward(&self, q: u32, t: u32) -> SolverWindow {
        (
            self.s - t,
            self.e - self.s,
            // (the window can start past its first hit: it is cut to stay clear of the anchors)
            (self.f.q as i64 - q as i64) - (self.f.t as i64 - self.s as i64),
            0,
        )
    }
    /// The same travelling backwards from read `q`, genome `t`.
    fn backward(&self, q: u32, t: u32) -> SolverWindow {
        let (lq, lt) = (self.l.q + self.l.ql as u32, self.l.t + self.l.tl as u32);
        (
            t - self.e,
            self.e - self.s,
            (q as i64 - lq as i64) - (self.e as i64 - lt as i64),
            0,
        )
    }
}

/// Candidate exon windows from level-2 hits in genome order. Hits that
/// continue one another on the same diagonal form one group; the groups with the most hits are
/// kept (at most `max_windows`), since a chance hit is usually alone. A window reaches past its
/// hits by the read bases they leave uncovered on that side (the exon's edge can lie anywhere
/// in them), but not past the midpoint to the next group, and stays inside `(t_lo, t_hi)`.
/// Consecutive hits of a group lie at most `q_gap` read bases apart.
fn windows_of(
    hits: &[Anchor],
    q_lo: u32,
    q_hi: u32,
    t_lo: u32,
    t_hi: u32,
    max_windows: usize,
    q_gap: u32,
) -> Vec<Window> {
    // groups as (first hit, last hit, hits)
    let mut groups: Vec<(Anchor, Anchor, u32)> = Vec::new();
    for &h in hits {
        let mut joined = false;
        for g in groups.iter_mut().rev().take(4) {
            let l = g.1;
            if h.q > l.q && h.t > l.t && h.t - l.t < 2000 && h.q - l.q <= q_gap {
                let d = (h.t - l.t) as i64 - (h.q - l.q) as i64;
                if d.abs() < 30 {
                    g.1 = h;
                    g.2 += 1;
                    joined = true;
                    break;
                }
            }
        }
        if !joined {
            groups.push((h, h, 1));
        }
    }
    let end = |a: Anchor| a.t + a.tl as u32;
    // A group's wish: its hits widened by the read bases they leave uncovered on each side.
    let wish = |g: &(Anchor, Anchor, u32)| {
        let lead = g.0.q.saturating_sub(q_lo).min(150) + 12;
        let trail = q_hi.saturating_sub(g.1.q + g.1.ql as u32).min(150) + 12;
        (g.0.t.saturating_sub(lead), end(g.1) + trail)
    };
    // Strongest groups first; a group whose hits overlap a stronger group's hits is dropped.
    // Windows may overlap one another: the solver takes them in genome order and uses a later
    // one only after it has left an earlier one, so a stray hit costs time, not accuracy.
    let mut by: Vec<usize> = (0..groups.len()).collect();
    by.sort_by_key(|&k| std::cmp::Reverse((groups[k].2, end(groups[k].1) - groups[k].0.t)));
    let mut kept: Vec<(Anchor, Anchor, u32)> = Vec::new();
    for k in by {
        let g = groups[k];
        if kept.iter().any(|o| g.0.t < end(o.1) && o.0.t < end(g.1)) {
            continue;
        }
        kept.push(g);
        if kept.len() == max_windows {
            break;
        }
    }
    kept.sort_by_key(|g| g.0.t);
    let mut out: Vec<Window> = Vec::new();
    for g in &kept {
        let (ws, we) = wish(g);
        let (s, e) = (ws.max(t_lo + 20), we.min(t_hi.saturating_sub(20)));
        if e > s + 4 && e - s <= 2000 {
            out.push(Window {
                s,
                e,
                f: g.0,
                l: g.1,
                hits: g.2,
            });
        }
    }
    out
}

impl Mapper {
    pub fn new(index: std::sync::Arc<GenomeIndex>, opt: MapOptions) -> Self {
        let hpc = index.hpc();
        // Whether introns under `sure_intron` are common is a property of the genome:
        // a sixth of the fly's are, and four in ten thousand of the human's. An annotation
        // shows which kind of genome this is; without one, the ends of the skip decide alone.
        let short_introns = opt.short_introns.unwrap_or_else(|| {
            index.junctions.as_ref().is_none_or(|j| {
                SHORT_INTRON_SHARE.1 * j.shorter_than(opt.sure_intron)
                    >= SHORT_INTRON_SHARE.0 * j.len().max(1)
            })
        });
        let mut kn = knobs(opt.sensitive).clone();
        if let Some(n) = opt.max_chains {
            kn.max_chains = n.max(1);
        }
        let mut opt = opt;
        // (the cost on a noisy read is the higher of the two; all of them stay far below
        // what the tables of costs hold)
        const TOP: u16 = 255;
        opt.novel_site_cost = opt.novel_site_cost.min(TOP);
        opt.novel_site_cost_noisy = opt.novel_site_cost_noisy.clamp(opt.novel_site_cost, TOP);
        let prices = Prices::new(
            opt.flank_cost.min(TOP),
            opt.gc_ag_cost.min(TOP),
            opt.at_ac_cost.min(TOP),
            opt.noncanonical_cost.min(TOP),
        );
        Mapper {
            l3_cap: index.max_occ().0,
            short_introns,
            kn,
            prices,
            index,
            opt,
            seeder: BaseSeeder::new(L3_SPEC, hpc).expect("valid seed spec"),
            seeder2: BaseSeeder::new(L2_SPEC, hpc).expect("valid seed spec"),
            ablate: ablation::from_env(),
            debug: std::env::var_os("GMAP_DEBUG").is_some(),
        }
    }

    #[inline]
    fn off(&self, part: u32) -> bool {
        self.ablate & part != 0
    }

    /// Hits of `read` (ASCII bases), best first. Empty when the read does not map.
    pub fn map(&self, read: &[u8], sc: &mut Scratch) -> Vec<SplicedHit> {
        UNKNOWN.set((self.opt.novel_site_cost, false));
        KNOWN_FLANK.set(0);
        PRICES.set(self.prices);
        let mut hits = self.map_inner(read, sc);
        let kn = &self.kn;
        if kn.simple_x100 > 0 && hits.first().is_some_and(|h| h.anchors <= 4) {
            let h = &hits[0];
            let codes = &sc.codes[h.reverse as usize];
            let (a, b) = (h.blocks[0].qs as usize, h.blocks[h.blocks.len() - 1].qe as usize);
            let mut seen = 0u64;
            for w in codes[a..b].windows(3) {
                seen |= 1 << (w[0] as u32 * 16 + w[1] as u32 * 4 + w[2] as u32);
            }
            let room = (b - a).saturating_sub(2).clamp(1, 64) as u32;
            if 100 * seen.count_ones() < kn.simple_x100 * room {
                hits.clear();
            }
        }
        // A simple repeat (a microsatellite, a run of two bases in any order) matches other
        // repeats of its kind all over the genome, and matches them whichever way it is read.
        // A best hit on few anchors that explains under a quarter of the read, in a stretch
        // of the read that is mostly two of the four bases and that it aligns poorly, is such a
        // match: the rest of the read, which says where it is from, is not at that place. (A
        // read that is from a repeat aligns well there, and is kept.)
        if kn.two_x100 > 0 && hits.first().is_some_and(|h| h.anchors <= kn.two_anchors) {
            let h = &hits[0];
            let codes = &sc.codes[h.reverse as usize];
            let (a, b) = (h.blocks[0].qs as usize, h.blocks[h.blocks.len() - 1].qe as usize);
            if 4 * (b - a) < read.len() && (10 * h.score.max(0) as usize) < kn.two_score_x10 * (b - a) {
                let mut n = [0u32; 4];
                codes[a..b].iter().for_each(|&c| n[c as usize & 3] += 1);
                n.sort_unstable();
                if 100 * (n[2] + n[3]) >= kn.two_x100 * (b - a) as u32 {
                    hits.clear();
                }
            }
        }
        sc.stats.solves += std::mem::take(&mut sc.gap.calls);
        sc.stats.prefix_cells += std::mem::take(&mut sc.gap.prefix_cells);
        sc.stats.window_cells += std::mem::take(&mut sc.gap.window_cells);
        sc.stats.narrow_cells += std::mem::take(&mut sc.gap.narrow_cells);
        if !hits.is_empty() {
            hits[0].calibrated = quality(&hits, read.len() as u32).1;
        }
        hits
    }

    fn map_inner(&self, read: &[u8], sc: &mut Scratch) -> Vec<SplicedHit> {
        let covered = |h: &[SplicedHit]| {
            h.first()
                .map_or(0, |h| h.blocks.iter().map(|b| b.qe - b.qs).sum::<u32>())
        };
        if read.len() < 30 {
            return Vec::new();
        }
        self.seed(read, sc);
        if trace() {
            eprintln!("READ {} {}", read.len(), String::from_utf8_lossy(&read[..24]));
        }
        let mut hits = self.map_with(read, self.opt.cap, false, sc);
        // A read that level 3 anchors weakly (no hit, three anchors or fewer, or under 60% of
        // the read covered) is seeded again with pairs of level-2 cores as well.
        let weak = hits.first().is_none_or(|h| h.anchors <= 3) || 10 * covered(&hits) < 6 * read.len() as u32;
        // (a long read with next to none of its level-3 cores in the genome is not from this
        // genome: the second pass would be its most expensive step, for nothing)
        let hopeless = sc.found_best < 2 && read.len() >= 600;
        if weak && !hopeless && self.index.has_pairs() {
            sc.stats.retried += 1;
            // More repetitive seeds are allowed here, but only for a read that has a few of its
            // level-3 cores in the genome: one with next to none is not from this genome, and
            // would only cost time.
            let cap = if 25 * sc.found_best >= sc.l3_best.max(1) && sc.found_best >= 3 {
                self.opt.cap.max(self.opt.repeat_cap)
            } else {
                self.opt.cap
            };
            let first_scored = sc.scored;
            let mut again = self.map_with(read, cap, true, sc);
            let same_place = |a: &SplicedHit, b: &SplicedHit| {
                a.reverse == b.reverse
                    && a.blocks[0].ts < b.blocks[b.blocks.len() - 1].te
                    && b.blocks[0].ts < a.blocks[a.blocks.len() - 1].te
            };
            if hits.is_empty()
                || again.first().is_some_and(|a| same_place(a, &hits[0]))
                || self.off(ablation::MERGE)
            {
                // (the same place seeded better: the fuller of the two)
                if covered(&again) > covered(&hits) {
                    hits = again;
                }
            } else if !again.is_empty() {
                // The two passes disagree on where the read goes. Which pass covers more of
                // the read does not say which is right: the hits of both are scored by
                // aligning their blocks, where that was not done, and ranked together.
                let (unseen_a, unseen_b) = (hits[0].unseen, again[0].unseen);
                for (list, scored) in [(&mut hits, first_scored), (&mut again, sc.scored)] {
                    if !scored {
                        for h in list.iter_mut() {
                            let codes = std::mem::take(&mut sc.codes[h.reverse as usize]);
                            h.score = self.align_score(&codes, h, sc);
                            sc.codes[h.reverse as usize] = codes;
                        }
                    }
                }
                for h in again {
                    if !hits.iter().any(|o| same_place(o, &h)) {
                        hits.push(h);
                    }
                }
                hits.sort_by_key(|h| std::cmp::Reverse(h.score));
                for (k, h) in hits.iter_mut().enumerate() {
                    h.primary = k == 0;
                    h.unseen = if k == 0 { unseen_a.max(unseen_b) } else { 0 };
                }
            }
        }
        // Still nothing, and nothing even to chain: allow the repetitive seeds too. (A read whose
        // chains all failed does not get better from more repeats.)
        if !hits.is_empty() || sc.had_hits || self.opt.cap >= self.opt.cap_retry {
            return hits;
        }
        self.map_with(read, self.opt.cap_retry, true, sc)
    }

    /// Seed the read once, in both orientations: level-3 and level-2 cores with raw coordinates.
    fn seed(&self, read: &[u8], sc: &mut Scratch) {
        let ix = &*self.index;
        // Both orientations as codes; other symbols read as A.
        sc.codes[0].clear();
        sc.codes[0].extend(read.iter().map(|&b| code(b) & 3));
        sc.codes[1].clear();
        let fw = std::mem::take(&mut sc.codes[0]);
        sc.codes[1].extend(fw.iter().rev().map(|&c| 3 - c));
        sc.codes[0] = fw;

        for o in 0..2 {
            let ascii: Vec<u8> = sc.codes[o].iter().map(|&c| b"ACGT"[c as usize]).collect();
            // Raw coordinates of a core: its span, the length of its first homopolymer run and
            // the offset of its last one, and (with compression) the number of runs.
            let h = self.seeder.parsed(&ascii);
            let parsed: &[u8] = h.as_ref().map_or(&ascii, |h| &h.seq);
            // (a function that is always inlined, not a closure called from the two loops
            // below: its five values came back through memory as three sizes of store and were
            // read as one, which waits for the stores each time)
            #[inline(always)]
            fn coords(
                h: &Option<lcp_core::hpc::Hpc>,
                ascii: &[u8],
                s: u32,
                e: u32,
            ) -> (u32, u32, u16, u16, u16) {
                match h {
                    Some(h) => {
                        let (qs, qe) = h.to_raw(s, e);
                        (
                            qs,
                            qe,
                            h.run_len(s) as u16,
                            (h.to_raw(e - 1, e).0 - qs) as u16,
                            (e - s) as u16,
                        )
                    }
                    None => {
                        let (mut a, mut b) = (s + 1, e - 1);
                        while a < e && ascii[a as usize] == ascii[s as usize] {
                            a += 1;
                        }
                        while b > s && ascii[b as usize - 1] == ascii[e as usize - 1] {
                            b -= 1;
                        }
                        (s, e, (a - s) as u16, (b - s) as u16, 0)
                    }
                }
            }
            // Level 3 is built from level 2, so one parse gives both.
            let (mut top, mut low) = (Vec::new(), Vec::new());
            if !self.seeder.seed_parsed_with_lower(parsed, 2, &mut top, &mut low) {
                top = self.seeder.seed_parsed(parsed);
                low = self.seeder2.seed_parsed(parsed);
            }
            sc.l3[o].clear();
            for s in top {
                let (qs, qe, q_in, q_out, runs) = coords(&h, &ascii, s.start, s.end);
                sc.l3[o].push(L2Seed {
                    q: qs,
                    ql: (qe - qs).min(u16::MAX as u32) as u16,
                    q_in,
                    q_out,
                    runs,
                    id: 0,
                    label: s.label,
                    occ: (0, 0),
                });
            }
            sc.l2[o].clear();
            for s in low {
                if let Some(id) = ix.l2_id(s.label) {
                    let (qs, qe, q_in, q_out, runs) = coords(&h, &ascii, s.start, s.end);
                    sc.l2[o].push(L2Seed {
                        q: qs,
                        ql: (qe - qs) as u16,
                        q_in,
                        q_out,
                        runs,
                        id,
                        label: s.label,
                        occ: (0, 0),
                    });
                }
            }
        }
        // Every level-3 core is looked up once per read, all of them a step at a time (see
        // `GenomeIndex::prefetch_dir`); the passes over the read share the result.
        for s in sc.l3.iter().flatten() {
            ix.prefetch_dir(s.label, false);
        }
        for s in sc.l3.iter().flatten() {
            ix.prefetch_bucket(s.label, false);
        }
        for s in sc.l3.iter_mut().flatten() {
            s.occ = ix.occ_range(s.label, false);
            if s.occ.1 - s.occ.0 > self.l3_cap {
                s.occ = (0, 0);
            }
        }
        sc.pair_seeds[0].clear();
        sc.pair_seeds[1].clear();
        sc.pairs_done = [false; 2];
    }

    /// The read's pairs of level-2 cores in orientation `o` that are in the index, looked up
    /// once per read like the level-3 cores.
    fn pair_seeds(&self, o: usize, sc: &mut Scratch) {
        if std::mem::replace(&mut sc.pairs_done[o], true) {
            return;
        }
        let ix = &*self.index;
        for w in sc.l2[o].windows(2) {
            let l = crate::index::pair_label(w[0].label, w[1].label);
            if w[1].q - w[0].q >= 64 || !crate::index::keep_pair(l) {
                continue;
            }
            ix.prefetch_dir(l, true);
            let ql = w[1].q + w[1].ql as u32 - w[0].q;
            sc.pair_seeds[o].push(L2Seed {
                q: w[0].q,
                ql: ql as u16,
                q_in: w[0].q_in,
                q_out: (w[1].q - w[0].q) as u16 + w[1].q_out,
                runs: 0,
                id: 0,
                label: l,
                occ: (0, 0),
            });
        }
        for s in &sc.pair_seeds[o] {
            ix.prefetch_bucket(s.label, true);
        }
        for s in sc.pair_seeds[o].iter_mut() {
            s.occ = ix.occ_range(s.label, true);
        }
    }

    fn map_with(&self, read: &[u8], cap: usize, pairs: bool, sc: &mut Scratch) -> Vec<SplicedHit> {
        let ix = &*self.index;
        sc.gap.reset();
        let n = read.len();
        let mut out: Vec<SplicedHit> = Vec::new();
        // (score, reverse, chain, and whether the chain is a further one of its locus)
        let mut cands: Vec<(f32, bool, Vec<Anchor>, bool)> = Vec::new();
        sc.had_hits = false;
        let mut unseen = 0u32;
        // Level-3 hits of both orientations first: which one the read maps in shows in them.
        let mut l3_count = [0usize; 2];
        let mut found = [0usize; 2];
        // A read from a repeat family with more copies than the cap on one strand and fewer on
        // the other would keep its seeds only for the strand with fewer, and map there. When
        // the cap takes a good share of the seeds an orientation has in the genome, the cap
        // is raised for the read.
        let mut cap = cap;
        loop {
            let mut repeat = false;
            for o in 0..2 {
                let mut over = 0usize;
                found[o] = 0;
                l3_count[o] = 0;
                for s in &sc.l3[o] {
                    let len = (s.occ.1 - s.occ.0) as usize;
                    found[o] += (len != 0) as usize;
                    if len > cap {
                        over += 1;
                    } else {
                        l3_count[o] += len;
                    }
                }
                repeat |= found[o] >= 3 && REPEAT_SHARE.1 * over >= REPEAT_SHARE.0 * found[o];
            }
            if !repeat || cap >= self.opt.repeat_cap || self.off(ablation::REPEATS) {
                break;
            }
            cap = self.opt.repeat_cap;
            sc.stats.repeat_reads += 1;
        }
        for o in 0..2 {
            sc.hits.clear();
            sc.hit_keys.clear();
            sc.templates.clear();
            // Pairs of level-2 cores as seeds too, for a noisy read: one with under a quarter of
            // its level-3 cores in the genome in its better orientation (about 7% error or
            // more). They keep the stretches between anchors short. An orientation that the
            // other one clearly beats is not the one the read maps in and is spared the lookups.
            let best = if found[0] >= found[1] { 0 } else { 1 };
            sc.found_best = found[best];
            sc.l3_best = sc.l3[best].len();
            let noisy = 3 * found[best] < sc.l3[best].len()
                && found[best] >= 3
                && 25 * found[best] >= sc.l3[best].len();
            let beaten = found[1 - o] >= 5 && 4 * found[o] <= found[1 - o];
            let use_pairs = (pairs || (self.opt.pairs && noisy && !beaten))
                && ix.has_pairs()
                && !self.off(ablation::PAIRS);
            if use_pairs {
                self.pair_seeds(o, sc);
            }
            let pair_slice = if use_pairs { &sc.pair_seeds[o][..] } else { &[] };
            let count = l3_count[o]
                + pair_slice
                    .iter()
                    .map(|s| (s.occ.1 - s.occ.0) as usize)
                    .filter(|&n| n <= cap)
                    .sum::<usize>();
            if count == 0 {
                continue;
            }
            sc.had_hits = true;
            let compact = count >= 512 && u32::try_from(count).is_ok();
            for (seeds, paired) in [(&sc.l3[o][..], false), (pair_slice, true)] {
                for s in seeds {
                    let (pos, lens) = ix.occ(s.occ, paired);
                    if pos.is_empty() || pos.len() > cap {
                        continue;
                    }
                    let mut anchor = Anchor {
                        t: 0,
                        q: s.q,
                        ql: s.ql,
                        tl: lens[0] as u16,
                        q_in: s.q_in,
                        q_out: s.q_out,
                        w: (s.ql as u32).min(40) as f32 / (1.0 + (pos.len() as f32).ln()),
                    };
                    if compact {
                        // Share all fields except position among occurrences of a seed with the same length.
                        anchor.t = weight_units(anchor.w);
                        sc.templates.push(anchor);
                        if lens.iter().all(|&tl| tl == lens[0]) {
                            // (nearly always: one template for all of them, and the keys
                            // are written many at a time)
                            let template = (sc.templates.len() - 1) as u64;
                            sc.hit_keys
                                .extend(pos.iter().map(|&t| ((t as u64) << 32) | template));
                            continue;
                        }
                        for (&t, &tl) in pos.iter().zip(lens) {
                            if tl as u16 != anchor.tl {
                                anchor.tl = tl as u16;
                                sc.templates.push(anchor);
                            }
                            sc.hit_keys
                                .push(((t as u64) << 32) | (sc.templates.len() - 1) as u64);
                        }
                    } else {
                        sc.hits.extend(pos.iter().zip(lens).map(|(&t, &tl)| Anchor {
                            t,
                            tl: tl as u16,
                            ..anchor
                        }));
                    }
                }
            }
            let mut seen = vec![0u32; n + 1];
            let single = self.off(ablation::REPEATS);
            // (the loci are cut below at a share of the heaviest one's weight, which is one of
            // two knobs: with the lower of the two and the heaviest so far, most of a read's
            // chance loci are not even listed. The trace lists them all.)
            let kn = &self.kn;
            let early_cut = if trace() {
                0.0
            } else {
                kn.wcut.min(kn.wcut_few).max(0.0)
            };
            let (mut loci, best, all_loci) = if compact {
                sort_positions(&mut sc.hit_keys);
                let position = |keys: &[u64], i: usize| (keys[i] >> 32) as u32;
                let runs = RUN_HITS.contains(&count);
                // (two hits at one position are rare, and the pass that finds the loci
                // comes by them on its way)
                let (found, ties) = if runs {
                    locus_runs(
                        count,
                        |i| position(&sc.hit_keys, i),
                        // (a template has no position: its weight in units is kept there)
                        |i| sc.templates[sc.hit_keys[i] as u32 as usize].t,
                        self.opt.max_intron,
                        &mut sc.runs,
                    )
                } else {
                    (0, true)
                };
                if ties {
                    let keys = &mut sc.hit_keys[..];
                    let same = |a: u64, b: u64| (a ^ b) >> 32 == 0;
                    let mut i = 0;
                    while i + 1 < keys.len() {
                        // (hits at one position are few: a stretch of the keys without any
                        // is found so many keys at a time, and passed over)
                        let stretch = (i + 33).min(keys.len());
                        let any = keys[i..stretch]
                            .windows(2)
                            .fold(false, |any, w| any | same(w[0], w[1]));
                        if !any {
                            i = stretch - 1;
                            continue;
                        }
                        while i + 1 < stretch {
                            if !same(keys[i], keys[i + 1]) {
                                i += 1;
                                continue;
                            }
                            let mut end = i + 2;
                            while end < keys.len() && same(keys[i], keys[end]) {
                                end += 1;
                            }
                            let group = &mut keys[i..end];
                            // Sort equal positions with the original Anchor sort, including its tie order.
                            sc.hits_sorted.clear();
                            sc.hits_sorted.extend(group.iter().map(|&k| Anchor {
                                t: k as u32,
                                ..sc.templates[k as u32 as usize]
                            }));
                            sc.hits_sorted.sort_unstable_by_key(|a| a.q);
                            for (k, a) in group.iter_mut().zip(&sc.hits_sorted) {
                                *k = (*k & 0xffff_ffff_0000_0000) | a.t as u64;
                            }
                            i = end;
                        }
                    }
                }
                let seed = |i: usize| {
                    let a = &sc.templates[sc.hit_keys[i] as u32 as usize];
                    (a.q, a.w)
                };
                if runs {
                    loci_weighed(count, &sc.runs[..found], seed, single, early_cut, &mut seen)
                } else {
                    loci_plain(
                        count,
                        |i| position(&sc.hit_keys, i),
                        seed,
                        self.opt.max_intron,
                        single,
                        early_cut,
                        &mut seen,
                    )
                }
            } else {
                sort_hits(&mut sc.hits, &mut sc.hit_keys, &mut sc.hits_sorted);
                loci_by_position(
                    count,
                    |i| sc.hits[i].t,
                    |i| (sc.hits[i].q, sc.hits[i].w),
                    |i| weight_units(sc.hits[i].w),
                    self.opt.max_intron,
                    single,
                    early_cut,
                    &mut seen,
                    &mut sc.runs,
                )
            };
            if trace() {
                eprintln!(
                    "PASS pairs={pairs} o={o} cap={cap} found={} l3={} loci={} best={best:.1} maxloci={}",
                    found[o],
                    sc.l3[o].len(),
                    loci.len(),
                    self.opt.max_loci
                );
                for l in &loci {
                    let pos = |i: usize| {
                        if compact {
                            (sc.hit_keys[i] >> 32) as u32
                        } else {
                            sc.hits[i].t
                        }
                    };
                    let (rid, ts) = ix.locate(pos(l.1));
                    let te = ts + (pos(l.2 - 1) - pos(l.1));
                    eprintln!(
                        "LOCUS o={o} w={:.1} {} {ts} {te} n={}",
                        l.0,
                        ix.names()[rid],
                        l.2 - l.1
                    );
                }
            }
            let marks_used = all_loci + 1;
            // (a read whose best locus is one or two seeds deep cannot rank its loci by
            // weight: all of them are looked at, and screened below)
            // (only for a read with a few of its level-3 cores in the genome; one with next to
            // none is not from this genome)
            let of_genome = sc.found_best >= 3 && 25 * sc.found_best >= sc.l3_best.max(1);
            let kn = &self.kn;
            let limit = if best >= 80.0 {
                if kn.max_loci > 0 {
                    kn.max_loci
                } else {
                    self.opt.max_loci
                }
            } else if of_genome {
                400
            } else {
                48
            };
            // The heaviest `limit` loci among those of at least 0.4 of the best, heaviest
            // first (a read of chance hits has thousands of loci of one hit each: they are
            // not all sorted).
            let wcut = if best >= 80.0 || (!pairs && best < kn.wcut_thin) {
                kn.wcut
            } else {
                kn.wcut_few
            };
            loci.retain(|l| l.0 >= wcut * best);
            if trace() {
                eprintln!("LIMIT o={o} limit={limit} kept={}", loci.len());
            }
            if loci.len() > limit {
                unseen += (loci.len() - limit) as u32;
                loci.select_nth_unstable_by(limit, |a, b| b.0.total_cmp(&a.0));
                loci.truncate(limit);
            }
            loci.sort_unstable_by(|a, b| b.0.total_cmp(&a.0));
            if compact {
                for (_, start, end) in &mut loci {
                    let keys = &sc.hit_keys[*start..*end];
                    *start = sc.hits.len();
                    sc.hits.extend(keys.iter().map(|&k| Anchor {
                        t: (k >> 32) as u32,
                        ..sc.templates[k as u32 as usize]
                    }));
                    *end = sc.hits.len();
                }
            }
            // A locus is a stretch of the genome, and it can hold more than one place the read
            // fits: a gene and a copy of it within an intron's length. One chain per locus
            // would leave the other copy unseen, and the hit unrivalled. So the hits to the
            // left and to the right of a chain's span are chained too when they weigh enough
            // to be a locus of their own (a few times at most).
            let mut next_id = marks_used;
            let mut work: Vec<(usize, usize)> = loci.iter().map(|l| (l.1, l.2)).collect();
            let mut extra = if self.off(ablation::SECOND) { 0 } else { kn.extra };
            let mut k = 0;
            while k < work.len() {
                let (s, e) = work[k];
                k += 1;
                let Some((score, chain)) = self.chain_locus(s, e, sc) else {
                    continue;
                };
                if extra > 0 {
                    let (ct0, ct1) = (chain[0].t, chain[chain.len() - 1].t);
                    // (what the chain's own seeds weigh: a copy of this place weighs about as much)
                    let cw: f32 = chain.iter().map(|h| h.w).sum();
                    let lo = s + sc.hits[s..e].partition_point(|h| h.t < ct0);
                    let hi = s + sc.hits[s..e].partition_point(|h| h.t <= ct1);
                    for (a, b) in [(s, lo), (hi, e)] {
                        if b <= a || extra == 0 {
                            continue;
                        }
                        next_id += 1;
                        let mut w = 0.0;
                        for h in &sc.hits[a..b] {
                            let mark = &mut seen[h.q as usize];
                            if *mark != next_id || single {
                                *mark = next_id;
                                w += h.w;
                            }
                        }
                        if w >= wcut * best && w >= 0.8 * cw {
                            work.push((a, b));
                            extra -= 1;
                        }
                    }
                }
                if trace() {
                    let (rid, ts) = ix.locate(chain[0].t);
                    let te = ts + (chain[chain.len() - 1].t - chain[0].t);
                    eprintln!(
                        "CHAIN o={o} score={score:.1} {} {ts} {te} n={} split={}",
                        ix.names()[rid],
                        chain.len(),
                        k > loci.len()
                    );
                }
                cands.push((score, o == 1, chain, k > loci.len()));
            }
        }
        // Only chains close to the best are worth building.
        cands.sort_by(|a, b| b.0.total_cmp(&a.0));
        // When even the best chain is one or two anchors, chance hits score like the true one.
        // Each candidate is then screened by whether the read goes on matching next to its
        // anchors (two word comparisons a side), and the best few of those are built.
        let mut screened_ok = false;
        if cands.first().is_some_and(|c| c.2.len() <= 2) && cands.len() > 1 {
            screened_ok = true;
            let kn = &self.kn;
            let pick = |late: u32, first: u32| if pairs && late > 0 { late } else { first };
            let (screen_m, screen_one, screen_far) = (
                pick(kn.screen2_m, kn.screen_m),
                pick(kn.screen2_one, kn.screen_one),
                pick(kn.screen2_far, kn.screen_far),
            );
            let screen_keep = pick(kn.screen2_keep as u32, kn.screen_keep as u32) as usize;
            let mut screened: Vec<(u32, f32, bool, Vec<Anchor>)> = Vec::new();
            // (a read of chance hits has hundreds of candidates, each somewhere else in the
            // genome: the bases next to their anchors are asked for ahead of the comparisons)
            for (_, _, chain, _) in &cands {
                let (f, l) = (chain[0], chain[chain.len() - 1]);
                ix.prefetch_seq(f.t.saturating_sub(34));
                ix.prefetch_seq(f.t);
                ix.prefetch_seq(l.t + l.tl as u32);
                ix.prefetch_seq(l.t + l.tl as u32 + 34);
            }
            for (score, reverse, chain, _) in cands.drain(..) {
                let read = &sc.codes[reverse as usize];
                let (f, l) = (chain[0], chain[chain.len() - 1]);
                let (lq, lt) = (l.q + l.ql as u32, l.t + l.tl as u32);
                let ml = self.diagonal_matches(read, f.q, f.t, true);
                let mr = self.diagonal_matches(read, lq, lt, false);
                let m = ml + mr;
                // (chance gives 6-10 a side; a true anchor of a read with 10% errors about 14-20;
                // an anchor at a read end has one side only)
                if m >= screen_m || ml.max(mr) >= screen_one {
                    screened.push((m, score, reverse, chain));
                }
            }
            screened.sort_by(|a, b| {
                (b.0, b.1)
                    .partial_cmp(&(a.0, a.1))
                    .unwrap_or(std::cmp::Ordering::Equal)
            });
            screened.truncate(screen_keep);
            // Among those, the ones the read really continues from: each is extended a little
            // way to both sides (the extension stops as soon as the score drops), and the
            // candidates are ranked by how far that got. A chance hit gets a few bases.
            let mut reached: Vec<(u32, bool, Vec<Anchor>)> = Vec::new();
            for (_, _, reverse, chain) in screened {
                let read = std::mem::take(&mut sc.codes[reverse as usize]);
                let (f, l) = (chain[0], chain[chain.len() - 1]);
                let far = self.extend(&read, f.q, f.t, true, sc).0
                    + self
                        .extend(&read, l.q + l.ql as u32, l.t + l.tl as u32, false, sc)
                        .0;
                sc.codes[reverse as usize] = read;
                if far >= screen_far {
                    reached.push((far, reverse, chain));
                }
            }
            reached.sort_by_key(|r| std::cmp::Reverse(r.0));
            cands = reached
                .into_iter()
                .take(4)
                .map(|(far, r, c)| (far as f32, r, c, false))
                .collect();
        }
        let top = cands.first().map_or(0.0, |c| c.0);
        if trace() {
            eprintln!("CANDS n={} top={top:.1} screened={screened_ok}", cands.len());
        }
        // Chains close to the best are built. With few anchors in the best chain, one anchor
        // more or less decides a chain's score, so "close" is then wider.
        let kn = &self.kn;
        let build_cut = if cands.first().is_some_and(|c| c.2.len() < 25) && !self.off(ablation::CUT) {
            kn.cut_few
        } else {
            kn.cut_many
        };
        // The best eight chains; and, past those, up to two that cross an intron: a gene with
        // many processed pseudogenes has more unspliced look-alikes than that, and each scores
        // above the gene itself, whose chain pays for its introns.
        // (only for a read with a few of its level-3 cores in the genome: among the chance
        // chains of a read from elsewhere, the ranking brings forward degenerate ones)
        if kn.cheap > 0 && (kn.cheap_any || (sc.found_best >= 3 && 25 * sc.found_best >= sc.l3_best.max(1))) {
            let ncut = cands
                .iter()
                .take_while(|c| c.0 >= build_cut * top)
                .count()
                .min(96);
            if ncut > kn.cheap {
                sc.stats.retried += 0;
                #[allow(clippy::type_complexity)]
                let mut keyed: Vec<(u32, (f32, bool, Vec<Anchor>, bool))> = cands
                    .drain(..ncut)
                    .map(|c| {
                        (
                            self.diag_score(&sc.codes[c.1 as usize], &c.2, kn.cheap_end)
                                + (kn.cheap_mix * c.0) as u32,
                            c,
                        )
                    })
                    .collect();
                keyed.sort_by(|a, b| b.0.cmp(&a.0).then(b.1.0.total_cmp(&a.1.0)));
                if trace() {
                    for (key, c) in &keyed {
                        let (rid, ts) = ix.locate(c.2[0].t);
                        eprintln!(
                            "RANK key={key} chain={:.1} {} {ts} n={}",
                            c.0,
                            ix.names()[rid],
                            c.2.len()
                        );
                    }
                }
                let rest = std::mem::take(&mut cands);
                cands = keyed.into_iter().map(|k| k.1).chain(rest).collect();
            }
        }
        let crosses = |chain: &[Anchor]| {
            chain
                .windows(2)
                .any(|w| (w[1].t - w[0].t) as i64 - (w[1].q - w[0].q) as i64 >= self.opt.min_intron as i64)
        };
        // A candidate far below the best chain is built to be a rival, not to win: it is built
        // without the searches past its read ends, which cost most of a build and find
        // nothing most of the time. (index in `out` and the chain, to build it in full from
        // when it scores near the best hit after all)
        let light_cut = if cands.first().is_some_and(|c| c.2.len() < 25) && !self.off(ablation::CUT) {
            kn.light_cut_few
        } else {
            kn.light_cut_many
        };
        let mut lights: Vec<(usize, bool, Vec<Anchor>, f32)> = Vec::new();
        let mut more = 2;
        // (a further chain of a locus does not take the place of another locus among the
        // eight: at most four of them are built besides)
        let (mut k, mut further) = (0, 0);
        for (ci, (score, reverse, chain, split)) in cands.into_iter().enumerate() {
            let why = |w: &str| {
                if trace() {
                    let (rid, ts) = ix.locate(chain[0].t);
                    let te = ts + (chain[chain.len() - 1].t - chain[0].t);
                    eprintln!(
                        "SKIP {w} score={score:.1} {} {ts} {te} n={}",
                        ix.names()[rid],
                        chain.len()
                    );
                }
            };
            if score < build_cut * top {
                break;
            }
            if k >= kn.max_chains && more == 0 {
                unseen += 1;
                why("eight");
                continue;
            }
            if split {
                // (a copy worth comparing chains nearly as well as the best: building costs
                // far more than chaining)
                if score < kn.split * top {
                    why("split09");
                    continue;
                }
                if further == kn.further {
                    unseen += 1;
                    why("further4");
                    continue;
                }
                further += 1;
            } else {
                k += 1;
            }
            if k > kn.max_chains {
                if !crosses(&chain) {
                    unseen += 1;
                    why("eight");
                    continue;
                }
                more -= 1;
            }
            let read = std::mem::take(&mut sc.codes[reverse as usize]);
            sc.gap.reset(); // another chain, possibly the other orientation of the read
            let light = !screened_ok && score < light_cut * top;
            // (after the screen a candidate's score is how far the read ran along the genome
            // from its anchors, and the candidates come best first)
            let thin_light = screened_ok
                && pairs
                && kn.screen2_full > 0
                && ci >= kn.screen2_full
                && score < kn.screen_far as f32;
            let mut hit = self.build(
                reverse,
                &chain,
                &read,
                n as u32,
                score,
                screened_ok,
                light || thin_light,
                sc,
            );
            self.known_pairs(&read, &mut hit);
            if hit.blocks.is_empty() {
                // (a chain that built to nothing: with the best hit kept whatever its score,
                // such a hit would reach code that reads its first block)
                if trace() {
                    eprintln!("EMPTY chain={score:.1} n={}", chain.len());
                }
                sc.codes[reverse as usize] = read;
                continue;
            }
            if trace() && !hit.blocks.is_empty() {
                let (rid, ts) = ix.locate(hit.blocks[0].ts);
                let te = ts + (hit.blocks[hit.blocks.len() - 1].te - hit.blocks[0].ts);
                eprintln!(
                    "BUILT chain={score:.1} score={} {} {ts} {te} anchors={} cov={}",
                    hit.score,
                    ix.names()[rid],
                    hit.anchors,
                    hit.blocks.iter().map(|b| b.qe - b.qs).sum::<u32>()
                );
            }
            out.push(hit);
            sc.codes[reverse as usize] = read;
            if light {
                lights.push((out.len() - 1, reverse, chain, score));
            }
        }
        // Rival hits, and a lone hit resting on few anchors or with more edits found between its
        // anchors than they are worth, are scored by aligning their blocks; a lone well-anchored
        // hit keeps its chain score and is never aligned inside its exons.
        sc.scored = false;
        let usual = out.len() > 1
            || out.first().is_some_and(|h| {
                h.anchors <= 3
                    || h.score <= 0
                    || (h.anchors < kn.lone_align && (!kn.lone_spliced || h.blocks.len() > 1))
            });
        // A lone unspliced hit on a few anchors is otherwise taken at its chain's word. When
        // that chain scores under the least score, a few anchors are too little to take it
        // by: a tandem repeat gives collinear anchors to a read that matches nothing between
        // them. Its blocks are aligned, and the rules below decide by that score whether it
        // is reported; what is reported of it is as before.
        let low = !usual
            && out
                .first()
                .is_some_and(|h| h.anchors <= kn.lone_low_anchors && h.score < self.opt.min_score);
        let chain_score = out.first().map_or(0, |h| h.score);
        if usual || low {
            sc.scored = true;
            sc.stats.scored_reads += 1;
            for h in out.iter_mut() {
                sc.stats.scored_bases += h.blocks.iter().map(|b| (b.qe - b.qs) as u64).sum::<u64>();
                let read = std::mem::take(&mut sc.codes[h.reverse as usize]);
                h.score = self.align_score(&read, h, sc);
                sc.codes[h.reverse as usize] = read;
                if self.debug {
                    eprintln!("scored {} blocks={:?}", h.score, h.blocks);
                }
                sc.stats.scored += 1;
                if trace() && !h.blocks.is_empty() {
                    let (rid, ts) = ix.locate(h.blocks[0].ts);
                    eprintln!(
                        "SCORED {} {} {ts} anchors={}",
                        h.score,
                        ix.names()[rid],
                        h.anchors
                    );
                }
            }
            // A hit built without the searches past its read ends that scores near the best hit
            // could gain from them: it is built again, in full.
            if !lights.is_empty() {
                let top = out.iter().map(|h| h.score).max().unwrap_or(0);
                for (i, reverse, chain, score) in lights.drain(..) {
                    if (out[i].score as f32) < kn.light_redo * top as f32 {
                        continue;
                    }
                    let read = std::mem::take(&mut sc.codes[reverse as usize]);
                    sc.gap.reset();
                    let mut hit = self.build(reverse, &chain, &read, n as u32, score, screened_ok, false, sc);
                    self.known_pairs(&read, &mut hit);
                    if !hit.blocks.is_empty() {
                        hit.score = self.align_score(&read, &hit, sc);
                        out[i] = hit;
                    }
                    sc.codes[reverse as usize] = read;
                }
            }
            // (the least score is for hits on few anchors and for rivals. The best hit, when
            // it rests on more than three anchors, would have been reported had it been alone,
            // and a rival that scores below it is no reason to drop it. A hit whose alignment
            // costs as much as it gains explains nothing of the read, however many anchors it
            // has: it is a few matched bases and the rest of the read as one insertion)
            let top = out.iter().map(|h| h.score).max().unwrap_or(0);
            // What a chance match scores: with two per matched base, the bits of the address of
            // a place in the genome on either strand and of a place in the read, and per
            // junction those of where the next block starts.
            let genome_bits = (2.0 * ix.total_len() as f32).log2();
            let floor = |h: &SplicedHit| {
                if h.anchors <= self.opt.chance_anchors {
                    let introns = h
                        .blocks
                        .windows(2)
                        .filter(|w| w[1].ts - w[0].te >= self.opt.min_intron)
                        .count() as f32;
                    (genome_bits + (n as f32).log2() + 24.0 * introns) as i32
                } else if h.anchors <= self.opt.few_anchors {
                    1
                } else {
                    i32::MIN
                }
            };
            // (a hit left with no block has nothing to report or to compare by)
            out.retain(|h| {
                !h.blocks.is_empty()
                    && (h.score >= self.opt.min_score
                        || (h.score == top && h.anchors > 3 && h.score >= floor(h)))
            });
            // (a hit aligned only for that check is not held to a score per base: a noisy read
            // at its own locus scores little per base, and what the check is for, a read that
            // matches nothing between its anchors, scores nothing at all)
            if !low && out.len() == 1 && out[0].anchors < kn.lone_align {
                let covered: u32 = out[0].blocks.iter().map(|b| b.qe - b.qs).sum();
                if 16 * out[0].score < kn.lone_min_x16 * covered as i32 {
                    out.clear();
                }
            }
            if low {
                // (the alignment decided whether the hit is reported, no more)
                if let Some(h) = out.first_mut() {
                    h.score = chain_score;
                }
                sc.scored = false;
            }
            // A spliced read also aligns, unspliced, to a processed pseudogene of its gene, and
            // there it can cover a few more bases: no read ends lost at junctions, and the
            // read's poly(A) tail matches the one the pseudogene was copied with. When a
            // spliced hit is within 10% of the best unspliced one and aligns at least as well
            // (per base; or, where the unspliced hit covers all the spliced one does, in what
            // its alignment costs in all), it is the gene the read came from.
            let cover = |h: &SplicedHit| h.blocks.iter().map(|b| b.qe - b.qs).sum::<u32>().max(1) as i64;
            // (the read interval of a hit, on the read as given)
            let span = |h: &SplicedHit| {
                let (a, b) = (h.blocks[0].qs, h.blocks[h.blocks.len() - 1].qe);
                if h.reverse {
                    (n as u32 - b, n as u32 - a)
                } else {
                    (a, b)
                }
            };
            // (blocks a short gap apart are one exon with a deletion)
            let introns = |h: &SplicedHit| {
                h.blocks
                    .windows(2)
                    .filter(|w| w[1].ts - w[0].te >= self.opt.sure_intron)
                    .count()
            };
            if let Some(u) = out
                .iter()
                .filter(|h| introns(h) == 0 && !self.off(ablation::COPY))
                .max_by_key(|h| h.score)
            {
                let (us, uc, (ua, ub)) = (u.score as i64, cover(u), span(u));
                for h in out.iter_mut().filter(|h| introns(h) > 0) {
                    let (hs, hc, (ha, hb)) = (h.score as i64, cover(h), span(h));
                    let within = ua <= ha + 3 && hb <= ub + 3;
                    let as_well = hs * uc >= us * hc || (within && 2 * hc - hs <= 2 * uc - us);
                    if hs <= us && 10 * hs >= 9 * us && as_well {
                        h.score = us as i32 + 1;
                        sc.stats.spliced_preferred += 1;
                    }
                }
            }
        }
        out.sort_by_key(|h| std::cmp::Reverse(h.score));
        if let Some(h) = out.first_mut() {
            h.primary = true;
            h.unseen = unseen;
        }
        // A skip under `sure_intron` is an intron or a deletion, and nothing in the
        // read's bases tells them apart. What does: a known intron is one; otherwise how
        // common such introns are in this genome (from the annotation, when there is one),
        // and the skip's ends, GT or GC at one and AG at the other on the hit's strand
        // (either strand when the hit has none). Genomes with short introns need this: a
        // sixth of the junctions in fly reads are under 60 bases.
        let ix = &*self.index;
        let sited = |l: u32, r: u32, strand: u8| {
            ix.junctions.as_ref().is_some_and(|j| j.intron(l, r))
                || self.short_introns
                    && r - l >= self.opt.min_intron
                    && [false, true].into_iter().any(|minus| {
                        let (d, a) = (donor_motif(ix, l, minus), acceptor_motif(ix, r, minus));
                        (strand == b'.' || (strand == b'-') == minus) && d.max(a) <= SEMI && d.min(a) <= FLANK
                    })
        };
        for h in out.iter_mut() {
            let mut k = 1;
            while k < h.blocks.len() {
                let (l, r) = (h.blocks[k - 1].te, h.blocks[k].ts);
                if r < l + self.opt.sure_intron && !sited(l, r, h.tx_strand) {
                    let b = h.blocks.remove(k);
                    h.blocks[k - 1].te = b.te;
                    h.blocks[k - 1].qe = b.qe;
                    if k - 1 < h.origins.len() {
                        h.origins.remove(k - 1);
                    }
                } else {
                    k += 1;
                }
            }
        }
        out
    }

    /// Chain the hits `sc.hits[s..e]` (sorted by genome position): the best chain and its score.
    fn chain_locus(&self, s: usize, e: usize, sc: &mut Scratch) -> Option<(f32, Vec<Anchor>)> {
        let hits = &sc.hits[s..e];
        let (best, best_i) = chain_scores(self.opt.min_intron, hits, &mut sc.chaining);
        sc.chain.clear();
        let mut i = best_i as u32;
        while i != u32::MAX {
            sc.chain.push(i);
            i = sc.chaining.back[i as usize];
        }
        sc.chain.reverse();
        Some((best, sc.chain.iter().map(|&i| hits[i as usize]).collect()))
    }

    /// Anchors for long stretches of the read that a chain leaves without one (several exons
    /// in a burst of errors): the level-2 hits between the two chain neighbours are chained,
    /// and those that another hit of that chain continues on the same diagonal are added to
    /// the chain. A chance hit is alone on its diagonal; two that agree are not chance. The
    /// stretch is then several shorter gaps, each within the solver's reach.
    fn refine(&self, reverse: bool, chain: &[Anchor], qlen: u32, sc: &mut Scratch) -> Vec<Anchor> {
        const LONG: u32 = 200;
        const NEAR: i64 = FILL_NEAR as i64;
        const RUN: usize = 3;
        let min_intron = self.opt.min_intron as i64;
        let mut out: Vec<Anchor> = Vec::with_capacity(chain.len());
        let mut bufs = FillBufs::default();
        let mut path: Vec<usize> = Vec::new();
        for (k, &a) in chain.iter().enumerate() {
            out.push(a);
            let Some(&b) = chain.get(k + 1) else { break };
            let diag = |x: Anchor, y: Anchor| (y.t as i64 - x.t as i64) - (y.q as i64 - x.q as i64);
            if b.q < a.q + a.ql as u32 + LONG || diag(a, b) < min_intron {
                continue;
            }
            let mut hits = self.rescue(reverse, Some(a), Some(b), 0, qlen, sc);
            // only hits that can follow `a` and precede `b`
            hits.retain(|&h| diag(a, h) >= -NEAR && diag(h, b) >= -NEAR);
            if hits.len() < 2 {
                continue;
            }
            let best_j = fill_scores(self.opt.min_intron, &hits, &mut bufs);
            path.clear();
            let mut i = best_j as u32;
            while i != u32::MAX {
                path.push(i as usize);
                i = bufs.back[i as usize];
            }
            path.reverse();
            let agree =
                |x: usize, y: usize| diag(hits[x], hits[y]).abs() <= NEAR && hits[y].q - hits[x].q <= 200;
            // runs of hits that continue one another; a run of fewer than `RUN` is left out
            let mut s0 = 0;
            for n in 1..=path.len() {
                if n == path.len() || !agree(path[n - 1], path[n]) {
                    if n - s0 >= RUN {
                        out.extend(path[s0..n].iter().map(|&x| hits[x]));
                    }
                    s0 = n;
                }
            }
        }
        out
    }

    /// Blocks from a chain: junctions placed, exons without an anchor recovered, read ends solved
    /// (`light`: the read ends only run along the genome, with no search for a further exon).
    #[allow(clippy::too_many_arguments)]
    fn build(
        &self,
        reverse: bool,
        chain: &[Anchor],
        read: &[u8],
        qlen: u32,
        score: f32,
        screened: bool,
        light: bool,
        sc: &mut Scratch,
    ) -> SplicedHit {
        // A chain is solid enough to look for more exons from when it has three anchors or more
        // and they cover a fortieth of the read (50 bases at least): a few chance hits strung
        // together across huge skips are not worth the solver.
        let anchored: u32 = chain.iter().map(|a| a.ql as u32).sum();
        // (a thin chain that passed the screen of thin candidates is trusted the same way: the
        // read was seen to go on matching next to its anchors)
        let solid = screened || (chain.len() >= 3 && anchored >= (qlen / 40).max(50));
        let refined;
        let chain = if solid && chain.windows(2).any(|w| w[1].q >= w[0].q + 200) {
            refined = self.refine(reverse, chain, qlen, sc);
            &refined[..]
        } else {
            chain
        };
        if self.index.junctions.is_some() && !UNKNOWN.get().1 {
            let (mut cover, mut end) = (0u32, 0u32);
            for a in chain {
                let e = a.q + a.ql as u32;
                cover += e.saturating_sub(a.q.max(end));
                end = end.max(e);
            }
            let span = end.saturating_sub(chain[0].q).max(1);
            let pct = (100 * cover / span).clamp(NOISY_COVER, CLEAN_COVER);
            let (clean, noisy) = (self.opt.novel_site_cost, self.opt.novel_site_cost_noisy);
            let price =
                clean + ((CLEAN_COVER - pct) * (noisy - clean) as u32 / (CLEAN_COVER - NOISY_COVER)) as u16;
            UNKNOWN.set((price, true));
            let pc = (100 * cover / span).clamp(KNOWN_FULL_COVER, CLEAN_COVER);
            let top = self.opt.known_site_flank_cost as u32;
            KNOWN_FLANK.set(((CLEAN_COVER - pc) * top / (CLEAN_COVER - KNOWN_FULL_COVER)) as u16);
        }
        if self.debug {
            let v: Vec<_> = chain.iter().map(|a| (a.q, a.ql, a.t, a.w)).collect();
            eprintln!("chain reverse={reverse} score={score} solid={solid} {v:?}");
        }
        // Each pair of chain neighbours that the genome separates by an intron, placed directly.
        let mut pairs: Vec<(Anchor, Anchor, [Placed; 2], bool)> = Vec::new();
        // the prefix tables of the junctions that may go to the solver, to not compute them twice
        let mut tables: Vec<Option<gap::Tables>> = Vec::new();
        for w in chain.windows(2) {
            let (a, b) = (w[0], w[1]);
            let d = (b.t - a.t) as i64 - (b.q - a.q) as i64;
            if d < self.opt.min_intron as i64 {
                continue;
            }
            sc.stats.junctions += 1;
            let (q0, t0, q1, t1) = self.fixed(a, b);
            let p = self.place(read, q0, t0, q1, t1, sc);
            let c = p[0].cost.min(p[1].cost);
            let doubtful = c < INF && c as u32 >= 18 + q1.saturating_sub(q0) * self.opt.trigger_x64 / 64;
            tables.push((solid && doubtful).then(|| sc.gap.stash()));
            pairs.push((a, b, p, false));
        }
        // Two levels of doubt about a junction. One that costs more than a clean read's would
        // gets the candidates backed by two or more seed hits. Only one that costs clearly more
        // than this read's junctions usually do (the median cost per base follows the read's
        // error rate) also gets the lone hits and the seedless search, so that a noisy read
        // does not send every junction through all of it.
        let per_base = |x: &(Anchor, Anchor, [Placed; 2], bool)| {
            let (q0, _, q1, _) = self.fixed(x.0, x.1);
            let c = x.2[0].cost.min(x.2[1].cost);
            (c < INF && q1 > q0).then(|| 64 * c as u32 / (q1 - q0))
        };
        let mut rates: Vec<u32> = pairs.iter().filter_map(per_base).collect();
        rates.sort_unstable();
        // (capped: on a read whose junctions are mostly bad the median says nothing about a
        // good one, and with no cap nothing on such a read would count as bad)
        let usual = if rates.len() >= 3 {
            rates[rates.len() / 2].min(USUAL_CAP)
        } else {
            0
        };
        let rate = (self.opt.trigger_x64).max(usual * 3 / 2); // cost per base, times 64
        let mut vote = [0u32; 2];
        for x in pairs.iter_mut() {
            let (q0, _, q1, _) = self.fixed(x.0, x.1);
            let (c, m) = (x.2[0].cost.min(x.2[1].cost), q1.saturating_sub(q0));
            x.3 = solid && (c >= INF || c as u32 >= 18 + m * self.opt.trigger_x64 / 64);
            // every placed junction votes on the strand (a noisy read's junctions are mostly
            // doubtful, and leaving them out left the strand undecided and the work doubled)
            if x.2[0].cost < INF && x.2[1].cost < INF {
                vote[0] += x.2[0].cost as u32;
                vote[1] += x.2[1].cost as u32;
            }
        }
        // The transcript strand, when the well-placed junctions agree on one.
        let strands: Vec<bool> = if self.opt.forward_only {
            vec![reverse]
        } else if vote[0] + 8 <= vote[1] {
            vec![false]
        } else if vote[1] + 8 <= vote[0] {
            vec![true]
        } else {
            vec![false, true]
        };
        // Where a junction leaves read bases unexplained, look for level-2 cores of those bases
        // inside that intron and solve the gap through the exons they point to.
        let mut cand: Vec<Option<Vec<Window>>> = vec![None; pairs.len()];
        let mut seedless: Vec<Option<Vec<SolverWindow>>> = vec![None; pairs.len()];
        let mut best: Option<(u32, bool, Vec<Placed>)> = None;
        for &minus in &strands {
            let mut total = 0u32;
            let mut juncs: Vec<Placed> = Vec::new();
            for (k, &(a, b, p, poor)) in pairs.iter().enumerate() {
                let direct = p[minus as usize];
                let (q0, t0, q1, t1) = self.fixed(a, b);
                if !poor {
                    // A junction that fits well enough may still hide a known exon of a few
                    // bases (written as a short insertion, it costs too little to raise doubt):
                    // with known junctions, try the short known exons inside the intron.
                    if direct.cost > 0 && direct.cost < INF && q1 > q0 && t1 > t0 {
                        let m = (q1 - q0) as usize;
                        let mut vw = self.known_exons(t0, t1, m);
                        vw.retain(|w| w.1 < MICRO_EXON);
                        if !vw.is_empty() {
                            vw.sort_by_key(|w| w.0);
                            sc.gap.known_only = true;
                            let t = gap::solve(
                                &self.index,
                                read,
                                ReadView { q: q0, rev: false },
                                m,
                                View {
                                    origin: t0,
                                    rev: false,
                                },
                                Some(t1),
                                &vw,
                                minus,
                                self.opt.min_intron / 2,
                                &mut sc.gap,
                            );
                            sc.gap.known_only = false;
                            if self.debug {
                                eprintln!(
                                    "  micro q0={q0} t0={t0} m={m} windows={vw:?} cost={} hops={:?} direct={direct:?}",
                                    t.cost, t.hops
                                );
                            }
                            if t.hops.len() > 1
                                && t.cost < direct.cost as u32
                                && self.hop_margin(&t, minus) <= 4
                            {
                                total += t.cost;
                                juncs.extend(t.hops.iter().map(|h| Placed {
                                    q: h.q,
                                    donor: h.leave,
                                    acceptor: h.enter,
                                    cost: 0,
                                    origin: b'k',
                                }));
                                continue;
                            }
                        }
                    }
                    total += direct.cost as u32;
                    juncs.push(direct);
                    continue;
                }
                if let Some(t) = &tables[k] {
                    sc.gap.restore(t);
                }
                let hard = {
                    let c = p[0].cost.min(p[1].cost);
                    c >= INF || c as u32 >= 18 + q1.saturating_sub(q0) * rate / 64
                };
                if cand[k].is_none() {
                    sc.stats.rescues_tried += 1;
                    let path = self.rescue(reverse, Some(a), Some(b), 0, qlen, sc);
                    sc.stats.empty += path.is_empty() as u64;
                    cand[k] = Some(windows_of(&path, q0, q1, t0, t1, 8, u32::MAX));
                }
                let wins = cand[k].as_ref().unwrap();
                let m = q1.saturating_sub(q0) as usize;
                let mut done = false;
                // the solution through candidate exons so far, and how its exons were found
                let mut sol: Option<(Solved, u8)> = None;
                // what a junction of this length usually costs on this read: an answer above it
                // still leaves something unexplained
                let fine = 18 + m as u32 * self.opt.trigger_x64.max(usual) / 64;
                if (!wins.is_empty() || self.index.junctions.is_some()) && q1 > q0 && t1 > t0 && m <= 600 {
                    let rv = ReadView { q: q0, rev: false };
                    let gv = View {
                        origin: t0,
                        rev: false,
                    };
                    let half = self.opt.min_intron / 2;
                    let known = self.known_exons(t0, t1, m);
                    // Candidates backed by two or more hits first; the lone hits (mostly
                    // strays) only if those explain nothing.
                    let strong = wins.iter().filter(|w| w.hits >= 2).count();
                    let mut s = Solved {
                        cost: u32::MAX,
                        ..Default::default()
                    };
                    // Then, if junctions were given, the known exons inside this intron on their
                    // own, believed only when every junction of the solution is a known one.
                    // (also after the seed hits gave an answer that is still a poor fit: an exon
                    // of a few bases costs more there than writing it as an insertion, so that
                    // answer leaves a known micro-exon out)
                    let mut found = false;
                    for (min_hits, from_known) in [(2u32, false), (0, false), (0, true)] {
                        // the lone hits are tried when the junction is clearly bad, and also when
                        // the well-supported candidates gave an answer that is still a poor fit
                        // (a second exon may be missing in the same gap)
                        let lone_too = hard || (found && s.cost >= fine);
                        if (from_known && known.is_empty())
                            || (!from_known && wins.is_empty())
                            || (!from_known && min_hits == 2 && strong == 0)
                            || (!from_known && min_hits == 0 && (!lone_too || strong == wins.len()))
                        {
                            continue;
                        }
                        let mut vw: Vec<SolverWindow> = if from_known {
                            known.clone()
                        } else {
                            wins.iter()
                                .filter(|w| w.hits >= min_hits)
                                .map(|w| w.forward(q0, t0))
                                .collect()
                        };
                        // (known exons inside the intron are candidates in every round: where
                        // the seed hits point to one of two missing exons, the other is often
                        // a known one)
                        if !from_known {
                            // (but not one that a seed window already covers)
                            let seeded = vw.len();
                            for k in &known {
                                if !vw[..seeded].iter().any(|w| w.0 <= k.0 && k.0 + k.1 <= w.0 + w.1) {
                                    vw.push(*k);
                                }
                            }
                        }
                        vw.sort_by_key(|w| w.0);
                        sc.gap.known_only = from_known;
                        let t = gap::solve(
                            &self.index,
                            read,
                            rv,
                            m,
                            gv,
                            Some(t1),
                            &vw,
                            minus,
                            half,
                            &mut sc.gap,
                        );
                        sc.gap.known_only = false;
                        let limit = if found {
                            s.cost
                        } else {
                            (direct.cost as u32).min(1 << 20)
                        };
                        if self.debug {
                            eprintln!(
                                "  try min_hits={min_hits} known={from_known} windows={vw:?} cost={} hops={:?} limit={limit} fine={fine} hard={hard}",
                                t.cost, t.hops
                            );
                        }
                        if t.hops.len() > 1
                            && t.cost < limit
                            && (!from_known || self.hop_margin(&t, minus) <= 4)
                        {
                            found = true;
                            s = t;
                            if s.cost < fine {
                                break;
                            }
                        }
                    }
                    if found {
                        sc.stats.rescues_kept += (minus == strands[0]) as u64;
                        sol = Some((s, b'w'));
                    }
                }
                // No level-2 hit led to an explanation, or only to one that is still a poor fit
                // (a lone hit can point next to an exon, and some stretch near it will fit the
                // read's bases better than nothing): look for an exon between a pair of splice
                // sites that matches the unexplained bases, and for one that shares short words
                // with them.
                let poor_fit = sol.as_ref().is_none_or(|x| x.0.cost >= 2 * fine);
                if poor_fit && hard && q1 > q0 && t1 > t0 && m <= 600 {
                    let (mut sites, mid) = self.site_windows(read, q0, t0, q1, t1, minus, sc);
                    if self.off(ablation::SITES) {
                        sites.clear();
                    }
                    // (the two searches below do not depend on the strand)
                    if seedless[k].is_none() {
                        let mut w = self.word_windows(read, q0, t0, q1, t1, sc);
                        if let Some(mid) = mid {
                            w.extend(self.scan_windows(read, q0, t0, q1, t1, mid));
                        }
                        seedless[k] = Some(w);
                    }
                    let words = seedless[k].clone().unwrap();
                    if !sites.is_empty() || !words.is_empty() {
                        sc.stats.site_tried += (minus == strands[0]) as u64;
                        let mut vw: Vec<SolverWindow> = sites.iter().map(|w| w.forward(q0, t0)).collect();
                        let by_words = !words.is_empty();
                        vw.extend(words);
                        if sol.is_some() {
                            vw.extend(wins.iter().map(|w| w.forward(q0, t0)));
                        }
                        vw.sort_by_key(|w| w.0);
                        let rv = ReadView { q: q0, rev: false };
                        let gv = View {
                            origin: t0,
                            rev: false,
                        };
                        let half = self.opt.min_intron / 2;
                        let s = gap::solve(
                            &self.index,
                            read,
                            rv,
                            m,
                            gv,
                            Some(t1),
                            &vw,
                            minus,
                            half,
                            &mut sc.gap,
                        );
                        let limit = sol
                            .as_ref()
                            .map_or((direct.cost as u32).min(1 << 20), |x| x.0.cost);
                        if self.debug {
                            eprintln!(
                                "  seedless windows={vw:?} cost={} hops={:?} limit={limit}",
                                s.cost, s.hops
                            );
                        }
                        if s.hops.len() > 1 && s.cost < limit {
                            sc.stats.site_kept += (minus == strands[0]) as u64;
                            sol = Some((s, if by_words { b'k' } else { b's' }));
                        }
                    }
                }
                if let Some((s, origin)) = sol {
                    total += s.cost;
                    juncs.extend(s.hops.iter().map(|h| Placed {
                        q: h.q,
                        donor: h.leave,
                        acceptor: h.enter,
                        cost: 0,
                        origin,
                    }));
                    done = true;
                }
                if self.debug {
                    eprintln!(
                        "gap q0={q0} q1={q1} t0={t0} t1={t1} minus={minus} direct={} windows={wins:?} done={done}",
                        direct.cost
                    );
                }
                if !done {
                    sc.stats.not_cheaper += (minus == strands[0]) as u64;
                    total += direct.cost.min(2000) as u32;
                    juncs.push(Placed {
                        origin: b'p',
                        ..direct
                    });
                }
            }
            if best.as_ref().is_none_or(|b| total < b.0) {
                best = Some((total, minus, juncs));
            }
        }
        let (mut edits, minus, juncs) = best.unwrap();
        let undecided = !self.opt.forward_only && juncs.is_empty();
        let tx_strand =
            if undecided || (strands.len() == 2 && pairs.iter().all(|p| p.2[0].cost == p.2[1].cost)) {
                b'.'
            } else if minus {
                b'-'
            } else {
                b'+'
            };
        let mut blocks: Vec<Block> = Vec::new();
        let first = chain[0];
        let (mut bq, mut bt) = (first.q, first.t);
        let mut origins: Vec<u8> = juncs.iter().map(|p| p.origin).collect();
        for p in &juncs {
            blocks.push(Block {
                qs: bq,
                qe: p.q,
                ts: bt,
                te: p.donor,
            });
            bq = p.q;
            bt = p.acceptor;
        }
        let last = chain[chain.len() - 1];
        blocks.push(Block {
            qs: bq,
            qe: last.q + last.ql as u32,
            ts: bt,
            te: last.t + last.tl as u32,
        });

        // Read ends, from a point inside the outermost anchors.
        // (A seed can run a few bases past an exon's edge when the intron begins as the next
        // exon does, so each end is solved from up to `BACK` bases further in, as far as the
        // read matches the genome base for base and the outermost block reaches.)
        const BACK: u32 = 8;
        let (_, _, mut q1, mut t1) = self.fixed(last, last);
        // (a light build runs each read end along the genome only: no exon is sought past it)
        let rescue = solid && !light;
        if rescue {
            let bl = blocks[blocks.len() - 1];
            let (rv, gv) = (
                ReadView { q: q1, rev: true },
                View {
                    origin: t1,
                    rev: true,
                },
            );
            let room = BACK
                .min(q1.saturating_sub(bl.qs + 1))
                .min(t1.saturating_sub(bl.ts + 1));
            let mut k = 0;
            while k < room && rv.base(read, k as usize) == gv.base(&self.index, k) {
                k += 1;
            }
            (q1, t1) = (q1 - k, t1 - k);
        }
        let right = self.end(read, reverse, q1, t1, false, minus, undecided, rescue, qlen, sc);
        let (mut q0, mut t0, _, _) = self.fixed(first, first);
        if rescue {
            let b0 = blocks[0];
            let (rv, gv) = (
                ReadView { q: q0, rev: false },
                View {
                    origin: t0,
                    rev: false,
                },
            );
            let room = BACK
                .min(b0.qe.saturating_sub(q0 + 1))
                .min(b0.te.saturating_sub(t0 + 1));
            let mut k = 0;
            while k < room && rv.base(read, k as usize) == gv.base(&self.index, k) {
                k += 1;
            }
            (q0, t0) = (q0 + k, t0 + k);
        }
        let left = self.end(read, reverse, q0, t0, true, minus, undecided, rescue, qlen, sc);
        edits += left.cost + right.cost;
        // left end: hops come in travel order (away from the anchor); in genome order the
        // furthest exon is first
        let b0 = blocks[0];
        let mut pre: Vec<Block> = Vec::new();
        let (mut eq, mut et) = left.end;
        for h in left.hops.iter().rev() {
            // travelling backwards, `enter` is the end of the exon further left
            pre.push(Block {
                qs: eq,
                qe: h.q,
                ts: et,
                te: h.enter,
            });
            eq = h.q;
            et = h.leave;
        }
        blocks[0] = Block {
            qs: eq,
            qe: b0.qe,
            ts: et,
            te: b0.te,
        };
        origins.splice(0..0, std::iter::repeat_n(b'e', pre.len()));
        origins.extend(std::iter::repeat_n(b'e', right.hops.len()));
        blocks.splice(0..0, pre);
        let nb = blocks.len() - 1;
        let bl = blocks[nb];
        let (mut sq, mut st) = (bl.qs, bl.ts);
        blocks.pop();
        for h in &right.hops {
            blocks.push(Block {
                qs: sq,
                qe: h.q,
                ts: st,
                te: h.leave,
            });
            sq = h.q;
            st = h.enter;
        }
        blocks.push(Block {
            qs: sq,
            qe: right.end.0,
            ts: st,
            te: right.end.1,
        });
        let fixed = tidy(&mut blocks, qlen);
        if fixed || origins.len() + 1 != blocks.len() {
            origins = vec![b'?'; blocks.len().saturating_sub(1)];
        }
        sc.stats.tidied += fixed as u64;
        // A chain can run from one sequence on into the next (the sequences lie end to end, and
        // a read can match across the join): a block that does is cut where the sequence ends.
        // Each piece keeps the read bases on the diagonal of the block's end it holds.
        if cut_at_ends(&mut blocks, self.index.offsets()) {
            origins = vec![b'?'; blocks.len().saturating_sub(1)];
        }
        // A hit lies on one sequence, that of its longest block: blocks that a chain or a read
        // end reached on a neighbouring one are dropped, and the read bases they held are
        // clipped.
        if !blocks.is_empty() {
            let k = (0..blocks.len())
                .max_by_key(|&x| blocks[x].te - blocks[x].ts)
                .unwrap_or(0);
            let o = self.index.offsets();
            let rid = self.index.locate(blocks[k].ts).0;
            let (lo, hi) = (o[rid], o[rid + 1]);
            if blocks[0].ts < lo || blocks[blocks.len() - 1].te > hi {
                let a = (0..=k)
                    .rev()
                    .take_while(|&x| blocks[x].ts >= lo)
                    .last()
                    .unwrap_or(k);
                let z = (k..blocks.len())
                    .take_while(|&x| blocks[x].te <= hi)
                    .last()
                    .unwrap_or(k);
                blocks.drain(z + 1..);
                blocks.drain(..a);
                origins = vec![b'?'; blocks.len() - 1];
            }
            // A few read bases left over at an end are aligned too when they fit the genome
            // next to the hit: where a read ends then shows in where its hit ends.
            let nb = blocks.len() - 1;
            if let Some(d) = self.close(read, blocks[0].qs, blocks[0].ts - lo, true, blocks[0].ts, sc) {
                blocks[0].qs = 0;
                blocks[0].ts -= d;
            }
            if let Some(d) = self.close(
                read,
                qlen - blocks[nb].qe,
                hi - blocks[nb].te,
                false,
                blocks[nb].te,
                sc,
            ) {
                blocks[nb].qe = qlen;
                blocks[nb].te += d;
            }
            debug_assert!(
                blocks[0].ts >= lo && blocks[nb].te <= hi,
                "a hit crosses a sequence end"
            );
        }
        let tx_strand = if tx_strand == b'.' && blocks.len() > 1 && !self.opt.forward_only {
            if left.minus.or(right.minus).unwrap_or(minus) {
                b'-'
            } else {
                b'+'
            }
        } else {
            tx_strand
        };
        SplicedHit {
            reverse,
            blocks,
            tx_strand,
            score: score as i32 - (edits / 3) as i32,
            anchors: chain.len() as u32,
            edits,
            primary: false,
            origins,
            seeds: if self.opt.keep_seeds {
                chain.iter().map(|a| (a.q, a.t, a.ql.min(a.tl))).collect()
            } else {
                Vec::new()
            },
            unseen: 0,
            calibrated: 0,
        }
    }

    /// The `c` read bases left over at a read end (`left`: before the hit), against the genome
    /// next to the hit at `t` with `room` bases to the end of the sequence: the number of genome
    /// bases they align to with the fewest edits (on a tie, the number closest to `c`), if those
    /// edits are few enough to be sequencing errors. A low-complexity end (a tail) stays clipped.
    fn close(&self, read: &[u8], c: u32, room: u32, left: bool, t: u32, sc: &mut Scratch) -> Option<u32> {
        if c == 0 || c > END_CLOSE || room == 0 {
            return None;
        }
        let (c, n) = (c as usize, (c + 3).min(room) as usize);
        let rb = |i: usize| if left { read[c - 1 - i] } else { read[read.len() - c + i] } & 3;
        if c >= 6 {
            let mut count = [0usize; 4];
            (0..c).for_each(|i| count[rb(i) as usize] += 1);
            if 4 * count.iter().max().unwrap() >= 3 * c {
                return None;
            }
        }
        if left {
            self.index.bases(t - n as u32, t, &mut sc.g1);
        } else {
            self.index.bases(t, t + n as u32, &mut sc.g1);
        }
        let g = &sc.g1;
        let gb = |j: usize| if left { g[n - 1 - j] } else { g[j] };
        let mut row = [0u8; END_CLOSE as usize + 4];
        (0..=n).for_each(|j| row[j] = j as u8);
        for i in 0..c {
            let mut diag = row[0];
            row[0] = i as u8 + 1;
            for j in 0..n {
                let v = (diag + (rb(i) != gb(j)) as u8)
                    .min(row[j] + 1)
                    .min(row[j + 1] + 1);
                diag = row[j + 1];
                row[j + 1] = v;
            }
        }
        let (e, _, j) = (0..=n).map(|j| (row[j], j.abs_diff(c), j)).min().unwrap();
        (3 * e as usize <= c + 2).then_some(j as u32)
    }

    /// Solve a read end: the bases before read position `q` (`left`) or from it on, starting
    /// at genome position `t`. Works in rounds until the read is used up or nothing more fits:
    /// run along the genome while it matches, then solve what follows (up to 400 bases) with
    /// the candidate exons found for it. Returns the junctions found, where the alignment
    /// stops, and the strand used when it had to be chosen here.
    #[allow(clippy::too_many_arguments)]
    fn end(
        &self,
        read: &[u8],
        reverse: bool,
        q: u32,
        t: u32,
        left: bool,
        minus: bool,
        undecided: bool,
        rescue: bool,
        qlen: u32,
        sc: &mut Scratch,
    ) -> EndSolved {
        // Known sites are free in the search past a read end: the few bases there seldom tell
        // two sites apart, and a known intron that costs more loses to clipping the end.
        struct Back(u16);
        impl Drop for Back {
            fn drop(&mut self) {
                KNOWN_FLANK.set(self.0);
            }
        }
        let _back = Back(KNOWN_FLANK.replace(0));
        let ix = &*self.index;
        let (mut q, mut t) = (q, t);
        let mut out = EndSolved {
            cost: 0,
            hops: Vec::new(),
            end: (q, t),
            minus: None,
        };
        let half = self.opt.min_intron / 2;
        let mut strands: Vec<bool> = if undecided { vec![false, true] } else { vec![minus] };
        if !rescue {
            // a thin chain: only run along the genome while it matches (stops early on junk)
            let (dq, dt, _) = self.extend(read, q, t, left, sc);
            out.end = if left { (q - dq, t - dt) } else { (q + dq, t + dt) };
            return out;
        }
        for _round in 0..8 {
            let mut m = if left { q } else { qlen - q };
            if m == 0 {
                break;
            }
            // A long stretch first runs along the genome until it stops matching; only what is
            // left (with a margin, since a run can overshoot an exon edge by chance) is solved.
            if m > 100 {
                let (dq, dt, _) = self.extend(read, q, t, left, sc);
                if m - dq < 10 {
                    out.end = if left { (q - dq, t - dt) } else { (q + dq, t + dt) };
                    break;
                }
                let back = dq.min(dt).min(25);
                let (aq, at) = (dq - back, dt - back);
                (q, t) = if left { (q - aq, t - at) } else { (q + aq, t + at) };
                m -= aq;
            }
            let whole = m <= 400;
            let m = m.min(400) as usize;
            let rv = ReadView { q, rev: left };
            let gv = View { origin: t, rev: left };
            let plain = gap::solve(ix, read, rv, m, gv, None, &[], strands[0], half, &mut sc.gap);
            let reached = plain.end.0.abs_diff(q);
            let plain_cost = plain.cost;
            let mut best = (plain, None);
            let known = self.index.junctions.is_some();
            // What is left of the read may be a poly(A) tail (poly(T) on the other strand) or
            // other low-complexity sequence: that is clipped, never searched for.
            // A tail can also follow a few bases of a last exon. Those bases are searched for as
            // if the read ended where the tail begins (`me`): with the tail counted in, the end
            // would look too long, or too uniform, for the searches made for short ends.
            let me = {
                let ch = if left { 3 } else { 0 };
                let (mut cur, mut start, mut found) = (0i32, reached as usize, m);
                for i in reached as usize..m {
                    if cur <= 0 {
                        (cur, start) = (0, i);
                    }
                    cur += if rv.base(read, i) & 3 == ch { 1 } else { -3 };
                    if cur >= TAIL_RUN {
                        found = start;
                        break;
                    }
                }
                found
            };
            let tail = {
                let n = (me - reached as usize).min(24);
                let mut c = [0usize; 4];
                for i in 0..n {
                    c[rv.base(read, reached as usize + i) as usize & 3] += 1;
                }
                n > 0 && 4 * c.iter().max().unwrap() >= 3 * n
            };
            // With known junctions, first the known introns that start where the alignment
            // stops: a read end that goes on in the exon after one of them is believed on a
            // few bases, and then nothing else is searched.
            let mut settled = false;
            let search = rescue && !self.off(ablation::ENDS);
            if search && !tail && known && me as u32 - reached >= 4 && me as u32 - reached <= KNOWN_END_SPAN {
                let p_end = best.0.end.1.abs_diff(t);
                let mut kh = self.known_hops(gv, p_end, reached as usize, me - reached as usize);
                kh.sort_by_key(|w| w.0);
                if !kh.is_empty() {
                    let j = self.index.junctions.as_ref().unwrap();
                    for &mi in &strands {
                        sc.gap.known_only = true;
                        sc.gap.known_extra = KNOWN_END;
                        let s = gap::solve(ix, read, rv, m, gv, None, &kh, mi, half, &mut sc.gap);
                        sc.gap.known_only = false;
                        sc.gap.known_extra = 0;
                        let all_known = !s.hops.is_empty()
                            && s.hops
                                .iter()
                                .all(|h| j.intron(h.leave.min(h.enter), h.leave.max(h.enter)));
                        if all_known && s.cost < best.0.cost && s.cost <= plain_cost {
                            settled = (me as u32).saturating_sub(s.end.0.abs_diff(q)) < 4;
                            best = (s, Some(mi));
                        }
                    }
                }
            }
            if search && !tail && !settled && me as u32 - reached >= 10 {
                sc.stats.end_tried += 1;
                // level-2 cores of the unexplained bases of this round (the bases the genome
                // next to the hit explains have their hits there), within reach of the longest
                // intron
                let slack = reached.saturating_sub(12);
                let here = Anchor {
                    t,
                    q: if left { q - slack } else { q + slack },
                    ql: 0,
                    tl: 0,
                    q_in: 0,
                    q_out: 0,
                    w: 0.0,
                };
                let hits = if left {
                    self.rescue(reverse, None, Some(here), q - me as u32, qlen, sc)
                } else {
                    self.rescue(reverse, Some(here), None, 0, q + me as u32, sc)
                };
                // windows start at the unexplained bases, not at the start of this round
                // (on the hit's sequence only)
                let windows = |hits: &[Anchor]| {
                    if left {
                        windows_of(
                            hits,
                            q.saturating_sub(me as u32),
                            q - slack,
                            t.saturating_sub(self.opt.max_intron)
                                .max(t - ix.seq_room(t, true)),
                            t,
                            4,
                            END_HIT_GAP,
                        )
                    } else {
                        let hi = t
                            .saturating_add(self.opt.max_intron)
                            .min(t + ix.seq_room(t, false));
                        windows_of(hits, q + slack, q + me as u32, t, hi, 4, END_HIT_GAP)
                    }
                };
                // Most introns are short, and within the longest intron's reach a noisy read
                // has chance groups of hits with more hits than its next exon has: the best
                // candidates nearby are kept as well as the best overall.
                let near: Vec<Anchor> = hits
                    .iter()
                    .copied()
                    .filter(|h| h.t.abs_diff(t) <= END_NEAR)
                    .collect();
                // A read end that is no part of the transcript (an adapter, a primer) has
                // chance hits too, one at a time. A single hit is a candidate only nearby, and
                // only when it lies in the first unexplained bases: a read that went on in an
                // exon further off, or for longer, would have more.
                let mut wins = windows(&hits);
                wins.retain(|w| w.hits >= 2);
                if near.len() < hits.len() {
                    for w in windows(&near) {
                        if wins.iter().all(|o| w.e <= o.s || o.e <= w.s) {
                            wins.push(w);
                        }
                    }
                    wins.sort_by_key(|w| w.s);
                }
                wins.retain(|w| {
                    w.hits >= 2
                        || (if left {
                            t - w.e <= END_NEAR
                        } else {
                            w.s - t <= END_NEAR
                        } && if left {
                            (q - reached).saturating_sub(w.l.q + w.l.ql as u32) <= END_HIT_GAP
                        } else {
                            w.f.q.saturating_sub(q + reached) <= END_HIT_GAP
                        })
                });
                let vw: Vec<SolverWindow> = if left {
                    wins.iter().rev().map(|w| w.backward(q, t)).collect()
                } else {
                    wins.iter().map(|w| w.forward(q, t)).collect()
                };
                let p_end = best.0.end.1.abs_diff(t);
                let unexplained = me as u32 - reached;
                // (the approximate search needs a long stretch to tell an exon from chance)
                let scanned = if unexplained >= SCAN_END_MIN {
                    self.scan_windows_end(read, rv, me, reached as usize, gv, p_end)
                } else {
                    Vec::new()
                };
                // the candidates from seed hits, plus known exons, exons that start at a
                // splice site and match the unexplained bases, and those of the approximate
                // search
                let mut cands: Vec<Vec<SolverWindow>> = Vec::new();
                for &mi in &strands {
                    let mut all = vw.clone();
                    all.extend(self.known_hops(gv, p_end, reached as usize, me - reached as usize));
                    // (an exon found by its splice site and a few matching bases alone is
                    // believed for a short read end only: those have no seed to be found by)
                    if unexplained < SITE_END_MAX {
                        all.extend(self.site_windows_end(
                            read,
                            rv,
                            me,
                            reached as usize,
                            gv,
                            p_end,
                            mi,
                            true,
                            sc,
                        ));
                    }
                    all.extend(scanned.iter().copied());
                    all.sort_by_key(|w| w.0);
                    cands.push(all);
                }
                // With the strand undecided, first one solve with every site priced as on its
                // cheaper strand and both strands' candidates: no strand can do better, so
                // when that does not beat what is in hand, neither strand is solved.
                let mut hopeless = false;
                if strands.len() == 2 && cands.iter().any(|c| !c.is_empty()) {
                    let mut both = cands[0].clone();
                    both.extend(cands[1].iter().copied());
                    both.sort_by_key(|w| w.0);
                    both.dedup();
                    sc.gap.set_both_strands(true);
                    let s = gap::solve(ix, read, rv, m, gv, None, &both, strands[0], half, &mut sc.gap);
                    sc.gap.set_both_strands(false);
                    hopeless = s.cost >= best.0.cost;
                }
                for (&mi, all) in strands.iter().zip(&cands) {
                    if hopeless {
                        break;
                    }
                    let mut s = Solved {
                        cost: u32::MAX,
                        ..Default::default()
                    };
                    if !all.is_empty() {
                        s = gap::solve(ix, read, rv, m, gv, None, all, mi, half, &mut sc.gap);
                    }
                    if s.cost == u32::MAX {
                        continue;
                    }
                    if self.debug {
                        eprintln!(
                            "end left={left} q={q} t={t} m={m} minus={mi} reached={reached} hits={} windows={:?} plain={} cost={} hops={:?} end={:?}",
                            hits.len(),
                            all,
                            best.0.cost,
                            s.cost,
                            s.hops,
                            s.end
                        );
                    }
                    // (an exon found by the approximate search alone has no seed behind it)
                    let by_scan = s.hops.iter().any(|h| {
                        let p = h.enter.abs_diff(t);
                        scanned.iter().any(|w| w.0 <= p && p <= w.0 + w.1)
                            && !vw.iter().any(|w| w.0 <= p && p <= w.0 + w.1)
                    });
                    let margin = self
                        .hop_margin(&s, mi)
                        .max(if by_scan { SCAN_END_MARGIN } else { 0 });
                    if !s.hops.is_empty() && s.cost < best.0.cost && s.cost + margin <= plain_cost {
                        best = (s, Some(mi));
                    }
                }
                sc.stats.end_kept += best.1.is_some() as u64;
            }
            let (s, chosen) = best;
            let got = s.end.0.abs_diff(q);
            out.cost += s.cost.saturating_sub(CLIP * (m as u32 - got));
            out.end = s.end;
            let hopped = !s.hops.is_empty();
            out.hops.extend(s.hops);
            if let Some(mi) = chosen {
                out.minus = out.minus.or(Some(mi));
                strands = vec![mi];
            }
            // Go on only if this round used all it was given and more of the read remains.
            // (after a junction, what is still left of the read may lie in a further exon)
            let more = hopped && got > 0 && m as u32 - got >= if known { 4 } else { 10 };
            if !more && (whole || (m as u32 - got >= 10 && !hopped) || got < 30) {
                break;
            }
            // The next round starts a few bases back, on the exact matches this one ended with:
            // an exon's last bases can match the intron beside it by chance, and a junction
            // there is placed by the round that crosses it.
            let seg = out.hops.last().map_or(got, |h| s.end.0.abs_diff(h.q).min(got));
            let back = self
                .exact_run(read, s.end.0, s.end.1, !left)
                .min(END_BACK)
                .min(seg);
            (q, t) = if left {
                (s.end.0 + back, s.end.1 + back)
            } else {
                (s.end.0 - back, s.end.1 - back)
            };
        }
        out
    }

    /// How many read bases next to read position `q` (before it when `left`) match the genome
    /// next to `t` exactly, one after another on the same diagonal; at most 24.
    fn exact_run(&self, read: &[u8], q: u32, t: u32, left: bool) -> u32 {
        const LOW: u64 = 0x5555_5555_5555_5555;
        let ix = &*self.index;
        let avail = if left { q as usize } else { read.len() - q as usize };
        let gv = View { origin: t, rev: left };
        // (the bases looked at are those just aligned, behind the end that the view's room
        // is measured from: only the genome's own ends limit them)
        let whole = if left { t } else { ix.total_len() - t };
        if avail < 24 || whole <= 32 {
            return 0;
        }
        let Some(g) = gv.word(ix, 0) else { return 0 };
        let rw = (0..24).fold(0u64, |w, i| {
            let b = if left {
                read[q as usize - 1 - i]
            } else {
                read[q as usize + i]
            };
            w | (b as u64 & 3) << (2 * i)
        });
        let x = (g ^ rw) & ((1u64 << 48) - 1);
        (((x | (x >> 1)) & LOW).trailing_zeros() / 2).min(24)
    }

    /// Alignment score of a hit: per block, two per read base minus the banded affine cost of
    /// the block against its genome interval; splice sites off the canonical pair cost as in
    /// junction placement.
    fn align_score(&self, read: &[u8], h: &SplicedHit, sc: &mut Scratch) -> i32 {
        let ix = &*self.index;
        let minus = h.tx_strand == b'-';
        let mut score = 0i32;
        for (k, b) in h.blocks.iter().enumerate() {
            let (m, n) = ((b.qe - b.qs) as usize, (b.te - b.ts) as usize);
            if m == 0 {
                continue;
            }
            if m == n {
                // equal lengths: when the block matches with a few mismatches and no shift, that
                // is its alignment, and no table is needed
                let (q, t) = (b.qs as usize, b.ts);
                let allowed = 2 + m / 64;
                // (all of the block's mismatches are counted, many bases at a time: stopping
                // at the first one too many meant looking at one base at a time)
                ix.bases(t, b.te, &mut sc.g1);
                let mm = read[q..q + m].iter().zip(&sc.g1).filter(|(x, y)| x != y).count();
                if mm <= allowed {
                    score += 2 * m as i32 - (mm as u16 * MISMATCH) as i32;
                    if k > 0 && h.tx_strand != b'.' {
                        score -= donor_pen(ix, h.blocks[k - 1].te, minus) as i32
                            + acceptor_pen(ix, b.ts, minus) as i32;
                    }
                    continue;
                }
            }
            // (a long block of a noisy read drifts: its two ends can agree in length while the
            // middle is tens of bases off the diagonal)
            let band = (8 + m / 16).min(48) + m.abs_diff(n);
            if m.abs_diff(n) > 64.max(m / 4) && m * (2 * band + 1) > SMALL_TABLE {
                // lengths too far apart to align in a band of reasonable width: the block
                // scores as unaligned. (A short block is aligned whatever its lengths, its
                // table being small: a read with many deletions can be a quarter shorter
                // than its exon)
                score -= 20;
                continue;
            }
            let (q, t) = (b.qs as usize, b.ts);
            // (only the last cell of the table is used)
            let cost = band_cost(
                |i| read[q + i],
                m,
                |j| ix.base(t + j as u32),
                n,
                band,
                &mut sc.e1,
                &mut sc.etmp,
            );
            score += 2 * m as i32 - cost.min(2 * m as u16 + 20) as i32;
            if k > 0 && h.tx_strand != b'.' {
                score -=
                    donor_pen(ix, h.blocks[k - 1].te, minus) as i32 + acceptor_pen(ix, b.ts, minus) as i32;
            }
        }
        score
    }

    /// Candidate exons for the read bases `[q0, q1)` inside the intron `(t0, t1)`, found by
    /// short words: every 8-base word of those read bases is looked for along the intron, and
    /// matches that agree on a diagonal and together cover `WORD_COVER` read bases or more make
    /// a candidate. Read bases with many errors keep too few level-2 cores for the usual search,
    /// but still share short words with their exon; by chance, a diagonal collects one match
    /// at most. For junctions that nothing else explained, and introns up to `WORD_SPAN`.
    fn word_windows(
        &self,
        read: &[u8],
        q0: u32,
        t0: u32,
        q1: u32,
        t1: u32,
        sc: &mut Scratch,
    ) -> Vec<SolverWindow> {
        if self.off(ablation::SCAN) {
            return Vec::new();
        }
        const K: usize = 8;
        const TOP: u32 = 2 * (K as u32 - 1);
        let ix = &*self.index;
        let m = (q1 - q0) as usize;
        let (lo, hi) = (t0 + 20, t1.saturating_sub(20));
        if !(24..=600).contains(&m) || hi <= lo + 2 * K as u32 || hi - lo > WORD_SPAN {
            return Vec::new();
        }
        if sc.kfirst.is_empty() {
            sc.kfirst.resize(1 << (2 * K), 0);
        }
        sc.knext.clear();
        sc.knext.resize(m, 0);
        // (words of one base or of two alternating are left out)
        let dull = |c: u32| (c ^ (c >> 2)) & 0x3fff == 0 || (c ^ (c >> 4)) & 0x0fff == 0;
        let (mut code, mut run) = (0u32, 0usize);
        for i in 0..m {
            let b = read[q0 as usize + i] as u32;
            run = if b > 3 { 0 } else { run + 1 };
            code = (code >> 2) | ((b & 3) << TOP);
            if run >= K && !dull(code) {
                let at = i + 1 - K;
                sc.knext[at] = sc.kfirst[code as usize];
                sc.kfirst[code as usize] = at as u16 + 1;
            }
        }
        // matches as (genome position of read offset 0, plus m to stay positive; read offset)
        sc.khits.clear();
        let (mut g, mut n, mut p) = (0u32, 0usize, lo);
        'scan: while p < hi {
            let w = ix.word(p);
            let cnt = (hi - p).min(32);
            for j in 0..cnt {
                g = (g >> 2) | ((((w >> (2 * j)) & 3) as u32) << TOP);
                n += 1;
                if n < K {
                    continue;
                }
                let mut x = sc.kfirst[g as usize];
                while x != 0 {
                    let at = x as u32 - 1;
                    sc.khits.push((p + j + 1 - K as u32 + m as u32 - at, at as u16));
                    x = sc.knext[at as usize];
                }
                if sc.khits.len() > 8192 {
                    break 'scan;
                }
            }
            p += cnt;
        }
        // (the table is cleared by walking the read's words again)
        let (mut code, mut run) = (0u32, 0usize);
        for i in 0..m {
            let b = read[q0 as usize + i] as u32;
            run = if b > 3 { 0 } else { run + 1 };
            code = (code >> 2) | ((b & 3) << TOP);
            if run >= K {
                sc.kfirst[code as usize] = 0;
            }
        }
        if sc.khits.len() > 8192 || sc.khits.len() < 2 {
            return Vec::new();
        }
        sc.khits.sort_unstable();
        // groups of matches on diagonals no more than 3 apart from one to the next
        let mut found: Vec<(u32, SolverWindow)> = Vec::new();
        let mut offs: Vec<u16> = Vec::new();
        let hits = &sc.khits;
        let mut a = 0;
        for b in 1..=hits.len() {
            if b < hits.len() && hits[b].0 - hits[b - 1].0 <= 3 {
                continue;
            }
            if b - a >= 2 {
                offs.clear();
                offs.extend(hits[a..b].iter().map(|h| h.1));
                offs.sort_unstable();
                let (mut cover, mut end) = (0u32, 0u32);
                for &o in &offs {
                    let (s, e) = (o as u32, o as u32 + K as u32);
                    cover += e - s.max(end).min(e);
                    end = end.max(e);
                }
                if cover >= WORD_COVER {
                    // where read offset 0 falls on the group's middle diagonal, and the window:
                    // the matched bases, and on either side the read bases still unexplained
                    // (150 at most), as for windows from level-2 hits
                    let zero = hits[(a + b) / 2].0 as i64 - m as i64;
                    let (first, last) = (offs[0] as i64, offs[offs.len() - 1] as i64 + K as i64);
                    let gs = (zero + first - first.min(150) - 8).max(lo as i64);
                    let ge = (zero + last + (m as i64 - last).min(150) + 8).min(hi as i64);
                    if ge > gs + K as i64 {
                        found.push((cover, ((gs - t0 as i64) as u32, (ge - gs) as u32, gs - zero, 0)));
                    }
                }
            }
            a = b;
        }
        // the best covered first; a few, apart from one another
        found.sort_by_key(|f| std::cmp::Reverse(f.0));
        let mut out: Vec<SolverWindow> = Vec::new();
        for (_, w) in found {
            if out.len() < 4 && out.iter().all(|o| w.0 + w.1 <= o.0 || o.0 + o.1 <= w.0) {
                out.push(w);
            }
        }
        out
    }

    /// Candidate exons for the read bases `[q0, q1)` inside the intron `(t0, t1)`, found by
    /// approximate matching: pieces of those read bases (32 and 48 long, overlapping) are
    /// looked for along the intron with Myers' bit-vector method, which gives, at every genome
    /// position, the fewest edits between a piece and any stretch of the genome ending there.
    /// A piece that matches within about a third of its length makes a candidate. This finds
    /// exons whose read bases are too noisy to share even a short word with the genome. For
    /// junctions that nothing else explained, and introns up to `WORD_SPAN`.
    #[allow(clippy::too_many_arguments)]
    fn scan_windows(
        &self,
        read: &[u8],
        q0: u32,
        t0: u32,
        q1: u32,
        t1: u32,
        mid: (usize, usize),
    ) -> Vec<SolverWindow> {
        if self.off(ablation::SCAN) {
            return Vec::new();
        }
        let ix = &*self.index;
        let m = (q1 - q0) as usize;
        let (lo, hi) = (t0 + 20, t1.saturating_sub(20));
        // the stretch neither side explains, with a few bases more on either side
        let (a, b) = (mid.0.saturating_sub(8), (mid.1 + 8).min(m));
        if !(32..=600).contains(&m) || b < a + 32 || hi <= lo + 32 || hi - lo > WORD_SPAN {
            return Vec::new();
        }
        // pieces: (offset in the gap, length, edits allowed)
        let mut pieces: Vec<(usize, usize, u32)> = Vec::new();
        for (len, allowed) in [(32usize, SCAN_EDITS[0]), (48, SCAN_EDITS[1])] {
            if b - a < len {
                continue;
            }
            let mut o = a;
            while o + len < b {
                pieces.push((o, len, allowed));
                o += 16;
            }
            pieces.push((b - len, len, allowed));
        }
        if pieces.len() > SCAN_PIECES {
            // too many for one pass: every other one
            let mut k = 0;
            pieces.retain(|_| {
                k += 1;
                k % 2 == 1
            });
            pieces.truncate(SCAN_PIECES);
        }
        let mut peq = [[0u64; 4]; SCAN_PIECES];
        for (k, &(o, len, _)) in pieces.iter().enumerate() {
            for i in 0..len {
                let b = read[q0 as usize + o + i];
                if b < 4 {
                    peq[k][b as usize] |= 1 << i;
                }
            }
        }
        // (edits per 64 bases, piece, genome position after the match)
        let mut found: Vec<(u32, usize, u32)> = Vec::new();
        scan(&|p| ix.word(p), lo, hi, &pieces, &peq, &mut found);
        // the best matches first; a few, apart from one another
        found.sort_unstable();
        let mut out: Vec<SolverWindow> = Vec::new();
        for (_, k, end) in found {
            let (o, len, _) = pieces[k];
            // where read offset 0 of the gap falls on the match's diagonal, and the window: the
            // stretch neither side explains, on that diagonal, and a few bases more
            let zero = end as i64 - (o + len) as i64;
            let gs = (zero + a as i64 - 16).max(lo as i64);
            let ge = (zero + b as i64 + 16).min(hi as i64);
            let w: SolverWindow = ((gs - t0 as i64) as u32, (ge - gs).max(0) as u32, gs - zero, 0);
            if ge > gs + 16 && out.len() < 4 && out.iter().all(|o| w.0 + w.1 <= o.0 || o.0 + o.1 <= w.0) {
                out.push(w);
            }
        }
        out
    }

    /// Candidate exons for read bases that neither side of a junction explains, found without
    /// any seed: genome intervals inside the intron that start after an acceptor site, end
    /// before a donor site, are about as long as the unexplained bases, and match them.
    #[allow(clippy::too_many_arguments)]
    fn site_windows(
        &self,
        read: &[u8],
        q0: u32,
        t0: u32,
        q1: u32,
        t1: u32,
        minus: bool,
        sc: &mut Scratch,
    ) -> (Vec<Window>, Option<(usize, usize)>) {
        let ix = &*self.index;
        let m = (q1 - q0) as usize;
        // How far the read follows the genome from either side.
        let band = 4 + m / 10;
        let n = (m + band).min((t1 - t0) as usize);
        let reach = |e: &Vec<u16>, rows: usize| {
            let w = 2 * band + 1;
            let mut best = (0i32, 0usize);
            for i in 1..=rows {
                let row = e[i * w..(i + 1) * w].iter().copied().min().unwrap_or(INF);
                let s = 2 * i as i32 - row as i32;
                if s > best.0 {
                    best = (s, i);
                }
            }
            best.1
        };
        let rows = band_prefix(
            |i| read[q0 as usize + i],
            m,
            |j| ix.base(t0 + j as u32),
            n,
            band,
            &mut sc.e1,
            &mut sc.etmp,
            30,
        );
        let up = reach(&sc.e1, rows);
        let rows = band_prefix(
            |i| read[q1 as usize - 1 - i],
            m,
            |j| ix.base(t1 - 1 - j as u32),
            n,
            band,
            &mut sc.e2,
            &mut sc.etmp,
            30,
        );
        let down = reach(&sc.e2, rows);
        if up + down + 6 > m {
            return (Vec::new(), None);
        }
        // The unexplained bases, with a margin on both sides (the read can follow an intron a
        // few bases by chance), and the exon lengths that fit them.
        const MARGIN: usize = 4;
        let (up, down) = (up.saturating_sub(MARGIN), down.saturating_sub(MARGIN));
        let k = m - up - down;
        let mid = &read[q0 as usize + up..q1 as usize - down];
        let (lo, hi) = (t0 + up as u32 + 20, (t1 - down as u32).saturating_sub(20));
        let mid_at = Some((up, m - down));
        if hi <= lo || k > 200 + 2 * MARGIN {
            return (Vec::new(), mid_at);
        }
        let slack = 2 + k / 10;
        let (len_lo, len_hi) = (k.saturating_sub(2 * MARGIN + slack).max(4), k + slack);
        // an exon under ten bases is only looked for close by: further off, chance matches win
        if len_lo < 10 && hi - lo > 20_000 {
            return (Vec::new(), mid_at);
        }
        let mut found: Vec<(usize, Window)> = Vec::new();
        let mut scanned = 0u64;
        scanned += (hi - lo) as u64;
        // acceptors: AG before the exon on the forward strand, AC on the reverse
        let (a0, a1) = if minus { (0, 1) } else { (0, 2) };
        let mut starts: Vec<u32> = Vec::new();
        ix.pair_scan(lo.saturating_sub(2), hi.saturating_sub(2), a0, a1, |s| {
            starts.push(s + 2)
        });
        // where an exon can end: before a usual donor site
        // (GT on the forward strand, CT on the reverse)
        let mut ends = vec![0u64; ((hi - lo) as usize >> 6) + 1];
        ix.pair_scan(lo, hi + 1, if minus { 1 } else { 2 }, 3, |e| {
            ends[(e - lo) as usize >> 6] |= 1 << ((e - lo) & 63)
        });
        let mut matches: Vec<(usize, u32, u32)> = Vec::new();
        site_matches(
            &|p| ix.word(p),
            mid,
            &starts,
            &ends,
            lo,
            (len_lo, len_hi),
            &mut matches,
        );
        for (differences, p, e) in matches {
            let at = Anchor {
                t: p,
                q: q0 + up as u32,
                ql: 0,
                tl: 0,
                q_in: 0,
                q_out: 0,
                w: 0.0,
            };
            let w = Window {
                s: p.saturating_sub(3).max(lo),
                e: (e + 3).min(hi),
                f: at,
                l: at,
                hits: 0,
            };
            found.push((differences, w));
        }
        sc.stats.site_bases += scanned;
        // Non-overlapping, best match first; a few at most.
        found.sort_by_key(|f| f.0);
        let mut out: Vec<Window> = Vec::new();
        for (_, w) in found {
            if out.len() < 4 && out.iter().all(|o| w.e + 20 <= o.s || o.e + 20 <= w.s) {
                out.push(w);
            }
        }
        out.sort_by_key(|w| w.s);
        (out, mid_at)
    }

    /// How much cheaper than clipping a read-end solution with junctions must be to be believed:
    /// little when every junction is a known one, otherwise enough that a short chance match
    /// (a level-2 core is 11-13 bases) cannot pay for an exon.
    fn hop_margin(&self, s: &Solved, minus: bool) -> u32 {
        let known = self.index.junctions.as_ref().is_some_and(|j| {
            s.hops.iter().all(|h| {
                let (l, r) = (h.leave.min(h.enter), h.leave.max(h.enter));
                j.left_site(l, minus) && j.right_site(r, minus)
            })
        });
        if known {
            return 4;
        }
        // An unknown junction at a read end is believed on little when both its sites are the
        // usual ones and the intron is short, and only on much more otherwise: among real
        // reads' end junctions, those are the ones that turn out to be annotated.
        let ix = &*self.index;
        s.hops
            .iter()
            .map(|h| {
                let (l, r) = (h.leave.min(h.enter), h.leave.max(h.enter));
                let (d, a) = (donor_motif(ix, l, minus), acceptor_motif(ix, r, minus));
                let plain = d + a == 0;
                // (a site of none of the known kinds: among simulated reads' unknown end
                // junctions, hardly one in ten of those is right)
                if d.max(a) >= NONCANON {
                    return END_REFUSE;
                }
                match (plain, r - l < END_NEAR) {
                    (true, true) => END_MARGIN[0],
                    (true, false) => END_MARGIN[1],
                    (false, true) => END_MARGIN[2],
                    (false, false) => END_MARGIN[3],
                }
            })
            .max()
            .unwrap_or(END_MARGIN[0])
    }

    /// Known exons inside the intron `(t0, t1)` that the read bases of a gap of `m` bases could
    /// hold, as windows for the gap solver (searched over the whole gap, since nothing says
    /// where in the read they fall).
    fn known_exons(&self, t0: u32, t1: u32, m: usize) -> Vec<SolverWindow> {
        let Some(j) = &self.index.junctions else {
            return Vec::new();
        };
        if t1 < t0 + 60 {
            return Vec::new();
        }
        let mut out: Vec<SolverWindow> = Vec::new();
        for &(s, e) in j.exons_in(t0 + 20, t1 - 20) {
            if e + 20 <= t1 && (e - s) as usize <= m + 20 && out.len() < 12 {
                // (the exon lies somewhere in the m read bases: its first base goes with a read
                // position from 0 to m less its length, give or take a few for indels)
                let (l, m) = ((e - s) as i64, m as i64);
                out.push((s - t0, e - s, (m - l) / 2, (m - l).abs() / 2 + 8 + l / 8));
            }
        }
        out
    }

    /// Windows past a read end that known junctions lead to: introns that start within a few
    /// bases of where the plain extension stopped (`p_end`, in the view's coordinates).
    fn known_hops(&self, gv: View, p_end: u32, reached: usize, k: usize) -> Vec<SolverWindow> {
        let Some(j) = &self.index.junctions else {
            return Vec::new();
        };
        let x = gv.real(p_end);
        let vl = (k as u32 + 12).min(300);
        let mut out: Vec<SolverWindow> = Vec::new();
        if gv.rev {
            // travelling backwards: introns whose right end is near x; the next exon ends at
            // their left end
            for &(right, left) in j.from_right(x.saturating_sub(12), x + 30) {
                let over = right as i64 - x as i64; // > 0: the extension ran past the site
                if left >= vl {
                    out.push((gv.origin - left, vl, reached as i64 - over, 24));
                }
            }
        } else {
            for &(left, right) in j.from_left(x.saturating_sub(30), x + 12) {
                let over = x as i64 - left as i64;
                if right >= gv.origin {
                    out.push((right - gv.origin, vl, reached as i64 - over, 24));
                }
            }
        }
        out.truncate(8);
        out
    }

    /// Candidate exons past a read end, found without any seed: places where an intron can end
    /// (in the direction of travel) and the genome then matches the read bases that the plain
    /// extension left unexplained. Returned as the gap solver's windows.
    #[allow(clippy::too_many_arguments)]
    fn site_windows_end(
        &self,
        read: &[u8],
        rv: ReadView,
        m: usize,
        reached: usize,
        gv: View,
        p_end: u32,
        minus: bool,
        near: bool,
        sc: &mut Scratch,
    ) -> Vec<SolverWindow> {
        if self.off(ablation::SITES) {
            return Vec::new();
        }
        const MARGIN: usize = 4;
        let ix = &*self.index;
        let start = reached.saturating_sub(MARGIN);
        let k = m - start;
        if k < 10 + MARGIN {
            return Vec::new();
        }
        // a short tail is only looked for close by: further off, chance matches win
        // Seedless candidates are looked for nearby only: a scan of the longest intron's reach
        // costs more than every other step and found an exon for under 2% of real read ends.
        let _ = near;
        let reach = 20_000u32.min(self.opt.max_intron);
        let hi = (p_end + reach).min(gv.room(ix).saturating_sub(k as u32 + 8));
        let probe: Vec<u8> = (0..k.min(28 + 2 * MARGIN))
            .map(|i| rv.base(read, start + i))
            .collect();
        let mut found: Vec<(usize, u32, SolverWindow)> = Vec::new();
        // Where an intron can end in the direction of travel: travelling forwards, after an
        // acceptor (AG, or AC for a reverse-strand transcript); backwards, before a donor (GT,
        // or CT).
        let from = p_end + 20;
        let mut cands: Vec<u32> = Vec::new();
        if from < hi {
            if gv.rev {
                let (b0, b1) = if minus { (1, 3) } else { (2, 3) };
                let (a, b) = (gv.real(hi), gv.real(from));
                ix.pair_scan(a + 1, b + 1, b0, b1, |s| cands.push(gv.origin - s));
            } else {
                let (b0, b1) = if minus { (0, 1) } else { (0, 2) };
                let (a, b) = (gv.real(from), gv.real(hi));
                ix.pair_scan(a.saturating_sub(2), b.saturating_sub(2), b0, b1, |s| {
                    cands.push(s + 2 - gv.origin)
                });
            }
        }
        // The probe at each offset the exon can start at in it, as packed words, so that a
        // candidate is compared by XOR and a bit count.
        const LOW: u64 = 0x5555_5555_5555_5555;
        let offsets = (2 * MARGIN).min(probe.len().saturating_sub(10));
        let packed: Vec<(u64, u64, u32)> = (0..=offsets)
            .map(|o| {
                let len = (probe.len() - o).min(20);
                let w = (0..len).fold(0u64, |w, i| w | (probe[o + i] as u64) << (2 * i));
                (w, (1u64 << (2 * len)) - 1, (len / 8) as u32)
            })
            .collect();
        // Nearly every candidate matches the probe at no offset, and to find that out offset
        // by offset is most of the work. A match has `allowed` bases wrong at most, so of
        // any `allowed + 1` stretches of it that do not overlap, one at least has none
        // wrong. The first three stretches of five bases of the probe at every offset are
        // noted here, each as a bit of a small table, and a candidate whose own three
        // stretches are all absent from the tables is passed over. (An offset with too few
        // bases for its stretches, which the lengths above rule out: no candidate is passed
        // over.)
        const STRETCH: u32 = 5;
        let mut noted = [[0u64; 16]; 3];
        let mut all = false;
        for &(w, mask, allowed) in &packed {
            let stretches = allowed as usize + 1;
            if stretches > noted.len() || (stretches as u32 * STRETCH) * 2 > mask.count_ones() {
                all = true;
                continue;
            }
            for (j, table) in noted.iter_mut().enumerate().take(stretches) {
                let key = (w >> (2 * STRETCH as usize * j)) as usize & 1023;
                table[key >> 6] |= 1 << (key & 63);
            }
        }
        let may_match = |g: u64| {
            let bit = |j: usize| {
                let key = (g >> (2 * STRETCH as usize * j)) as usize & 1023;
                noted[j][key >> 6] >> (key & 63) & 1
            };
            all || (bit(0) | bit(1) | bit(2)) != 0
        };
        for p in cands {
            if p < from || p >= hi {
                continue;
            }
            let Some(g) = gv.word(ix, p) else { continue };
            if !may_match(g) || gv.enter_motif(ix, p, minus) > 5 {
                continue;
            }
            // the exon can start a few read bases into the probe
            for (o, &(w, mask, allowed)) in packed.iter().enumerate() {
                let x = (g ^ w) & mask;
                let d = ((x | (x >> 1)) & LOW).count_ones();
                if d <= allowed {
                    let vs = p.saturating_sub(3);
                    let vl = (k as u32 + 12).min(300);
                    found.push((d as usize, p, (vs, vl, (start + o) as i64 - (p - vs) as i64, 0)));
                    break;
                }
            }
        }
        sc.stats.site_bases += (hi.saturating_sub(p_end)) as u64;
        // best match first, then nearest; a few at most
        found.sort_by_key(|f| (f.0, f.1));
        found.truncate(3);
        found.into_iter().map(|f| f.2).collect()
    }

    /// Candidate exons for the bases of a read end that the genome next to it does not explain
    /// (from `reached` bases into the `m` of the view `rv`), found by approximate matching as in
    /// [`Self::scan_windows`]: the first of those bases, in pieces, are looked for within
    /// `END_NEAR` of the view's origin, past `p_end`.
    fn scan_windows_end(
        &self,
        read: &[u8],
        rv: ReadView,
        m: usize,
        reached: usize,
        gv: View,
        p_end: u32,
    ) -> Vec<SolverWindow> {
        if self.off(ablation::SCAN) {
            return Vec::new();
        }
        let ix = &*self.index;
        let start = reached.saturating_sub(8);
        let from = p_end + 20;
        let hi = (p_end + SCAN_END_SPAN.min(self.opt.max_intron)).min(gv.room(ix).saturating_sub(64));
        if m < start + 32 || hi <= from + 64 {
            return Vec::new();
        }
        // pieces as (offset in the view, length, edits allowed)
        let mut pieces: Vec<(usize, usize, u32)> = Vec::new();
        for (len, allowed, n) in [(32usize, SCAN_EDITS_END[0], 3), (48, SCAN_EDITS_END[1], 2)] {
            for k in 0..n {
                if start + 16 * k + len <= m {
                    pieces.push((start + 16 * k, len, allowed));
                }
            }
        }
        // (a piece is matched in genome order: backwards in the view when it runs backwards)
        let mut peq = [[0u64; 4]; SCAN_PIECES];
        for (k, &(o, len, _)) in pieces.iter().enumerate() {
            for i in 0..len {
                let b = rv.base(read, if rv.rev { o + len - 1 - i } else { o + i });
                if b < 4 {
                    peq[k][b as usize] |= 1 << i;
                }
            }
        }
        let (lo_real, hi_real) = if gv.rev {
            (gv.origin - hi, gv.origin - from)
        } else {
            (gv.origin + from, gv.origin + hi)
        };
        let mut found: Vec<(u32, usize, u32)> = Vec::new();
        scan(&|p| ix.word(p), lo_real, hi_real, &pieces, &peq, &mut found);
        found.sort_unstable();
        let mut out: Vec<SolverWindow> = Vec::new();
        for (_, k, end) in found {
            let (o, len, _) = pieces[k];
            // where the piece starts in the view, and the window: from a few bases before
            // it, for the read bases that remain
            let ps = if gv.rev {
                gv.origin - end
            } else {
                (end - gv.origin).saturating_sub(len as u32)
            };
            let vs = ps.saturating_sub(16).max(from);
            let vl = ((m - o) as u32 + 28)
                .min(300)
                .min(gv.room(ix).saturating_sub(vs + 8));
            if ps >= vs && vl >= 16 && out.len() < 3 && out.iter().all(|w| vs + vl <= w.0 || w.0 + w.1 <= vs)
            {
                out.push((vs, vl, o as i64 - (ps - vs) as i64, 0));
            }
        }
        out
    }

    /// Score change of chaining anchor `a` after `p`: the read bases `a` adds, minus the price of
    /// the gap between them.
    #[inline]
    /// Read bases a chain matches without any alignment: its anchors, the bases between two
    /// anchors compared along the diagonal of the left one and of the right one (the best
    /// place to change over), and the bases past the outermost anchors along their diagonals.
    fn diag_score(&self, read: &[u8], chain: &[Anchor], end: u32) -> u32 {
        let ix = &*self.index;
        let n = read.len() as u32;
        let mut m = 0u32;
        let (f, l) = (chain[0], chain[chain.len() - 1]);
        // (ends: matches minus mismatches of the best prefix, so that a clipped end costs nothing)
        let run = |q: u32, t: u32, left: bool, len: u32| -> u32 {
            let (mut s, mut best) = (0i32, 0i32);
            for i in 0..len {
                let (rq, rt) = if left {
                    (q - 1 - i, t.wrapping_sub(1 + i))
                } else {
                    (q + i, t + i)
                };
                if left && t < 1 + i {
                    break;
                }
                s += if read[rq as usize] == ix.base(rt) { 1 } else { -2 };
                best = best.max(s);
                if s < best - 12 {
                    break;
                }
            }
            best as u32
        };
        m += run(f.q, f.t, true, f.q.min(end));
        let (lq, lt) = (l.q + l.ql as u32, l.t + l.tl as u32);
        m += run(lq, lt, false, (n - lq.min(n)).min(end));
        let (mut near, mut far): (Vec<u8>, Vec<u8>) = (Vec::new(), Vec::new());
        let mut pay = 0f32;
        let mut row: Vec<u32> = Vec::new();
        for (k, a) in chain.iter().enumerate() {
            m += (a.ql as u32).min(a.tl as u32);
            let Some(b) = chain.get(k + 1) else { break };
            let (q0, t0) = (a.q + a.ql as u32, a.t + a.tl as u32);
            if b.q <= q0 || b.t <= t0 {
                // (overlapping anchors: the overlap was counted twice)
                m = m.saturating_sub(
                    q0.saturating_sub(b.q)
                        .max(t0.saturating_sub(b.t).min(a.tl as u32)),
                );
                // (the step is paid for all the same: anchors stacked on a few genome bases
                // are a long insertion)
                let d = (b.t as i64 - a.t as i64) - (b.q as i64 - a.q as i64);
                pay += 0.5 * d.abs() as f32;
                continue;
            }
            let (qg, tg) = (b.q - q0, b.t - t0);
            let g = qg.min(tg).min(4000);
            // (what the chain pays for the step: an intron or an indel)
            let d = tg as i64 - qg as i64;
            pay += if d >= self.opt.min_intron as i64 {
                6.0 + 0.5 * (d as f32).log2()
            } else {
                0.5 * d.abs() as f32
            };
            if knobs(false).cheap_dp && qg as u64 * tg as u64 <= 60_000 && d.unsigned_abs() <= 40 {
                // a short stretch: its edit distance
                let (a_len, b_len) = (qg as usize, tg as usize);
                row.clear();
                row.extend(0..=b_len as u32);
                for i in 1..=a_len {
                    let mut diag = row[0];
                    row[0] = i as u32;
                    let r = read[q0 as usize + i - 1];
                    for j in 1..=b_len {
                        let up = row[j];
                        let v = (diag + (r != ix.base(t0 + j as u32 - 1)) as u32)
                            .min(up + 1)
                            .min(row[j - 1] + 1);
                        diag = up;
                        row[j] = v;
                    }
                }
                m += qg.saturating_sub(row[b_len]);
                if d.abs() < self.opt.min_intron as i64 {
                    pay -= 0.5 * d.abs() as f32;
                }
                continue;
            }
            // (the genome's bases are taken a stretch at a time: asked for one by one, they
            // were most of the work here)
            let left = &read[q0 as usize..(q0 + g) as usize];
            ix.bases(t0, t0 + g, &mut near);
            if qg == tg {
                m += left.iter().zip(&near).filter(|(x, y)| x == y).count() as u32;
                continue;
            }
            // Matches of the first i bases on the left diagonal, and of the rest on the right
            // one, for the best i: the matches on the right one all count, less those among
            // the first i, so the best i is where the left diagonal is furthest ahead of the
            // right one.
            let right = &read[(b.q - g) as usize..b.q as usize];
            ix.bases(b.t - g, b.t, &mut far);
            let (mut ahead, mut most, mut on_right) = (0i32, 0i32, 0u32);
            for ((x, y), (u, v)) in left.iter().zip(&near).zip(right.iter().zip(&far)) {
                ahead += (x == y) as i32 - (u == v) as i32;
                on_right += (u == v) as u32;
                most = most.max(ahead);
            }
            m += (on_right as i32 + most) as u32;
        }
        m.saturating_sub(pay as u32)
    }

    /// Level-2 anchors for read bases the chain leaves unexplained, searched only where they can
    /// lie: between chain neighbours `a` and `b`, or, when one of them is missing, within the
    /// longest intron's reach past the chain's first or last anchor, for the read bases from
    /// `q_lo` on or up to `q_hi`. Returns every hit, in genome order.
    fn rescue(
        &self,
        reverse: bool,
        a: Option<Anchor>,
        b: Option<Anchor>,
        q_lo: u32,
        q_hi: u32,
        sc: &mut Scratch,
    ) -> Vec<Anchor> {
        if self.off(ablation::L2) {
            return Vec::new();
        }
        let ix = &*self.index;
        // (a search past a read end stays on the sequence of the anchor it starts from)
        let (qa, ta) = match a {
            Some(a) => (a.q + a.ql as u32, a.t + a.tl as u32),
            None => (
                q_lo,
                b.map_or(0, |b| {
                    b.t.saturating_sub(self.opt.max_intron)
                        .max(b.t - ix.seq_room(b.t, true))
                }),
            ),
        };
        let (qb, tb) = match b {
            Some(b) => (b.q, b.t),
            None => (
                q_hi,
                ta.saturating_add(self.opt.max_intron)
                    .min(ta + ix.seq_room(ta, false)),
            ),
        };
        if qb < qa + 8 || tb <= ta {
            return Vec::new();
        }
        let seeds = &sc.l2[reverse as usize];
        let lo = seeds.partition_point(|s| s.q < qa);
        let hi = lo + seeds[lo..].partition_point(|s| s.q + s.ql as u32 <= qb);
        if lo == hi {
            return Vec::new();
        }
        let (pos, ids) = ix.l2_window(ta, tb);
        sc.stats.window_bases += (tb - ta) as u64;
        if sc.want.is_empty() {
            sc.want.resize(1 << 16, 0);
            sc.want_bits.resize(1 << 10, 0);
        }
        // The read seeds of one label, in read order: `want[id]` is the first with that label
        // (where `want_bits` has the label) and `next[k - lo]` the one after seed `k`, so
        // that a genome core is given its seeds without a look at the others.
        const LAST: u32 = u32::MAX;
        let (want, want_bits, next) = (&mut sc.want, &mut sc.want_bits, &mut sc.want_next);
        next.clear();
        next.resize(hi - lo, LAST);
        for (k, s) in seeds[lo..hi].iter().enumerate().rev() {
            let id = s.id as usize;
            if want_bits[id >> 6] & (1 << (id & 63)) != 0 {
                next[k] = want[id];
            }
            want[id] = (lo + k) as u32;
            want_bits[id >> 6] |= 1 << (id & 63);
        }
        let (want, next) = (&*want, &*next);
        let mut hits: Vec<Anchor> = Vec::new();
        let mut at = |k: usize| {
            let (t, id) = (pos[k], ids[k]);
            let mut following = want[id as usize];
            while following != LAST {
                let s = &seeds[following as usize];
                following = next[following as usize - lo];
                // the genome length of the core: as many runs as in the read
                // (without compression the genome core is as long as the read's)
                let mut e = if s.runs == 0 { t + s.ql as u32 } else { t };
                for _ in 0..s.runs {
                    let c = ix.base(e);
                    e += 1;
                    while e < tb && ix.base(e) == c {
                        e += 1;
                    }
                }
                if e > tb || hits.len() >= 8192 {
                    continue;
                }
                hits.push(Anchor {
                    t,
                    q: s.q,
                    ql: s.ql,
                    tl: (e - t).min(u16::MAX as u32) as u16,
                    q_in: s.q_in,
                    q_out: s.q_out,
                    w: 0.0,
                });
            }
        };
        // A few labels are looked for by comparing many genome labels at a time; more, through
        // the table (after a smaller table that 32 genome labels are looked up in at a time
        // has said which of them can be in it).
        let mut few = [0u16; 8];
        let mut n = 0;
        for s in &seeds[lo..hi] {
            if !few[..n].contains(&s.id) {
                if n == 8 {
                    n = 9;
                    break;
                }
                few[n] = s.id;
                n += 1;
            }
        }
        let wide = cfg!(target_arch = "x86_64") && crate::simd_level() == Level::Avx512;
        if wide && n <= 8 {
            #[cfg(target_arch = "x86_64")]
            // SAFETY: the level says the processor has AVX-512 F and BW.
            unsafe {
                ids_among_avx512(ids, &few[..n], &mut at)
            };
        } else if wide {
            let mut marks = [0u16; 32];
            for s in &seeds[lo..hi] {
                marks[(s.id as usize % 512) / 16] |= 1 << (s.id % 16);
            }
            #[cfg(target_arch = "x86_64")]
            // SAFETY: the level says the processor has AVX-512 F and BW.
            unsafe {
                ids_marked_avx512(ids, &marks, |k| {
                    let id = ids[k] as usize;
                    if want_bits[id >> 6] & (1 << (id & 63)) != 0 {
                        at(k);
                    }
                })
            };
        } else {
            for (k, &id) in ids.iter().enumerate() {
                let id = id as usize;
                if want_bits[id >> 6] & (1 << (id & 63)) != 0 {
                    at(k);
                }
            }
        }
        for s in &seeds[lo..hi] {
            want_bits[s.id as usize >> 6] = 0;
        }
        hits
    }

    /// Two known splice sites cost nothing each, whether or not any known intron joins them.
    /// So where two known introns end a few bases apart, one read error next to the junction
    /// is enough to pair the left end of one with the right end of the other, an intron no
    /// transcript has. Such a junction (both ends known, the pair not) is moved onto a known
    /// intron within `PAIR_REACH` bases at both ends unless the read's bases around it fit
    /// the reported one better by more than `PAIR_EDITS` edits.
    fn known_pairs(&self, read: &[u8], h: &mut SplicedHit) {
        let ix = &*self.index;
        let Some(j) = &ix.junctions else { return };
        if self.off(ablation::KNOWN_PAIRS) {
            return;
        }
        // Read bases looked at on each side of the junction.
        const W: u32 = 40;
        // Genome bases allowed beyond the read's on each side (for deletions in the read).
        const SLACK: usize = 15;
        let known = |p: u32, right: bool| {
            [false, true].into_iter().any(|m| {
                if right {
                    j.right_site(p, m)
                } else {
                    j.left_site(p, m)
                }
            })
        };
        // out[i]: fewest edits of the first `i` bases of `r` against genome bases that end
        // (in the order given by `g`, last to first) at the junction. `g(k)` is the k-th base
        // away from the junction; `r` is given nearest the far end first.
        let ends =
            |r: &[u8], far_first: bool, g: &dyn Fn(u32) -> u8, col: &mut Vec<u32>, out: &mut Vec<u32>| {
                let (m, n) = (r.len(), r.len() + SLACK);
                col.clear();
                col.resize(m + 1, 0); // col[i] after genome base x: read bases i used
                for (i, c) in col.iter_mut().enumerate() {
                    *c = i as u32;
                }
                // (free start in the genome: column 0 of every genome row costs nothing)
                for x in (0..n as u32).rev() {
                    let gb = g(x);
                    let mut diag = col[0];
                    col[0] = 0;
                    for i in 1..=m {
                        let rb = if far_first { r[i - 1] } else { r[m - i] };
                        let v = (diag + (rb != gb) as u32).min(col[i] + 1).min(col[i - 1] + 1);
                        diag = col[i];
                        col[i] = v;
                    }
                }
                out.clear();
                out.extend_from_slice(col);
            };
        let (mut col, mut left, mut right) = (Vec::new(), Vec::new(), Vec::new());
        for k in 0..h.blocks.len().saturating_sub(1) {
            let (b0, b1) = (h.blocks[k], h.blocks[k + 1]);
            let (d, a) = (b0.te, b1.ts);
            if a < d + self.opt.sure_intron || j.intron(d, a) || !known(d, false) || !known(a, true) {
                continue;
            }
            let near = j
                .from_left(d.saturating_sub(PAIR_REACH), d + PAIR_REACH + 1)
                .iter()
                .filter(|&&(x, y)| y.abs_diff(a) <= PAIR_REACH && x > b0.ts + 3 && y + 3 < b1.te);
            let qj = (b0.qe + b1.qs) / 2;
            let (lo, hi) = (qj.saturating_sub(W).max(b0.qs), (qj + W).min(b1.qe));
            let reach = (2 * W) as u64 + SLACK as u64;
            if hi <= lo + 2
                || (d as u64) < reach + PAIR_REACH as u64
                || a as u64 + reach + PAIR_REACH as u64 > ix.total_len() as u64
            {
                continue;
            }
            let (s_lo, s_hi) = (qj.saturating_sub(14).max(lo + 1), (qj + 14).min(hi - 1));
            if s_lo > s_hi {
                continue;
            }
            let r = &read[lo as usize..hi as usize];
            // The cheapest split of the read bases between an intron's two sides, and where.
            let mut cost = |x: u32, y: u32| -> (u32, u32) {
                // left[i]: read[lo..lo + i] against the genome ending at x
                ends(r, true, &|k| ix.base(x - 1 - k), &mut col, &mut left);
                // right[i]: the last i bases of read[lo..hi] against the genome starting at y
                ends(r, false, &|k| ix.base(y + k), &mut col, &mut right);
                (s_lo..=s_hi)
                    .map(|s| (left[(s - lo) as usize] + right[(hi - s) as usize], s))
                    .min()
                    .unwrap_or((u32::MAX, qj))
            };
            let mut best: Option<(u32, u32, u32, u32)> = None;
            for &(x, y) in near {
                let (c, s) = cost(x, y);
                if best.is_none_or(|b| (c, x, y) < (b.0, b.2, b.3)) {
                    best = Some((c, s, x, y));
                }
            }
            let Some((c1, s1, x, y)) = best else { continue };
            if c1 <= cost(d, a).0 + PAIR_EDITS {
                h.blocks[k].te = x;
                h.blocks[k].qe = s1;
                h.blocks[k + 1].ts = y;
                h.blocks[k + 1].qs = s1;
                if let Some(o) = h.origins.get_mut(k) {
                    *o = b'p';
                }
            }
        }
    }

    /// The corresponding read/genome points a junction after anchor `a` and before anchor `b`
    /// is placed between: the end of `a`'s first homopolymer run and the start of `b`'s last
    /// one. The anchors themselves lie between the two points on purpose: after homopolymer
    /// compression an anchor can run a few bases past the true exon edge (the intron's first
    /// bases often look like the next exon's), so the edge is searched for inside them too.
    fn fixed(&self, a: Anchor, b: Anchor) -> (u32, u32, u32, u32) {
        let ix = &*self.index;
        let mut t0 = a.t + 1;
        let c = ix.base(a.t);
        while t0 < a.t + a.tl as u32 && ix.base(t0) == c {
            t0 += 1;
        }
        let mut t1 = b.t + b.tl as u32 - 1;
        let c = ix.base(t1);
        while t1 > b.t && ix.base(t1 - 1) == c {
            t1 -= 1;
        }
        (a.q + a.q_in as u32, t0, b.q + b.q_out as u32, t1)
    }

    /// The best split of read `[q0, q1)` into a part that continues the genome from `t0` and a
    /// part that ends at `t1`, for a transcript on the forward strand (`[0]`) and on the reverse
    /// strand (`[1]`): the gap solver without candidate exons. The prefix tables are shared by
    /// the two strands and stay in `sc.gap` for whoever solves this gap next.
    fn place(&self, read: &[u8], q0: u32, t0: u32, q1: u32, t1: u32, sc: &mut Scratch) -> [Placed; 2] {
        let none = Placed {
            q: q0,
            donor: t0,
            acceptor: t1,
            cost: INF,
            origin: b'd',
        };
        if q1 <= q0 || t1 <= t0 || (q1 - q0) > 600 {
            // anchors that overlap on the read, or too many read bases to explain from two
            // sides (an unanchored exon; rescue comes later)
            return [none; 2];
        }
        let m = (q1 - q0) as usize;
        let half = self.opt.min_intron / 2;
        // Most junctions of a clean read need no table: the read bases match the genome exactly
        // from the left up to some point and from the right back to some point, and where the
        // two stretches overlap there is a split at canonical sites. That split costs nothing,
        // so no alignment can beat it.
        {
            let ix = &*self.index;
            let (r, span) = (&read[q0 as usize..q1 as usize], (t1 - t0) as usize);
            let mut l = 0;
            while l < m && l < span && r[l] == ix.base(t0 + l as u32) {
                l += 1;
            }
            let mut rr = 0;
            while rr < m && rr < span && r[m - 1 - rr] == ix.base(t1 - 1 - rr as u32) {
                rr += 1;
            }
            if l + rr >= m && m + (half as usize) <= span {
                let mut fast = [none; 2];
                let mut free = false;
                for (s, o) in fast.iter_mut().enumerate() {
                    let mut best = (u16::MAX, 0usize);
                    for i in (m - rr)..=l {
                        let c = donor_pen(ix, t0 + i as u32, s == 1)
                            + acceptor_pen(ix, t1 - (m - i) as u32, s == 1);
                        if c < best.0 {
                            best = (c, i);
                        }
                    }
                    free |= best.0 == 0;
                    *o = Placed {
                        q: q0 + best.1 as u32,
                        donor: t0 + best.1 as u32,
                        acceptor: t1 - (m - best.1) as u32,
                        cost: best.0,
                        origin: b'd',
                    };
                }
                if free {
                    sc.gap.reset(); // the tables in there are not this junction's
                    sc.stats.fast_placed += 1;
                    return fast;
                }
            }
        }
        let rv = ReadView { q: q0, rev: false };
        let gv = View {
            origin: t0,
            rev: false,
        };
        let mut out = [none; 2];
        for (s, o) in out.iter_mut().enumerate() {
            let solved = gap::solve(
                &self.index,
                read,
                rv,
                m,
                gv,
                Some(t1),
                &[],
                s == 1,
                half,
                &mut sc.gap,
            );
            if let (true, Some(h)) = (solved.cost < INF as u32, solved.hops.first()) {
                *o = Placed {
                    q: h.q,
                    donor: h.leave,
                    acceptor: h.enter,
                    cost: solved.cost as u16,
                    origin: b'd',
                };
            }
        }
        out
    }

    /// Of the 24 read bases next to read position `q` (before it when `left`), how many match
    /// the genome next to `t` on the best of the five nearest diagonals. Chance gives about 6-10.
    fn diagonal_matches(&self, read: &[u8], q: u32, t: u32, left: bool) -> u32 {
        const LOW: u64 = 0x5555_5555_5555_5555;
        let ix = &*self.index;
        let avail = if left { q as usize } else { read.len() - q as usize };
        if avail < 24 {
            return 0;
        }
        let rw = (0..24).fold(0u64, |w, i| {
            let b = if left {
                read[q as usize - 1 - i]
            } else {
                read[q as usize + i]
            };
            w | (b as u64 & 3) << (2 * i)
        });
        let gv = View { origin: t, rev: left };
        let room = gv.room(ix);
        let mut best = 0u32;
        for shift in 0..5u32 {
            // read offset 0 against genome offsets 0..=2, and read offsets 1..=2 against 0
            let (gs, rs) = if shift < 3 { (shift, 0) } else { (0, shift - 2) };
            if gs + 32 >= room {
                continue;
            }
            if let Some(g) = gv.word(ix, gs) {
                let n = 24 - rs;
                let x = (g ^ (rw >> (2 * rs))) & ((1u64 << (2 * n)) - 1);
                best = best.max(n - ((x | (x >> 1)) & LOW).count_ones());
            }
        }
        best
    }

    /// Extend from read position `q` / genome position `t` towards the read's start (`left`) or
    /// end. Returns the read and genome bases added and the edits among them.
    fn extend(&self, read: &[u8], q: u32, t: u32, left: bool, sc: &mut Scratch) -> (u32, u32, u32) {
        let ix = &*self.index;
        let m = if left { q as usize } else { read.len() - q as usize };
        if m == 0 {
            return (0, 0, 0);
        }
        // A quick look before any table: if the next 24 read bases match the genome on none of
        // the five nearest diagonals better than chance allows, there is nothing to extend
        // into (junk past a stray anchor, or the bases after an exon's edge).
        if m >= 24 && self.diagonal_matches(read, q, t, left) < 12 {
            return (0, 0, 0);
        }
        let band = (8 + m / 20).min(32);
        let w = 2 * band + 1;
        // (no further than the end of the sequence: the next one lies right after it)
        let n = (m + band).min(ix.seq_room(t, left) as usize);
        if left {
            ix.bases(t - n as u32, t, &mut sc.g1);
        } else {
            ix.bases(t, t + n as u32, &mut sc.g1);
        }
        let g = &sc.g1;
        if left {
            band_prefix(
                |i| read[q as usize - 1 - i],
                m,
                |j| g[n - 1 - j],
                n,
                band,
                &mut sc.e1,
                &mut sc.etmp,
                60,
            );
        } else {
            band_prefix(
                |i| read[q as usize + i],
                m,
                |j| g[j],
                n,
                band,
                &mut sc.e1,
                &mut sc.etmp,
                60,
            );
        }
        // The furthest point whose score (one per read base, minus three per edit) is best.
        let mut best = (0i32, 0usize, 0usize, 0u16);
        for i in 1..=m {
            // the row's cells within the genome stretch; on a tie, the genome length closest
            // to the read length
            let k_lo = band.saturating_sub(i);
            let mut row = (INF, 0usize);
            if i <= n + band {
                let k_hi = (n + band - i).min(w - 1);
                let best =
                    crate::gap::row_end(&sc.e1[i * w + k_lo..=i * w + k_hi], k_lo as i32 - band as i32);
                if best != u32::MAX {
                    row = ((best >> 16) as u16, i + k_lo + (best & 0xff) as usize - band);
                }
            }
            let s = 2 * i as i32 - row.0 as i32;
            if s > best.0 {
                best = (s, i, row.1, row.0);
            }
            if s + 60 < best.0 {
                break;
            }
        }
        (best.1 as u32, best.2 as u32, best.3 as u32)
    }
}

/// Mapping quality of a read's best hit (`hits` are the read's, best first). See [`quality`].
pub fn mapq(hits: &[SplicedHit], read_len: u32) -> u8 {
    quality(hits, read_len).0
}

/// Mapping quality of a read's best hit, as reported and as estimated.
///
/// The estimate is -10 log10 of the chance that the hit is misplaced, from a logistic model
/// fitted on simulated reads of three species: one fit for a hit that stands alone (what it
/// rests on: anchors, bases covered, how much of the read) and one for a hit with a rival
/// (also the lead in score, alone and as a share of the score, the score per covered base,
/// and how many rivals there are). A rival that scores the same makes it 0.
///
/// The reported value is the estimate from 26 up. Below, it is compressed (16 -> 5, 19 -> 10,
/// 23 -> 20), so that a threshold of 5, 10 or 20 keeps about what it keeps with other
/// mappers: a reported value is never above the estimate. A hit on four anchors or fewer
/// that covers under a quarter of the read and under 200 bases is what a read from elsewhere
/// produces, and is reported as 3 at most.
pub fn quality(hits: &[SplicedHit], read_len: u32) -> (u8, u8) {
    let Some(a) = hits.first() else { return (60, 60) };
    let covered: u32 = a.blocks.iter().map(|b| b.qe - b.qs).sum();
    let l2 = |x: f32| x.max(1.0).log2();
    let (cm, cv, len) = (a.anchors as f32, covered.max(1) as f32, read_len.max(1) as f32);
    let per = a.score as f32 / cv;
    let frac = cv / len;
    let uncov = l2((len - cv).max(0.0) + 1.0);
    let many = if a.anchors >= 25 { 1.0 } else { 0.0 };
    let thin = if a.anchors <= 2 && 4 * covered < read_len {
        1.0
    } else {
        0.0
    };
    let unseen = if a.unseen > 0 { 1.0 } else { 0.0 };
    let z = match hits.get(1) {
        None => {
            -0.0686 - 0.8945 * l2(cm) - 0.0646 * many + 0.0135 * thin + 0.0307 * unseen
                - 0.0732 * per
                - 0.0955 * frac
                + 0.1885 * uncov
                - 0.7233 * l2(cv)
        }
        Some(b) => {
            let lead = a.score - b.score.max(0);
            if lead <= 0 {
                return (0, 0);
            }
            let lead = lead as f32;
            -0.0919 - 1.0917 * l2(cm) + 0.2028 * many + 0.5917 * thin + 0.8858 * unseen
                - 1.0862 * per
                - 1.8019 * frac
                + 0.0102 * uncov
                + 0.9126 * l2(cv)
                - 0.7571 * l2(lead)
                - 0.2173 * lead.min(10.0)
                + 0.2421 * l2(hits.len().min(21) as f32)
                + 1.6932 * lead / (a.score.max(1) as f32)
        }
    };
    // -10 log10 of the logistic of z
    let honest = (10.0 * (1.0 + (-z).exp()).log10()).clamp(0.0, 60.0);
    const KNOTS: [(f32, f32); 6] = [
        (0.0, 0.0),
        (16.0, 5.0),
        (19.0, 10.0),
        (23.0, 20.0),
        (26.0, 26.0),
        (60.0, 60.0),
    ];
    let mut q = honest;
    for w in KNOTS.windows(2) {
        if honest >= w[0].0 && honest <= w[1].0 {
            q = w[0].1 + (honest - w[0].0) * (w[1].1 - w[0].1) / (w[1].0 - w[0].0);
            break;
        }
    }
    let cap = knobs(false).short_cap;
    if cap > 0 && a.anchors <= 4 && 4 * covered < read_len && covered < 200 {
        q = q.min(cap as f32);
    }
    (q.round().clamp(1.0, 60.0) as u8, honest.round() as u8)
}

/// PAF line of a hit (with a block-level `cg` tag: `M` per block, `I`/`D` for a length
/// difference inside it, `N` for introns). With `base`, the base-level CIGAR and edit count
/// from [`crate::base::Aligner::cigar`], `cg` holds that alignment and an `NM` tag is added.
pub fn paf_line(
    ix: &GenomeIndex,
    name: &str,
    qlen: u32,
    h: &SplicedHit,
    mapq: u8,
    base: Option<(&[u32], u32)>,
    out: &mut Vec<u8>,
) {
    use std::fmt::Write as _;
    use std::io::Write as _;
    let (first, last) = (h.blocks[0], h.blocks[h.blocks.len() - 1]);
    let (rid, ts) = ix.locate(first.ts);
    let off = ix.offsets()[rid];
    let tlen = ix.offsets()[rid + 1] - off;
    let (qs, qe) = if h.reverse {
        (qlen - last.qe, qlen - first.qs)
    } else {
        (first.qs, last.qe)
    };
    let mut matches = 0u32;
    let mut cg = String::new();
    for (i, b) in h.blocks.iter().enumerate() {
        if i > 0 {
            let _ = write!(cg, "{}N", b.ts - h.blocks[i - 1].te);
        }
        let (lq, lt) = (b.qe - b.qs, b.te - b.ts);
        let mm = lq.min(lt);
        matches += mm;
        if mm > 0 {
            let _ = write!(cg, "{mm}M");
        }
        if lq > lt {
            let _ = write!(cg, "{}I", lq - lt);
        } else if lt > lq {
            let _ = write!(cg, "{}D", lt - lq);
        }
    }
    let mut nm = String::new();
    if let Some((ops, edits)) = base {
        cg.clear();
        let mut aligned = 0;
        for &op in ops.iter().filter(|&&op| op & 15 != 4) {
            let _ = write!(cg, "{}{}", op >> 4, b"MIDNS"[(op & 15) as usize] as char);
            aligned += if op & 15 == 0 { op >> 4 } else { 0 };
        }
        matches = aligned.saturating_sub(edits);
        let _ = write!(nm, "\tNM:i:{edits}");
    }
    if h.primary {
        let _ = write!(nm, "\tcq:i:{}", h.calibrated);
    }
    if knobs(false).tags {
        let covered: u32 = h.blocks.iter().map(|b| b.qe - b.qs).sum();
        let _ = write!(nm, "\tus:i:{}\tcv:i:{covered}", h.unseen);
    }
    let _ = writeln!(
        out,
        "{name}\t{qlen}\t{qs}\t{qe}\t{}\t{}\t{tlen}\t{ts}\t{}\t{matches}\t{}\t{mapq}\ttp:A:{}\tAS:i:{}\tcm:i:{}\tts:A:{}\tjo:Z:{}{nm}\tcg:Z:{cg}",
        if h.reverse { '-' } else { '+' },
        ix.names()[rid],
        last.te - off,
        last.te - first.ts,
        if h.primary { 'P' } else { 'S' },
        h.score,
        h.anchors,
        h.tx_strand as char,
        if h.origins.is_empty() {
            "-"
        } else {
            std::str::from_utf8(&h.origins).unwrap_or("-")
        },
    );
}

/// SAM header for the index's sequences. `program` is the version and command line of the
/// program writing the file, for the `@PG` line.
pub fn sam_header(ix: &GenomeIndex, program: Option<(&str, &str)>, out: &mut Vec<u8>) {
    sam_header_with_description(ix, program, None, out);
}

/// As [`sam_header`], with an optional `DS:` description field on the `@PG` line (e.g.
/// `base-level=blocks` so downstream tools can observe the alignment detail directly from
/// the header without parsing `CL:`).
pub fn sam_header_with_description(
    ix: &GenomeIndex,
    program: Option<(&str, &str)>,
    description: Option<&str>,
    out: &mut Vec<u8>,
) {
    use std::io::Write as _;
    out.extend_from_slice(b"@HD\tVN:1.6\tSO:unsorted\tGO:query\n");
    for (i, n) in ix.names().iter().enumerate() {
        let _ = writeln!(out, "@SQ\tSN:{n}\tLN:{}", ix.seq_len(i));
    }
    let clean = |s: &str| s.replace(['\t', '\n', '\r'], " ");
    out.extend_from_slice(b"@PG\tID:spearfish\tPN:spearfish");
    if let Some((version, command_line)) = program {
        // (a tab or a line break would end the field)
        let _ = write!(out, "\tVN:{}", clean(version));
        if !command_line.is_empty() {
            let _ = write!(out, "\tCL:{}", clean(command_line));
        }
    }
    if let Some(desc) = description.filter(|d| !d.is_empty()) {
        let _ = write!(out, "\tDS:{}", clean(desc));
    }
    out.push(b'\n');
}

/// SAM record of a hit, with a block-level CIGAR (`M` per block, `I`/`D` for a length
/// difference inside it, `N` for introns, `S` for unaligned read ends). `read` is the read as
/// sequenced and `qual` its base qualities (Phred+33), if it has them; secondary records
/// carry neither.
#[allow(clippy::too_many_arguments)]
pub fn sam_line(
    ix: &GenomeIndex,
    name: &str,
    read: &[u8],
    qual: Option<&[u8]>,
    h: &SplicedHit,
    mapq: u8,
    base: Option<(&[u32], u32)>,
    out: &mut Vec<u8>,
) {
    use std::io::Write as _;
    let qlen = read.len() as u32;
    let (first, last) = (h.blocks[0], h.blocks[h.blocks.len() - 1]);
    let (rid, ts) = ix.locate(first.ts);
    let flag = if h.reverse { 16 } else { 0 } | if h.primary { 0 } else { 256 };
    let _ = write!(out, "{name}\t{flag}\t{}\t{}\t{mapq}\t", ix.names()[rid], ts + 1);
    if let Some((ops, _)) = base {
        for &op in ops {
            let _ = write!(out, "{}{}", op >> 4, b"MIDNS"[(op & 15) as usize] as char);
        }
    } else {
        if first.qs > 0 {
            let _ = write!(out, "{}S", first.qs);
        }
        for (i, b) in h.blocks.iter().enumerate() {
            if i > 0 {
                let _ = write!(out, "{}N", b.ts - h.blocks[i - 1].te);
            }
            let (lq, lt) = (b.qe - b.qs, b.te - b.ts);
            let mm = lq.min(lt);
            if mm > 0 {
                let _ = write!(out, "{mm}M");
            }
            if lq > lt {
                let _ = write!(out, "{}I", lq - lt);
            } else if lt > lq {
                let _ = write!(out, "{}D", lt - lq);
            }
        }
        if last.qe < qlen {
            let _ = write!(out, "{}S", qlen - last.qe);
        }
    }
    out.extend_from_slice(b"\t*\t0\t0\t");
    if !h.primary {
        out.push(b'*');
    } else if h.reverse {
        out.extend(read.iter().rev().map(|&b| match b.to_ascii_uppercase() {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' | b'U' => b'A',
            _ => b'N',
        }));
    } else {
        out.extend(read.iter().map(|&b| b.to_ascii_uppercase()));
    }
    out.push(b'\t');
    match qual.filter(|q| h.primary && q.len() == read.len()) {
        Some(q) if h.reverse => out.extend(q.iter().rev()),
        Some(q) => out.extend_from_slice(q),
        None => out.push(b'*'),
    }
    let _ = write!(out, "\tAS:i:{}\tcm:i:{}", h.score, h.anchors);
    if h.primary {
        let _ = write!(out, "\tcq:i:{}", h.calibrated);
    }
    if let Some((_, edits)) = base {
        let _ = write!(out, "\tNM:i:{edits}");
    }
    if h.tx_strand != b'.' {
        let ts = if (h.tx_strand == b'-') == h.reverse {
            '+'
        } else {
            '-'
        };
        let _ = write!(out, "\tXS:A:{}\tts:A:{ts}", h.tx_strand as char);
    }
    out.push(b'\n');
}

/// SAM record of a read that did not map (flag 4), with its sequence and qualities.
pub fn sam_unmapped(name: &str, read: &[u8], qual: Option<&[u8]>, out: &mut Vec<u8>) {
    out.extend_from_slice(name.as_bytes());
    out.extend_from_slice(b"\t4\t*\t0\t0\t*\t*\t0\t0\t");
    if read.is_empty() {
        out.push(b'*');
    }
    out.extend(read.iter().map(|&b| b.to_ascii_uppercase()));
    out.push(b'\t');
    match qual.filter(|q| q.len() == read.len() && !q.is_empty()) {
        Some(q) => out.extend_from_slice(q),
        None => out.push(b'*'),
    }
    out.push(b'\n');
}

#[cfg(test)]
mod tests {
    use super::{Block, cut_at_ends};

    /// A block that runs from one sequence into the next is cut where the first one ends;
    /// blocks within a sequence are left alone.
    #[test]
    fn blocks_are_cut_at_sequence_ends() {
        let b = |qs, qe, ts, te| Block { qs, qe, ts, te };
        let offsets = [0, 1000, 1100, 3000];
        let mut v = vec![b(0, 300, 500, 800), b(300, 700, 2000, 2400)];
        assert!(!cut_at_ends(&mut v, &offsets));
        assert_eq!(v, [b(0, 300, 500, 800), b(300, 700, 2000, 2400)]);
        // over one join, a block with a deletion (more genome than read): each piece keeps the
        // diagonal of the block's end it holds
        let mut v = vec![b(0, 200, 300, 500), b(200, 400, 850, 1060)];
        assert!(cut_at_ends(&mut v, &offsets));
        assert_eq!(
            v,
            [
                b(0, 200, 300, 500),
                b(200, 350, 850, 1000),
                b(340, 400, 1000, 1060)
            ]
        );
        // over a whole short sequence: the piece in between keeps what lies on both diagonals
        let mut v = vec![b(10, 610, 900, 1500)];
        assert!(cut_at_ends(&mut v, &offsets));
        assert_eq!(
            v,
            [
                b(10, 110, 900, 1000),
                b(110, 210, 1000, 1100),
                b(210, 610, 1100, 1500)
            ]
        );
        // ... and is dropped when that leaves it no read bases (an insertion in the block)
        let mut v = vec![b(0, 400, 950, 1150)];
        assert!(cut_at_ends(&mut v, &offsets));
        assert_eq!(v, [b(0, 50, 950, 1000), b(350, 400, 1100, 1150)]);
    }

    /// With the default costs a site is priced at its kind's code: the tables of kinds are
    /// then the tables of costs, as before the costs were settings.
    #[test]
    fn default_prices_are_the_kinds_codes() {
        for k in [0, super::FLANK, super::SEMI, super::ATAC, super::NONCANON] {
            assert_eq!(super::Prices::DEFAULT.of(k), k);
        }
        for t in [&super::DONOR, &super::ACCEPTOR] {
            assert!(t.iter().flatten().all(|&k| super::Prices::DEFAULT.of(k) == k));
        }
        let p = super::Prices::new(1, 2, 3, 4);
        assert_eq!((p.of(0), p.of(super::FLANK), p.of(super::NONCANON)), (0, 1, 4));
    }

    use super::*;

    /// The prefix table as first written, a cell at a time: what the row kernels must reproduce.
    #[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
    fn reference(
        a: impl Fn(usize) -> u8,
        m: usize,
        b: impl Fn(usize) -> u8,
        n: usize,
        band: usize,
        e: &mut Vec<u16>,
        tmp: &mut Vec<u16>,
        drop: i32,
    ) -> usize {
        let w = 2 * band + 1;
        e.clear();
        e.resize((m + 1) * w, INF);
        // gap states of the row above (a gap that consumes `a`), per k
        tmp.clear();
        tmp.resize(w, INF);
        // the bases of `b` once each, not once per cell, and only as far as the rows get
        let mut bb: Vec<u8> = Vec::with_capacity(n.min(m + band));
        let (open_ins, open_del) = (GAP_OPEN + INS_EXT, GAP_OPEN + GAP_EXT);
        let mut best = 0i32;
        for i in 0..=m {
            // the row's cells: j = i + k - band within 0..=n
            let k_lo = band.saturating_sub(i);
            if i > n + band {
                // past the end of `b`: nothing reachable in this or any later row
                if drop > 0 {
                    return i;
                }
                tmp.fill(INF);
                continue;
            }
            let k_hi = (n + band - i).min(w - 1);
            while bb.len() < (i + band).min(n) {
                bb.push(b(bb.len()));
            }
            let ai = if i > 0 { a(i - 1) } else { 0 };
            let (above, here) = e.split_at_mut(i * w);
            let above = if i > 0 { &above[(i - 1) * w..] } else { &above[..0] };
            let here = &mut here[..w];
            let mut left = INF; // a gap that consumes `b`, ending at the cell to the left
            let mut row = INF;
            for k in k_lo..=k_hi {
                let j = i + k - band;
                // cell above is (i-1, j): k + 1 in the previous row
                let up = if i > 0 && k + 1 < w {
                    (tmp[k + 1] + INS_EXT).min(above[k + 1] + open_ins)
                } else {
                    INF
                };
                left = if j > 0 && k > k_lo {
                    (left + GAP_EXT).min(here[k - 1] + open_del)
                } else {
                    INF
                };
                let v = if i == 0 && j == 0 {
                    0
                } else {
                    let diag = if i > 0 && j > 0 {
                        above[k] + if ai != bb[j - 1] { MISMATCH } else { 0 }
                    } else {
                        INF
                    };
                    diag.min(up).min(left)
                };
                here[k] = v.min(INF);
                tmp[k] = up.min(INF);
                left = left.min(INF);
                row = row.min(v);
            }
            tmp[..k_lo].fill(INF);
            tmp[k_hi + 1..].fill(INF);
            if drop > 0 {
                let s = 2 * i as i32 - row as i32;
                best = best.max(s);
                if s + drop < best {
                    return i;
                }
            }
        }
        m
    }

    fn rng(state: &mut u64) -> u64 {
        *state ^= *state << 13;
        *state ^= *state >> 7;
        *state ^= *state << 17;
        *state
    }

    #[test]
    fn prefix_table_matches_reference() {
        let mut st = 0x9E37_79B9_7F4A_7C15u64;
        for round in 0..400 {
            let m = (rng(&mut st) % 90) as usize;
            let band = 1 + (rng(&mut st) % 30) as usize;
            // related sequences, so that paths with gaps and mismatches are both taken
            let a: Vec<u8> = (0..m).map(|_| (rng(&mut st) % 4) as u8).collect();
            let mut b: Vec<u8> = Vec::new();
            for &x in &a {
                match rng(&mut st) % 12 {
                    0 => {}
                    1 => b.extend([x, (rng(&mut st) % 4) as u8]),
                    2 => b.push((rng(&mut st) % 4) as u8),
                    _ => b.push(x),
                }
            }
            b.truncate((rng(&mut st) % 130) as usize);
            let n = b.len();
            let drop = if round % 3 == 0 { 20 } else { 0 };
            let (mut e1, mut t1, mut e2, mut t2) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
            let r1 = band_prefix_plain(|i| a[i], m, |j| b[j], n, band, &mut e1, &mut t1, drop);
            let r2 = reference(|i| a[i], m, |j| b[j], n, band, &mut e2, &mut t2, drop);
            assert_eq!(r1, r2, "rows, round {round}");
            let w = 2 * band + 1;
            let rows = if drop > 0 { (r1 + 1).min(m + 1) } else { m + 1 };
            assert_eq!(
                e1[..rows * w],
                e2[..rows * w],
                "cells, round {round} m {m} n {n} band {band}"
            );
        }
    }

    /// Every row kernel this processor can run against the two-pass rows: the whole table,
    /// the rows computed, and the last cell on its own.
    #[test]
    fn row_kernel_matches_plain() {
        use lcp_core::simd;
        // the levels with a kernel of their own (on aarch64 the NEON one), as the mapper
        // reaches them
        let levels: Vec<Level> = simd::supported()
            .into_iter()
            .filter(|&l| l != Level::Scalar)
            .collect();
        #[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
        assert!(
            cfg!(target_arch = "x86_64") || levels == [Level::Neon],
            "no NEON kernel under test: {levels:?}"
        );
        let mut st = 0x2545_F491_4F6C_DD1Du64;
        for round in 0..3000 {
            let m = (rng(&mut st) % if round % 10 == 0 { 700 } else { 120 }) as usize;
            let a: Vec<u8> = (0..m).map(|_| (rng(&mut st) % 4) as u8).collect();
            // related sequences, with more or fewer differences
            let rate = [6, 12, 40][round % 3];
            let mut b: Vec<u8> = Vec::new();
            for &x in &a {
                match rng(&mut st) % rate {
                    0 => {}
                    1 => b.extend([x, (rng(&mut st) % 4) as u8]),
                    2 => b.push((rng(&mut st) % 4) as u8),
                    _ => b.push(x),
                }
            }
            if round % 7 == 0 {
                b.truncate((rng(&mut st) % (2 * m as u64 + 1)) as usize);
            }
            let n = b.len();
            let band = 1 + (rng(&mut st) % 70) as usize;
            let drop = if round % 3 == 0 { 20 } else { 0 };
            let w = 2 * band + 1;
            let (mut e2, mut t2) = (Vec::new(), Vec::new());
            let r2 = band_prefix_plain(|i| a[i], m, |j| b[j], n, band, &mut e2, &mut t2, drop);
            let rows = if drop > 0 { (r2 + 1).min(m + 1) } else { m + 1 };
            let whole = drop == 0 && m <= n + band && n <= m + band;
            let check = |what: &str, r1: usize, e1: &[u16], cost: Option<u16>| {
                let at = format!("{what}, round {round} m {m} n {n} band {band}");
                assert_eq!(r1, r2, "rows, {at}");
                assert_eq!(e1[..rows * w], e2[..rows * w], "cells, {at}");
                if whole {
                    assert_eq!(cost, Some(e2[m * w + (n + band - m)]), "last cell, {at}");
                }
            };
            for &level in &levels {
                let (mut e1, mut t1) = (Vec::new(), Vec::new());
                let (r1, cost) = crate::at_level(level, || {
                    let r1 = band_prefix(|i| a[i], m, |j| b[j], n, band, &mut e1, &mut t1, drop);
                    let (mut e3, mut t3) = (Vec::new(), Vec::new());
                    let cost = whole.then(|| band_cost(|i| a[i], m, |j| b[j], n, band, &mut e3, &mut t3));
                    (r1, cost)
                });
                check(level.name(), r1, &e1, cost);
            }
            // the same kernel eight cells at a time (the NEON kernel's group), where SSE4.1
            // can stand in for NEON
            #[cfg(target_arch = "x86_64")]
            if std::is_x86_feature_detected!("sse4.1") && std::is_x86_feature_detected!("ssse3") {
                let (mut e1, mut t1) = (Vec::new(), Vec::new());
                // SAFETY: the features were just detected.
                let (r1, _) = unsafe {
                    rows::band_rows_sse::<true>(|i| a[i], m, |j| b[j], n, band, &mut e1, &mut t1, drop)
                };
                let (mut e3, mut t3) = (Vec::new(), Vec::new());
                // SAFETY: as above.
                let cost = whole.then(|| unsafe {
                    rows::band_rows_sse::<false>(|i| a[i], m, |j| b[j], n, band, &mut e3, &mut t3, 0).1
                });
                check("sse", r1, &e1, cost);
            }
        }
    }

    /// The gap pass of a row, 32 cells at a time, against the cell-by-cell one.
    #[cfg(target_arch = "x86_64")]
    #[test]
    fn ids_among_matches_plain() {
        #[cfg(target_arch = "x86_64")]
        {
            if !std::is_x86_feature_detected!("avx512bw") {
                return;
            }
            let mut state = 7u64;
            for len in [0usize, 1, 31, 32, 33, 64, 1000] {
                let ids: Vec<u16> = (0..len).map(|_| (rng(&mut state) % 40) as u16).collect();
                for n in 1..=8usize {
                    let want: Vec<u16> = (0..n).map(|_| (rng(&mut state) % 40) as u16).collect();
                    let plain: Vec<usize> = (0..len).filter(|&k| want.contains(&ids[k])).collect();
                    let mut got = Vec::new();
                    // SAFETY: the feature was just detected.
                    unsafe { ids_among_avx512(&ids, &want, |k| got.push(k)) };
                    assert_eq!(got, plain, "len {len}, {n} values");
                }
            }
        }
    }

    /// The chaining scores at every level against the pass they come from.
    #[test]
    fn chain_scores_match_at_every_level() {
        let mut st = 0x9E37_79B9_7F4A_7C15u64;
        for round in 0..400 {
            let m = 1 + (rng(&mut st) % if round % 8 == 0 { 600 } else { 90 }) as usize;
            let min_intron = [40u32, 0, 1, 2, 7, 100_000][round % 6];
            // hits in genome order: stretches that follow a diagonal, introns between them,
            // hits out of read order, the same place twice, and now and then a huge step
            let (mut t, mut q) = (rng(&mut st) as u32 % 1000, rng(&mut st) as u32 % 50);
            let mut hits: Vec<Anchor> = Vec::new();
            for _ in 0..m {
                match rng(&mut st) % 16 {
                    0..=7 => {
                        let d = (rng(&mut st) % 30) as u32;
                        (t, q) = (t.saturating_add(d + (rng(&mut st) % 3) as u32), q + d);
                    }
                    8..=10 => t = t.saturating_add((rng(&mut st) % 5000) as u32),
                    11 => t = t.saturating_add(1 << (rng(&mut st) % 32)),
                    12..=13 => q = (rng(&mut st) % 4000) as u32,
                    14 => q += 3000 + (rng(&mut st) % 4000) as u32,
                    _ => {}
                }
                hits.push(Anchor {
                    t,
                    q,
                    ql: 8 + (rng(&mut st) % 30) as u16,
                    tl: 12,
                    q_in: 0,
                    q_out: 0,
                    w: 1.0,
                });
            }
            // (the pass as it was first written: with its two ways of passing over hits,
            // and without the bound)
            let (mut f0, mut back0, mut fmax): (Vec<f32>, Vec<u32>, Vec<f32>) = Default::default();
            for j in 0..m {
                let a = hits[j];
                let (mut fj, mut bj) = (a.ql as f32, u32::MAX);
                let first = j.saturating_sub(40);
                let mut i = j;
                while i > first {
                    i -= 1;
                    if i % 8 == 7 && fmax[i / 8] + a.ql as f32 <= fj {
                        i -= 7;
                        continue;
                    }
                    let p = hits[i];
                    if p.q >= a.q || p.t >= a.t || f0[i] + a.ql as f32 <= fj {
                        continue;
                    }
                    let v = f0[i] + step(min_intron, p, a);
                    assert!(v <= f0[i] + step_most(min_intron, p, a), "bound, round {round}");
                    if v > fj {
                        (fj, bj) = (v, i as u32);
                    }
                }
                f0.push(fj);
                back0.push(bj);
                if j % 8 == 0 {
                    fmax.push(fj);
                } else {
                    fmax[j / 8] = fmax[j / 8].max(fj);
                }
            }
            let top = (0..m).fold(0, |b, j| if f0[j] > f0[b] { j } else { b });
            for level in lcp_core::simd::supported() {
                let mut bufs = ChainBufs::default();
                let (best, at) = crate::at_level(level, || chain_scores(min_intron, &hits, &mut bufs));
                let what = format!("{level:?}, round {round}, {m} hits, min_intron {min_intron}");
                assert_eq!(bufs.f[bufs.f.len() - m..], f0[..], "scores, {what}");
                assert_eq!(bufs.back, back0, "predecessors, {what}");
                assert_eq!((best, at), (f0[top], top), "best, {what}");
            }
        }
    }

    /// The exons that match a stretch of read bases, at every level, against the comparison
    /// base by base.
    #[test]
    fn site_matches_match_base_by_base() {
        let mut st = 0xD1B5_4A32_D192_ED03u64;
        let g: Vec<u8> = (0..9000).map(|_| (rng(&mut st) % 4) as u8).collect();
        let word = |p: u32| (0..32).fold(0u64, |w, i| w | (g[p as usize + i] as u64) << (2 * i));
        let mut some = 0;
        for round in 0..300 {
            // a stretch of the genome with a few changes, now and then a base that is none
            let k = 6 + (rng(&mut st) % 203) as usize;
            let from = 200 + (rng(&mut st) % 8000) as usize;
            let mut mid: Vec<u8> = g[from..from + k].to_vec();
            for b in mid.iter_mut() {
                match rng(&mut st) % if round % 3 == 0 { 400 } else { 25 } {
                    0 => *b = (*b + 1) & 3,
                    1 if round % 4 == 0 => *b = 4,
                    _ => {}
                }
            }
            if round % 5 == 0 {
                let cut = (rng(&mut st) % 5) as usize;
                mid.drain(..cut.min(k - 6));
            }
            let k = mid.len();
            let slack = 2 + k / 10;
            let (len_lo, len_hi) = (k.saturating_sub(8 + slack).max(4), k + slack);
            let (lo, hi) = (from as u32 - 150, from as u32 + 300);
            let starts: Vec<u32> = (lo.saturating_sub(1)..hi)
                .filter(|_| !rng(&mut st).is_multiple_of(3))
                .collect();
            let mut ends = vec![0u64; ((hi - lo) as usize >> 6) + 1];
            for e in lo..=hi {
                if rng(&mut st).is_multiple_of(4) {
                    ends[(e - lo) as usize >> 6] |= 1 << ((e - lo) & 63);
                }
            }
            let mut want: Vec<(usize, u32, u32)> = Vec::new();
            for &p in &starts {
                if p < lo {
                    continue;
                }
                for len in len_lo..=len_hi {
                    let e = p + len as u32;
                    if e > hi || ends[(e - lo) as usize >> 6] >> ((e - lo) & 63) & 1 == 0 {
                        continue;
                    }
                    let allowed = len / 8;
                    let mut best = usize::MAX;
                    for o in 0..=k.saturating_sub(len) {
                        let n = len.min(k - o);
                        let d = (0..n).filter(|&i| mid[o + i] != g[p as usize + i]).count();
                        best = best.min(d);
                    }
                    if best <= allowed {
                        want.push((best * 64 / len, p, e));
                    }
                }
            }
            some += !want.is_empty() as usize;
            for level in lcp_core::simd::supported() {
                let mut got = Vec::new();
                crate::at_level(level, || {
                    site_matches(&word, &mid, &starts, &ends, lo, (len_lo, len_hi), &mut got)
                });
                assert_eq!(got, want, "{level:?}, round {round}, {k} bases");
            }
        }
        assert!(some > 100);
    }

    /// The chaining inside a gap, at every level against the pass that goes one hit at a time.
    #[test]
    fn fill_scores_match_at_every_level() {
        let mut st = 0xA076_1D64_78BD_642Fu64;
        for round in 0..400 {
            let m = 2 + (rng(&mut st) % if round % 8 == 0 { 700 } else { 100 }) as usize;
            let min_intron = [40u32, 0, 1, 500][round % 4];
            // hits in genome order: some follow a diagonal, some drift off it, some jump
            let (mut t, mut q) = (rng(&mut st) as u32 % 1000, rng(&mut st) as u32 % 50);
            let mut hits: Vec<Anchor> = Vec::new();
            for _ in 0..m {
                match rng(&mut st) % 16 {
                    0..=6 => {
                        let d = (rng(&mut st) % 40) as u32;
                        (t, q) = (t.saturating_add(d + (rng(&mut st) % 4) as u32), q + d);
                    }
                    7..=8 => (t, q) = (t.saturating_add(20), q + 20 + (rng(&mut st) % 30) as u32),
                    9..=10 => t = t.saturating_add((rng(&mut st) % 3000) as u32),
                    11 => t = t.saturating_add(1 << (rng(&mut st) % 32)),
                    12..=13 => q = (rng(&mut st) % 3000) as u32,
                    _ => {}
                }
                // (a hit ends inside the genome)
                t = t.min(u32::MAX - 100);
                hits.push(Anchor {
                    t,
                    q,
                    ql: 8 + (rng(&mut st) % 12) as u16,
                    tl: 8 + (rng(&mut st) % 12) as u16,
                    q_in: 0,
                    q_out: 0,
                    w: 1.0,
                });
            }
            let mut plain = FillBufs::default();
            let want = fill_scores_plain(min_intron, &hits, &mut plain);
            assert!(round % 8 != 0 || plain.back.iter().filter(|&&b| b != u32::MAX).count() > m / 4);
            for level in lcp_core::simd::supported() {
                let mut bufs = FillBufs::default();
                let got = crate::at_level(level, || fill_scores(min_intron, &hits, &mut bufs));
                let what = format!("{level:?}, round {round}, {m} hits, min_intron {min_intron}");
                assert_eq!(bufs.f[bufs.f.len() - m..], plain.f[..], "scores, {what}");
                assert_eq!(bufs.back, plain.back, "predecessors, {what}");
                assert_eq!(got, want, "best, {what}");
            }
        }
    }

    #[cfg(target_arch = "x86_64")]
    #[test]
    fn ids_marked_matches_plain() {
        if !std::is_x86_feature_detected!("avx512bw") {
            return;
        }
        let mut state = 11u64;
        for len in [0usize, 1, 31, 32, 33, 64, 1000, 5000] {
            let ids: Vec<u16> = (0..len).map(|_| rng(&mut state) as u16).collect();
            for n in [0usize, 1, 9, 40, 300] {
                let mut marks = [0u16; 32];
                for _ in 0..n {
                    let v = rng(&mut state) as u16;
                    marks[(v as usize % 512) / 16] |= 1 << (v % 16);
                }
                let plain: Vec<usize> = (0..len)
                    .filter(|&k| marks[(ids[k] as usize % 512) / 16] >> (ids[k] % 16) & 1 == 1)
                    .collect();
                let mut got = Vec::new();
                // SAFETY: the feature was just detected.
                unsafe { ids_marked_avx512(&ids, &marks, |k| got.push(k)) };
                assert_eq!(got, plain, "len {len}, {n} values");
            }
        }
    }

    #[test]
    fn scans_match() {
        // a random genome, and pieces that are noisy copies of stretches of it
        let mut st = 7u64;
        let g: Vec<u8> = (0..6100).map(|_| (rng(&mut st) % 4) as u8).collect();
        let word = |p: u32| (0..32).fold(0u64, |w, i| w | (g[p as usize + i] as u64) << (2 * i));
        for round in 0..20 {
            let at = 100 + (rng(&mut st) % 5000) as usize;
            let mut pieces = Vec::new();
            let mut peq = [[0u64; 4]; SCAN_PIECES];
            for k in 0..(1 + round % SCAN_PIECES) {
                let len = [32usize, 48, 64][k % 3];
                for i in 0..len {
                    let c = g[at + 7 * k + i];
                    let c = if rng(&mut st).is_multiple_of(8) {
                        (c + 1) & 3
                    } else {
                        c
                    };
                    peq[k][c as usize] |= 1 << i;
                }
                pieces.push((0, len, len as u32 / 4));
            }
            let (mut a, mut b) = (Vec::new(), Vec::new());
            scan_plain(&word, 20, 5990, &pieces, &peq, &mut a);
            a.sort_unstable();
            assert!(!a.is_empty());
            for level in lcp_core::simd::supported() {
                b.clear();
                crate::at_level(level, || scan(&word, 20, 5990, &pieces, &peq, &mut b));
                b.sort_unstable();
                assert_eq!(a, b, "{level:?}, round {round}");
            }
        }
    }

    #[cfg(target_arch = "x86_64")]
    #[test]
    fn row_gaps_match() {
        if !std::is_x86_feature_detected!("avx512bw") {
            return;
        }
        let mut st = 0x2545_F491_4F6C_DD1Du64;
        for round in 0..2000 {
            let len = 1 + (rng(&mut st) % 150) as usize;
            // mostly close costs with a few unreachable cells, or anything up to INF
            let row: Vec<u16> = (0..len)
                .map(|_| match (round % 2, rng(&mut st) % 10) {
                    (0, 0) => INF,
                    (0, _) => (rng(&mut st) % 40) as u16,
                    _ => (rng(&mut st) % (INF as u64 + 1)) as u16,
                })
                .collect();
            let (mut x, mut y) = (row.clone(), row.clone());
            let lx = prefix_left_plain(&mut x);
            // SAFETY: the feature was just detected.
            let ly = unsafe { prefix_left_avx512(&mut y) };
            assert_eq!(x, y, "cells, round {round} {row:?}");
            assert_eq!(lx, ly, "lowest, round {round} {row:?}");
        }
    }

    /// A hit of `bases` read bases on `anchors` seed matches, with a score.
    fn hit(anchors: u32, bases: u32, score: i32) -> SplicedHit {
        SplicedHit {
            reverse: false,
            blocks: vec![Block {
                qs: 0,
                qe: bases,
                ts: 1000,
                te: 1000 + bases,
            }],
            tx_strand: b'.',
            score,
            anchors,
            edits: 0,
            primary: true,
            origins: Vec::new(),
            seeds: Vec::new(),
            unseen: 0,
            calibrated: 0,
        }
    }

    #[test]
    fn mapping_quality_follows_what_the_hit_rests_on() {
        let q = |hits: &[SplicedHit]| mapq(hits, 1000);
        // A lone hit: more anchors and more of the read covered, more quality; next to
        // nothing for a few anchors on a small part of the read.
        let lone: Vec<u8> = [1, 4, 10, 25, 40]
            .iter()
            .map(|&n| q(&[hit(n, 900, 800)]))
            .collect();
        assert!(lone.windows(2).all(|w| w[0] <= w[1]), "{lone:?}");
        assert!(lone[0] < 30 && lone[4] >= 40, "{lone:?}");
        assert!(q(&[hit(2, 150, 100)]) <= 3);
        assert!(q(&[hit(4, 150, 100)]) <= 3);
        // With a rival: a tie is 0, and the quality grows with the lead.
        assert_eq!(quality(&[hit(40, 900, 800), hit(40, 900, 800)], 1000), (0, 0));
        let rival: Vec<u8> = [808, 864, 1000, 1600]
            .iter()
            .map(|&s| q(&[hit(40, 900, s), hit(40, 900, 800)]))
            .collect();
        assert!(rival.windows(2).all(|w| w[0] <= w[1]), "{rival:?}");
        assert!(rival[0] < 20 && rival[3] >= 30, "{rival:?}");
        // Few anchors under the same lead: less.
        assert!(q(&[hit(4, 900, 1000), hit(4, 900, 936)]) < q(&[hit(40, 900, 1000), hit(40, 900, 936)]));
        // Candidates that were never examined lower it.
        let mut h = hit(10, 900, 800);
        let seen = quality(std::slice::from_ref(&h), 1000).1;
        h.unseen = 3;
        assert!(quality(std::slice::from_ref(&h), 1000).1 <= seen);
        // The reported value is never above the estimate.
        for n in [1, 3, 8, 20, 60] {
            let (r, e) = quality(&[hit(n, 900, 800)], 1000);
            assert!(r <= e.max(1), "{n}: {r} {e}");
        }
        assert_eq!(mapq(&[], 1000), 60);
    }

    #[test]
    fn loci_in_two_passes_match_the_plain_listing() {
        let mut st = 0x2545_F491_4F6C_DD1Du64;
        for round in 0..600 {
            let len = 1 + (rng(&mut st) % if round % 7 == 0 { 3000 } else { 60 }) as usize;
            let reads = 1 + (rng(&mut st) % 40) as u32;
            let max_intron = 1 + (rng(&mut st) % 500) as u32;
            // few distinct weights, so that sums meet the cut exactly now and then
            let few = round % 3 == 0;
            let mut hits: Vec<(u32, u32, f32)> = (0..len)
                .map(|_| {
                    let t = (rng(&mut st) % (len as u64 * (1 + round as u64 % 400))) as u32;
                    let q = (rng(&mut st) % reads as u64) as u32;
                    let occurrences = 1 + rng(&mut st) % if few { 2 } else { 500 };
                    let ql = if few { 40 } else { 10 + (rng(&mut st) % 50) as u32 };
                    (t, q, ql.min(40) as f32 / (1.0 + (occurrences as f32).ln()))
                })
                .collect();
            hits.sort_unstable_by_key(|h| (h.0, h.1));
            for cut in [0.0, 0.2, 0.4, 0.5, 1.0, 1.5, f32::NAN] {
                for single in [false, true] {
                    let mut seen = vec![0u32; reads as usize + 1];
                    let plain = loci_plain(
                        len,
                        |i| hits[i].0,
                        |i| (hits[i].1, hits[i].2),
                        max_intron,
                        single,
                        cut,
                        &mut seen,
                    );
                    let mut seen = vec![0u32; reads as usize + 1];
                    let mut runs = Vec::new();
                    let two = loci_by_position(
                        len,
                        |i| hits[i].0,
                        |i| (hits[i].1, hits[i].2),
                        |i| weight_units(hits[i].2),
                        max_intron,
                        single,
                        cut,
                        &mut seen,
                        &mut runs,
                    );
                    assert_eq!(plain.1.to_bits(), two.1.to_bits(), "round {round} cut {cut}");
                    assert_eq!(plain.2, two.2, "round {round} cut {cut}");
                    assert_eq!(plain.0.len(), two.0.len(), "round {round} cut {cut}");
                    for (x, y) in plain.0.iter().zip(&two.0) {
                        assert_eq!((x.0.to_bits(), x.1, x.2), (y.0.to_bits(), y.1, y.2));
                    }
                }
            }
        }
    }
}
