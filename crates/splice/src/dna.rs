//! Mapping of genomic DNA reads (in development; `spearfish map-dna`).
//!
//! A genomic read lies, for almost all of its length, on one diagonal of one place in the
//! genome. So seeds are used only to say where to start: a few rare cores spread over the read
//! vote for diagonal bins, and from a seed of each strong bin the read is compared with the
//! genome outward in both directions, base by base, with a wavefront search only where the two
//! differ. An extension stops where the read stops matching (a breakpoint, an adapter). What
//! it leaves of the read is placed the same way, and pieces that follow one another on one
//! strand of one sequence are joined with the insertion or deletion between them.
//!
//! This file is the skeleton: placement, base-level alignment, split records, PAF and SAM.

use std::sync::Arc;

use seeds::BaseSeeder;

use crate::index::{GenomeIndex, L3_SPEC};

/// CIGAR operation codes (BAM numbering).
const M: u32 = 0;
const I: u32 = 1;
const D: u32 = 2;
const S: u32 = 4;
/// A mismatch (BAM's `X`); `M` here is a run of matches, and the two are written as `M`.
const X: u32 = 8;

/// Read bases extended at a time: the wavefront search costs the square of the edits met, so
/// short pieces keep it linear in the read. Of a piece that is not the last, the first
/// `COMMIT` read bases are kept, and the next piece starts there: where a piece ends is the
/// part of its alignment least sure.
const PIECE: usize = 512;
const COMMIT: u32 = 384;
/// Width of a diagonal bin of the vote; a seed counts for a bin and the one before it.
const BIN: i64 = 1024;
const NONE: i32 = i32::MIN / 2;

/// Settings of the DNA mapper.
#[derive(Clone, Debug)]
pub struct DnaOptions {
    /// Tiles a read (or what is left of one) is cut into for the vote, at most.
    pub tiles: usize,
    /// Read bases per tile on the first try, and the bases of each tile that are parsed into
    /// cores then (its middle). A stretch that does not place this way is parsed whole.
    pub tile_len: usize,
    pub window: usize,
    /// Seeds with at most this many occurrences are taken before any with more.
    pub rare: u32,
    /// The occurrences that the frequent seeds of one stretch and orientation vote with, at most.
    pub vote_cap: u64,
    /// Seeds of a tile that vote: its rarest ones.
    pub per_tile: usize,
    /// Seeds with more occurrences than this do not vote.
    pub occ_cap: u32,
    /// Bins tried per placement, the strongest first; and when all of a stretch's cores
    /// vote (it was not placed surely from a sample of them).
    pub candidates: usize,
    pub dense_candidates: usize,
    /// The longest insertion or deletion one record holds; pieces further apart are separate
    /// records.
    pub max_gap: u32,
    /// Unaligned read stretches at least this long are placed on their own; at an end of the
    /// read, at least `min_end_rest`.
    pub min_rest: u32,
    pub min_end_rest: u32,
    /// What an edit costs in the score of an extension, in matched bases, and how far the
    /// score may fall below its best before the extension stops.
    pub edit_cost: i32,
    pub drop: i32,
    /// What an edit costs while extending: an extension gives up in sequence that differs by
    /// more than one base in this many.
    pub drop_cost: i32,
    /// Bins with at least four fifths of the votes of the strongest are tried up to this many
    /// (0: no more than other bins; trying 48 placed a few more reads of tandem arrays for a
    /// sixth more time).
    pub twins: usize,
    /// Extensions from a seed per read, at most, and stretches placed. A read from a satellite
    /// the genome holds another version of has hundreds of places that all fit badly; past
    /// this much work the best found so far stands.
    pub max_walks: u32,
    pub max_places: u32,
    /// Wavefront cells a read may spend per base (and 100,000 besides). A read that aligns
    /// spends a few; one that fits nowhere well could spend thousands of times more.
    pub cells_per_base: u64,
    /// Records per read, at most.
    pub max_records: usize,
    /// How indels are placed after the alignment of fewest edits: 0 as it left them; 1 each
    /// moved as far left as it goes (the convention of variant files); 2 also, stretches
    /// with several edits near an indel aligned again with affine gap costs, so that one
    /// event is one gap.
    pub polish: u8,
    /// A read that places for under half its length is tried again as a noisy read.
    pub retry_noisy: bool,
    /// The costs of the affine re-alignment of `polish`: mismatch, gap open, gap extension,
    /// beside a match of 2. Callers were trained on alignments made with these.
    pub polish_costs: (i8, i8, i8),
    /// Print what each placement tried (development).
    pub trace: bool,
    /// A seed's vote counts 16 over its occurrences (at least 1); off: every vote counts 1.
    pub weighted: bool,
    /// While the best place tried has more than one edit in this many aligned bases, further
    /// bins are tried (up to four times `candidates`).
    pub poor: u32,
    /// A read up to this long is short. A short read has few cores, so the two rarest of
    /// each tile say little about where else it could lie: all of its cores vote, and the
    /// places are tried once, as many as when all cores vote.
    pub short: u32,
    /// A short read with fewer cores of at most `rare` occurrences than this lets its
    /// frequent cores vote as well, the rarest first, up to `short_votes` occurrences per
    /// base: it lies in a repeat, and only they can tell its copies apart. With more rare
    /// cores, those alone vote.
    pub short_rare: usize,
    pub short_votes: u64,
    /// Places tried for a short read while the best two are within a tenth of one
    /// another: it has several copies, and each further one costs little to try.
    pub short_tries: usize,
    /// The share of wrong bases expected of a read that says nothing about its own (no
    /// base qualities, or the same quality at every base). The mapping quality compares
    /// a read's divergence with the error it claims.
    pub typical_error: f32,
    /// A vote of sampled cores in which no place holds two fifths of the seeds is not
    /// extended from: all cores vote at once.
    pub skip_unsure: bool,
    /// Seed matches past a stop that are tried after one that led nowhere.
    pub anchor_retries: u32,
    /// A seed match past a stop must lie past it on the genome as well as on the read.
    pub anchor_side: bool,
    /// A rival is extended only while it may come within this many times the lead that
    /// saturates the mapping quality (0: no such bound).
    pub rival_lead: f64,
    /// The votes of a place found after an unsure sample are written on the sample's scale.
    pub sample_scale: bool,
    /// A read longer than `long_read` gets one more stretch placed and one more record than
    /// `max_places` and `max_records` for every `per_place` bases beyond that (0: none). A
    /// read of a hundred thousand bases has more stretches that do not align than one of ten
    /// thousand, each of which splits it.
    pub per_place: u32,
    pub long_read: u32,
    /// A piece beside another is kept if it mostly matches, with each long gap counted as in
    /// a score (off: by its length).
    pub gaps_as_events: bool,
    /// Supplementary records of fewer read bases than this are dropped when their place is a
    /// toss and lies away from the read's other records (0: none are).
    pub short_record: u32,
    /// The second try of a read as a noisy one does not stand if its first record gains fewer
    /// read bases than its records together lose against those of the first try.
    pub retry_by_cover: bool,
    /// Two extensions that end or start at the same base of read and genome are one place.
    pub twin_places: bool,
    /// How far the sample is expected to differ from the reference beyond the errors of
    /// its reads, as a share of bases (0: a sample of the reference's own kind). A place is
    /// doubted when the read diverges from it by more than its errors explain, because a
    /// wrong copy of a repeat looks like that; in a sample that differs from the reference
    /// everywhere, that much divergence is the sample's and says nothing against a place.
    /// Such a sample also has structure of its own (see [`DnaHit::rival_over`]). See
    /// [`sample_excess`] for how a run measures it.
    pub divergence: f32,
    /// An end of a record that does not pay for itself is clipped (see `clip`): an adapter
    /// left on the read, or a noisy tail.
    pub clip_ends: bool,
    /// A part of the read with a record of its own is no rival of the read's other parts
    /// (see `finish`).
    pub own_parts: bool,
    /// Of the places tried for other parts of the read, each is weighed on its own: one that
    /// became a record is no rival, and the best of those that did not is (off: one place
    /// that did not become a record keeps every other part as a rival).
    pub part_rivals: bool,
    /// The far side of a stretch that read and genome both skip, once it is joined into the
    /// record, is no rival of the record's other side.
    pub joined_parts: bool,
    /// A record joined from pieces that were placed apart keeps a tie that one of them had
    /// (see `join`).
    pub keep_ties: bool,
    /// Long gaps beside a stretch thick with edits are aligned again with the stretch (see
    /// `regap`).
    pub regap: bool,
    /// A read that fell into several records is looked at once more: each record is tried on
    /// along its own line through the read bases that the records beside it hold, and stands
    /// in for them where it explains those bases as well (see `through`).
    pub through: bool,
    /// The second try of a read as a noisy one also looks where the first try put it (see
    /// `place`).
    pub first_place: bool,
    /// Two hand-set terms of the mapping quality (see `quality_with`): excess divergence
    /// in sequence with copies, and untried places with the votes of the chosen one. Both
    /// off, the default: they also take reads whose place is well supported.
    pub copy_excess: bool,
    pub peers_doubt: bool,
    /// The lead over a rival is measured against the alignment's edits with a long gap as
    /// one event where the read fits its place otherwise (on, the default; off: always with
    /// all of its bases). On keeps more reads that hold a structural variant and lie in a
    /// repeat.
    pub gap_events: bool,
    /// A piece that goes on along the line of another but begins on genome that the other
    /// holds already is joined to it, with the copies that the read has more of as an
    /// insertion (see `join`). Off, the default: the two stay two records, which by the
    /// score hold more of the read.
    pub more_copies: bool,
    /// The stretch of an alignment around a long insertion or deletion is aligned again
    /// with the costs a gap has when indels are placed, so that one event is one gap at
    /// the same place in every read through it (see `stretches`). On, the default. Place,
    /// score and mapping quality of a record are the same either way: only its
    /// operations change.
    pub event_stretches: bool,
    /// In `event_stretches`, a gap of up to 1,000 bases has every diagonal that it
    /// crosses in the table (400 when off), in a table of up to twice the cells. A long
    /// insertion or deletion in a tandem repeat whose copies differ is often two events
    /// some copies apart: with the diagonals between, they are written as two, each
    /// where its bases match, in every read. On, the default. As with
    /// `event_stretches`, only the operations of a record change.
    pub wide_events: bool,
    /// The second look at a read in several records also tries each record on with the
    /// records further along its line (see `through`).
    pub through_records: bool,
    /// The second look is also taken by a record toward read bases that no record holds,
    /// with cells of its own to spend (see `through`).
    pub through_ends: bool,
}

impl DnaOptions {
    fn doubts(&self) -> (bool, bool, bool) {
        (self.copy_excess, self.peers_doubt, self.gap_events)
    }
}

impl Default for DnaOptions {
    fn default() -> Self {
        DnaOptions {
            tiles: 128,
            tile_len: 1024,
            window: 256,
            rare: 64,
            vote_cap: 40_000,
            per_tile: 2,
            occ_cap: 5000,
            candidates: 4,
            dense_candidates: 8,
            max_gap: 20_000,
            min_rest: 100,
            min_end_rest: 200,
            edit_cost: 4,
            drop: 100,
            drop_cost: 8,
            twins: 0,
            max_walks: 32,
            max_places: 10,
            cells_per_base: 32,
            max_records: 16,
            polish: 2,
            polish_costs: (4, 4, 2),
            retry_noisy: true,
            trace: false,
            weighted: false,
            poor: 12,
            short: 2048,
            short_rare: 16,
            short_votes: 40,
            short_tries: 32,
            typical_error: 0.002,
            skip_unsure: true,
            anchor_retries: 3,
            anchor_side: true,
            rival_lead: 1.5,
            sample_scale: true,
            divergence: 0.0,
            clip_ends: true,
            own_parts: true,
            part_rivals: true,
            joined_parts: true,
            keep_ties: true,
            regap: true,
            through: true,
            first_place: true,
            copy_excess: false,
            peers_doubt: false,
            gap_events: true,
            more_copies: false,
            event_stretches: true,
            wide_events: true,
            through_records: true,
            through_ends: true,
            twin_places: true,
            retry_by_cover: true,
            short_record: 500,
            per_place: 4096,
            long_read: 65_536,
            gaps_as_events: true,
        }
    }
}

/// One record of a read's alignment.
#[derive(Clone, Debug, Default)]
pub struct DnaHit {
    /// Sequence of the index, and the span on it (0-based, half-open).
    pub rid: u32,
    pub ts: u32,
    pub te: u32,
    /// Span on the read as sequenced.
    pub qs: u32,
    pub qe: u32,
    pub reverse: bool,
    /// `M`, `I`, `D` in the order of the reference, without clips (`len << 4 | op`).
    pub ops: Vec<u32>,
    /// Mismatches, inserted and deleted bases.
    pub edits: u32,
    pub score: i32,
    pub mapq: u8,
    /// Not the read's primary record (flag 2048).
    pub supplementary: bool,
    /// Seeds that voted for the place.
    pub votes: u32,
    /// What the mapping quality is made from: the best score of another place tried for the
    /// same stretch (0: none), the seeds that voted in this orientation, and the votes of the
    /// strongest place that was not tried. For the votes (`untried` and `second`) another
    /// place is one elsewhere: an alignment that overlaps this one on the genome or
    /// continues it past a long gap, and a bin on a diagonal beside it, are this place
    /// again and count for nothing.
    pub rival: i32,
    pub cast: u32,
    pub untried: u32,
    /// Other places tried whose score came within a twentieth of this one's.
    pub close: u32,
    /// The votes of the strongest other place, tried or not.
    pub second: u32,
    /// Seeds that voted for the place and occur once in the genome, and the fewest
    /// occurrences of any seed that voted for it.
    pub unique: u32,
    pub min_occ: u32,
    /// As `rival`, `second` and `untried`, of places for read bases that this alignment
    /// holds too: a place tried with half or more of the shorter of the two alignments in
    /// common, and of a place not tried the seeds that lie in this alignment's part of the
    /// read. A place tried that holds another
    /// part of the read is a rival in a sample of the reference's own kind: there, a read
    /// whose parts lie in different places is most often a read of a repeat, placed
    /// wrongly. A sample that diverges from the reference has sequence where the
    /// reference has none (mobile elements, rearrangements): a read across such sequence
    /// has that part at a copy elsewhere, and the rest of it is no less surely where it
    /// is. So for a divergent sample ([`DnaOptions::divergence`] above 0) the mapping
    /// quality is made from these three.
    pub rival_over: i32,
    pub second_over: u32,
    pub untried_over: u32,
    /// By how many bases this place leads the closest such rival when the two are compared
    /// by the read bases that each leaves without a match (none: no rival of about the
    /// same length was tried). The score prices a long gap as one event, so where a long
    /// insertion or deletion of the sample is aligned as one gap at one copy of a repeat
    /// and in several pieces at another, or split differently in the two orientations,
    /// two places that are equally good by their bases differ in score. This count has no
    /// such steps: mismatches, inserted bases, read bases left out at the ends, and
    /// deleted bases up to 50 a gap (a longer deletion leaves no read base unmatched
    /// beyond those). The mapping quality of a divergent sample calls a place a toss when
    /// this lead is one base or less.
    pub edit_lead: Option<i32>,
    /// Places elsewhere that were not tried although their bins had at least four fifths of
    /// the votes of this one, and the places that were tried for the stretch (this one
    /// among them).
    pub peers: u32,
    pub tries: u32,
    /// The share of the read's bases expected to be wrong: what its qualities say, or
    /// [`DnaOptions::typical_error`] when they say nothing.
    pub error: f32,
    /// What an edit costs in the scores of this read, in matched bases.
    pub edit_cost: i32,
    /// What the mapping quality counts of the alignment, where the operations above are no
    /// longer the alignment of fewest edits (see [`Fit`]); none: it is counted on them.
    pub fit: Option<Fit>,
}

/// What the mapping quality counts of an alignment: its differences from the genome with
/// each gap once, over the bases aligned; its edits; the read bases in insertions of 50 or
/// more; and its edits with a long gap as one event (see `quality_with`).
///
/// The weights of the mapping quality were fitted on alignments of fewest edits, and score
/// and rival are of those too. Where an event was aligned again with gap costs (see
/// `stretches`), a stretch thick with mismatches has become a gap or two, and by these
/// counts the read would seem to fit its place better than the reads it was fitted on; a
/// read at a wrong copy of a repeat gains most. So the counts are kept as they were.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Fit {
    pub divergence: f64,
    pub edits: u32,
    pub inserted: u32,
    pub events: u32,
}

impl Fit {
    fn of(ops: &[u32], edits: u32) -> Self {
        let (mut inserted, mut events) = (0u32, 0u32);
        for &c in ops {
            match c & 15 {
                X => events += c >> 4,
                I | D => {
                    events += place_gap(c >> 4);
                    if c & 15 == I && c >> 4 >= 50 {
                        inserted += c >> 4;
                    }
                }
                _ => {}
            }
        }
        Fit {
            divergence: gap_compressed(ops),
            edits,
            inserted,
            events,
        }
    }
}

impl DnaHit {
    /// What the mapping quality counts of this record's alignment.
    fn fit(&self) -> Fit {
        self.fit.unwrap_or_else(|| Fit::of(&self.ops, self.edits))
    }
}

#[derive(Clone, Copy)]
struct Seed {
    q: u32,
    len: u16,
    occ: (u32, u32),
    /// From the extra table of longer cores, not the index.
    extra: bool,
}

/// A vote is one occurrence of a seed, packed into a word so that votes sort by place with
/// plain integer comparisons: the orientation (1 bit), the diagonal bin (24 bits), the number
/// of the seed (29 bits), and the diagonal within the bin (10 bits). The seed's number gives
/// its read position and length (`DnaScratch::voters`), and with the diagonal the genome
/// position, so nothing else is carried along.
const VOTE_PLACE: u32 = 39;
const VOTE_ID: u64 = (1 << 29) - 1;
/// What is added to a diagonal (genome position minus read position) to keep it positive.
const DIAG0: u64 = 1 << 33;

#[inline]
fn vote_id(v: u64) -> u32 {
    ((v >> 10) & VOTE_ID) as u32
}

/// [`crate::index::code`] by arithmetic on the letter, which the compiler turns into vector code over a
/// read where a table costs a load per base: bits 1 and 2 of A, C, G, T (and U) in either
/// case spell 0, 1, 3, 2 and 0, 0, 1, 1.
#[inline(always)]
fn code_of(b: u8) -> u8 {
    let l = b | 0x20;
    let base = (l == b'a') | (l == b'c') | (l == b'g') | (l == b't') | (l == b'u');
    if base { ((b >> 1) ^ (b >> 2)) & 3 } else { 4 }
}

/// A diagonal bin with votes: the seeds that voted for it, its orientation and number (as
/// the votes hold them, `v >> VOTE_PLACE`), and where its votes are in the sorted list.
#[derive(Clone, Copy, Default)]
struct Bin {
    n: u32,
    place: u32,
    lo: u32,
    hi: u32,
}

/// Sort the votes by orientation, bin and seed. Seeds vote in the order of their numbers, so
/// a sort by orientation and bin that keeps the order of equal ones is enough: for a long
/// list, three passes of a counting sort over those 25 bits, which costs a few steps per
/// vote where a comparison sort costs one per vote and halving.
fn sort_votes(v: &mut Vec<u64>, tmp: &mut Vec<u64>) {
    let n = v.len();
    if n < RADIX_FROM {
        v.sort_unstable();
        return;
    }
    const SHIFT: [u32; 3] = [VOTE_PLACE, VOTE_PLACE + 9, VOTE_PLACE + 17];
    const MASK: [u64; 3] = [511, 255, 255];
    let mut count = [[0u32; 512]; 3];
    for &x in v.iter() {
        for d in 0..3 {
            count[d][((x >> SHIFT[d]) & MASK[d]) as usize] += 1;
        }
    }
    tmp.clear();
    tmp.resize(n, 0);
    for d in 0..3 {
        // (all votes in one bucket: the pass would move nothing)
        if count[d].iter().any(|&c| c as usize == n) {
            continue;
        }
        let mut at = 0u32;
        for c in count[d].iter_mut() {
            (*c, at) = (at, at + *c);
        }
        for &x in v.iter() {
            let b = ((x >> SHIFT[d]) & MASK[d]) as usize;
            tmp[count[d][b] as usize] = x;
            count[d][b] += 1;
        }
        std::mem::swap(v, tmp);
    }
}

/// Bins looked at per placement, at most, the strongest first.
const MOST_BINS: usize = 128;

/// Lists shorter than this are sorted by comparisons.
const RADIX_FROM: usize = 1024;

/// The seeds among the votes `a` and `b` (each in the order of the seeds' numbers), every seed
/// counted once with its weight.
#[inline]
fn voters(a: &[u64], b: &[u64], weight: &[u8]) -> u32 {
    let (mut i, mut j, mut n, mut last) = (0, 0, 0u32, 0u32);
    while i < a.len() || j < b.len() {
        let id = if j == b.len() || (i < a.len() && vote_id(a[i]) <= vote_id(b[j])) {
            i += 1;
            vote_id(a[i - 1])
        } else {
            j += 1;
            vote_id(b[j - 1])
        };
        if id != last {
            n += weight[id as usize] as u32;
            last = id;
        }
    }
    n
}

/// Cores of a higher level with their places, beside the index (an experiment: whether longer
/// seeds place reads from repeats that the index's cores do not).
pub struct ExtraTable {
    seeder: BaseSeeder,
    labels: Vec<u64>,
    pos: Vec<u32>,
}

impl ExtraTable {
    /// The cores of `level` of every sequence of `ix`, on its concatenated axis. `genome` is
    /// that axis as letters (other symbols split it).
    pub fn build(genome: &[u8], level: u8) -> Self {
        use rayon::prelude::*;
        let seeder = BaseSeeder::new(&format!("lcp:K={level}"), false).unwrap();
        let mut segs = Vec::new();
        let mut i = 0;
        while i < genome.len() {
            if !matches!(genome[i], b'A' | b'C' | b'G' | b'T') {
                i += 1;
                continue;
            }
            let s = i;
            while i < genome.len() && matches!(genome[i], b'A' | b'C' | b'G' | b'T') {
                i += 1;
            }
            let mut a = s;
            while a < i {
                let b = (a + (8 << 20)).min(i);
                segs.push((a, b));
                a = b;
            }
        }
        let mut all: Vec<(u64, u32)> = segs
            .par_iter()
            .flat_map_iter(|&(a, b)| {
                seeder
                    .seed_parsed(&genome[a..b])
                    .into_iter()
                    .map(move |s| (s.label, a as u32 + s.start))
            })
            .collect();
        all.par_sort_unstable();
        ExtraTable {
            seeder,
            labels: all.iter().map(|x| x.0).collect(),
            pos: all.iter().map(|x| x.1).collect(),
        }
    }

    fn range(&self, label: u64) -> (u32, u32) {
        let lo = self.labels.partition_point(|&x| x < label);
        let hi = lo + self.labels[lo..].partition_point(|&x| x == label);
        (lo as u32, hi as u32)
    }
}

/// A piece of the read aligned in orientation `o` (0: as sequenced, 1: reverse complement),
/// in coordinates of that orientation and of the concatenated genome.
#[derive(Clone, Default)]
struct Piece {
    o: usize,
    qa: u32,
    qb: u32,
    ts: u32,
    te: u32,
    ops: Vec<u32>,
    edits: u32,
    score: i32,
    votes: u32,
    /// The best score of another place for the same stretch of the read (0: none tried).
    rival: i32,
    /// Seeds that voted in this orientation, and the votes of the strongest bin that no
    /// extension was made from.
    cast: u32,
    untried: u32,
    /// Other places tried whose score came within a twentieth of this one's.
    close: u32,
    /// The votes of the strongest other bin, tried or not; and of the seeds that voted for
    /// this one, how many occur once in the genome, and the fewest occurrences of any.
    second: u32,
    unique: u32,
    min_occ: u32,
    /// As `second` and `untried`, of places elsewhere only (see [`DnaHit`]): what the
    /// mapping quality is made from. The plain ones say how the search went.
    second_far: u32,
    untried_far: u32,
    /// As `rival` and `second_far`, of places that hold read bases this one holds too (see
    /// [`DnaHit::rival_over`]).
    rival_over: i32,
    second_over: u32,
    untried_over: u32,
    /// See [`DnaHit::edit_lead`].
    edit_lead: Option<i32>,
    /// See [`DnaHit::peers`] and [`DnaHit::tries`].
    peers: u32,
    tries: u32,
    /// What the same line is worth past a stretch that read and genome both skip (kept apart
    /// from the piece; see `walk`).
    more: i32,
    /// The score of the piece when its rivals were measured, and how much of what stood
    /// against them was `more`: see `finish`.
    placed: i32,
    credit: i32,
    /// A piece joined into this one had a rival within an edit of it (`rival`, `rival_over`).
    tied: [bool; 2],
    /// Read bases gained in the second look toward bases that no record holds (see
    /// `through`), and read bases that the piece holds beyond what the longer of two
    /// records held that the second look made one of (with the former). Neither counts
    /// when a read is asked whether it placed for half its length: the second try of a
    /// read is made, and weighed, as it was before that look.
    alone: u32,
    late: u32,
    /// The places tried that hold another part of the read and that `rival` or `second_far`
    /// count and `rival_over` and `second_over` do not (see `finish`).
    apart: Vec<Apart>,
}

/// A place tried that holds another part of the read than the piece chosen: its orientation
/// and spans on the genome and on the read (in that orientation), what it counts as a rival
/// of the piece (as [`Piece::rival`]; 0: nothing beyond `rival_over`) and its votes as another
/// place (0: none beyond `second_over`), and whether it continues the piece along its line.
#[derive(Clone, Copy)]
struct Apart {
    o: usize,
    ts: u32,
    te: u32,
    qa: u32,
    qb: u32,
    rival: i32,
    votes: u32,
    line: bool,
}

/// A seed match to extend from past a stop: (distance class, occurrences), then (read
/// position, genome position, length).
type Anchor = ((u32, u32), (u32, u32, u32));

/// A stretch of the read still to place (as sequenced), with the orientation and diagonal of
/// the piece beside it.
type Todo = ((u32, u32), Option<(usize, i64)>);

/// Working memory of one thread.
#[derive(Default)]
pub struct DnaScratch {
    codes: [Vec<u8>; 2],
    /// The codes with every other symbol as A, for parsing (the index does not hold other
    /// symbols either); filled only for a read that has such symbols (`masked`).
    pcodes: [Vec<u8>; 2],
    masked: bool,
    /// The cores of all tiles of a stretch, one tile after the other (`tile_end`: where each
    /// tile's cores end), and their labels.
    seeds: Vec<Seed>,
    labels: Vec<u64>,
    tile_end: Vec<u32>,
    picks: Vec<(Seed, u32)>,
    /// The stretches of the read at hand that seeds were picked for (orientation and whether
    /// densely, start, end), and where in `kept` each one's seeds are.
    asked: Vec<((u8, u32, u32), u32, u32)>,
    kept: Vec<(Seed, u32)>,
    /// The windows of the read at hand that were parsed for a seed past a stop (orientation,
    /// start, end), and where in `window_cores` each one's cores are: read position, length
    /// and occurrence range of those that may anchor.
    windows: rustc_hash::FxHashMap<(usize, u32, u32), (u32, u32)>,
    window_cores: Vec<(u32, u32, (u32, u32))>,
    parsed: Vec<seeds::Seed>,
    parsed4: Vec<seeds::Seed>,
    ptmp: Vec<(u64, u32, u32)>,
    votes: Vec<u64>,
    vtmp: Vec<u64>,
    /// Read position, length and occurrences of each seed that votes, by its number.
    voters: Vec<(u32, u32, u32)>,
    bins: Vec<Bin>,
    runs: Vec<(u32, u32, u32)>,
    /// A bit per seed that votes, by its number; all clear between uses.
    marks: Vec<u64>,
    diags: Vec<u64>,
    /// The costs in force for the read at hand (see `DnaMapper::tune`): what an edit costs
    /// in a score, what it costs while extending, and the edits per base past which a place
    /// is poor (one in this many).
    edit_cost: i32,
    drop_cost: i32,
    poor: u32,
    /// The read is being tried again as a noisy one: only the strongest places are tried.
    again: bool,
    /// Extensions from a seed made for the read at hand, and stretches of it placed.
    walks: u32,
    places: u32,
    /// The share of the read's bases that its qualities say are wrong (0 without qualities).
    error: f32,
    /// Wavefront cells spent on the read at hand, and the most it may spend.
    cells: u64,
    budget: u64,
    ksw: ksw2rs::Aligner,
    small: crate::base::Small,
    levels: crate::levels::Levels,
    seg: Vec<u32>,
    out: Vec<u32>,
    /// What the vote of each seed counts, by its number (rarer seeds count more).
    weight: Vec<u8>,
    waves: Vec<i32>,
    gbuf: Vec<u8>,
    abuf: Vec<u8>,
    tmp: Vec<u32>,
    pieces: Vec<Piece>,
    /// The error rate the base qualities of the read at hand claim (none without qualities).
    qual_error: Option<f64>,
    /// Both orientations of the read packed two bits a base, for the base-level kernel, and
    /// whether the read is all A, C, G, T (the packed kernel takes only such reads).
    packed: [crate::wave::Packed; 2],
    clean: bool,
    wave: crate::wave::Scratch,
    /// What the last alignment is charged in wavefront cells (see `DnaMapper::align`).
    charge: u64,
    /// The seeds that voted in each orientation when the sample of a stretch's cores was not
    /// extended from (see `DnaOptions::skip_unsure`); none otherwise.
    unsure: Option<[u32; 2]>,
    /// The divergence of the sample, where a run has measured it: used in place of
    /// [`DnaOptions::divergence`].
    divergence: Option<f32>,
    /// The sample's divergence is still being measured: see [`DnaScratch::set_pending`].
    pending: bool,
    /// The read bases that the first record of the last try held before its ends were
    /// clipped (0: no record).
    held: u32,
    /// Read bases of the try's records that were gained toward bases no record held (see
    /// `through`).
    alone: u32,
    /// Where the first try put its best record, while the read is tried again as a noisy
    /// one: the orientation and the diagonal bins of the record's two ends (see `place`).
    first: Option<(u32, u32, u32)>,
}

impl DnaScratch {
    /// The error rate the base qualities of the last read mapped claim: the mean of
    /// 10^(-Q/10) over its bases (none for a read without qualities).
    pub fn quality_error(&self) -> Option<f64> {
        self.qual_error
    }

    /// Use `divergence` as the sample's divergence for the reads mapped with this working
    /// memory, in place of [`DnaOptions::divergence`] (none: the setting again). A run that
    /// measures the divergence on its first reads sets it here for all of them.
    pub fn set_divergence(&mut self, divergence: Option<f32>) {
        self.divergence = divergence;
    }

    /// While `pending`, reads are mapped for a caller that does not know the sample's
    /// divergence yet and will pass their records to [`DnaMapper::requalify`] once it does:
    /// every record is returned, with mapping qualities that are not final.
    pub fn set_pending(&mut self, pending: bool) {
        self.pending = pending;
    }
}

pub struct DnaMapper {
    pub index: Arc<GenomeIndex>,
    pub opt: DnaOptions,
    seeder: BaseSeeder,
    /// Longer cores that vote beside the index's (an experiment).
    pub extra: Option<Arc<ExtraTable>>,
}

fn push(ops: &mut Vec<u32>, len: u32, op: u32) {
    if len == 0 {
        return;
    }
    match ops.last_mut() {
        Some(last) if *last & 15 == op => *last += len << 4,
        _ => ops.push(len << 4 | op),
    }
}

/// How many bases from `a[i..]` and `g[j..]` on are the same, `max` at most (a code above 3
/// in the read matches nothing).
#[inline]
fn common(a: &[u8], g: &[u8], i: usize, j: usize, max: usize) -> usize {
    let (a, g) = (&a[i..i + max], &g[j..j + max]);
    let mut l = 0;
    while l + 8 <= max {
        let x = u64::from_le_bytes(a[l..l + 8].try_into().unwrap())
            ^ u64::from_le_bytes(g[l..l + 8].try_into().unwrap());
        if x != 0 {
            return l + (x.trailing_zeros() / 8) as usize;
        }
        l += 8;
    }
    while l < max && a[l] == g[l] {
        l += 1;
    }
    l
}

/// Development counters: extensions to a free end (calls, wavefront cells, those given up)
/// and between two ends (calls, cells, those that failed).
pub static STATS: [std::sync::atomic::AtomicU64; 16] = [const { std::sync::atomic::AtomicU64::new(0) }; 16];

pub(crate) use crate::wave::End;

/// Align `a` (read) from its start against `g` (genome) from its start with the fewest edits,
/// by wavefronts: per edit count, the furthest read position reached on each diagonal.
/// Appends the operations to `ops` (in order) and returns the read bases used, the genome bases
/// used, the edits, and whether the end asked for was reached. With [`End::Both`], `None` when
/// more than `cap` edits are needed.
pub(crate) fn extend(
    a: &[u8],
    g: &[u8],
    end: End,
    cap: usize,
    waves: &mut Vec<i32>,
    ops: &mut Vec<u32>,
) -> Option<(usize, usize, u32, bool)> {
    #[cfg(feature = "dev-bins")]
    crate::wave::dump::record(a, g, end, cap);
    let (m, n) = (a.len() as i32, g.len() as i32);
    if m == 0 || n == 0 {
        return match end {
            End::Free { .. } => Some((0, 0, 0, m == 0)),
            End::Both => {
                push(ops, m as u32, I);
                push(ops, n as u32, D);
                Some((m as usize, n as usize, (m + n) as u32, true))
            }
        };
    }
    let ext = |i: i32, j: i32| common(a, g, i as usize, j as usize, (m - i).min(n - j) as usize) as i32;
    waves.clear();
    waves.push(ext(0, 0));
    let mut s = 0usize;
    // The end of the alignment: edits, diagonal (genome position - read position), read position.
    let fin: (usize, i32, i32);
    let mut complete = true;
    // (the best point so far, for an extension that is given up)
    let mut best = (waves[0], 0usize, 0i32, waves[0]);
    loop {
        let w = &waves[s * s..];
        match end {
            End::Free { edit_cost, drop } => {
                // the diagonal nearest the main one among those that used up the read
                let done = (0..w.len()).filter(|&x| w[x] >= m).min_by_key(|&x| x.abs_diff(s));
                if let Some(x) = done {
                    fin = (s, x as i32 - s as i32, m);
                    break;
                }
                let (x, &v) = w.iter().enumerate().max_by_key(|&(_, &v)| v).unwrap();
                let sc = v - edit_cost * s as i32;
                if sc > best.0 {
                    best = (sc, s, x as i32 - s as i32, v);
                }
                if sc < best.0 - drop || s >= cap {
                    fin = (best.1, best.2, best.3);
                    complete = false;
                    break;
                }
            }
            End::Both => {
                let kf = n - m;
                if kf.unsigned_abs() as usize <= s && w[(kf + s as i32) as usize] >= m {
                    fin = (s, kf, m);
                    break;
                }
                if s >= cap {
                    use std::sync::atomic::Ordering::Relaxed;
                    STATS[3].fetch_add(1, Relaxed);
                    STATS[4].fetch_add((s * s) as u64, Relaxed);
                    STATS[5].fetch_add(1, Relaxed);
                    return None;
                }
            }
        }
        s += 1;
        let base = s * s;
        waves.resize(base + 2 * s + 1, NONE);
        let (prev, cur) = waves.split_at_mut(base);
        let prev = &prev[(s - 1) * (s - 1)..];
        let ps = s as i32 - 1;
        let get = |k: i32| {
            if k < -ps || k > ps {
                NONE
            } else {
                prev[(k + ps) as usize]
            }
        };
        let lo = (-(s as i32)).max(-m);
        let hi = (s as i32).min(n);
        for k in lo..=hi {
            // a mismatch on this diagonal, a genome base skipped, a read base left over
            let mut v = NONE;
            for c in [get(k) + 1, get(k - 1), get(k + 1) + 1] {
                if c >= 0 && c <= m && c + k <= n && c + k >= 0 {
                    v = v.max(c);
                }
            }
            if v == NONE {
                continue;
            }
            v += ext(v, v + k);
            cur[(k + s as i32) as usize] = v;
        }
    }
    {
        use std::sync::atomic::Ordering::Relaxed;
        let b = (end == End::Both) as usize * 3;
        STATS[b].fetch_add(1, Relaxed);
        STATS[b + 1].fetch_add((s * s) as u64, Relaxed);
        STATS[b + 2].fetch_add(!complete as u64, Relaxed);
        if b == 0 {
            // (cells by the edits reached, for extensions that ended and that were given up)
            let k = 6
                + 2 * (if s < 16 {
                    0
                } else if s < 48 {
                    1
                } else if s < 96 {
                    2
                } else {
                    3
                })
                + !complete as usize;
            STATS[k].fetch_add((s * s) as u64, Relaxed);
            let _ = fin;
        }
    }
    // Walk back from the end, an edit at a time; the matches before each edit are what the
    // diagonal ran on after it was entered.
    let start = ops.len();
    let (mut s, mut k, mut at) = fin;
    let edits = s as u32;
    loop {
        if s == 0 {
            if at > 0 {
                ops.push((at as u32) << 4 | M);
            }
            break;
        }
        let ps = s as i32 - 1;
        let prev = &waves[(s - 1) * (s - 1)..s * s];
        let get = |k: i32| {
            if k < -ps || k > ps {
                NONE
            } else {
                prev[(k + ps) as usize]
            }
        };
        let ok = |c: i32, k: i32| c >= 0 && c <= m && c + k <= n && c + k >= 0;
        let (x, d, i) = (get(k) + 1, get(k - 1), get(k + 1) + 1);
        let mut v = NONE;
        for c in [x, d, i] {
            if ok(c, k) {
                v = v.max(c);
            }
        }
        debug_assert!(v != NONE && v <= at);
        put(ops, start, (at - v) as u32, M);
        if ok(x, k) && x == v {
            put(ops, start, 1, X);
            at = v - 1;
        } else if ok(d, k) && d == v {
            put(ops, start, 1, D);
            at = v;
            k -= 1;
        } else {
            put(ops, start, 1, I);
            at = v - 1;
            k += 1;
        }
        s -= 1;
    }
    ops[start..].reverse();
    if start > 0 && ops.len() > start && ops[start - 1] & 15 == ops[start] & 15 {
        ops[start - 1] += ops[start] & !15;
        ops.remove(start);
    }
    Some((fin.2 as usize, (fin.2 + fin.1) as usize, edits, complete))
}

/// [`push`] that joins runs only from `start` on (what is before is in the other order).
fn put(ops: &mut Vec<u32>, start: usize, len: u32, op: u32) {
    if len == 0 {
        return;
    }
    if ops.len() > start && ops[ops.len() - 1] & 15 == op {
        let n = ops.len() - 1;
        ops[n] += len << 4;
    } else {
        ops.push(len << 4 | op);
    }
}

/// The first `want` read bases of `ops` appended to `out`: returns the genome bases and the
/// edits of that part.
fn prefix(ops: &[u32], want: u32, out: &mut Vec<u32>) -> (u32, u32) {
    let (mut q, mut t, mut e) = (0u32, 0u32, 0u32);
    for &c in ops {
        if q >= want {
            break;
        }
        let (l, op) = (c >> 4, c & 15);
        match op {
            D => {
                push(out, l, D);
                t += l;
                e += l;
            }
            _ => {
                let l = l.min(want - q);
                push(out, l, op);
                q += l;
                if op != I {
                    t += l;
                }
                if op != M {
                    e += l;
                }
            }
        }
    }
    (t, e)
}

/// Places where an insertion of fifty bases or more stands next to a deletion of as many: a
/// stretch that read and genome both skip, and that was not aligned across.
fn skips(ops: &[u32]) -> usize {
    ops.windows(2)
        .filter(|w| w[0] & 15 == I && w[0] >> 4 >= 50 && w[1] & 15 == D && w[1] >> 4 >= 50)
        .count()
}

/// The divergence of an alignment with each gap counted once whatever its length (what
/// minimap2 writes as `de`): a read across a long deletion is as good a read as any, and its
/// edits per base would say otherwise.
fn gap_compressed(ops: &[u32]) -> f64 {
    let (mut same, mut events) = (0u64, 0u64);
    for &c in ops {
        match c & 15 {
            M => same += (c >> 4) as u64,
            X => events += (c >> 4) as u64,
            _ => events += 1,
        }
    }
    events as f64 / (same + events).max(1) as f64
}

/// Mismatches, inserted and deleted bases of an operation list.
fn edits_of(ops: &[u32]) -> u32 {
    ops.iter().filter(|c| *c & 15 != M).map(|c| c >> 4).sum()
}

/// What a gap of `l` bases costs in a score, in edits: its length up to 30, and beyond that
/// ten more for each doubling. A long insertion or deletion is one event, so it must not
/// cost its length; but a line through a repeat that needs many of them must lose to one
/// that needs none.
fn gap_cost(l: u32) -> u32 {
    if l <= 30 { l } else { 30 + 10 * (l / 30).ilog2() }
}

/// The score of an alignment: the read bases paired with a genome base, less `cost` for
/// every mismatch and for every gap what [`place_gap`] makes of its length. Every place of a
/// read is scored this way from its operations alone, so that two places compare by what
/// their alignments are and not by how the extensions happened to be cut and joined. Bases
/// of an insertion count for nothing: a place that leaves much of the read out between two
/// matching stretches must not score as if it held the whole read.
fn score_of(ops: &[u32], cost: i32) -> i32 {
    let (mut paired, mut edits) = (0u32, 0u32);
    for &c in ops {
        let l = c >> 4;
        match c & 15 {
            M => paired += l,
            X => {
                paired += l;
                edits += l;
            }
            _ => edits += place_gap(l),
        }
    }
    paired as i32 - cost * edits as i32
}

/// What piece `p` makes of read bases `r` (as sequenced, in a read of `len` bases): the score
/// of that part of its alignment, as [`score_of`] counts, and its differences from the
/// genome with each gap counted once.
fn within(p: &Piece, len: u32, r: (u32, u32), cost: i32) -> (i32, u32) {
    let (a, b) = if p.o == 0 { r } else { (len - r.1, len - r.0) };
    let mut q = p.qa;
    let (mut paired, mut edits, mut events) = (0u32, 0u32, 0u32);
    for &c in &p.ops {
        let (l, op) = (c >> 4, c & 15);
        match op {
            M | X => {
                let n = (q + l).min(b).saturating_sub(q.max(a));
                paired += n;
                if op == X {
                    edits += n;
                    events += n;
                }
                q += l;
            }
            I => {
                if (q + l).min(b) > q.max(a) {
                    edits += place_gap(l);
                    events += 1;
                }
                q += l;
            }
            _ => {
                if q > a && q < b {
                    edits += place_gap(l);
                    events += 1;
                }
            }
        }
    }
    (paired as i32 - cost * edits as i32, events)
}

/// The lead of a piece over a rival of score `rival`, once the read's records are made.
/// When the two were compared the piece stood at `placed` and `credit` besides, for what its
/// line was thought to be worth past a stretch it skips; `came` is how much of that came
/// true (in what was joined to the piece, or in other records along its line). Credit that
/// did not come true is no lead: the rest of the read went elsewhere.
fn standing(placed: i32, rival: i32, credit: i32, came: i32) -> i32 {
    (placed - rival - (credit - came).max(0)).max(0)
}

/// What a gap of `l` bases costs when places are compared, in edits: [`gap_cost`] with the
/// full length up to 50 bases. Copies of a repeat differ by gaps of a few dozen bases as
/// often as by mismatches, and between two copies those bases are differences like any
/// other; a longer gap is one event of the sample.
fn place_gap(l: u32) -> u32 {
    if l <= 50 { l } else { 50 + 10 * (l / 50).ilog2() }
}

/// Seed matches past a stop that the longer search of `through` passes over, counted in
/// halves: a match that extends for a few dozen bases is half, any other that adds nothing
/// is one. Sequence that the genome lacks has several chance matches near the line, and the
/// search of the first extension gives up on them.
const FAR_TRIES: u32 = 12;

/// What a base and a gap of `l` bases cost where an end of an alignment is weighed, beside a
/// match that pays 2: a mismatch 4, and a gap the smaller of two affine costs (a short gap
/// by its length, a long one mostly by its being there). These are the costs of the aligners
/// whose clipped ends users know.
const END_MISMATCH: i32 = 4;
fn end_gap(l: u32) -> i32 {
    (4 + 2 * l).min(24 + l) as i32
}

/// The divergence beyond the read's errors and the sample's up to which a part of a read
/// counts as fitting its place (see `finish`).
const OWN_EXCESS: f64 = 0.01;

/// Read bases at an end of an alignment within which a clip is looked for: an adapter, a
/// barcode or a noisy tail is shorter, and a longer stretch that fits badly was a stop of
/// the extension already.
const END_REACH: u32 = PIECE as u32;
/// How far below nothing the score of an end must lie for the end to be clipped: more than
/// one mismatch costs. A mismatch a few bases from the end of a read is as often a variant as
/// an error, and is worth keeping in the alignment; an end that costs more than that beyond
/// what its matches pay for is not the genome's sequence.
const END_SLACK: i32 = END_MISMATCH;

/// The ends of an alignment that do not pay: the operations to take from the start of `ops`
/// with the read and genome bases they hold, and the same from its end.
///
/// An extension that reaches the end of the read takes every base on the way, since it looks
/// for the fewest edits and not for where to stop. An adapter that was not trimmed, or a
/// noisy tail, is then written into the genome as a run of mismatches and gaps. Seen from
/// the end of the read inward, the score of such a stretch falls and never recovers what it
/// lost, whereas an end at its place gains with every base. So an end is cut where that
/// score is lowest, if it lies below nothing by more than [`END_SLACK`]: the end
/// that a local alignment would report. Only cuts within [`END_REACH`] read bases of the
/// end are looked at.
fn clip(ops: &[u32]) -> [(usize, u32, u32); 2] {
    fn cut(ops: impl Iterator<Item = u32>) -> (usize, u32, u32) {
        let (mut score, mut low) = (0i32, -END_SLACK - 1);
        let (mut q, mut t) = (0u32, 0u32);
        let mut best = (0usize, 0u32, 0u32);
        for (k, c) in ops.enumerate() {
            let (l, op) = (c >> 4, c & 15);
            score += match op {
                M => 2 * l as i32,
                X => -END_MISMATCH * l as i32,
                _ => -end_gap(l),
            };
            q += if op == D { 0 } else { l };
            t += if op == I { 0 } else { l };
            if q > END_REACH || t > 2 * END_REACH {
                break;
            }
            if score <= low {
                (low, best) = (score, (k + 1, q, t));
            }
        }
        best
    }
    let head = cut(ops.iter().copied());
    let tail = cut(ops[head.0..].iter().rev().copied());
    [head, tail]
}

/// Read and genome bases an operation list covers.
fn spans(ops: &[u32]) -> (u32, u32) {
    let (mut q, mut t) = (0, 0);
    for &c in ops {
        let l = c >> 4;
        match c & 15 {
            M | X => {
                q += l;
                t += l;
            }
            I => q += l,
            D => t += l,
            _ => {}
        }
    }
    (q, t)
}

impl DnaMapper {
    pub fn new(index: Arc<GenomeIndex>, opt: DnaOptions) -> Self {
        assert!(
            !index.hpc(),
            "map-dna needs an index without homopolymer compression"
        );
        DnaMapper {
            index,
            opt,
            seeder: BaseSeeder::new(L3_SPEC, false).unwrap(),
            extra: None,
        }
    }

    /// Both orientations of the read as codes. Returns false, with nothing more done, for a
    /// read with fewer than 50 bases.
    fn prepare(&self, read: &[u8], sc: &mut DnaScratch) -> bool {
        let [fw, rc] = &mut sc.codes;
        fw.clear();
        fw.extend(read.iter().map(|&b| code_of(b)));
        // (counted in bytes over short blocks, which the compiler turns into vector code)
        let valid: usize = fw
            .chunks(128)
            .map(|c| c.iter().map(|&c| (c < 4) as u8).sum::<u8>() as usize)
            .sum();
        if valid < 50 {
            return false;
        }
        // The other strand, eight bases at a time as one word: its bytes turned around, then
        // 3 minus each code that is a base (bit 2 is set in the code of any other symbol).
        const ONES: u64 = 0x0101_0101_0101_0101;
        let complement = |c: u8| if c < 4 { 3 - c } else { c };
        rc.clear();
        rc.resize(fw.len(), 0);
        let (head, tail) = rc.as_chunks_mut::<8>();
        let (first, back) = fw.as_rchunks::<8>();
        for (r, f) in head.iter_mut().zip(back.iter().rev()) {
            let x = u64::from_le_bytes(*f).swap_bytes();
            let other = (x >> 2) & ONES;
            *r = (x ^ (3 * ONES) ^ (3 * other)).to_le_bytes();
        }
        for (r, &f) in tail.iter_mut().zip(first.iter().rev()) {
            *r = complement(f);
        }
        sc.masked = valid < read.len();
        if sc.masked {
            for o in 0..2 {
                sc.pcodes[o].clear();
                let (codes, pcodes) = (&sc.codes[o], &mut sc.pcodes[o]);
                pcodes.extend(codes.iter().map(|&c| c & 3));
            }
        }
        sc.clean = true;
        for o in 0..2 {
            sc.clean &= sc.packed[o].set(&sc.codes[o]);
        }
        true
    }

    /// The index's occurrence range of every core in `sc.seeds`. A lookup touches places in
    /// memory that are each known only from the one before, so the cores go through its steps
    /// one behind the other, a few cores apart: while one waits for memory, the next ones
    /// have already asked for theirs.
    fn lookup(&self, sc: &mut DnaScratch) {
        const AHEAD: usize = 12;
        let ix = &*self.index;
        let (labels, seeds) = (&sc.labels, &mut sc.seeds);
        let n = labels.len();
        for &l in &labels[..n.min(2 * AHEAD)] {
            ix.prefetch_dir(l, false);
        }
        for &l in &labels[..n.min(AHEAD)] {
            ix.prefetch_bucket(l, false);
        }
        for k in 0..n {
            if k + 2 * AHEAD < n {
                ix.prefetch_dir(labels[k + 2 * AHEAD], false);
            }
            if k + AHEAD < n {
                ix.prefetch_bucket(labels[k + AHEAD], false);
            }
            if !seeds[k].extra {
                seeds[k].occ = ix.occ_range_only(labels[k], false);
            }
        }
    }

    /// One call of the base-level kernel: `m` bases of the read in orientation `o` against
    /// `n` bases of the genome, both from (`q`, `t`) on, or with `left` both before (`q`,
    /// `t`) and aligned backward from there. The operations are appended to `part` in the
    /// order aligned; the result is that of [`extend`]. `sc.charge` is set to the wavefront
    /// cells the call is charged.
    ///
    /// A read of the four bases only is compared as packed words, straight from the index.
    /// Any other read goes through the byte-wise search, for which the genome is decoded
    /// (and for `left` both sequences reversed): a symbol that is no base must match nothing.
    #[allow(clippy::too_many_arguments)]
    fn align(
        &self,
        sc: &mut DnaScratch,
        o: usize,
        (q, m): (u32, usize),
        (t, n): (u32, usize),
        left: bool,
        end: End,
        cap: usize,
        part: &mut Vec<u32>,
    ) -> Option<(usize, usize, u32, bool)> {
        let ix = &*self.index;
        let (q, t) = (q as usize, t as usize);
        // (while calls are recorded for the kernel benchmark, all go through the byte-wise
        // search, which is where they are recorded)
        #[cfg(feature = "dev-bins")]
        let packed = !crate::wave::dump::active();
        #[cfg(not(feature = "dev-bins"))]
        let packed = true;
        if packed && sc.clean && m.max(n).max(cap) <= crate::wave::LONGEST {
            let read = &sc.packed[o];
            let (a, at) = if left {
                (read.backward(q - m, q), t)
            } else {
                (read.forward(q, q + m), t)
            };
            let g = crate::wave::Side {
                words: ix.packed(),
                at,
                len: n,
            };
            let r = crate::wave::extend(a, g, left, end, cap, &mut sc.wave, part);
            if m > 0 && n > 0 {
                sc.charge = sc.wave.cells;
            }
            return r;
        }
        let r = if left {
            ix.bases((t - n) as u32, t as u32, &mut sc.gbuf);
            sc.gbuf.reverse();
            sc.abuf.clear();
            sc.abuf.extend(sc.codes[o][q - m..q].iter().rev());
            extend(&sc.abuf, &sc.gbuf, end, cap, &mut sc.waves, part)
        } else {
            ix.bases(t as u32, (t + n) as u32, &mut sc.gbuf);
            extend(&sc.codes[o][q..q + m], &sc.gbuf, end, cap, &mut sc.waves, part)
        };
        if m > 0 && n > 0 {
            sc.charge = sc.waves.len() as u64;
        }
        r
    }

    /// The votes of stretch `[ia, ib)` of orientation `o`: the stretch is cut into tiles, and the
    /// rarest cores of each tile vote with every place the index has them. `dense`: every base
    /// is parsed into cores; otherwise only a window in the middle of each tile. Returns the
    /// seeds that voted.
    fn gather(&self, sc: &mut DnaScratch, o: usize, (ia, ib): (u32, u32), dense: bool, id: &mut u32) -> u32 {
        let mut cast = 0u32;
        let ix = &*self.index;
        let opt = &self.opt;
        // The seeds that vote depend on the stretch alone, and a read is often asked for the
        // same stretch again (when it is tried again as a noisy read; and a short stretch is
        // parsed whole on the first try as on the second): they are kept.
        let whole = dense || ((ib - ia) as usize) < 4 * opt.tile_len;
        let key = (o as u8 | (whole as u8) << 1, ia, ib);
        match sc.asked.iter().find(|m| m.0 == key) {
            Some(&(_, a, b)) => {
                sc.picks.clear();
                sc.picks.extend_from_slice(&sc.kept[a as usize..b as usize]);
            }
            None => {
                self.pick(sc, o, (ia, ib), dense);
                let a = sc.kept.len() as u32;
                sc.kept.extend_from_slice(&sc.picks);
                sc.asked.push((key, a, sc.kept.len() as u32));
            }
        }
        // The seeds vote. Frequent ones (over `rare` occurrences) are thinned evenly along the
        // stretch when together they have more than `vote_cap` occurrences: a read of a
        // satellite has hundreds of seeds with thousands of places each, and sorting all of
        // their votes costs far more than the read is worth.
        let frequent: u64 = sc
            .picks
            .iter()
            .filter(|p| p.1 > opt.rare)
            .map(|p| p.1 as u64)
            .sum();
        let stride = (frequent / opt.vote_cap.max(1) + 1) as usize;
        for (s, _) in sc.picks.iter().filter(|p| !p.0.extra) {
            ix.prefetch_occ(s.occ, false);
        }
        let mut nth = 0usize;
        for k in 0..sc.picks.len() {
            let (s, n) = sc.picks[k];
            if n > opt.rare {
                nth += 1;
                if !nth.is_multiple_of(stride) {
                    continue;
                }
            }
            *id += 1;
            debug_assert!(*id as u64 <= VOTE_ID);
            sc.weight.push(if opt.weighted {
                (16 / n).clamp(1, 16) as u8
            } else {
                1
            });
            cast += sc.weight[*id as usize] as u32;
            sc.voters.push((s.q, s.len as u32, n));
            let pos = match &self.extra {
                Some(x) if s.extra => &x.pos[s.occ.0 as usize..s.occ.1 as usize],
                _ => ix.occ(s.occ, false).0,
            };
            // (the diagonal's bin and the diagonal within the bin are its high and low bits)
            let head = (o as u64) << 63 | (*id as u64) << 10;
            let (shift, low) = (VOTE_PLACE - BIN.trailing_zeros(), BIN as u64 - 1);
            sc.votes.extend(pos.iter().map(|&p| {
                let d = p as u64 + DIAG0 - s.q as u64;
                head | (d & !low) << shift | (d & low)
            }));
        }
        cast
    }

    /// The seeds of stretch `[ia, ib)` of orientation `o` that vote, into `sc.picks` with
    /// their occurrences: the rarest cores of each tile.
    fn pick(&self, sc: &mut DnaScratch, o: usize, (ia, ib): (u32, u32), dense: bool) {
        let opt = &self.opt;
        let span = (ib - ia) as usize;
        let sparse = !dense && span >= 4 * opt.tile_len;
        let tiles = if sparse {
            (span / opt.tile_len).min(opt.tiles)
        } else {
            opt.tiles.min(span / 128).max(1)
        };
        let per = opt.per_tile.clamp(1, 4);
        sc.picks.clear();
        // The cores of every tile first, then all of their lookups together (see `lookup`).
        sc.seeds.clear();
        sc.labels.clear();
        sc.tile_end.clear();
        let codes = if sc.masked { &sc.pcodes[o] } else { &sc.codes[o] };
        if !sparse {
            self.seeder
                .seed_codes_into(&codes[ia as usize..ib as usize], &mut sc.parsed, &mut sc.ptmp);
            if let Some(x) = &self.extra {
                x.seeder
                    .seed_codes_into(&codes[ia as usize..ib as usize], &mut sc.parsed4, &mut sc.ptmp);
            }
        }
        for t in 0..tiles {
            let (a, b) = (
                ia as usize + span * t / tiles,
                ia as usize + span * (t + 1) / tiles,
            );
            let mid = (a + b) / 2;
            let (wa, wb) = (
                mid.saturating_sub(opt.window / 2).max(a),
                (mid + opt.window / 2).min(b),
            );
            // The cores of this tile: read position, length, and (below) where in the index.
            let (base, tile) = if sparse {
                self.seeder
                    .seed_codes_into(&codes[wa..wb], &mut sc.parsed, &mut sc.ptmp);
                (wa as u32, &sc.parsed[..])
            } else {
                let lo = sc.parsed.partition_point(|s| ((ia + s.start) as usize) < a);
                let hi = sc.parsed.partition_point(|s| ((ia + s.start) as usize) < b);
                (ia, &sc.parsed[lo..hi])
            };
            for s in tile {
                sc.seeds.push(Seed {
                    q: base + s.start,
                    len: (s.end - s.start).min(u16::MAX as u32) as u16,
                    occ: (0, 0),
                    extra: false,
                });
                sc.labels.push(s.label);
            }
            if let Some(x) = &self.extra {
                let tile = if sparse {
                    x.seeder
                        .seed_codes_into(&codes[wa..wb], &mut sc.parsed4, &mut sc.ptmp);
                    &sc.parsed4[..]
                } else {
                    let lo = sc.parsed4.partition_point(|s| ((ia + s.start) as usize) < a);
                    let hi = sc.parsed4.partition_point(|s| ((ia + s.start) as usize) < b);
                    &sc.parsed4[lo..hi]
                };
                for s in tile {
                    sc.seeds.push(Seed {
                        q: base + s.start,
                        len: (s.end - s.start).min(u16::MAX as u32) as u16,
                        occ: x.range(s.label),
                        extra: true,
                    });
                    sc.labels.push(s.label);
                }
            }
            sc.tile_end.push(sc.seeds.len() as u32);
        }
        self.lookup(sc);
        if sc.codes[0].len() <= opt.short as usize {
            // A short read: every core that may vote does. Its rare cores are enough when
            // there are many; otherwise the frequent ones are added, the rarest first, while
            // their occurrences fit the budget (sorting the votes is what they cost).
            sc.picks.extend(sc.seeds.iter().filter_map(|s| {
                let n = s.occ.1 - s.occ.0;
                (n > 0 && n <= opt.occ_cap).then_some((*s, n))
            }));
            let rare = sc.picks.iter().filter(|p| p.1 <= opt.rare).count();
            if rare >= opt.short_rare {
                sc.picks.retain(|p| p.1 <= opt.rare);
            } else {
                let budget = (opt.short_votes * span as u64).max(2000);
                sc.picks.sort_unstable_by_key(|p| (p.1, p.0.q));
                let (mut sum, mut keep) = (0u64, 0usize);
                for p in &sc.picks {
                    sum += p.1 as u64;
                    if p.1 > opt.rare && sum > budget {
                        break;
                    }
                    keep += 1;
                }
                sc.picks.truncate(keep);
                sc.picks.sort_unstable_by_key(|p| p.0.q);
            }
            return;
        }
        let mut first = 0usize;
        for t in 0..tiles {
            let tile = &sc.seeds[first..sc.tile_end[t] as usize];
            first = sc.tile_end[t] as usize;
            // The rarest `per` of them (those of at most `rare` occurrences first, then any
            // under the cap; kept sorted, the rarest first).
            let mut pick: [(u32, usize); 4] = [(u32::MAX, 0); 4];
            for (x, s) in tile.iter().enumerate() {
                let n = s.occ.1 - s.occ.0;
                if n == 0 || n > opt.occ_cap {
                    continue;
                }
                let mut c = (n, x);
                for p in pick[..per].iter_mut() {
                    if c.0 < p.0 {
                        std::mem::swap(p, &mut c);
                    }
                }
            }
            for (j, &(n, x)) in pick[..per].iter().enumerate() {
                if n == u32::MAX || (j > 0 && n > opt.rare) {
                    continue;
                }
                sc.picks.push((tile[x], n));
            }
        }
    }

    /// Extend from the seed match of read position `q0` (orientation `o`) and genome position
    /// `p0`, `len` bases long, in both directions inside read stretch `[ia, ib)`.
    #[allow(clippy::too_many_arguments)]
    fn walk1(
        &self,
        sc: &mut DnaScratch,
        o: usize,
        (ia, ib): (u32, u32),
        q0: u32,
        p0: u32,
        len: u32,
        floor: i32,
    ) -> Piece {
        // (the most the score can still become, were the rest of the stretch to match)
        let edit_cost = sc.edit_cost;
        let hopeless = |edits: u32| ((ib - ia) as i32 - edit_cost * edits as i32) < floor;
        let ix = &*self.index;
        let (rid, _) = ix.locate(p0);
        let (c0, c1) = (ix.offsets()[rid], ix.offsets()[rid + 1]);
        let end = End::Free {
            edit_cost: sc.drop_cost,
            drop: self.opt.drop,
        };
        // (the most edits a piece may take: one base in `drop_cost` and a few. Without it a
        // stretch that differs by just under what stops an extension costs the square of its
        // length before the score falls far enough)
        let per = sc.drop_cost.max(1) as usize;
        let cap = |m: usize| m / per + 16;
        let mut edits = 0u32;
        let mut part = std::mem::take(&mut sc.tmp);
        // The genome around the seed is asked for before it is read. The comparison reads it
        // a word after the other, each known only once the one before agreed, so without
        // the hint every stretch of memory is waited for in turn; and the place is a new
        // one, which nothing has read before. (256 bases to a stretch.)
        const AHEAD: u32 = 256;
        for k in 0..4 {
            ix.prefetch_seq(p0.saturating_sub(k * AHEAD));
            ix.prefetch_seq(p0.saturating_add(len + k * AHEAD));
        }
        // to the left, both sequences read backward from the seed
        let mut left: Vec<u32> = Vec::new();
        let (mut q, mut t) = (q0, p0);
        while q > ia && t > c0 && sc.cells < sc.budget {
            let m = ((q - ia) as usize).min(PIECE);
            let n = ((t - c0) as usize).min(m + m / 4 + 32);
            // (the stretches that the next piece will read)
            ix.prefetch_seq(t.saturating_sub(4 * AHEAD));
            ix.prefetch_seq(t.saturating_sub(5 * AHEAD));
            part.clear();
            let (qu, gu, e, complete) = self
                .align(sc, o, (q, m), (t, n), true, end, cap(m), &mut part)
                .unwrap();
            sc.cells += sc.charge;
            if complete && m == PIECE && q - ia > PIECE as u32 {
                let (g, e) = prefix(&part, COMMIT, &mut left);
                q -= COMMIT;
                t -= g;
                edits += e;
                if hopeless(edits) {
                    break;
                }
                continue;
            }
            for &c in &part {
                push(&mut left, c >> 4, c & 15);
            }
            q -= qu as u32;
            t -= gu as u32;
            edits += e;
            if !complete || hopeless(edits) {
                break;
            }
        }
        let (qa, ts) = (q, t);
        left.reverse();
        let mut ops = left;
        push(&mut ops, len, M);
        // to the right
        let (mut q, mut t) = (q0 + len, p0 + len);
        while q < ib && t < c1 && !hopeless(edits) && sc.cells < sc.budget {
            let m = ((ib - q) as usize).min(PIECE);
            let n = ((c1 - t) as usize).min(m + m / 4 + 32);
            ix.prefetch_seq(t.saturating_add(4 * AHEAD));
            ix.prefetch_seq(t.saturating_add(5 * AHEAD));
            part.clear();
            let (qu, gu, e, complete) = self
                .align(sc, o, (q, m), (t, n), false, end, cap(m), &mut part)
                .unwrap();
            sc.cells += sc.charge;
            if complete && m == PIECE && ib - q > PIECE as u32 {
                let (g, e) = prefix(&part, COMMIT, &mut ops);
                q += COMMIT;
                t += g;
                edits += e;
                continue;
            }
            for &c in &part {
                push(&mut ops, c >> 4, c & 15);
            }
            q += qu as u32;
            t += gu as u32;
            edits += e;
            if !complete {
                break;
            }
        }
        sc.tmp = part;
        let score = score_of(&ops, edit_cost);
        let edits = edits_of(&ops);
        Piece {
            o,
            qa,
            qb: q,
            ts,
            te: t,
            ops,
            edits,
            score,
            votes: 0,
            rival: 0,
            cast: 0,
            untried: 0,
            close: 0,
            second: 0,
            unique: 0,
            min_occ: 0,
            second_far: 0,
            untried_far: 0,
            rival_over: 0,
            second_over: 0,
            untried_over: 0,
            edit_lead: None,
            peers: 0,
            tries: 0,
            more: 0,
            placed: 0,
            credit: 0,
            tied: [false; 2],
            alone: 0,
            late: 0,
            apart: Vec::new(),
        }
    }

    /// A seed match past where an extension stopped, near its diagonal: cores of windows of the
    /// read further and further from the stop (`right`: after read position `from`, else
    /// before it) are looked up, and the first with an occurrence within `max_gap` of
    /// diagonal `diag` is returned as (read position, genome position, length). With `stop`,
    /// the genome position where the extension stopped, only matches past it count.
    #[allow(clippy::too_many_arguments)]
    fn reanchor(
        &self,
        sc: &mut DnaScratch,
        o: usize,
        (ia, ib): (u32, u32),
        from: u32,
        diag: i64,
        right: bool,
        stop: Option<u32>,
    ) -> Option<(u32, u32, u32)> {
        let ix = &*self.index;
        let opt = &self.opt;
        let win = 384u32;
        let mut off = 8u32;
        while off < opt.max_gap {
            let (wa, wb) = if right {
                ((from + off).min(ib), (from + off + win).min(ib))
            } else {
                (
                    from.saturating_sub(off + win).max(ia),
                    from.saturating_sub(off).max(ia),
                )
            };
            if wb < wa + 32 {
                return None;
            }
            // (extensions from several places of a read tend to stop where the read does
            // something, so the same window is often asked for again: its cores are kept)
            let (ca, cb) = match sc.windows.get(&(o, wa, wb)) {
                Some(&c) => c,
                None => {
                    let codes = if sc.masked { &sc.pcodes[o] } else { &sc.codes[o] };
                    self.seeder.seed_codes_into(
                        &codes[wa as usize..wb as usize],
                        &mut sc.parsed,
                        &mut sc.ptmp,
                    );
                    // (the lookups a step at a time, all cores together: see `lookup`)
                    for s in &sc.parsed {
                        ix.prefetch_dir(s.label, false);
                    }
                    for s in &sc.parsed {
                        ix.prefetch_bucket(s.label, false);
                    }
                    let ca = sc.window_cores.len() as u32;
                    for s in &sc.parsed {
                        let r = ix.occ_range(s.label, false);
                        let n = r.1 - r.0;
                        if n > 0 && n <= opt.occ_cap {
                            sc.window_cores.push((wa + s.start, s.end - s.start, r));
                        }
                    }
                    let c = (ca, sc.window_cores.len() as u32);
                    sc.windows.insert((o, wa, wb), c);
                    c
                }
            };
            // (the core with an occurrence nearest the diagonal, in steps of a doubling of the
            // distance from 64 bases on; among those the rarest)
            let mut best: Option<Anchor> = None;
            for &(q, len, r) in &sc.window_cores[ca as usize..cb as usize] {
                let n = r.1 - r.0;
                let (pos, _) = ix.occ(r, false);
                let want = diag + q as i64;
                let at = pos.partition_point(|&p| (p as i64) < want - opt.max_gap as i64);
                // (`stop`: only matches beyond that genome position, on the side searched. A
                // match on the near side of it is the read against genome that the piece
                // already holds, as where the read has more copies of a tandem repeat)
                let beyond = |p: u32| match stop {
                    Some(t) if right => p >= t,
                    Some(t) => p + len <= t,
                    None => true,
                };
                if let Some(&p) = pos[at..]
                    .iter()
                    .take_while(|&&p| p as i64 <= want + opt.max_gap as i64)
                    .filter(|&&p| beyond(p))
                    .min_by_key(|&&p| (p as i64 - want).abs())
                {
                    let far = ((p as i64 - want).unsigned_abs() / 64 + 1).ilog2();
                    if best.is_none_or(|b| (far, n) < b.0) {
                        best = Some(((far, n), (q, p, len)));
                    }
                }
            }
            if let Some((_, a)) = best {
                return Some(a);
            }
            off = if off < win { win } else { off * 2 };
        }
        None
    }

    /// [`Self::walk1`], and where it stops short of an end of the stretch, the same again from
    /// a seed match beyond the stop that lies near its diagonal, joined to it with the
    /// insertion or deletion between: one piece for all of the stretch that follows one line.
    #[allow(clippy::too_many_arguments)]
    fn walk(
        &self,
        sc: &mut DnaScratch,
        o: usize,
        (ia, ib): (u32, u32),
        q0: u32,
        p0: u32,
        len: u32,
        floor: i32,
        nested: bool,
    ) -> Piece {
        let p = self.walk1(sc, o, (ia, ib), q0, p0, len, floor);
        if (ib - ia) as i32 - sc.edit_cost * p.edits as i32 <= floor {
            return p;
        }
        self.reach(sc, o, (ia, ib), p, floor, nested, (true, true), false, false)
    }

    /// The part of [`Self::walk`] past the stops of piece `p`: to the right and to the left
    /// (`sides`), a seed match beyond the stop is extended from and joined to the piece.
    ///
    /// `far` is the longer search of [`Self::through`], for a piece whose read has other
    /// records beside it. It asks one thing, whether the line of the piece goes on by one
    /// gap, and so it passes over more: [`FAR_TRIES`] matches that lead nowhere, and a far
    /// side that lies past a stretch that read and genome both skip, which is no gap and
    /// earns no credit here. If nothing goes on by one gap, the first such far side of 256
    /// bases or more is taken after all, joined to the piece with the stretch between as
    /// an insertion beside a deletion: what stands between is then for `through` to weigh
    /// against the records that hold those bases now. That is done only where there are
    /// such records (`weighed`): toward read bases that no record holds nothing was placed
    /// to weigh against, and the stretch may be an inversion in place that would be lost
    /// in the gap.
    #[allow(clippy::too_many_arguments)]
    fn reach(
        &self,
        sc: &mut DnaScratch,
        o: usize,
        (ia, ib): (u32, u32),
        mut p: Piece,
        floor: i32,
        nested: bool,
        sides: (bool, bool),
        far: bool,
        weighed: bool,
    ) -> Piece {
        // A seed match past a stop is not always the continuation. Where the read has more or
        // fewer copies of a tandem repeat than the genome, the nearest match is often one of the
        // read's copies against a copy of the genome that the piece already holds: the
        // extension from it runs back into the piece and adds nothing. And a match that
        // extends for a few dozen bases is chance. Either is passed over, and a match is looked
        // for further out, a few times.
        let retries = self.opt.anchor_retries;
        let side = self.opt.anchor_side;
        let (mut from, mut fails) = (p.qb, 0u32);
        // (what the place can still become, were every base outside the piece to match: a
        // place that cannot reach the floor is not worth looking further for)
        let hopeless = |p: &Piece| (p.score + p.more).saturating_add((p.qa - ia + ib - p.qb) as i32) < floor;
        // (matches that led nowhere are counted in halves: see `FAR_TRIES`)
        let most = if far { FAR_TRIES } else { 2 * retries };
        // (`spare`: the piece joined to the first far side past a stretch that both skip,
        // while nothing has gone on by one gap since; taken once when the search ends)
        let mut spare: Option<Piece> = None;
        let mut spared = false;
        let mut turns = if sides.0 { 16 } else { 0 };
        while turns > 0 || spare.is_some() {
            if turns == 0 {
                (p, from, fails, turns, spared) = (spare.take().unwrap(), 0, 0, 16, true);
            }
            turns -= 1;
            if p.qb + 64 >= ib || hopeless(&p) {
                turns = 0;
                continue;
            }
            let Some((q1, p1, l1)) = self.reanchor(
                sc,
                o,
                (ia, ib),
                from.max(p.qb),
                p.te as i64 - p.qb as i64,
                true,
                side.then_some(p.te),
            ) else {
                turns = 0;
                continue;
            };
            let ry = (p.qb.saturating_sub(256).max(p.qa + 1).min(q1), ib);
            let y = self.walk1(sc, o, ry, q1, p1, l1, i32::MIN);
            let thin = retries > 0 && y.qb - y.qa < 100 && y.qb < ib;
            // Read and genome both skip a stretch: what the read has there may lie elsewhere or on
            // the other strand, so the two sides stay apart and the stretch is placed on its
            // own. What the line is worth beyond the stretch still counts for this place when
            // places are compared.
            // (a noisy stretch that can be aligned across is joined below like any gap)
            let joined = if thin { None } else { self.join(sc, &p, &y) };
            if self.opt.trace {
                eprintln!(
                    "      right of q={} t={}: anchor q={q1} t={p1} len={l1}; piece q[{},{}) t[{},{}) edits={}; joined={:?}",
                    p.qb,
                    p.te,
                    y.qa,
                    y.qb,
                    y.ts,
                    y.te,
                    y.edits,
                    joined.as_ref().map(|j| (j.qa, j.qb, j.edits, j.score))
                );
            }
            let open = joined
                .as_ref()
                .is_none_or(|j| skips(&j.ops) > skips(&p.ops) + skips(&y.ops));
            let skip = !thin && y.qa >= p.qb + 100 && y.ts >= p.te + 100 && open;
            if skip && !far {
                let pen = sc.edit_cost * (gap_cost(y.qa - p.qb) + gap_cost(y.ts - p.te)) as i32;
                let beyond = if nested {
                    y.score
                } else {
                    let c = self.walk(sc, o, (y.qa, ib), q1, p1, l1, i32::MIN, true);
                    c.score + c.more
                };
                p.more += (beyond - pen).max(0);
                break;
            }
            if skip && weighed && !spared && spare.is_none() && y.qb - y.qa >= 256 {
                spare = joined.clone();
            }
            match joined {
                Some(j) if !skip && j.qb > p.qb => {
                    p = j;
                    spare = None;
                }
                _ => {
                    fails += if far && thin { 1 } else { 2 };
                    from = from.max(y.qb).max(q1 + l1);
                    if fails > most {
                        turns = 0;
                    }
                }
            }
        }
        let (mut from, mut fails) = (p.qa, 0u32);
        let mut spare: Option<Piece> = None;
        let mut spared = false;
        let mut turns = if sides.1 { 16 } else { 0 };
        while turns > 0 || spare.is_some() {
            if turns == 0 {
                (p, from, fails, turns, spared) = (spare.take().unwrap(), u32::MAX, 0, 16, true);
            }
            turns -= 1;
            if p.qa < ia + 64 || hopeless(&p) {
                turns = 0;
                continue;
            }
            let Some((q1, p1, l1)) = self.reanchor(
                sc,
                o,
                (ia, ib),
                from.min(p.qa),
                p.ts as i64 - p.qa as i64,
                false,
                side.then_some(p.ts),
            ) else {
                turns = 0;
                continue;
            };
            let rx = (ia, (p.qa + 256).min(p.qb - 1).max(q1 + l1));
            let x = self.walk1(sc, o, rx, q1, p1, l1, i32::MIN);
            let thin = retries > 0 && x.qb - x.qa < 100 && x.qa > ia;
            let joined = if thin { None } else { self.join(sc, &x, &p) };
            if self.opt.trace {
                eprintln!(
                    "      left of q={} t={}: anchor q={q1} t={p1} len={l1}; piece q[{},{}) t[{},{}) edits={}; joined={:?}",
                    p.qa,
                    p.ts,
                    x.qa,
                    x.qb,
                    x.ts,
                    x.te,
                    x.edits,
                    joined.as_ref().map(|j| (j.qa, j.qb, j.edits, j.score))
                );
            }
            let open = joined
                .as_ref()
                .is_none_or(|j| skips(&j.ops) > skips(&p.ops) + skips(&x.ops));
            let skip = !thin && p.qa >= x.qb + 100 && p.ts >= x.te + 100 && open;
            if skip && !far {
                let pen = sc.edit_cost * (gap_cost(p.qa - x.qb) + gap_cost(p.ts - x.te)) as i32;
                let beyond = if nested {
                    x.score
                } else {
                    let c = self.walk(sc, o, (ia, x.qb), q1, p1, l1, i32::MIN, true);
                    c.score + c.more
                };
                p.more += (beyond - pen).max(0);
                break;
            }
            if skip && weighed && !spared && spare.is_none() && x.qb - x.qa >= 256 {
                spare = joined.clone();
            }
            match joined {
                Some(j) if !skip && j.qa < p.qa => {
                    p = j;
                    spare = None;
                }
                _ => {
                    fails += if far && thin { 1 } else { 2 };
                    from = from.min(x.qa).min(q1);
                    if fails > most {
                        turns = 0;
                    }
                }
            }
        }
        p
    }

    /// Place read stretch `[ra, rb)` (as sequenced): the vote, then an extension from each
    /// strong bin. `near`: an orientation and diagonal that is preferred when scores are close
    /// (the piece beside this stretch).
    fn place(
        &self,
        sc: &mut DnaScratch,
        len: u32,
        (ra, rb): (u32, u32),
        near: Option<(usize, i64)>,
        dense: bool,
    ) -> Option<Piece> {
        let opt = &self.opt;
        sc.votes.clear();
        sc.weight.clear();
        sc.weight.push(0);
        sc.voters.clear();
        sc.voters.push((0, 0, 0));
        let mut id = 0u32;
        let range = [(ra, rb), (len - rb, len - ra)];
        let mut cast = [0u32; 2];
        for o in 0..2 {
            cast[o] = self.gather(sc, o, range[o], dense, &mut id);
        }
        if sc.votes.is_empty() {
            return None;
        }
        sort_votes(&mut sc.votes, &mut sc.vtmp);
        if sc.marks.len() < id as usize / 64 + 1 {
            sc.marks.resize(id as usize / 64 + 1, 0);
        }
        // Bins with their distinct seeds; the strong ones only. A seed counts for the bin of
        // its diagonal and for the one before it, so the votes of a bin are those of its own
        // diagonals and those of the next bin's: two runs that lie one after the other in the
        // sorted list.
        sc.bins.clear();
        let mut top = 0;
        let short = len <= opt.short;
        let most = if sc.again {
            2
        } else if dense {
            opt.dense_candidates
        } else {
            opt.candidates
        };
        // The two strongest bins of each orientation (found only when they are used below).
        let mut lead = [[Bin::default(); 2]; 2];
        let leaders = dense && most >= 4;
        {
            let v = &sc.votes[..];
            let place = |i: usize| (v[i] >> VOTE_PLACE) as u32;
            // The runs of votes with one orientation and bin: (that place, where the run
            // starts, its seeds). A bin has at least the seeds of its own run, so the
            // strongest run says early which bins are too weak to keep, and the second
            // strongest run of an orientation which are weaker than its two leaders.
            let mut floor = [[0u32; 2]; 2];
            sc.runs.clear();
            let mut i = 0;
            while i < v.len() {
                let k = place(i);
                let (start, mut n, mut last) = (i, 0u32, 0u32);
                while i < v.len() && place(i) == k {
                    let id = vote_id(v[i]);
                    if id != last {
                        n += sc.weight[id as usize] as u32;
                        last = id;
                    }
                    i += 1;
                }
                sc.runs.push((k, start as u32, n));
                top = top.max(n);
                let f = &mut floor[(k >> 24) as usize];
                if n > f[0] {
                    *f = [n, f[0]];
                } else if n > f[1] {
                    f[1] = n;
                }
            }
            sc.runs.push((u32::MAX, v.len() as u32, 0));
            // (a bin is kept if it has an eighth of the seeds of the strongest so far; returns
            // the seeds of the second strongest of its orientation)
            let (bins, top) = (&mut sc.bins, &mut top);
            let mut bin = |n: u32, place: u32, lo: u32, hi: u32, top: &mut u32| {
                let b = Bin { n, place, lo, hi };
                if n * 8 >= *top {
                    *top = n.max(*top);
                    bins.push(b);
                }
                let l = &mut lead[(place >> 24) as usize];
                if n > l[0].n {
                    l[1] = l[0];
                    l[0] = b;
                } else if n > l[1].n {
                    l[1] = b;
                }
                l[1].n
            };
            // (the second strongest bin so far of the orientation at hand)
            let (mut second, mut o) = (0, 0);
            for r in 0..sc.runs.len() - 1 {
                let ((k, lo, n), (next, mid, n2)) = (sc.runs[r], sc.runs[r + 1]);
                if k >> 24 != o {
                    (second, o) = (0, k >> 24);
                }
                // Most runs of a read with a clear place are far too weak to matter, with
                // the next run's seeds and all: no bin of theirs is kept, and none can be
                // one of the two leaders.
                let most = n + if next == k + 1 { n2 } else { 0 };
                if most * 8 < *top && (!leaders || most <= second || most < floor[o as usize][1]) {
                    continue;
                }
                // (the bin before this run's, unless the run before was that bin's own)
                if r == 0 || sc.runs[r - 1].0 != k - 1 {
                    bin(n, k - 1, lo, mid, top);
                }
                if next != k + 1 {
                    second = bin(n, k, lo, mid, top);
                    continue;
                }
                let hi = sc.runs[r + 2].1;
                let (a, b) = (&v[lo as usize..mid as usize], &v[mid as usize..hi as usize]);
                let both = if a.len() == 1 && b.len() == 1 {
                    n + if vote_id(a[0]) != vote_id(b[0]) { n2 } else { 0 }
                } else if opt.weighted {
                    voters(a, b, &sc.weight)
                } else {
                    // (every seed counts one: each is marked in a row of bits, and the marks
                    // are counted; seeds vote in the order of their numbers, so the first and
                    // last votes of the two runs say where in the row the marks are)
                    let word = |v: u64| (vote_id(v) >> 6) as usize;
                    for &v in a.iter().chain(b) {
                        sc.marks[word(v)] |= 1 << (vote_id(v) & 63);
                    }
                    let first = word(a[0]).min(word(b[0]));
                    let last = word(a[a.len() - 1]).max(word(b[b.len() - 1]));
                    let mut seeds = 0;
                    for w in &mut sc.marks[first..=last] {
                        seeds += w.count_ones();
                        *w = 0;
                    }
                    seeds
                };
                second = bin(both, k, lo, hi, top);
            }
        }
        sc.bins.retain(|b| b.n * 8 >= top);
        let strong = sc.bins.len();
        // A read that is tried again as a noisy one is compared at its two strongest bins
        // only. Where the first try put it is a place that try preferred to those, after
        // looking at more: unless the second try looks there too, it can only confirm
        // itself. A read of a repeat with a partial copy elsewhere shows why: the rare cores
        // of the partial copy make its bin the strongest, the first try finds a full copy
        // among the many bins of equal votes, in parts that it has no allowance left to put
        // together, and the second try, with room for more edits, carries the partial copy
        // through most of the read and never meets the full one. So the bin of the first
        // try's best record is tried as well (the strongest bin along that record's line).
        let wanted = sc
            .first
            .filter(|_| sc.again && opt.first_place)
            .and_then(|(o, lo, hi)| {
                sc.bins
                    .iter()
                    .filter(|b| b.place >> 24 == o && (lo..=hi + 1).contains(&((b.place & 0xff_ffff) + 1)))
                    .max_by_key(|b| (b.n, std::cmp::Reverse(b.place)))
                    .copied()
            });
        // (only the first `MOST_BINS` are looked at, and what follows moves at most two of
        // them: the rest need not be sorted)
        let order = |b: &Bin| (std::cmp::Reverse(b.n), b.place);
        if strong > 2 * MOST_BINS {
            sc.bins.select_nth_unstable_by_key(MOST_BINS + 8, order);
            sc.bins[..MOST_BINS + 8].sort_unstable_by_key(order);
        } else {
            sc.bins.sort_unstable_by_key(order);
        }
        // A sample of the cores is trusted only when one place holds a good share of the seeds
        // that voted (see `sure` in `map_once`). When no bin does, every core will vote anyway,
        // and extensions from this vote would spend the read's allowance on places that the
        // full vote ranks low.
        if !dense
            && self.opt.skip_unsure
            && !sc
                .bins
                .iter()
                .any(|b| b.n >= 3 && b.n * 5 >= cast[(b.place >> 24) as usize] * 2)
        {
            sc.unsure = Some(cast);
            return None;
        }
        let mut tried: Vec<Piece> = Vec::new();
        let mut keys: Vec<u32> = Vec::new();
        // When every core voted, the two strongest bins of the weaker strand are tried among the
        // first, weak as they may be beside the other strand's: where one strand's seeds are
        // mostly too frequent to vote, as in some satellites, the place is among them.
        if dense && most >= 4 {
            let weak = (lead[1][0].n < lead[0][0].n) as usize;
            for (k, &b) in lead[weak].iter().enumerate() {
                if b.n >= 3 && !sc.bins.iter().take(most).any(|x| x.place == b.place) {
                    sc.bins.retain(|x| x.place != b.place);
                    sc.bins.insert((most - 2 + k).min(sc.bins.len()), b);
                }
            }
        }
        // (the first try's place comes right after the bins that are tried anyway)
        if let Some(b) = wanted
            && !sc.bins.iter().take(most).any(|x| x.place == b.place)
        {
            sc.bins.retain(|x| x.place != b.place);
            sc.bins.insert(most.min(sc.bins.len()), b);
        }
        let wanted = wanted.map(|b| b.place);
        // (bins past those looked at are untried as well; the strongest of them is the first)
        let mut untried = sc.bins.get(MOST_BINS).map_or(0, |b| b.n);
        let past = untried;
        // (the bins passed over, to tell afterwards which of them lie beside the place chosen)
        let mut skipped: Vec<(u32, u32, u32, u32)> = Vec::new();
        // (where in the sorted votes the bin of each place tried lies)
        let mut spans: Vec<(u32, u32)> = Vec::new();
        if opt.trace {
            eprintln!(
                "  place [{ra},{rb}) dense={dense} cast={cast:?} bins={strong} top={top} most={most} cells={} budget={} walks={}",
                sc.cells, sc.budget, sc.walks
            );
        }
        // (development: what became of a bin, with the place its diagonal starts at)
        let note = |b: &Bin, what: &str| {
            if opt.trace {
                let ix = &*self.index;
                let d = ((b.place & 0xff_ffff) as u64 * BIN as u64).saturating_sub(DIAG0);
                let d = d.min(ix.total_len() as u64 - 1) as u32;
                let (rid, pos) = ix.locate(d);
                eprintln!(
                    "    bin o={} {}:{} n={} {what}",
                    b.place >> 24,
                    ix.names()[rid],
                    pos,
                    b.n
                );
            }
        };
        if opt.trace {
            for b in sc.bins.iter().skip(MOST_BINS) {
                note(b, "past");
            }
        }
        for bi in 0..sc.bins.len().min(MOST_BINS) {
            let Bin {
                n,
                place: key,
                lo,
                hi,
            } = sc.bins[bi];
            let this = sc.bins[bi];
            // (a bin beside a stronger one is the same place)
            if keys.iter().any(|&k| k.abs_diff(key) <= 2) {
                note(&this, "beside");
                continue;
            }
            keys.push(key);
            let o = (key >> 24) as usize;
            // (past the two strongest, a bin must have real support: one seed in twenty of those
            // that voted. A long read from sequence the genome lacks has many bins of two or
            // three chance votes, and extending from each finds nothing; a short read has few
            // seeds, and each of its bins counts)
            if tried.len() >= 2 && n * 20 < cast[o] && wanted != Some(key) {
                untried = untried.max(n);
                skipped.push((key, n, lo, hi));
                note(&this, "weak");
                continue;
            }
            let poor = tried
                .iter()
                .all(|p: &Piece| p.edits * sc.poor > p.qb - p.qa || (p.qb - p.qa) * 2 < rb - ra);
            // (a bin with nearly the votes of the strongest is a copy as likely as it: copies are
            // tried while they last, since one that matches costs little and one that does not is
            // given up early)
            let twin = n * 5 >= top * 4 && tried.len() < opt.twins;
            // (a short read whose two best places are within a tenth of one another has
            // several copies: the remaining bins may hold a better one, and are cheap to try)
            let contest = short && !sc.again && tried.len() < opt.short_tries && {
                let mut top2 = [0i32; 2];
                for p in &tried {
                    let v = p.score + p.more;
                    if v > top2[0] {
                        top2 = [v, top2[0]];
                    } else if v > top2[1] {
                        top2[1] = v;
                    }
                }
                top2[1] > 0 && top2[1] * 10 >= top2[0] * 9
            };
            if tried.len() >= most
                && !(poor && !sc.again && tried.len() < 2 * opt.dense_candidates)
                && !twin
                && !contest
                && wanted != Some(key)
            {
                untried = untried.max(n);
                skipped.push((key, n, lo, hi));
                note(&this, "count");
                continue;
            }
            // The seed to extend from: one on the diagonal most of the bin's seeds share (a bin is
            // wide enough to hold several lines of a tandem repeat, a unit apart).
            let (q0, p0, sl) = {
                // (diagonal, then seed: a seed has one vote on a diagonal, so the order is one)
                let d = &mut sc.diags;
                d.clear();
                d.extend(sc.votes[lo as usize..hi as usize].iter().map(|&v| {
                    let diag = ((v >> VOTE_PLACE & 0xff_ffff) * BIN as u64) | (v & (BIN as u64 - 1));
                    diag << 29 | vote_id(v) as u64
                }));
                d.sort_unstable();
                let (mut best, mut lo) = ((0usize, 0usize), 0usize);
                for hi in 0..d.len() {
                    while (d[hi] >> 29) - (d[lo] >> 29) > 16 {
                        lo += 1;
                    }
                    if hi + 1 - lo > best.0 {
                        best = (hi + 1 - lo, (lo + hi) / 2);
                    }
                }
                let (diag, id) = (d[best.1] >> 29, d[best.1] & VOTE_ID);
                let (q, len, _) = sc.voters[id as usize];
                (q, (diag + q as u64 - DIAG0) as u32, len)
            };
            // (already inside an alignment made from another bin: the same place again)
            if tried
                .iter()
                .any(|p| p.o == o && p.qa <= q0 && q0 < p.qb && p.ts <= p0 && p0 < p.te)
            {
                note(&this, "inside");
                continue;
            }
            let most_walks = if sc.again {
                opt.max_walks / 4
            } else {
                opt.max_walks
            };
            if (sc.cells >= sc.budget || sc.walks >= most_walks) && !tried.is_empty() {
                untried = untried.max(n);
                skipped.push((key, n, lo, hi));
                note(&this, "budget");
                continue;
            }
            sc.walks += 1;
            // A place that cannot come near the best so far is given up early: within 15% of
            // its score, and within the lead in edits past which the mapping quality no longer
            // tells one rival from another (see `quality`: four standard errors of the edits,
            // and half as much again). The second bound is what keeps the rivals of a clean
            // place cheap: each stops after a few dozen edits.
            let floor = tried
                .iter()
                .max_by_key(|p| p.score + p.more)
                .map_or(i32::MIN, |p: &Piece| {
                    let b = p.score + p.more;
                    let lead = 8.0 + 4.0 * (2.0 * p.edits as f64 + 5.0).sqrt();
                    let near = if opt.rival_lead > 0.0 {
                        b - (sc.edit_cost as f64 * lead * opt.rival_lead) as i32
                    } else {
                        i32::MIN
                    };
                    (b - b / 7).max(near)
                });
            let mut p = self.walk(sc, o, range[o], q0, p0, sl, floor, false);
            p.votes = n;
            p.cast = cast[o];
            if opt.trace {
                let ix = &*self.index;
                let (rid, pos) = ix.locate(p.ts);
                note(&this, "tried");
                eprintln!(
                    "    walk o={} {}:{}-{} q[{},{}) votes={} edits={} score={} more={} floor={} cells={}",
                    p.o,
                    ix.names()[rid],
                    pos,
                    pos + (p.te - p.ts),
                    p.qa,
                    p.qb,
                    p.votes,
                    p.edits,
                    p.score,
                    p.more,
                    floor,
                    sc.cells
                );
            }
            tried.push(p);
            spans.push((lo, hi));
        }
        // The best by score; a piece on the neighbor's diagonal wins when close.
        let lean = |p: &Piece| -> i32 {
            let d = p.ts as i64 - p.qa as i64;
            match near {
                Some((o, nd)) if o == p.o && (d - nd).abs() <= opt.max_gap as i64 => {
                    p.score + p.more + p.score / 8
                }
                _ => p.score + p.more,
            }
        };
        // (of two places with one score, the one with fewer edits: its gaps are shorter)
        let bi = (0..tried.len()).max_by_key(|&x| (lean(&tried[x]), std::cmp::Reverse(tried[x].edits)))?;
        // (an alignment that holds another part of the read, with under half of the shorter of
        // the two in common: see `DnaHit::rival_over`)
        let span = |p: &Piece| {
            if p.o == 0 {
                (p.qa, p.qb)
            } else {
                (len - p.qb, len - p.qa)
            }
        };
        let (ba, bb) = span(&tried[bi]);
        let apart = |p: &Piece| {
            let (a, b) = span(p);
            let common = b.min(bb).saturating_sub(a.max(ba));
            common * 2 < (b - a).min(bb - ba)
        };
        // The same alignment found twice is no rival of itself. Where the read has a long
        // insertion or deletion, the seeds of its two sides vote in different bins, and the
        // extension from one bin may stop at the gap while the one from the other gets
        // across: the two then end (or start) at the same base of read and genome, and are
        // one place, with the votes of the stronger bin. (Lines of a tandem repeat a unit
        // apart share no such point, and stay rivals.)
        let twin = |p: &Piece| {
            let b = &tried[bi];
            opt.twin_places
                && p.o == b.o
                && ((p.qb == b.qb && p.te == b.te) || (p.qa == b.qa && p.ts == b.ts))
        };
        let twin_votes = tried
            .iter()
            .filter(|p| twin(p))
            .map(|p| p.votes)
            .max()
            .unwrap_or(0);
        // (scores are compared with what each line is worth past stretches it skips)
        let others = || {
            tried
                .iter()
                .enumerate()
                .filter(|&(x, p)| x != bi && !twin(p))
                .map(|(_, p)| p)
        };
        let rival = others().map(|p| p.score + p.more).max().unwrap_or(0);
        let rival_over = others()
            .filter(|p| !apart(p))
            .map(|p| p.score + p.more)
            .max()
            .unwrap_or(0);
        // The lead over the rivals counted in unmatched read bases (see `DnaHit::edit_lead`),
        // against the rivals that hold about as much of the read as the best place does (within
        // a tenth of its length): a shorter or longer alignment differs by the part it leaves
        // out or takes in, which the score weighs and this count does not.
        let unmatched = |p: &Piece| {
            let long: u32 = p
                .ops
                .iter()
                .filter(|c| *c & 15 == D)
                .map(|c| (c >> 4).saturating_sub(50))
                .sum();
            (p.edits - long + (rb - ra) - (p.qb - p.qa)) as i32
        };
        let edit_lead = if tried.len() > 1 {
            let b = &tried[bi];
            let (whole, held) = (b.score + b.more, b.qb - b.qa);
            let mine = unmatched(b);
            others()
                .filter(|p| !apart(p) && (p.score + p.more) * 4 >= whole)
                .filter(|p| (p.qb - p.qa).abs_diff(held) * 10 <= held)
                .map(|p| unmatched(p) - mine)
                .min()
        } else {
            None
        };
        // (a piece that holds another part of the read further along the same line, within
        // the longest gap: the other side of a long gap, or of a stretch that both skip)
        let max_gap = opt.max_gap;
        let follows = move |p: &Piece, b: &Piece| {
            let (x, y) = if p.qa < b.qa { (p, b) } else { (b, p) };
            let apart = x.qb.min(y.qb).saturating_sub(y.qa) * 2 <= (x.qb - x.qa).min(y.qb - y.qa);
            p.o == b.o && apart && y.ts >= x.te && y.ts - x.te <= max_gap
        };
        let entry = |p: &Piece, b: &Piece, rival: i32, votes: u32| Apart {
            o: p.o,
            ts: p.ts,
            te: p.te,
            qa: p.qa,
            qb: p.qb,
            rival,
            votes,
            line: follows(p, b) && self.index.locate(p.ts).0 == self.index.locate(b.ts).0,
        };
        // (the score of each for now; as it stands beside the piece once that is known)
        let apart_places: Vec<Apart> = others()
            .filter(|p| apart(p) && p.score + p.more > rival_over)
            .map(|p| entry(p, &tried[bi], p.score + p.more, 0))
            .collect();
        let tries = tried.len() as u32;
        let mut best = tried.swap_remove(bi);
        best.tries = tries;
        best.apart = apart_places;
        best.edit_lead = edit_lead;
        best.votes = best.votes.max(twin_votes);
        let (lo, hi) = spans.swap_remove(bi);
        // Which of the other places are this one again, when votes are compared. An alignment
        // that overlaps the best on the genome would have put the read at the same place; one
        // that holds another part of the read and lies along the same line within the longest
        // gap continues it (the two sides of a long insertion or deletion vote in different
        // bins). The votes of neither say that the read may belong elsewhere, and likewise
        // those of a bin not tried whose diagonal is nearer to the best alignment's than that
        // alignment is long. (The score of such an alignment still counts as a rival's: where
        // lines a repeat unit apart score alike, the read lies in a repeat, and reads of
        // repeats are the ones that other places claim.)
        let same_place = |p: &Piece| {
            if p.o != best.o || self.index.locate(p.ts).0 != self.index.locate(best.ts).0 {
                return false;
            }
            if p.ts < best.te && best.ts < p.te {
                return true;
            }
            follows(p, &best)
        };
        let beside = |key: u32| {
            let d = (key & 0xff_ffff) as i64 * BIN;
            let (d0, d1) = (
                best.ts as i64 - best.qa as i64 + DIAG0 as i64,
                best.te as i64 - best.qb as i64 + DIAG0 as i64,
            );
            let off = if d < d0.min(d1) {
                d0.min(d1) - d
            } else {
                (d + BIN - d0.max(d1)).max(0)
            };
            (key >> 24) as usize == best.o && off < (best.te - best.ts) as i64
        };
        let untried_far = skipped
            .iter()
            .filter(|&&(key, ..)| !beside(key))
            .map(|&(_, n, ..)| n)
            .max()
            .unwrap_or(0)
            .max(past);
        // (the seeds of a bin that lie in the part of the read that the best alignment holds:
        // the others vote for a place of another part of the read)
        let within = |key: u32, n: u32, lo: u32, hi: u32| {
            let reverse = key >> 24 == 1;
            let (mut seeds, mut last) = (0u32, 0u32);
            for &v in &sc.votes[lo as usize..hi as usize] {
                let id = vote_id(v);
                if id != last {
                    last = id;
                    let (q, l, _) = sc.voters[id as usize];
                    let mid = if reverse { len - q - l / 2 } else { q + l / 2 };
                    seeds += (ba <= mid && mid < bb) as u32;
                }
            }
            seeds.min(n)
        };
        let untried_over = skipped
            .iter()
            .filter(|&&(key, ..)| !beside(key))
            .map(|&(key, n, lo, hi)| within(key, n, lo, hi))
            .max()
            .unwrap_or(0)
            .max(past);
        let second_over = tried
            .iter()
            .filter(|p| !same_place(p) && !apart(p))
            .map(|p| p.votes)
            .max()
            .unwrap_or(0)
            .max(untried_over);
        let second_far = tried
            .iter()
            .filter(|p| !same_place(p))
            .map(|p| p.votes)
            .max()
            .unwrap_or(0)
            .max(untried_far);
        let more: Vec<Apart> = tried
            .iter()
            .filter(|p| !same_place(p) && apart(p) && p.votes > second_over)
            .map(|p| entry(p, &best, 0, p.votes))
            .collect();
        for m in more {
            match best
                .apart
                .iter_mut()
                .find(|e| (e.o, e.ts, e.te, e.qa) == (m.o, m.ts, m.te, m.qa))
            {
                Some(e) => e.votes = m.votes,
                None => best.apart.push(m),
            }
        }
        // (the bins elsewhere that were passed over with at least four fifths of this one's
        // votes. Of the bins past those looked at, a place has two as a rule, since a seed
        // counts for its bin and the one before)
        let peer = |n: u32| n * 5 >= best.votes * 4;
        best.peers = skipped
            .iter()
            .filter(|&&(key, n, ..)| peer(n) && !beside(key))
            .count() as u32
            + sc.bins
                .iter()
                .skip(MOST_BINS)
                .filter(|b| peer(b.n) && !beside(b.place))
                .count()
                .div_ceil(2) as u32;
        (best.untried_far, best.second_far) = (untried_far, second_far);
        (best.second_over, best.untried_over) = (second_over, untried_over);
        // What the vote alone says about other places: the strongest other bin, tried or
        // not, and how rare the seeds of this one are.
        best.second = tried.iter().map(|p| p.votes).max().unwrap_or(0).max(untried);
        best.min_occ = u32::MAX;
        let mut last = 0;
        for &v in &sc.votes[lo as usize..hi as usize] {
            let id = vote_id(v);
            if id != last {
                last = id;
                let n = sc.voters[id as usize].2;
                best.unique += (n == 1) as u32;
                best.min_occ = best.min_occ.min(n);
            }
        }
        let whole = best.score + best.more;
        // (a place that reaches under a quarter of this one's score is no rival: a repeat
        // inside the read, or a seed match that extended nowhere)
        best.close = tried
            .iter()
            .filter(|p| (p.score + p.more) * 20 >= whole * 19)
            .count() as u32;
        // (the rival's score as it stands beside this piece alone)
        let alone = best.score;
        let beside = move |rival: i32| {
            if rival > 0 && rival * 4 >= whole {
                (alone - (whole - rival)).max(1)
            } else {
                0
            }
        };
        (best.rival, best.rival_over) = (beside(rival), beside(rival_over));
        for e in best.apart.iter_mut() {
            e.rival = beside(e.rival);
        }
        (best.placed, best.credit) = (best.score, best.more);
        best.untried = untried;
        // The votes of a place found after the sample of cores was unsure are counted on the
        // sample's scale: with every core voting, a place leads another by a few seeds on
        // chance alone, and the sample has already said that the read has no clear place.
        if let (true, true, Some(sample)) = (dense, opt.sample_scale, sc.unsure) {
            let (a, b) = (sample[best.o] as u64, cast[best.o].max(1) as u64);
            if a < b {
                let scale = |v: u32| (v as u64 * a / b) as u32;
                best.votes = scale(best.votes);
                best.second = scale(best.second);
                best.untried = scale(best.untried);
                best.second_far = scale(best.second_far);
                best.second_over = scale(best.second_over);
                best.untried_over = scale(best.untried_over);
                best.untried_far = scale(best.untried_far);
                best.cast = scale(best.cast);
                for e in best.apart.iter_mut() {
                    e.votes = scale(e.votes);
                }
            }
        }
        // (a floor on what is reported: a hundred aligned bases, or most of a stretch shorter
        // than that; a lone seed match is not an alignment)
        let need = 100.min((rb - ra) * 4 / 5);
        (best.qb - best.qa >= need && best.score >= need as i32 / 2).then_some(best)
    }

    /// Write the mapping qualities of a read's records again for a sample of divergence
    /// `sample` (see [`DnaOptions::divergence`]), and drop the records that are not written:
    /// what [`Self::map`] would have returned with that setting, for records mapped with
    /// [`DnaScratch::set_pending`]. `qlen`: the read's length.
    pub fn requalify(&self, hits: &mut Vec<DnaHit>, qlen: u32, sample: f32) {
        for h in hits.iter_mut() {
            h.mapq = quality_with(h, qlen, sample, self.opt.doubts());
        }
        prune(hits, self.opt.short_record, self.opt.max_gap);
    }

    /// Map one read: its records, the primary first.
    pub fn map(&self, read: &[u8], sc: &mut DnaScratch) -> Vec<DnaHit> {
        self.map_with_qualities(read, None, sc)
    }

    /// The costs for a read whose bases are wrong at rate `error` (as its base qualities say).
    /// An accurate read is extended only through sequence that agrees closely, which is what
    /// makes a wrong place fail fast. A noisy read needs more room: an extension through it
    /// must not stop at its own errors, and an edit must cost little enough that its true
    /// place still scores above nothing.
    fn tune(&self, sc: &mut DnaScratch, error: f64) {
        let drop = ((1.0 / (3.0 * error.max(1e-4))) as i32).clamp(3, self.opt.drop_cost.max(3));
        sc.drop_cost = drop;
        sc.edit_cost = (drop / 2).clamp(1, self.opt.edit_cost);
        sc.poor = (self.opt.poor as i32).min(drop * 3 / 2).max(3) as u32;
    }

    /// [`Self::map`] with the read's base qualities (Phred+33), which say how noisy it is.
    pub fn map_with_qualities(&self, read: &[u8], qual: Option<&[u8]>, sc: &mut DnaScratch) -> Vec<DnaHit> {
        let mut hits = self.map_tries(read, qual, sc);
        // (while the sample's divergence is being measured, the mapping qualities are not
        // final: `requalify` writes them and drops what is to be dropped)
        if !sc.pending {
            prune(&mut hits, self.opt.short_record, self.opt.max_gap);
        }
        hits
    }

    /// The read's records from the first try, or from a second as a noisy read.
    fn map_tries(&self, read: &[u8], qual: Option<&[u8]>, sc: &mut DnaScratch) -> Vec<DnaHit> {
        let error = match qual.filter(|q| q.len() == read.len() && !q.is_empty()) {
            Some(q) => {
                static P: std::sync::LazyLock<[f64; 256]> = std::sync::LazyLock::new(|| {
                    std::array::from_fn(|c| 10f64.powf(-((c as f64 - 33.0).max(0.0)) / 10.0))
                });
                // (how often each quality occurs, then one product per quality: a sum over
                // the bases one after the other waits for each addition before the next)
                // (eight counters in turn: runs of one quality are common, and a counter that is
                // raised again at once waits for its own last value)
                let mut count = [[0u32; 256]; 8];
                let (eight, rest) = q.as_chunks::<8>();
                for c in eight {
                    for k in 0..8 {
                        count[k][c[k] as usize] += 1;
                    }
                }
                for &c in rest {
                    count[0][c as usize] += 1;
                }
                let total = |c: usize| count.iter().map(|t| t[c] as u64).sum::<u64>();
                // (one quality at every base is a placeholder, as files converted from
                // FASTA carry: it says nothing about the read)
                if (0..256).any(|c| total(c) == q.len() as u64) {
                    0.0
                } else {
                    (0..256).map(|c| total(c) as f64 * P[c]).sum::<f64>() / q.len() as f64
                }
            }
            None => 0.0,
        };
        // (every quality gives a positive error, so zero means none)
        sc.qual_error = (error > 0.0).then_some(error);
        self.tune(sc, error);
        sc.error = if error > 0.0 {
            error as f32
        } else {
            self.opt.typical_error
        };
        sc.asked.clear();
        sc.kept.clear();
        sc.windows.clear();
        sc.window_cores.clear();
        sc.held = 0;
        sc.alone = 0;
        let hits = self.map_once(read, sc);
        // (without what the first record gained in the second look toward bases that no
        // record held: the second try is made, and weighed, as it was before that look)
        let placed = hits.first().map_or(0, |h| (h.qe - h.qs).min(sc.held));
        let alone = sc.alone as u64;
        // (a read that places for under half its length may be noisier than its qualities say;
        // an end that was aligned and then clipped is an adapter, not noise)
        if sc.held as usize * 2 >= read.len() || sc.drop_cost <= 3 || !self.opt.retry_noisy {
            return hits;
        }
        self.tune(sc, 0.2);
        sc.again = true;
        // (the diagonals of the first try's best record at its two ends, as the vote bins them)
        sc.first = hits.first().map(|h| {
            let (len, at) = (
                read.len() as u64,
                self.index.offsets()[h.rid as usize] as u64 + DIAG0,
            );
            let (qa, qb) = if h.reverse {
                (len - h.qe as u64, len - h.qs as u64)
            } else {
                (h.qs as u64, h.qe as u64)
            };
            let (a, b) = (at + h.ts as u64 - qa, at + h.te as u64 - qb);
            let bin = |d: u64| (d / BIN as u64) as u32;
            (h.reverse as u32, bin(a.min(b)), bin(a.max(b)))
        });
        let again = self.map_once(read, sc);
        sc.again = false;
        sc.first = None;
        // (the read bases in any record)
        let cover = |hits: &[DnaHit]| {
            let mut spans: Vec<(u32, u32)> = hits.iter().map(|h| (h.qs, h.qe)).collect();
            spans.sort_unstable();
            let (mut bases, mut end) = (0u64, 0);
            for (a, b) in spans {
                bases += b.saturating_sub(a.max(end)) as u64;
                end = end.max(b);
            }
            bases
        };
        // The second try stands if its first record holds more of the read, unless it gains
        // less there than it loses of what the first try had placed in other records: the
        // second try looks at few places, and a read of several parts that each align well is
        // not a noisy read.
        let gain = again.first().map_or(0, |h| h.qe - h.qs).saturating_sub(placed) as u64;
        let loss = cover(&hits).saturating_sub(alone + cover(&again));
        if self.opt.trace {
            eprintln!("  second try: gain={gain} loss={loss}");
        }
        if gain > 0 && (!self.opt.retry_by_cover || gain >= loss) {
            again
        } else {
            hits
        }
    }

    fn map_once(&self, read: &[u8], sc: &mut DnaScratch) -> Vec<DnaHit> {
        let opt = &self.opt;
        let len = read.len() as u32;
        if len < 50 || !self.prepare(read, sc) {
            return Vec::new();
        }
        if opt.trace {
            eprintln!(
                " try again={} edit_cost={} drop_cost={}",
                sc.again, sc.edit_cost, sc.drop_cost
            );
        }
        let mut pieces = std::mem::take(&mut sc.pieces);
        pieces.clear();
        // Stretches of the read still to place, as sequenced, with the piece beside each.
        let mut todo: Vec<Todo> = vec![((0, len), None)];
        sc.walks = 0;
        sc.places = 0;
        sc.cells = 0;
        // (a noisy read needs more cells for the same bases: they grow with the square of the
        // edits a piece takes)
        let noise = if sc.again {
            1
        } else {
            (8 / sc.drop_cost.clamp(1, 8)) as u64
        };
        sc.budget = opt.cells_per_base * noise * noise * len as u64 + 100_000;
        // (a long read has room for more parts: one more place and record for every `per_place`
        // bases past `long_read`)
        let room = len
            .saturating_sub(opt.long_read)
            .checked_div(opt.per_place)
            .unwrap_or(0);
        while let Some((r, near)) = todo.pop() {
            if pieces.len() >= opt.max_records + room as usize || sc.places >= opt.max_places + room {
                break;
            }
            sc.places += 1;
            // Sparse first; a stretch that finds no place, or one that holds for under half of
            // it, is tried again with all of its cores. (All cores of a short read vote in
            // either case: it is placed once, the second way.)
            sc.unsure = None;
            let mut got = if len <= opt.short {
                None
            } else {
                self.place(sc, len, r, near, false)
            };
            let sure = |p: &Piece| {
                (p.qb - p.qa) * 2 >= r.1 - r.0
                    && p.votes >= if opt.weighted { 32 } else { 3 }
                    && p.votes * 5 >= p.cast * 2
                    && p.untried == 0
                    && p.rival * 2 < p.score
            };
            if !got.as_ref().is_some_and(sure) {
                let again = self.place(sc, len, r, near, true);
                sc.unsure = None;
                if again.as_ref().map_or(0, |p| p.score) > got.as_ref().map_or(0, |p| p.score) {
                    got = again;
                }
            }
            if opt.trace {
                match &got {
                    Some(p) => {
                        let (rid, pos) = self.index.locate(p.ts);
                        eprintln!(
                            "  placed [{},{}): o={} {}:{}-{} q[{},{}) score={} more={} rival={} rival_over={} apart={}",
                            r.0,
                            r.1,
                            p.o,
                            self.index.names()[rid],
                            pos,
                            pos + (p.te - p.ts),
                            p.qa,
                            p.qb,
                            p.score,
                            p.more,
                            p.rival,
                            p.rival_over,
                            p.apart.len()
                        );
                    }
                    None => eprintln!("  placed [{},{}): nothing", r.0, r.1),
                }
            }
            let Some(p) = got else { continue };
            let first = pieces.is_empty();
            let (mut lo, mut hi) = (u32::MAX, 0u32);
            let mut ends: [Option<(usize, i64)>; 2] = [None, None];
            for p in [p] {
                let aligned = p.qb - p.qa;
                // (a piece beside another must stand on its own: long enough and mostly matching.
                // A long insertion or deletion inside it is one difference, not its length in
                // edits: gaps count as they do in a score)
                let differences = if opt.gaps_as_events {
                    p.ops
                        .iter()
                        .map(|c| {
                            if c & 15 == X {
                                c >> 4
                            } else if c & 15 == M {
                                0
                            } else {
                                place_gap(c >> 4)
                            }
                        })
                        .sum()
                } else {
                    p.edits
                };
                if !first && (aligned < opt.min_rest.min(80) || differences * sc.poor.min(5) > aligned) {
                    continue;
                }
                let (qs, qe) = if p.o == 0 {
                    (p.qa, p.qb)
                } else {
                    (len - p.qb, len - p.qa)
                };
                // (orientation and diagonal of the piece seen from each side, in its own orientation)
                let d = p.ts as i64 - p.qa as i64;
                let de = p.te as i64 - p.qb as i64;
                let (dl, dr) = if p.o == 0 { (d, de) } else { (de, d) };
                if qs < lo {
                    lo = qs;
                    ends[0] = Some((p.o, dl));
                }
                if qe > hi {
                    hi = qe;
                    ends[1] = Some((p.o, dr));
                }
                pieces.push(p);
            }
            if hi == 0 {
                continue;
            }
            // (an unaligned end of the read is mostly adapter or a noisy tail: it is placed on
            // its own only if it is long; a stretch between two pieces from a hundred bases)
            let need = |a: u32, b: u32| {
                if a == 0 || b == len {
                    opt.min_end_rest
                } else {
                    opt.min_rest
                }
            };
            if lo - r.0 >= need(r.0, lo) {
                todo.push(((r.0, lo), ends[0]));
            }
            if r.1 - hi >= need(hi, r.1) {
                todo.push(((hi, r.1), ends[1]));
            }
        }
        let hits = self.finish(sc, len, &mut pieces);
        sc.pieces = pieces;
        if opt.trace {
            for h in &hits {
                eprintln!(
                    "  record again={} {}:{}-{} {} q[{},{}) score={} rival={} rival_over={} mapq={}",
                    sc.again,
                    self.index.names()[h.rid as usize],
                    h.ts,
                    h.te,
                    if h.reverse { '-' } else { '+' },
                    h.qs,
                    h.qe,
                    h.score,
                    h.rival,
                    h.rival_over,
                    h.mapq
                );
            }
        }
        hits
    }

    /// `x` and then `y` (in the order of their orientation) as one piece, with the insertion or
    /// deletion between them, if `y` continues `x` on the same strand of the same sequence.
    fn join(&self, sc: &mut DnaScratch, x: &Piece, y: &Piece) -> Option<Piece> {
        let ix = &*self.index;
        let opt = &self.opt;
        let same = x.o == y.o && ix.locate(x.ts).0 == ix.locate(y.ts).0;
        let slack = 2 * PIECE as i64;
        let gq = y.qa as i64 - x.qb as i64;
        let gt = y.ts as i64 - x.te as i64;
        // Where the read has more copies of a tandem repeat than the genome, the piece past
        // them was extended back through the read's further copies along the genome's own:
        // it begins on genome that `x` holds, by more than the slack that two extensions
        // meeting are given. As one record the further copies are an insertion: `y` loses
        // the genome that `x` holds, and the read bases it had there. That is one record
        // for one event, as a read through a long insertion of any other sequence gets;
        // but by the score the two records hold more of the read than the one, so this is
        // a convention and is off unless asked for. The far side must be worth more than
        // the gap, and one that lies whole on genome that `x` holds is the same stretch
        // of the genome once more and no continuation.
        let copies = opt.more_copies && gt < -slack;
        if !(same
            && y.ts > x.ts
            && y.qa > x.qa
            && gq >= -slack
            && (gt >= -slack || copies)
            && gq <= opt.max_gap as i64
            && gt <= opt.max_gap as i64)
        {
            return None;
        }
        // Take from the start of `y` what overlaps `x` on the read or on the genome.
        let (mut yq, mut yt) = (y.qa, y.ts);
        let mut rest: Vec<u32> = Vec::with_capacity(y.ops.len());
        let mut k = 0;
        while k < y.ops.len() && (yq < x.qb || yt < x.te) {
            let (l, op) = (y.ops[k] >> 4, y.ops[k] & 15);
            match op {
                M | X => {
                    let need = (x.qb.saturating_sub(yq)).max(x.te.saturating_sub(yt)).min(l);
                    yq += need;
                    yt += need;
                    if need < l {
                        rest.push((l - need) << 4 | op);
                    }
                }
                I => yq += l,
                _ => yt += l,
            }
            k += 1;
        }
        if yq < x.qb || yt < x.te {
            // nothing of `y` is left
            if copies && opt.trace {
                eprintln!("      more copies: nothing left of the far side");
            }
            return (!copies).then(|| x.clone());
        }
        rest.extend_from_slice(&y.ops[k..]);
        let (gq, gt) = (yq - x.qb, yt - x.te);
        if copies && gq > opt.max_gap {
            return None;
        }
        let mut ops = x.ops.clone();
        // What lies between: aligned when both sides are short, else an insertion and a deletion.
        let mut closed = false;
        // (what lies between is aligned if it can be with edits in at most 35% of its bases: a
        // noisy stretch of the read does that, the other strand or other sequence does not)
        // (a long stretch at up to 15%: the search costs the square of the edits)
        let between = gq.max(gt) as usize;
        let cap = if gq.min(gt) < 100 {
            // (a short stretch on one side is no inversion or foreign piece: any alignment of
            // it is better than a gap on each side)
            300
        } else if between <= 300 {
            between * 35 / 100 + 10
        } else {
            (between * 15 / 100).max(115)
        };
        if gq > 0
            && gt > 0
            && gq <= 1000
            && gt <= 1000
            && (gq.min(gt) < 100 || gq.abs_diff(gt) as usize <= cap)
        {
            let mut part = Vec::new();
            let fit = sc.cells < sc.budget
                && self
                    .align(
                        sc,
                        x.o,
                        (x.qb, gq as usize),
                        (x.te, gt as usize),
                        false,
                        End::Both,
                        cap,
                        &mut part,
                    )
                    .is_some();
            // (what joins two pieces is charged a quarter: it is what a variant costs, and a read
            // with a few variants must not run out before one that fits nowhere does)
            sc.cells += sc.charge / 4;
            if fit {
                for &c in &part {
                    push(&mut ops, c >> 4, c & 15);
                }
                closed = true;
            }
        }
        if !closed {
            push(&mut ops, gq, I);
            push(&mut ops, gt, D);
        }
        for &c in &rest {
            push(&mut ops, c >> 4, c & 15);
        }
        let edits = edits_of(&ops);
        let score = score_of(&ops, sc.edit_cost);
        if copies && score <= x.score.max(y.score) {
            if opt.trace {
                eprintln!(
                    "      more copies: insertion={gq} score={score} of {} and {}: not joined",
                    x.score, y.score
                );
            }
            return None;
        }
        if copies && opt.trace {
            eprintln!(
                "      more copies: insertion={gq} score={score} of {} and {}: joined",
                x.score, y.score
            );
        }
        Some(Piece {
            o: x.o,
            qa: x.qa,
            qb: y.qb,
            ts: x.ts,
            te: y.te,
            score,
            ops,
            edits,
            votes: x.votes.max(y.votes),
            rival: if x.score >= y.score { x.rival } else { y.rival },
            cast: x.cast.max(y.cast),
            untried: x.untried.max(y.untried),
            close: x.close.max(y.close),
            second: if x.score >= y.score { x.second } else { y.second },
            unique: if x.score >= y.score { x.unique } else { y.unique },
            min_occ: if x.score >= y.score { x.min_occ } else { y.min_occ },
            second_far: if x.score >= y.score {
                x.second_far
            } else {
                y.second_far
            },
            untried_far: x.untried_far.max(y.untried_far),
            rival_over: if x.score >= y.score {
                x.rival_over
            } else {
                y.rival_over
            },
            second_over: if x.score >= y.score {
                x.second_over
            } else {
                y.second_over
            },
            untried_over: x.untried_over.max(y.untried_over),
            edit_lead: if x.score >= y.score {
                x.edit_lead
            } else {
                y.edit_lead
            },
            peers: if x.score >= y.score { x.peers } else { y.peers },
            tries: if x.score >= y.score { x.tries } else { y.tries },
            more: x.more + y.more,
            placed: if x.score >= y.score { x.placed } else { y.placed },
            credit: if x.score >= y.score { x.credit } else { y.credit },
            // (the rival of the stronger piece stands for both. A tie of the weaker piece is
            // kept beside it: its stretch has a copy as good elsewhere, and the stronger
            // piece may have one that was not tried)
            tied: {
                let tie = |p: &Piece, rival: i32| rival > 0 && p.placed - rival <= sc.edit_cost;
                let other = if x.score >= y.score { y } else { x };
                [
                    x.tied[0] || y.tied[0] || tie(other, other.rival),
                    x.tied[1] || y.tied[1] || tie(other, other.rival_over),
                ]
            },
            alone: x.alone + y.alone,
            late: x.late + y.late,
            apart: if x.score >= y.score {
                x.apart.clone()
            } else {
                y.apart.clone()
            },
        })
    }

    /// A second look at a read that fell into several records `out` (in the order of the
    /// read): each is tried on along its own line through the read bases that the records
    /// beside it hold, and stands in for them where it explains those bases as well.
    ///
    /// An extension stops where the read stops matching and looks a few times for a seed
    /// match past the stop. Where the read has a long insertion in a repeat, or sequence
    /// that the genome lacks with chance matches in it, that search gives up although the
    /// line goes on. The rest of the read is then placed again, and a copy elsewhere that
    /// happens to hold more of the read in one stretch than either side of the stop does
    /// takes the read: it is reported split between two places, the larger part on the
    /// copy. Once the records are made the question can be put again, with a longer search
    /// (`far` in [`Self::reach`]), because now there is something to compare the answer
    /// with: what the other records make of the same read bases.
    ///
    /// The record as extended replaces the records it runs into when three things hold. It
    /// holds each of them whole (but for an end shorter than a stretch that is placed on
    /// its own), and none is on the other strand within its own span on the genome: that
    /// is an inversion in place, and stays. By score, it makes of the bases it gained at
    /// least what those records made of them, less the cost of the longest gap for each
    /// record replaced: a break in a read is no likelier than a long gap in a record. (So
    /// two records along one line, with a stretch between them that read and genome both
    /// skip, become one when what was placed of that stretch is worth less than the breaks
    /// around it.) And
    /// it differs from the genome there in no more places than they do, with a gap counted
    /// once and each of those records once more for its break: this is what keeps a line
    /// that crosses to a later stretch by one long insertion from taking the place of a
    /// record that fits the bases between.
    ///
    /// Two more things are tried the same way and weighed by the same rule. A record
    /// further along the line, with another record between, is the far side found
    /// already: it was placed on its own, and the join of neighbours passed it over
    /// because of the record between. And toward read bases that no record holds (an end
    /// of the read long enough to be placed on its own) the search is made as well, in the
    /// first try of a read: the rest of a read can go unplaced because the placements
    /// spent all the read had on other places, although its line goes on by one gap.
    ///
    /// What the mapping quality is made from comes from the strongest record that went
    /// into the new one along its line. A record replaced that lay elsewhere is a rival:
    /// it was a place for a part of the same bases. Where it was the stronger, the
    /// comparison of the first placement is made again with the line now whole, and the
    /// lead is the lead over it; where the piece was the stronger, its lead stands, up to
    /// the lead over the record replaced.
    fn through(&self, sc: &mut DnaScratch, len: u32, out: &mut Vec<Piece>) {
        // (not in the second try of a read as a noisy one: at its costs any stretch of
        // the read gains along any line)
        let ends = self.opt.through_ends && !sc.again;
        if out.len() < 2 && !ends {
            return;
        }
        if ends {
            // (cells of its own, a quarter of what the placements may spend: they search
            // for places, and a read with many spends all it has on them; this search goes
            // only along a line that is the read's already)
            sc.budget = sc.budget.max(sc.cells + self.opt.cells_per_base / 4 * len as u64);
        }
        let ix = &*self.index;
        let seq = |p: &Piece| {
            if p.o == 0 {
                (p.qa, p.qb)
            } else {
                (len - p.qb, len - p.qa)
            }
        };
        let charge = sc.edit_cost * place_gap(self.opt.max_gap) as i32;
        // (a read of many parts is tried a few times and no more)
        let (mut i, mut tries) = (0, 0);
        while i < out.len() && tries < 8 {
            let mut taken = false;
            // (toward the record after this one in the read, then toward the one before)
            for fwd in [true, false] {
                let (a, b) = seq(&out[i]);
                let beside = if fwd { i + 1 < out.len() } else { i > 0 };
                let rest = if fwd { len - b } else { a };
                // (toward an end of the read that no record holds: only one long enough to
                // have been placed on its own)
                if rest < self.opt.min_rest || (!beside && !(ends && rest >= self.opt.min_end_rest)) {
                    continue;
                }
                tries += 1;
                let right = fwd == (out[i].o == 0);
                // The record as the longer search extends it; and the record joined to each
                // record further along its line that has another between them, the nearest
                // first. Such a record is the far side already found: placed on its own, it
                // was not joined because another record holds read bases between the two.
                let mut exts = vec![(
                    self.reach(
                        sc,
                        out[i].o,
                        (0, len),
                        out[i].clone(),
                        i32::MIN,
                        true,
                        (right, !right),
                        true,
                        beside,
                    ),
                    None,
                )];
                if self.opt.through_records {
                    let mut j = i;
                    for step in 1.. {
                        j = if fwd { j + 1 } else { j.wrapping_sub(1) };
                        if j >= out.len() {
                            break;
                        }
                        if step < 2 {
                            continue;
                        }
                        let joined = if right {
                            self.join(sc, &out[i], &out[j])
                        } else {
                            self.join(sc, &out[j], &out[i])
                        };
                        exts.extend(joined.map(|x| (x, Some(j))));
                    }
                }
                let mut chosen = None;
                for (mut ext, far) in exts {
                    let p = &out[i];
                    let (ea, eb) = seq(&ext);
                    // (the read bases gained, and what they are worth along this line)
                    let r = if fwd { (b, eb) } else { (ea, a) };
                    let gain = ext.score - p.score;
                    if self.opt.trace {
                        eprintln!(
                            "  through: record {i} o={} [{a},{b}) to [{ea},{eb}) gain={gain}",
                            p.o
                        );
                    }
                    if r.1 <= r.0 || gain <= 0 {
                        continue;
                    }
                    let events = within(&ext, len, r, sc.edit_cost).1;
                    // What the other records make of those bases, how many they are, and their
                    // differences; the strongest of them on this line, and elsewhere.
                    let (mut now, mut records, mut differences) = (0i32, 0i32, 0u32);
                    let (mut on, mut off) = (i, 0i32);
                    let mut whole = true;
                    for (j, z) in out.iter().enumerate() {
                        let (za, zb) = seq(z);
                        let held = zb.min(r.1).saturating_sub(za.max(r.0));
                        if j == i || held == 0 {
                            continue;
                        }
                        let spans =
                            z.ts < ext.te && ext.ts < z.te && ix.locate(z.ts).0 == ix.locate(ext.ts).0;
                        if zb - za - held >= self.opt.min_rest || (z.o != ext.o && spans) {
                            whole = false;
                        }
                        let (score, events) = within(z, len, r, sc.edit_cost);
                        now += score;
                        differences += events + 1;
                        records += 1;
                        if z.o != ext.o || !spans {
                            off = off.max(z.score);
                        } else if z.score > out[on].score {
                            on = j;
                        }
                    }
                    if self.opt.trace {
                        eprintln!(
                            "    now={now} records={records} whole={whole} events={events} differences={differences}"
                        );
                    }
                    if !whole || gain < now - charge * records || (records > 0 && events > differences) {
                        continue;
                    }
                    let from = &out[on];
                    ext.votes = from.votes;
                    ext.rival = from.rival;
                    ext.cast = from.cast;
                    ext.untried = from.untried;
                    ext.close = from.close;
                    ext.second = from.second;
                    ext.unique = from.unique;
                    ext.min_occ = from.min_occ;
                    ext.second_far = from.second_far;
                    ext.untried_far = from.untried_far;
                    ext.rival_over = from.rival_over;
                    ext.second_over = from.second_over;
                    ext.untried_over = from.untried_over;
                    ext.edit_lead = from.edit_lead;
                    ext.placed = from.placed;
                    ext.credit = from.credit;
                    ext.tied = from.tied;
                    ext.apart = from.apart.clone();
                    ext.more = 0;
                    if records == 0 {
                        ext.alone = out[i].alone + (r.1 - r.0);
                        ext.late = out[i].late + (r.1 - r.0);
                    } else if let Some(j) = far {
                        let before = |z: &Piece| (z.qb - z.qa).saturating_sub(z.late);
                        ext.late = (ext.qb - ext.qa).saturating_sub(before(&out[i]).max(before(&out[j])));
                    }
                    if off > 0 {
                        let came = (ext.score - ext.placed).max(0);
                        let (whole, placed, credit, strong) = (ext.score, ext.placed, ext.credit, from.score);
                        let after = move |rival: i32| {
                            let lead = if rival > 0 && off <= strong {
                                standing(placed, rival, credit, came).min(whole - off)
                            } else {
                                whole - off
                            };
                            (whole - lead).max(1)
                        };
                        (ext.rival, ext.rival_over) = (after(ext.rival), after(ext.rival_over));
                        // (a place for another part that counted for nothing still counts for
                        // nothing: the record replaced is in `rival_over` now)
                        for e in ext.apart.iter_mut().filter(|e| e.rival > 0) {
                            e.rival = after(e.rival);
                        }
                        (ext.placed, ext.credit) = (ext.score, 0);
                    }
                    chosen = Some((ext, r));
                    break;
                }
                let Some((ext, r)) = chosen else { continue };
                out[i] = ext;
                // (the records replaced go, and `i` stays with the new one)
                let (at, mut j) = (i, 0);
                out.retain(|z| {
                    let (za, zb) = seq(z);
                    let keep = j == at || zb.min(r.1).saturating_sub(za.max(r.0)) == 0;
                    if !keep && j < at {
                        i -= 1;
                    }
                    j += 1;
                    keep
                });
                taken = true;
                break;
            }
            if !taken {
                i += 1;
            }
        }
    }

    /// Gaps of one event that stand apart in a repeat, written as one. A gap may be moved right
    /// while the base after it is its first base; when it can be moved all the way to the next
    /// gap of its kind, the two are the same event (an insertion of three repeat units and a
    /// part of a fourth, say, which the search wrote as the units here and the part there).
    fn gather_gaps(&self, sc: &mut DnaScratch, p: &mut Piece) {
        let ix = &*self.index;
        let a = &sc.codes[p.o];
        let (mut q, mut t) = (p.qa, p.ts);
        let mut x = 0;
        while x < p.ops.len() {
            let (len, op) = (p.ops[x] >> 4, p.ops[x] & 15);
            if (op == I || op == D)
                && x + 2 < p.ops.len()
                && p.ops[x + 1] & 15 == M
                && p.ops[x + 2] & 15 == op
                && p.ops[x + 1] >> 4 <= 64
            {
                let run = p.ops[x + 1] >> 4;
                let all = (0..run).all(|k| {
                    if op == D {
                        ix.base(t + k) == ix.base(t + k + len)
                    } else {
                        a[(q + k) as usize] == a[(q + k + len) as usize]
                    }
                });
                if all {
                    // (the run of matches goes before the gap; the two gaps become one, which
                    // is looked at again, for the next gap may be of the same event too)
                    p.ops[x] = run << 4 | M;
                    p.ops[x + 1] = (len + (p.ops[x + 2] >> 4)) << 4 | op;
                    p.ops.remove(x + 2);
                    if x > 0 && p.ops[x - 1] & 15 == M {
                        p.ops[x - 1] += run << 4;
                        p.ops.remove(x);
                    } else {
                        x += 1;
                    }
                    q += run;
                    t += run;
                    continue;
                }
            }
            if op != D {
                q += len;
            }
            if op != I {
                t += len;
            }
            x += 1;
        }
    }

    /// Every gap as far left as it goes: while the base before it is the gap's last base, the
    /// gap moves one base left and that base goes to its right (it still matches).
    fn left_align(&self, sc: &mut DnaScratch, p: &mut Piece) {
        let ix = &*self.index;
        let a = &sc.codes[p.o];
        let (mut q, mut t) = (p.qa, p.ts);
        let mut x = 0;
        while x < p.ops.len() {
            let (len, op) = (p.ops[x] >> 4, p.ops[x] & 15);
            if (op == I || op == D) && x > 0 && x + 1 < p.ops.len() {
                let mut moved = 0u32;
                loop {
                    let before = p.ops[x - 1];
                    // (the piece's first run keeps a base: a piece does not begin with a gap)
                    if before & 15 != M || (before >> 4) <= moved + (x == 1) as u32 {
                        break;
                    }
                    let same = if op == D {
                        ix.base(t - moved - 1) == ix.base(t - moved - 1 + len)
                    } else {
                        a[(q - moved - 1) as usize] == a[(q - moved - 1 + len) as usize]
                    };
                    if !same {
                        break;
                    }
                    moved += 1;
                }
                if moved > 0 {
                    p.ops[x - 1] -= moved << 4;
                    if p.ops[x + 1] & 15 == M {
                        p.ops[x + 1] += moved << 4;
                    } else {
                        p.ops.insert(x + 1, moved << 4 | M);
                    }
                    q -= moved;
                    t -= moved;
                    // The run of matches before the gap may be used up: the gap then stands
                    // beside what was before the run. If that is a gap of its kind the two
                    // are one event, written as one, and it is moved again as one. (Only
                    // it: the gaps before it lie as far left as they go, and nothing to
                    // their left has changed.)
                    if p.ops[x - 1] >> 4 == 0 {
                        p.ops.remove(x - 1);
                        x -= 1;
                        if x > 0 && p.ops[x - 1] & 15 == op {
                            let before = p.ops[x - 1] >> 4;
                            p.ops[x - 1] += len << 4;
                            p.ops.remove(x);
                            x -= 1;
                            if op == D {
                                t -= before;
                            } else {
                                q -= before;
                            }
                            continue;
                        }
                    }
                }
            }
            if op != D {
                q += len;
            }
            if op != I {
                t += len;
            }
            x += 1;
        }
    }

    /// Stretches that hold an event, aligned again with the costs a gap has when indels are
    /// placed.
    ///
    /// The extensions look for the fewest edits, and an extension that stops is taken up
    /// again from a seed match past the stop: the two pieces are then cut where they meet,
    /// or what lies between them is aligned by edits again, or left as an insertion beside
    /// a deletion. Around an insertion or deletion of some length, none of that is the
    /// alignment that an event leaves. By edits a gap costs its length, so a deletion of a
    /// copy of a repeat is dearer than a run of mismatches and short gaps along the next
    /// copy; a gap at the cut of two pieces lies where the first extension happened to
    /// stop, which differs from read to read, and holds in one gap what the sample has as
    /// several at their own places; and an insertion beside a deletion says nothing of the
    /// bases that the two have in common. A caller that gathers reads by the gaps they
    /// show at a place then finds no two reads alike.
    ///
    /// So each long gap, and each group of gaps that together are long, is aligned again
    /// with what is around it, from end to end, with the two gap costs of
    /// [`crate::levels`]: a gap pays mostly for being there once it is long, so one event
    /// comes out as one gap, and two events stay two where the bases between them match.
    ///
    /// How much is aligned again is asked of the sequence. The gap could lie further left
    /// if the read bases before it also match the genome along the diagonal that the
    /// alignment has after it, and further right if those after it match along the
    /// diagonal before it; so the stretch reaches as far to each side as the bases, a
    /// window at a time, go on matching on the other side's diagonal. In sequence that is
    /// no repeat that is no further than a window; in a tandem repeat it is the repeat.
    /// From there the stretch goes on for as long as the old alignment is thick with
    /// edits, which is how an alignment a copy off looks where the copies differ. The
    /// table holds the diagonals that the old alignment runs along with some to each
    /// side, and all those that a gap of moderate length crosses, where the event may be
    /// two; a long gap may cross from any of them to any other. The new alignment stands
    /// when it scores higher by these costs.
    ///
    /// The pass is the last thing done to a record (see `finish`), and reports whether it
    /// changed the operations.
    fn stretches(&self, sc: &mut DnaScratch, p: &mut Piece) -> bool {
        // (a run of this many matches parts two groups of gaps; a gap this long counts in a
        // group; a gap this long is an event by itself, and so is a group with this many
        // bases in two gaps or more)
        const CLEAN: u32 = 64;
        const LEAST: u32 = EVENT_GAP;
        const LONG: u32 = 50;
        // (the window of the reach, the matches it must hold, and the furthest reach)
        const WINDOW: u32 = 32;
        const ALIKE: u32 = 20;
        const SUM: u32 = 30;
        // (diagonals of the table to each side of a stretch of the old alignment; the
        // longest gap whose diagonals are all in the table; the furthest reach to a side,
        // and the most cells of a table: a stretch that needs more stays as it is)
        const SLACK: i64 = crate::levels::LANES as i64;
        const FULL: i64 = 400;
        const REACH: u32 = 1024;
        const CELLS: usize = 1 << 20;
        // (with `wide_events`: the longest gap whose diagonals are all in the table, the
        // most cells of a table that holds those of a gap longer than FULL, and how much
        // higher its alignment must score to stand)
        const WIDE: i64 = 1000;
        const ROOMY: usize = 1 << 21;
        const MARGIN: i64 = 12;
        let wide = if self.opt.wide_events { WIDE } else { FULL };
        let costs = crate::levels::COSTS;
        let gap = |c: u32| matches!(c & 15, I | D);
        let counts = |c: u32| gap(c) && c >> 4 >= LEAST;
        if !p.ops.iter().any(|&c| counts(c)) {
            return false;
        }
        let mut any = false;
        let ix = &*self.index;
        let o = p.o;
        let score = |ops: &[u32]| -> i64 {
            ops.iter()
                .map(|&c| {
                    let l = (c >> 4) as i64;
                    match c & 15 {
                        M => 2 * l,
                        X => -(costs.mismatch as i64) * l,
                        _ => -costs.gap(l),
                    }
                })
                .sum()
        };
        // (how many of the read bases [`from`, `from` + WINDOW) match the genome on the
        // diagonal `line`, at best when the diagonal may be up to SHIFT to either side: the
        // read's errors move it, and in a repeat of a short unit the copies may be told
        // off from another base of the unit. Returns the matches and the diagonal.)
        const SHIFT: i64 = 4;
        let alike = |sc: &mut DnaScratch, from: u32, line: i64| -> (u32, i64) {
            let ta = from as i64 + line - SHIFT;
            if ta < 0 || ta + WINDOW as i64 + 2 * SHIFT > ix.total_len() as i64 {
                return (0, line);
            }
            ix.bases(ta as u32, ta as u32 + WINDOW + 2 * SHIFT as u32, &mut sc.gbuf);
            let a = &sc.codes[o][from as usize..(from + WINDOW) as usize];
            let mut best = (0u32, line);
            // (the diagonal itself first, then the nearest: the first wins a tie)
            for d in [0, -1, 1, -2, 2, -3, 3, -4, 4] {
                let g = &sc.gbuf[(SHIFT + d) as usize..];
                let same = a.iter().zip(g).filter(|(x, y)| x == y).count() as u32;
                if same > best.0 {
                    best = (same, line + d);
                }
            }
            best
        };
        // (edit bases in a window of the old alignment that are no read errors: four times
        // what the read claims, and at least one base in twenty-five)
        let thick = ((4.0 * sc.error as f64).max(0.04) * WINDOW as f64).ceil() as u32;
        // From operation `at` of `ops` outward (on, or back): the operation reached, its
        // bases that are left out, and the read and genome bases taken. `sure` read bases
        // are taken, then a window more for as long as the window before it held `thick`
        // edit bases, up to `most` windows' worth.
        fn outward(
            ops: &[u32],
            at: usize,
            on: bool,
            sure: u32,
            thick: u32,
            most: u32,
        ) -> (usize, u32, u32, u32) {
            let (mut x, mut rest, mut kind) = (at, 0u32, M);
            let (mut dq, mut dt, mut edits) = (0u32, 0u32, 0u32);
            let mut goal = sure + WINDOW;
            loop {
                if rest == 0 {
                    if if on { x == ops.len() } else { x == 0 } {
                        break;
                    }
                    let c = if on { ops[x] } else { ops[x - 1] };
                    x = if on { x + 1 } else { x - 1 };
                    match c & 15 {
                        D => {
                            dt += c >> 4;
                            edits += c >> 4;
                            continue;
                        }
                        I => {
                            dq += c >> 4;
                            edits += c >> 4;
                        }
                        op => (rest, kind) = (c >> 4, op),
                    }
                }
                let take = rest.min(goal.saturating_sub(dq));
                (dq, dt, rest) = (dq + take, dt + take, rest - take);
                if kind == X {
                    edits += take;
                }
                if dq >= goal {
                    if edits < thick || dq >= sure + most {
                        break;
                    }
                    (edits, goal) = (0, dq + WINDOW);
                }
            }
            (x, rest, dq, dt)
        }
        let mut old: Vec<u32> = Vec::new();
        let mut fresh: Vec<u32> = Vec::new();
        let mut bands: Vec<crate::levels::Band> = Vec::new();
        let (mut q, mut t) = (p.qa, p.ts);
        let mut x = 0;
        while x < p.ops.len() {
            let c = p.ops[x];
            if !counts(c) {
                q += if c & 15 == D { 0 } else { c >> 4 };
                t += if c & 15 == I { 0 } else { c >> 4 };
                x += 1;
                continue;
            }
            // The group: from this gap to the last one that counts before a clean run.
            let n = p.ops.len();
            let (lo, mut hi, mut y) = (x, x, x);
            while y < n && !(p.ops[y] & 15 == M && p.ops[y] >> 4 >= CLEAN) {
                if counts(p.ops[y]) {
                    hi = y + 1;
                }
                y += 1;
            }
            let (mut cm, mut cg) = (0u32, 0u32);
            let (mut gaps, mut bases, mut longest) = (0u32, 0u32, 0u32);
            for &d in &p.ops[lo..hi] {
                let l = d >> 4;
                cm += if d & 15 == D { 0 } else { l };
                cg += if d & 15 == I { 0 } else { l };
                if counts(d) {
                    gaps += 1;
                    bases += l;
                    longest = longest.max(l);
                }
            }
            let (q1, t1) = (q + cm, t + cg);
            let mut next = (hi, q1, t1);
            if longest >= LONG || (bases >= SUM && gaps >= 2) {
                // How far the group could lie to each side.
                let (before, after) = (t as i64 - q as i64, t1 as i64 - q1 as i64);
                let (mut left, mut right) = (0u32, 0u32);
                if before.abs_diff(after) >= 4 {
                    // (the group lies `left` bases further left if the alignment after it
                    // begins that much earlier: the read bases that end where the group
                    // ends, on the diagonal after it; and the mirror of that to the right)
                    let mut line = after;
                    while left < REACH && q1 >= p.qa + left + WINDOW {
                        let (same, at) = alike(sc, q1 - left - WINDOW, line);
                        if same < ALIKE {
                            break;
                        }
                        (left, line) = (left + WINDOW, at);
                    }
                    let mut line = before;
                    while right < REACH && q + right + WINDOW <= p.qb {
                        let (same, at) = alike(sc, q + right, line);
                        if same < ALIKE {
                            break;
                        }
                        (right, line) = (right + WINDOW, at);
                    }
                }
                // The old alignment that far, and on while it is thick with edits: from
                // operation `a` less its first `ac` bases to operation `b` (not included)
                // less the last `bc` of the one before it.
                let (a, ac, dq, dt) = outward(&p.ops, lo, false, left, thick, REACH);
                let (qa, ta, left) = (q - dq, t - dt, dq);
                let (b, bc, dq, dt) = outward(&p.ops, hi, true, right, thick, REACH);
                let (qb, tb, right) = (q1 + dq, t1 + dt, dq);
                old.clear();
                for (k, &d) in p.ops[a..b].iter().enumerate() {
                    let cut = if k == 0 { ac } else { 0 } + if a + k + 1 == b { bc } else { 0 };
                    push(&mut old, (d >> 4) - cut, d & 15);
                }
                // The cells: around each stretch of the old alignment, SLACK diagonals to
                // each side, from as far before it to as far after it as the group could
                // lie elsewhere; and with a gap of up to `full` bases, all the diagonals
                // that it crosses. Returns their number.
                let m = (qb - qa) as usize;
                // (a stretch may go on along its diagonal as far as the group could lie
                // to the right, and may have begun on it as far as that to the left)
                let (early, late) = (left as usize, right as usize);
                let lanes = 2 * crate::levels::LANES as i64;
                let around = |bands: &mut Vec<crate::levels::Band>, full: i64| {
                    bands.clear();
                    let (mut k, mut r) = (0i64, 0usize);
                    for &d in &old {
                        let l = (d >> 4) as i64;
                        let (to, rows) = match d & 15 {
                            I => (k - l, l as usize),
                            D => (k + l, 0),
                            _ => (k, l as usize),
                        };
                        let rows = (r.saturating_sub(early), (r + rows + late).min(m));
                        if to == k || l <= full {
                            bands.push((k.min(to) - SLACK, k.max(to) + SLACK - 1, rows.0, rows.1));
                        } else {
                            bands.push((k - SLACK, k + SLACK - 1, rows.0, (r + late).min(m)));
                            bands.push((
                                to - SLACK,
                                to + SLACK - 1,
                                rows.1.saturating_sub(early + late),
                                rows.1,
                            ));
                        }
                        (k, r) = (to, r + if d & 15 == D { 0 } else { l as usize });
                    }
                    bands.sort_unstable();
                    let mut w = 0;
                    for r in 1..bands.len() {
                        if bands[r].0 <= bands[w].1 + 1 {
                            bands[w].1 = bands[w].1.max(bands[r].1);
                            bands[w].2 = bands[w].2.min(bands[r].2);
                            bands[w].3 = bands[w].3.max(bands[r].3);
                        } else {
                            w += 1;
                            bands[w] = bands[r];
                        }
                    }
                    bands.truncate(w + 1);
                    // (a few diagonals more where there is room, so that a line of a band is
                    // whole groups of cells)
                    for r in 0..bands.len() {
                        let more = (lanes - (bands[r].1 - bands[r].0 + 1) % lanes) % lanes;
                        if r + 1 == bands.len() || bands[r].1 + more < bands[r + 1].0 {
                            bands[r].1 += more;
                        }
                    }
                    crate::levels::cells(bands)
                };
                // A table that holds the diagonals of a gap longer than FULL may be
                // larger; one too large even so is made without them.
                let longer = old
                    .iter()
                    .any(|&d| gap(d) && (d >> 4) as i64 > FULL && (d >> 4) as i64 <= wide);
                let (mut size, mut most) = (around(&mut bands, wide), CELLS);
                if longer {
                    if size <= ROOMY {
                        most = ROOMY;
                    } else {
                        size = around(&mut bands, FULL);
                    }
                }
                let g = tb - ta;
                // (a gap alone among matches lies as well as it can)
                let alone = old.iter().filter(|&&d| d & 15 != M).count() < 2;
                let mut moved = false;
                if !alone && size <= most {
                    ix.bases(ta, tb, &mut sc.gbuf);
                    let read = &sc.codes[p.o][qa as usize..qb as usize];
                    // (a record neither begins nor ends with a gap)
                    let ends = |f: &[u32]| {
                        (a > 0 || ac > 0 || !gap(f[0])) && (b < n || bc > 0 || !gap(f[f.len() - 1]))
                    };
                    // With the diagonals of a longer gap in the table, bases that have
                    // nothing to do with each other, such as an insertion beside a
                    // deletion, pair somewhere for a few points more: there the new
                    // alignment must be better by more than two mismatches. When it is
                    // not, the table without those diagonals is aligned, as it would be
                    // with no such table.
                    let was = score(&old);
                    let better = loop {
                        let margin = if most == ROOMY { MARGIN } else { 0 };
                        fresh.clear();
                        let got = crate::levels::align(&mut sc.levels, read, &sc.gbuf, &bands, &mut fresh);
                        let better = got.is_some_and(|s| s as i64 > was + margin) && ends(&fresh);
                        if better || most != ROOMY {
                            break better;
                        }
                        (size, most) = (around(&mut bands, FULL), CELLS);
                        if size > most {
                            break false;
                        }
                    };
                    if better {
                        let mut ops: Vec<u32> = Vec::with_capacity(p.ops.len() + fresh.len());
                        for &d in &p.ops[..a] {
                            push(&mut ops, d >> 4, d & 15);
                        }
                        push(&mut ops, ac, p.ops[a] & 15);
                        for &d in &fresh {
                            push(&mut ops, d >> 4, d & 15);
                        }
                        push(&mut ops, bc, p.ops[b - 1] & 15);
                        for &d in &p.ops[b..] {
                            push(&mut ops, d >> 4, d & 15);
                        }
                        // (on from the first operation that begins at or past the end of
                        // what was aligned again)
                        next = (0, p.qa, p.ts);
                        while next.0 < ops.len() && (next.1 < qb || next.2 < tb) {
                            let d = ops[next.0];
                            next.1 += if d & 15 == D { 0 } else { d >> 4 };
                            next.2 += if d & 15 == I { 0 } else { d >> 4 };
                            next.0 += 1;
                        }
                        p.ops = ops;
                        (moved, any) = (true, true);
                    }
                }
                if self.opt.trace {
                    eprintln!(
                        "  stretch: gaps={gaps} longest={longest} reach={left}+{right} read={m} genome={g} \
                         bands={} cells={size} moved={moved}",
                        bands.len()
                    );
                }
            }
            (x, q, t) = next;
        }
        p.edits = edits_of(&p.ops);
        any
    }

    /// Long gaps put where they belong. The extensions count a gap by its length, so in a
    /// tandem repeat whose copies differ a little, a long insertion or deletion of whole
    /// copies costs more than running on along the neighbouring copy with a mismatch every
    /// dozen bases: the extension stays a copy off until the repeat ends, and takes the gap
    /// there. The stretch between the true place of the gap and that place is then aligned
    /// off its diagonal. Such a stretch shows: beside a long gap, edits far denser than the
    /// read's errors, with no clean run among them. Each long gap with such a stretch
    /// beside it is aligned again together with the stretch (and with further long gaps
    /// met in it), with gap costs that grow slowly with the length, and the new alignment
    /// stands if it scores better by those costs.
    fn regap(&self, sc: &mut DnaScratch, p: &mut Piece) {
        const LONG: u32 = 50;
        // (a run of this many matches ends a stretch; a stretch is looked at this far)
        const CLEAN: u32 = 64;
        const REACH: u32 = 4096;
        // (the most cells of a table: a stretch that needs more stays as it is)
        const CELLS: usize = 1 << 20;
        let long = |c: u32| matches!(c & 15, I | D) && c >> 4 >= LONG;
        if !p.ops.iter().any(|&c| long(c)) {
            return;
        }
        let ix = &*self.index;
        let (mm, go, ge) = self.opt.polish_costs;
        let score = |ops: &[u32]| -> i64 {
            ops.iter()
                .map(|&c| {
                    let l = (c >> 4) as i64;
                    match c & 15 {
                        M => 2 * l,
                        X => -(mm as i64) * l,
                        _ => -(go as i64 + ge as i64 * l),
                    }
                })
                .sum()
        };
        // (edits per base that are no read errors: four times what the read claims, and at
        // least one base in twenty-five)
        let rate = (4.0 * sc.error as f64).max(0.04);
        let dense = |edits: u32, bases: u32| edits >= 12 && edits as f64 >= bases as f64 * rate;
        let mut x = 0;
        // (read and genome position of operation `x`)
        let (mut q, mut t) = (p.qa, p.ts);
        while x < p.ops.len() {
            let c = p.ops[x];
            if !long(c) {
                q += if c & 15 == D { 0 } else { c >> 4 };
                t += if c & 15 == I { 0 } else { c >> 4 };
                x += 1;
                continue;
            }
            // The stretch to each side: up to a clean run, with further long gaps taken in.
            // (lo, hi: the operations of the stretch; the read and genome bases before the
            // gap and from the gap on, and the edits outside long gaps on each side)
            let (mut lo, mut lq, mut lt, mut le) = (x, 0u32, 0u32, 0u32);
            while lo > 0 && lq < REACH {
                let d = p.ops[lo - 1];
                if d & 15 == M && d >> 4 >= CLEAN {
                    break;
                }
                lq += if d & 15 == D { 0 } else { d >> 4 };
                lt += if d & 15 == I { 0 } else { d >> 4 };
                le += if d & 15 == M || long(d) { 0 } else { d >> 4 };
                lo -= 1;
            }
            let (mut hi, mut hq, mut ht, mut he) = (x, 0u32, 0u32, 0u32);
            while hi < p.ops.len() && hq < REACH + (c >> 4) {
                let d = p.ops[hi];
                if d & 15 == M && d >> 4 >= CLEAN {
                    break;
                }
                hq += if d & 15 == D { 0 } else { d >> 4 };
                ht += if d & 15 == I { 0 } else { d >> 4 };
                he += if d & 15 == M || long(d) { 0 } else { d >> 4 };
                hi += 1;
            }
            let gap = c >> 4;
            // (a stretch that read and genome both skip is no gap to move)
            let skip = p.ops[lo..hi].windows(2).any(|w| long(w[0]) && long(w[1]));
            // A dense stretch beside the gap is aligned off its diagonal only if it fits the
            // diagonal of the gap's other side: its hundred bases next to the gap are laid
            // on that diagonal as they are, and most must match. (A stretch that is dense
            // for another reason, such as a noisy part of the read or sequence that the
            // genome has otherwise, fits neither, and is left alone at little cost.)
            const LOOK: u32 = 96;
            let (ins, del) = if c & 15 == I { (gap, 0) } else { (0, gap) };
            let fits = |sc: &mut DnaScratch, left: bool| {
                let k = LOOK.min(if left {
                    lq.min(lt)
                } else {
                    (hq - ins).min(ht - del)
                });
                // (read and genome position of the stretch on the other diagonal)
                let (rq, gt) = if left {
                    (q - k, (t + del).checked_sub(ins + k))
                } else {
                    (q + ins, Some(t + ins))
                };
                let Some(gt) = gt else { return false };
                if k < 32 || gt as u64 + k as u64 > ix.total_len() as u64 {
                    return false;
                }
                ix.bases(gt, gt + k, &mut sc.gbuf);
                let a = &sc.codes[p.o][rq as usize..(rq + k) as usize];
                let same = a.iter().zip(&sc.gbuf).filter(|(x, y)| x == y).count() as u32;
                same * 5 >= k * 3
            };
            let beside =
                !skip && ((dense(le, lq) && fits(sc, true)) || (dense(he, hq - ins) && fits(sc, false)));
            // (how far the path leaves the diagonal of the stretch's start: the band)
            let (mut off, mut wide) = (0i64, 0i64);
            for &d in &p.ops[lo..hi] {
                match d & 15 {
                    I => off -= (d >> 4) as i64,
                    D => off += (d >> 4) as i64,
                    _ => {}
                }
                wide = wide.max(off.abs());
            }
            let (m, n) = ((lq + hq) as usize, (lt + ht) as usize);
            let w = wide as usize + 64;
            let mut done = false;
            if beside && m > 0 && n > 0 && m.max(n) * w <= CELLS {
                let (qa, ta) = (q - lq, t - lt);
                ix.bases(ta, ta + n as u32, &mut sc.gbuf);
                let a = &sc.codes[p.o][qa as usize..qa as usize + m];
                let mut part = std::mem::take(&mut sc.tmp);
                part.clear();
                if crate::base::affine_scored(&mut sc.ksw, a, &sc.gbuf, w as i32, (mm, go, ge), &mut part) {
                    // (the kernel writes matches and mismatches alike as M)
                    let mut fresh: Vec<u32> = Vec::with_capacity(part.len() + 16);
                    let (mut i, mut j) = (0usize, 0usize);
                    for &d in &part {
                        let l = (d >> 4) as usize;
                        match d & 15 {
                            M => {
                                for k in 0..l {
                                    push(&mut fresh, 1, if a[i + k] == sc.gbuf[j + k] { M } else { X });
                                }
                                i += l;
                                j += l;
                            }
                            I => {
                                push(&mut fresh, l as u32, I);
                                i += l;
                            }
                            _ => {
                                push(&mut fresh, l as u32, D);
                                j += l;
                            }
                        }
                    }
                    // The new alignment must be the old one with its long gaps moved: as many
                    // of each kind, and far fewer mismatches. Anything else is another reading
                    // of the stretch (a part that read and genome both skip aligned base
                    // against base, a long gap in pieces), which is not what is looked for.
                    let gaps = |ops: &[u32], kind: u32| {
                        ops.iter().filter(|&&d| d & 15 == kind && d >> 4 >= LONG).count()
                    };
                    let mism =
                        |ops: &[u32]| ops.iter().filter(|&&d| d & 15 == X).map(|d| d >> 4).sum::<u32>();
                    let old = &p.ops[lo..hi];
                    if score(&fresh) > score(old)
                        && gaps(&fresh, I) == gaps(old, I)
                        && gaps(&fresh, D) == gaps(old, D)
                        && mism(&fresh) * 2 <= mism(old)
                    {
                        // (the runs at the seams join the runs beside them)
                        let mut ops: Vec<u32> = Vec::with_capacity(p.ops.len() + fresh.len());
                        for &d in p.ops[..lo].iter().chain(&fresh).chain(&p.ops[hi..]) {
                            push(&mut ops, d >> 4, d & 15);
                        }
                        p.ops = ops;
                        done = true;
                    }
                }
                sc.tmp = part;
                if self.opt.trace {
                    eprintln!("  regap: gap={gap} read={m} genome={n} band={w} moved={done}");
                }
            } else if self.opt.trace {
                eprintln!(
                    "  regap: gap={gap} skip={skip} dense={} not aligned",
                    dense(le, lq) || dense(he, hq - ins)
                );
            }
            if done {
                // (on from the start of the piece: the operations have new numbers; a stretch
                // aligned again has no dense stretch left beside its gaps, or none that the
                // costs can better)
                p.edits = edits_of(&p.ops);
                let (mut k, mut qq, mut tt) = (0, p.qa, p.ts);
                while qq < q + hq {
                    let d = p.ops[k];
                    qq += if d & 15 == D { 0 } else { d >> 4 };
                    tt += if d & 15 == I { 0 } else { d >> 4 };
                    k += 1;
                }
                (x, q, t) = (k, qq, tt);
            } else {
                // (past this gap alone: a later gap of the stretch is looked at in its turn)
                q += if c & 15 == D { 0 } else { gap };
                t += if c & 15 == I { 0 } else { gap };
                x += 1;
            }
        }
    }

    /// Indels as callers expect them. The alignment of fewest edits may write one event as
    /// several gaps with matches by chance between them, and puts a gap in a repeat wherever
    /// the search met it. With `polish` 2, each stretch with an indel and another edit within
    /// 16 bases is aligned again with affine gap costs (a long gap by the second, cheaper
    /// cost); then every gap is moved as far left as its sequence lets it.
    fn polish(&self, sc: &mut DnaScratch, p: &mut Piece) {
        let ix = &*self.index;
        if self.opt.polish == 0 {
            return;
        }
        const CUT: u32 = 8;
        if self.opt.polish >= 2 && self.opt.regap {
            self.regap(sc, p);
        }
        // (first, so that gaps of one event that the search left apart, each at the right end
        // of the same repeat, come together and are aligned again as one)
        self.gather_gaps(sc, p);
        self.left_align(sc, p);
        if self.opt.polish >= 2 && p.ops.iter().any(|c| matches!(c & 15, I | D)) {
            let ops = std::mem::take(&mut p.ops);
            let mut out = std::mem::take(&mut sc.out);
            out.clear();
            sc.seg.clear();
            // (read and genome positions of the open segment's start, and of what has been read)
            let (mut i0, mut j0, mut i, mut j) = (p.qa as usize, p.ts, p.qa as usize, p.ts);
            let n = ops.len();
            #[allow(clippy::needless_range_loop)]
            for x in 0..=n {
                let (len, op) = if x < n { (ops[x] >> 4, ops[x] & 15) } else { (0, M) };
                // A run of 16 matches or more ends a segment: 8 of them close it, 8 open the next.
                let cut = x == n || (op == M && len >= 2 * CUT);
                let head = if cut { len.min(CUT) } else { len };
                if head > 0 {
                    push(&mut sc.seg, head, op);
                    if op != D {
                        i += head as usize;
                    }
                    if op != I {
                        j += head;
                    }
                }
                if cut {
                    let (mut gaps, mut edits, mut longest) = (0u32, 0u32, 0u32);
                    for &o in &sc.seg {
                        if o & 15 != M {
                            edits += 1;
                            if o & 15 != X {
                                gaps += 1;
                                longest = longest.max(o >> 4);
                            }
                        }
                    }
                    let mut done = false;
                    // (a gap of 50 bases or more is a variant of its own, placed by the two
                    // extensions that met at it: it stays where it is)
                    if gaps > 0 && (edits >= 2 || self.opt.polish >= 3) && longest < 50 {
                        ix.bases(j0, j, &mut sc.gbuf);
                        let a = &sc.codes[p.o][i0..i];
                        // (a stretch thick with edits may be two long gaps that cancel, which
                        // the alignment of fewest edits wrote as mismatches: the band is made
                        // wide enough for the gaps)
                        let w = a.len().abs_diff(sc.gbuf.len())
                            + 8
                            + if edits >= 8 { edits.min(64) as usize } else { 0 };
                        let mut part = std::mem::take(&mut sc.tmp);
                        part.clear();
                        #[cfg(feature = "dev-bins")]
                        crate::wave::dump::record_polish(a, &sc.gbuf, w, longest);
                        if (longest >= 10
                            && crate::base::window(&mut sc.small, a, &sc.gbuf, 8, true, &mut part))
                            || crate::base::affine_scored(
                                &mut sc.ksw,
                                a,
                                &sc.gbuf,
                                w as i32,
                                self.opt.polish_costs,
                                &mut part,
                            )
                        {
                            // (the kernels write matches and mismatches alike as M)
                            let (mut q, mut t) = (0usize, 0usize);
                            for &c in &part {
                                let l = (c >> 4) as usize;
                                match c & 15 {
                                    M => {
                                        for k in 0..l {
                                            push(&mut out, 1, if a[q + k] == sc.gbuf[t + k] { M } else { X });
                                        }
                                        q += l;
                                        t += l;
                                    }
                                    I => {
                                        push(&mut out, l as u32, I);
                                        q += l;
                                    }
                                    _ => {
                                        push(&mut out, l as u32, D);
                                        t += l;
                                    }
                                }
                            }
                            done = true;
                        }
                        sc.tmp = part;
                    }
                    if !done {
                        for &o in &sc.seg {
                            push(&mut out, o >> 4, o & 15);
                        }
                    }
                    sc.seg.clear();
                    // (the middle of a long run stays as it is; its last 8 open the next segment)
                    let rest = len - head;
                    let keep = rest.saturating_sub(CUT);
                    push(&mut out, keep, M);
                    i += keep as usize;
                    j += keep;
                    (i0, j0) = (i, j);
                    let tail = rest - keep;
                    if tail > 0 {
                        push(&mut sc.seg, tail, M);
                        i += tail as usize;
                        j += tail;
                    }
                }
            }
            sc.out = ops;
            p.ops = out;
        }
        self.gather_gaps(sc, p);
        self.left_align(sc, p);
        p.edits = edits_of(&p.ops);
    }

    /// Where the reference has another symbol than a base (the index holds some base there),
    /// nothing matches: such positions of a match run are mismatches.
    fn symbols(&self, p: &mut Piece) {
        let ix = &*self.index;
        let runs = ix.n_runs();
        let runs = runs.as_chunks::<2>().0;
        let first = runs.partition_point(|r| r[1] <= p.ts);
        if runs.get(first).is_some_and(|r| r[0] < p.te) {
            let old = std::mem::take(&mut p.ops);
            let mut t = p.ts;
            for &c in &old {
                let (l, op) = (c >> 4, c & 15);
                if op != M {
                    push(&mut p.ops, l, op);
                    if op != I {
                        t += l;
                    }
                    continue;
                }
                let end = t + l;
                for r in runs[first..].iter().take_while(|r| r[0] < end) {
                    let (a, b) = (r[0].clamp(t, end), r[1].clamp(t, end));
                    push(&mut p.ops, a - t, M);
                    push(&mut p.ops, b - a, X);
                    t = b;
                }
                push(&mut p.ops, end - t, M);
                t = end;
            }
            p.edits = edits_of(&p.ops);
        }
    }

    /// Join pieces that follow one another on one strand of one sequence, and make the records.
    fn finish(&self, sc: &mut DnaScratch, len: u32, pieces: &mut Vec<Piece>) -> Vec<DnaHit> {
        let ix = &*self.index;
        if pieces.is_empty() {
            return Vec::new();
        }
        // In the order of the read as sequenced.
        let seq_start = |p: &Piece| if p.o == 0 { p.qa } else { len - p.qb };
        pieces.sort_by_key(seq_start);
        let mut out: Vec<Piece> = Vec::new();
        for p in pieces.drain(..) {
            let joined = match out.last() {
                Some(a) if p.o == 0 => self.join(sc, a, &p),
                Some(a) => self.join(sc, &p, a),
                None => None,
            };
            match joined {
                Some(j) => *out.last_mut().unwrap() = j,
                None => out.push(p),
            }
        }
        if self.opt.through {
            self.through(sc, len, &mut out);
        }
        // A part of the read that has a record of its own is no rival of the other parts. The
        // first placement looks at the whole read, and for a read that covers one place and
        // then another (or the same place again on the other strand) it finds both: the
        // weaker one then stands as the rival of the stronger, and its votes as the votes of
        // another place, although it holds other read bases and says nothing about where
        // these lie. Once that part is a record of the read, it is known for what it is. A
        // place for another part of the read that did not become a record stays a rival:
        // there the read may lie at that place whole, and only a part of it was tried.
        //
        // Each such place is weighed on its own. A read of three parts, two of them
        // recorded and the third tried somewhere it did not hold, has the second part as
        // no rival of the first and the third as one: the rival of a record is then the
        // best place for the same bases or for a part that is not on record.
        //
        // One more place is the read's own: the far side of a stretch that read and genome
        // both skip. The two sides vote in different bins, each is extended from on its
        // own and credited with what the other is worth, so the two stand level, each the
        // other's rival. Once the far side is joined into this record it is this record.
        // (for each record and each of its places for another part: the record that the
        // place became, or this record itself)
        #[derive(Clone, Copy, PartialEq)]
        enum Part {
            No,
            Record(usize),
            Joined,
        }
        let mut parts: Vec<Vec<Part>> = vec![Vec::new(); out.len()];
        if self.opt.own_parts {
            let places: Vec<(usize, u32, u32)> = out.iter().map(|p| (p.o, p.ts, p.te)).collect();
            for (i, p) in out.iter().enumerate() {
                // (a part on this record's own stretch of the genome, on its strand, is
                // another matter: the read holds that stretch several times over, as a read
                // of an array of copies does of which the genome has one, and such a read
                // is from the array, wherever that is)
                let (mo, ma, mb) = places[i];
                let again = |o: usize, a: u32, b: u32| {
                    o == mo && b.min(mb).saturating_sub(a.max(ma)) * 2 >= (b - a).min(mb - ma)
                };
                let own = |e: &Apart| {
                    // (joined in: on the record's line when it was tried, and now inside
                    // the record on the genome and, for the most part, on the read)
                    if self.opt.joined_parts
                        && e.line
                        && e.o == p.o
                        && p.ts <= e.ts
                        && e.te <= p.te
                        && e.qb.min(p.qb).saturating_sub(e.qa.max(p.qa)) * 2 >= e.qb - e.qa
                    {
                        return Part::Joined;
                    }
                    places
                        .iter()
                        .position(|&(po, pa, pb)| {
                            po == e.o
                                && pb.min(e.te).saturating_sub(pa.max(e.ts)) * 2 >= e.te - e.ts
                                && !again(po, pa, pb)
                        })
                        .map_or(Part::No, Part::Record)
                };
                parts[i] = p.apart.iter().map(own).collect();
            }
        }
        // (what each of those places counts as a rival of the finished record, and its votes)
        let mut standing_parts: Vec<Vec<(i32, u32)>> = vec![Vec::new(); out.len()];
        let tied: Vec<bool> = out.iter().map(|p| self.opt.keep_ties && p.tied[0]).collect();
        // (for each record, the scores of the other records that lie along its line: the same
        // strand of the same sequence, before or after it on read and genome alike, within
        // the longest gap)
        let mates: Vec<i32> = (0..out.len())
            .map(|i| {
                let p = &out[i];
                let near = |a: u32, b: u32| {
                    (b as i64 - a as i64) >= -1024 && (b as i64 - a as i64) <= self.opt.max_gap as i64
                };
                out.iter()
                    .enumerate()
                    .filter(|&(j, q)| {
                        j != i
                            && q.o == p.o
                            && ix.locate(q.ts).0 == ix.locate(p.ts).0
                            && ((near(p.qb, q.qa) && near(p.te, q.ts))
                                || (near(q.qb, p.qa) && near(q.te, p.ts)))
                    })
                    .map(|(_, q)| q.score.max(0))
                    .sum()
            })
            .collect();
        // Edits and score of each record, counted on its final operations.
        let mut hits: Vec<DnaHit> = Vec::new();
        // (the score of the best record so far, and the read bases it held before its ends
        // were clipped)
        let mut held = (i32::MIN, 0u32);
        sc.alone = out.iter().map(|p| p.alone).sum();
        for mut p in out {
            // The lead over the rival is that of the alignments as they were compared. What
            // stood against the rival then included what the line was thought to be worth
            // past a stretch it skips (`more`). That counts only as far as it came true: in
            // what was joined to the piece since, or in other records along the same line.
            let came = (p.score - p.placed).max(0) + mates[hits.len()];
            let (mut lead, mut lead_over) = (
                standing(p.placed, p.rival, p.credit, came),
                standing(p.placed, p.rival_over, p.credit, came),
            );
            // (a tie of a piece joined into this record is a tie of the record)
            if self.opt.keep_ties && p.tied[0] {
                (lead, p.rival) = (0, 1);
            }
            if self.opt.keep_ties && p.tied[1] {
                (lead_over, p.rival_over) = (0, 1);
            }
            self.polish(sc, &mut p);
            self.symbols(&mut p);
            // (ends that do not pay are clipped, and what follows is counted on what is left)
            let whole = p.qb - p.qa;
            if self.opt.clip_ends {
                // A record that would lose half of its bases, or fall under what is reported
                // at all, is no alignment with an adapter beside it: the read fits the place
                // badly throughout, and the record stays whole for the mapping quality to
                // say so.
                let [(n0, q0, t0), (n1, q1, t1)] = clip(&p.ops);
                let left = whole.saturating_sub(q0 + q1);
                if n0 + n1 > 0 && left * 2 >= whole && left >= 100.min(len * 4 / 5) {
                    p.ops.truncate(p.ops.len() - n1);
                    p.ops.drain(..n0);
                    (p.qa, p.ts, p.qb, p.te) = (p.qa + q0, p.ts + t0, p.qb - q1, p.te - t1);
                }
            }
            let edits = edits_of(&p.ops);
            let mism: u32 = p.ops.iter().filter(|c| *c & 15 == X).map(|c| c >> 4).sum();
            let gaps: u32 = p
                .ops
                .iter()
                .filter(|c| matches!(*c & 15, I | D))
                .map(|c| gap_cost(c >> 4))
                .sum();
            let (qspan, _) = spans(&p.ops);
            let score = qspan as i32 - sc.edit_cost * (mism + gaps) as i32;
            if score > held.0 {
                held = (score, whole.saturating_sub(p.late));
            }
            if p.rival > 0 {
                p.rival = (score - lead).max(1);
            }
            if p.rival_over > 0 {
                p.rival_over = (score - lead_over).max(1);
            }
            standing_parts[hits.len()] = p
                .apart
                .iter()
                .map(|e| {
                    let rival = if e.rival > 0 {
                        (score - standing(p.placed, e.rival, p.credit, came)).max(1)
                    } else {
                        0
                    };
                    (rival, e.votes)
                })
                .collect();
            let (rid, ts) = ix.locate(p.ts);
            let (qs, qe) = if p.o == 0 {
                (p.qa, p.qb)
            } else {
                (len - p.qb, len - p.qa)
            };
            hits.push(DnaHit {
                rid: rid as u32,
                ts,
                te: ts + (p.te - p.ts),
                qs,
                qe,
                reverse: p.o == 1,
                ops: p.ops,
                edits,
                fit: None,
                score,
                mapq: 0,
                supplementary: true,
                votes: p.votes,
                rival: p.rival,
                cast: p.cast,
                untried: p.untried_far,
                close: p.close,
                second: p.second_far,
                unique: p.unique,
                min_occ: p.min_occ,
                rival_over: p.rival_over,
                second_over: p.second_over,
                untried_over: p.untried_over,
                edit_lead: p.edit_lead,
                peers: p.peers,
                tries: p.tries,
                error: sc.error,
                edit_cost: sc.edit_cost,
            });
        }
        sc.held = held.1;
        if hits.is_empty() {
            return hits;
        }
        let divergence = sc.divergence.unwrap_or(self.opt.divergence);
        // (the parts must each fit their place as well as the read's errors explain. A read
        // of sequence that the genome lacks also falls into parts, each at the copy nearest
        // to it, and there each part diverges: such parts say nothing for one another)
        let fits = |h: &DnaHit| excess_of(h.fit().divergence, h.error) - divergence as f64 <= OWN_EXCESS;
        for i in 0..hits.len() {
            if parts[i].is_empty() || !fits(&hits[i]) {
                continue;
            }
            let on_record: Vec<bool> = parts[i]
                .iter()
                .map(|&part| match part {
                    Part::No => false,
                    Part::Record(j) => fits(&hits[j]),
                    Part::Joined => true,
                })
                .collect();
            if on_record.iter().all(|&x| x) {
                let h = &mut hits[i];
                (h.rival, h.second) = (h.rival_over, h.second_over);
            } else if self.opt.part_rivals && on_record.iter().any(|&x| x) && !tied[i] {
                // (a tie that a joined piece brought along is with a place not known here)
                let (mut rival, mut second) = (hits[i].rival_over, hits[i].second_over);
                for (k, &(r, v)) in standing_parts[i].iter().enumerate() {
                    if !on_record[k] {
                        (rival, second) = (rival.max(r), second.max(v));
                    }
                }
                let h = &mut hits[i];
                (h.rival, h.second) = (rival.min(h.rival), second.min(h.second));
            }
        }
        hits.sort_by_key(|h| std::cmp::Reverse(h.score));
        hits[0].supplementary = false;
        for h in hits.iter_mut() {
            h.mapq = quality_with(h, len, divergence, self.opt.doubts());
        }
        // Events are aligned again last: score, rival and what the mapping quality counts
        // are of the alignment as it was compared with the other places, and a record
        // keeps those counts (see [`Fit`]). A record whose place is a toss is left as it
        // is: no caller reads its gaps.
        if self.opt.polish >= 2 && self.opt.event_stretches {
            for h in hits.iter_mut() {
                if h.mapq < READ
                    || !h
                        .ops
                        .iter()
                        .any(|&c| matches!(c & 15, I | D) && c >> 4 >= EVENT_GAP)
                {
                    continue;
                }
                let start = ix.offsets()[h.rid as usize];
                let (qa, qb) = if h.reverse {
                    (len - h.qe, len - h.qs)
                } else {
                    (h.qs, h.qe)
                };
                let mut p = Piece {
                    o: h.reverse as usize,
                    qa,
                    qb,
                    ts: start + h.ts,
                    te: start + h.te,
                    ops: std::mem::take(&mut h.ops),
                    ..Default::default()
                };
                let before = Fit::of(&p.ops, h.edits);
                if self.stretches(sc, &mut p) {
                    self.gather_gaps(sc, &mut p);
                    self.left_align(sc, &mut p);
                    self.symbols(&mut p);
                    (h.edits, h.fit) = (edits_of(&p.ops), Some(before));
                }
                h.ops = p.ops;
            }
        }
        hits
    }
}

/// The mapping quality from which variant callers take a read (see [`quality_with`]).
const READ: u8 = 5;

/// The shortest gap that counts toward an event that is aligned again (see `stretches`).
const EVENT_GAP: u32 = 8;

/// The mapping quality of a record, from a logistic model's estimate of the chance that the
/// place is wrong (minus ten times its logarithm).
///
/// A place can be wrong in two ways, and the model weighs the evidence against each. The
/// true place may never have been tried: against that speak a lead in votes over the
/// strongest other bin, tried or not, and over the strongest bin that was not tried, and
/// seeds that are rare in the genome (one that occurs once leaves no other place for itself).
/// Or another place that was tried is the true one: against that speaks the lead in edits
/// over the best of them, measured by its standard error were edits to fall at random (a
/// place that reached under a quarter of the score is no rival). Votes are compared with
/// those of places elsewhere only: the two sides of a long insertion or deletion vote in
/// different bins, and an alignment through a tandem repeat has bins beside it a unit apart,
/// and the votes of none of these say that the read belongs somewhere else. A place is
/// doubted further
/// when the read diverges from it by more than twice the error the read claims, or by more
/// than that error and one base in a hundred if that is less (a read at its own place
/// diverges as much as it is noisy, one at a copy by more), when much of its
/// alignment lies in long gaps, when few bases are aligned, and when part of the read is
/// left out (of a primary record: the rest may fit another place whole). A place with a
/// rival within one edit is written as a toss whatever the model says.
///
/// One term is set by hand and not fitted: in sequence with copies, a read that fits its
/// place a hundredth worse than its errors explain is doubted much more than elsewhere,
/// because the reference may lack the read's own copy (see the comment in the function).
/// So is another: a place is doubted when several places elsewhere had about its votes and
/// were not tried while a place with more votes was, as for reads of long arrays of units
/// that are nearly the same.
///
/// In a sample that diverges from the reference (`sample` above 0, see
/// [`DnaOptions::divergence`]) divergence counts only beyond that of the sample, rivals and
/// votes are those of places for the same read bases ([`DnaHit::rival_over`]), long gaps
/// count for nothing and a part of the read left out for half: all of these are what such
/// a sample looks like at the right place. Two more things differ there, both about the
/// lead over a rival. The differences that the sample has from the reference everywhere
/// are the same at both copies of a repeat, so they are no noise in the lead between the
/// two: the standard error counts only the events beyond the sample's (for an alignment
/// that holds half the read or more with little of it in gaps; elsewhere the lead itself
/// is less sure, and all edits count as before). And a lead in score that is no lead in
/// unmatched bases ([`DnaHit::edit_lead`]) comes from how long gaps happened to be cut,
/// and is a tie. Reads of a donor genome with both divergence and structural variants,
/// and reads of a sample far from its reference, were the check.
///
/// The weights were fitted on simulated HiFi and ONT reads of two human assemblies, half of
/// them cut to 150 to 8,000 bases, together with real reads of both kinds labelled by two
/// other mappers (right where both place the read here with their highest confidence, wrong
/// where either is confident of another place); the form was checked by fitting on one
/// half and testing on the other.
///
/// The estimate is written on the scale other mappers' users filter by: `SCALE` pairs
/// estimates with what is written, linear in between. The pairs for 10, 30 and 60 lie where
/// few of the reads kept were wrong, or placed apart from a confident place of those
/// mappers. Estimates under the second pair, where about one read in twenty is wrong, are
/// written under 5, since variant callers take reads from 5 up.
fn quality_with(
    h: &DnaHit,
    qlen: u32,
    sample: f32,
    (copy_excess, peers_doubt, gap_events): (bool, bool, bool),
) -> u8 {
    const W: [f64; 12] = [
        -0.5039, -4.2138, 2.6049, -2.8589, 1.3322, -0.7746, -0.633, 3.1363, 1.8483, 1.164, 0.76, -2.5834,
    ];
    /// What excess divergence adds in sequence with copies (see below): set by hand on real
    /// reads with a known origin, since simulated reads are copies of the reference and do
    /// not show it.
    const COPY_EXCESS: f64 = 4.0;
    /// What untried places with the votes of this one add (see below), set by hand likewise.
    const PEERS: f64 = 3.0;
    /// A long gap counts as one event against a lead where the excess divergence of the
    /// alignment, its gaps counted once, is under this.
    const GAP_EVENTS_FIT: f64 = 0.01;
    const SCALE: [(f64, f64); 5] = [(0.0, 0.0), (12.0, 4.0), (13.0, 10.0), (17.0, 30.0), (24.0, 60.0)];
    if h.score <= 0 {
        return 0;
    }
    // (in a divergent sample, only places for the same read bases are rivals)
    let (rival, second, untried) = if sample > 0.0 {
        (h.rival_over, h.second_over, h.untried_over)
    } else {
        (h.rival, h.second, h.untried)
    };
    let (score, rival_score) = (h.score as f64, rival.clamp(0, h.score) as f64);
    let has = (rival > 0) as u8 as f64;
    let lead = (score - rival_score) / h.edit_cost.max(1) as f64;
    let aligned = (h.qe - h.qs).max(1) as f64;
    let fit = h.fit();
    // (a record beside the primary one is a part of the read by its nature. A record with
    // more of its read bases in long insertions than beside them is two short stretches
    // around a part of the read that is not at this place: it holds the stretches only, as
    // if the rest were left out at an end. A read of an array of copies of which the genome
    // has one aligns so, one copy's start and a far copy's end with the array between)
    let share = if h.supplementary {
        1.0
    } else {
        let inserted = fit.inserted;
        let around = aligned - inserted as f64;
        let held = if inserted as f64 > around { around } else { aligned };
        (held / qlen.max(1) as f64).min(1.0)
    };
    let votes = h.votes as f64;
    let over_second = (votes - second as f64).max(0.0);
    let over_untried = (votes - untried as f64).max(0.0);
    let divergence = fit.divergence;
    let excess = (excess_of(divergence, h.error) - sample as f64).max(0.0);
    // (the bases of gaps past the first of each, over the aligned bases)
    let in_gaps = ((fit.edits as f64 - divergence * aligned) / aligned).max(0.0);
    // What the lead is measured against: the edits of the alignment, as many of which may
    // fall otherwise at the rival. In a divergent sample the sample's own differences fall
    // alike at both, and only the events beyond them count, where the alignment is one whose
    // score can be trusted that far: half the read or more, and little of it in gaps.
    let steady = aligned * 2.0 >= qlen as f64 && in_gaps <= 0.05;
    let noise = if sample > 0.0 && steady {
        ((divergence - sample as f64) * aligned).clamp(0.0, fit.edits as f64)
    } else if gap_events && excess < GAP_EVENTS_FIT {
        // (a long insertion or deletion of the sample is one event, and counts here what
        // it costs in the score that the lead is a difference of: counted by its bases, one
        // structural variant in the read would drown any lead. This holds for a read that
        // fits its place apart from the gap; in one that fits badly throughout, long gaps
        // are more often the steps of an alignment through copies of a repeat, and each
        // of their bases counts)
        fit.events as f64
    } else {
        fit.edits as f64
    };
    let z = has * lead / (2.0 * noise + lead + 1.0).sqrt();
    // A sample that diverges from the reference differs from it in structure as well: long
    // insertions and deletions, and sequence the reference lacks, which leaves part of a
    // read out of its alignment. There, long gaps say nothing against a place, and a part
    // left out says half as much.
    let (in_gaps, share) = if sample > 0.0 {
        (0.0, (1.0 + share) / 2.0)
    } else {
        (in_gaps, share)
    };
    // A rival within one edit is a tie, whatever else speaks for the place: which of the two
    // is reported is a toss, and the quality says so. (Places are scored alike, so equal
    // scores mean equal alignments; among reads with such a rival, half and more were wrong.)
    // In a divergent sample, so is a rival within one unmatched base.
    let tie = rival > 0 && (lead <= 1.0 || (sample > 0.0 && h.edit_lead.is_some_and(|l| l <= 1)));
    // Two things the weights above do not hold. One is about reads of sequence that the
    // genome has several copies of, known by another place that was tried and came within
    // three tenths of this one's score.
    //
    // The read of a copy that the reference lacks goes to the nearest copy the reference
    // has, and leads the others there by as much as a read at its own place would: the lead
    // says which copy is nearest, not that the read is from it. What tells the two apart is
    // how the read fits. One that fits its place a hundredth worse than its errors explain,
    // with a copy that near, is more likely from a copy that is not there than a diverged
    // read of this one (the doubt grows from one hundredth to two). A sample that diverges
    // from the reference does so unevenly, more in some places than its measure says: there
    // the doubt starts as much further out as the sample diverges. (A strong bin that was
    // not tried is no such sign: reads of variant-rich sequence with votes elsewhere were
    // mostly at their own place.)
    let beyond = 0.01 + sample as f64;
    let family = rival > 0 && (score - rival_score) * 10.0 < score * 3.0;
    // Another is about places that were never compared. Where several bins elsewhere had
    // about the votes of this one and were not tried, while another place had more votes
    // still, the vote cannot tell the candidates apart and only a few of them were
    // compared: a lead over those few says little about the rest. Reads of long arrays of
    // near-identical units are the case.
    let many_peers = h.peers >= 4 && h.votes < second;
    let x = W[0]
        + W[1] * over_second.min(4.0) / 4.0
        + W[2] * (h.min_occ.clamp(1, 256) as f64).log2() / 8.0
        + W[3] * z.min(4.0) / 4.0
        + W[4] * in_gaps.min(0.05) / 0.05
        + W[5] * over_untried.min(2.0) / 2.0
        + W[6] * aligned.min(2000.0) / 2000.0
        + W[7] * has
        + W[8] * excess.min(0.01) / 0.01
        + W[9] * (excess - 0.01).clamp(0.0, 0.03) / 0.03
        + W[10] * (excess - 0.04).clamp(0.0, 0.16) / 0.16
        + W[11] * share
        + COPY_EXCESS * ((family && copy_excess) as u8 as f64) * ((excess - beyond) / beyond).clamp(0.0, 1.0)
        + PEERS * ((many_peers && peers_doubt) as u8 as f64);
    let wrong = 1.0 / (1.0 + (-x).exp());
    let q = (-10.0 * wrong.max(1e-7).log10()).max(0.0);
    let k = SCALE.partition_point(|s| s.0 <= q);
    if k == SCALE.len() {
        return if tie { 3 } else { 60 };
    }
    let ((q0, m0), (q1, m1)) = (SCALE[k - 1], SCALE[k]);
    let written = (m0 + (q - q0) * (m1 - m0) / (q1 - q0)) as u8;
    if tie {
        return written.min(3);
    }
    written
}

/// [`quality_with`] with both of its hand-set terms and a long gap counted by its bases.
#[cfg(test)]
fn quality(h: &DnaHit, qlen: u32, sample: f32) -> u8 {
    quality_with(h, qlen, sample, (true, true, false))
}

/// The divergence of an alignment beyond what the read's own errors explain: beyond twice
/// the error the read claims, or that error and one base in a hundred if that is less.
fn excess_of(divergence: f64, claimed: f32) -> f64 {
    let claimed = claimed as f64;
    (divergence - (2.0 * claimed).min(claimed + 0.01)).max(0.0)
}

/// What one read says about how far the sample is from the reference: the divergence of its
/// primary record beyond the read's own errors, if the place is beyond doubt on grounds
/// that have nothing to do with divergence (none otherwise, and for a record that is not
/// the read's first).
///
/// A read at a wrong copy of a repeat diverges too, so only reads count whose place the
/// search itself vouches for: no other place was tried and scored, the place leads every
/// other in votes by four seeds or more, no place with support was left untried, and a
/// thousand bases or more are aligned. In a sample of the reference's own kind nearly all
/// such reads show no excess. A run takes a high quantile of these values over its first
/// reads as the sample's divergence ([`DnaOptions::divergence`]); the mapping quality then
/// doubts a place only for divergence beyond that.
pub fn sample_excess(h: &DnaHit) -> Option<f32> {
    let sure =
        !h.supplementary && h.rival == 0 && h.untried == 0 && h.votes >= h.second + 4 && h.qe - h.qs >= 1000;
    sure.then(|| excess_of(h.fit().divergence, h.error) as f32)
}

/// Drop the supplementary records of under `short` read bases whose place is a toss
/// (mapping quality under 3) and lies away from the read's other records (on another
/// sequence, or further than `near` bases from each of them). A short stretch of a read
/// left over between or beside its main parts, with several places as good as one another,
/// is most often a piece of a repeat or of an adapter: a record for it says nothing about
/// where the read is from, and reads as a breakpoint that is not there. A short piece
/// beside the rest of the read is kept whatever its quality: the inverted or repeated
/// stretch of a small rearrangement lies there.
fn prune(hits: &mut Vec<DnaHit>, short: u32, near: u32) {
    if short == 0 || hits.len() < 2 {
        return;
    }
    let lone = |i: usize| {
        let h = &hits[i];
        h.supplementary
            && h.mapq < 3
            && h.qe - h.qs < short
            && !hits.iter().enumerate().any(|(j, o)| {
                j != i
                    && o.rid == h.rid
                    && o.ts < h.te.saturating_add(near)
                    && h.ts < o.te.saturating_add(near)
            })
    };
    let drop: Vec<bool> = (0..hits.len()).map(lone).collect();
    let mut i = 0;
    hits.retain(|_| {
        i += 1;
        !drop[i - 1]
    });
}

/// The operations with matches and mismatches as one `M` run.
fn merged(ops: &[u32]) -> impl Iterator<Item = (u32, u32)> + '_ {
    let mut i = 0;
    std::iter::from_fn(move || {
        let c = *ops.get(i)?;
        let op = if c & 15 == X { M } else { c & 15 };
        let mut l = c >> 4;
        i += 1;
        while op == M && ops.get(i).is_some_and(|n| matches!(n & 15, M | X)) {
            l += ops[i] >> 4;
            i += 1;
        }
        Some((l, op))
    })
}

/// `n` in decimal and the letter `op` after it: an operation of a CIGAR string. A read has
/// thousands of them, and the formatting machinery costs several times the digits.
#[inline]
fn cigar_op(n: u32, op: u8, out: &mut Vec<u8>) {
    let mut text = [0u8; 11];
    text[10] = op;
    let (mut at, mut n) = (10, n);
    loop {
        at -= 1;
        text[at] = b'0' + (n % 10) as u8;
        n /= 10;
        if n == 0 {
            break;
        }
    }
    out.extend_from_slice(&text[at..]);
}

fn cigar_text(h: &DnaHit, qlen: u32, eqx_clip: (u8, u8), out: &mut Vec<u8>) {
    let (head, tail) = if h.reverse {
        (qlen - h.qe, h.qs)
    } else {
        (h.qs, qlen - h.qe)
    };
    if head > 0 {
        cigar_op(head, eqx_clip.0, out);
    }
    for (l, op) in merged(&h.ops) {
        cigar_op(l, b"MID"[op as usize], out);
    }
    if tail > 0 {
        cigar_op(tail, eqx_clip.1, out);
    }
}

/// The PAF line of a record: the twelve columns, then `tp:A:P`, `NM`, `AS`, what the mapping
/// quality is made from (`nv` seeds that voted, `rv` the rival's score, `nc` seeds cast, `nu`
/// votes of the strongest untried place, `nr` close rivals, `sb` votes of the strongest other
/// place, `u1` seeds that occur once, `mo` fewest occurrences of a seed, `ro`, `so` and `uo` as
/// `rv`, `sb` and `nu` of places for the same read bases, `de` divergence with each gap counted once,
/// `er` the error the read claims, `el` the lead in unmatched bases where there is one, `np`
/// untried places with about this one's votes, `nt` places tried) and `cg:Z` (without clips).
pub fn paf_line(ix: &GenomeIndex, name: &str, qlen: u32, h: &DnaHit, out: &mut Vec<u8>) {
    use std::io::Write as _;
    let (qspan, tspan) = spans(&h.ops);
    let indel: u32 = h
        .ops
        .iter()
        .filter(|c| matches!(*c & 15, I | D))
        .map(|c| c >> 4)
        .sum();
    let matches: u32 = h.ops.iter().filter(|c| *c & 15 == M).map(|c| c >> 4).sum();
    let mlen = matches + (h.edits - indel);
    debug_assert!(qspan == h.qe - h.qs && tspan == h.te - h.ts);
    let _ = write!(
        out,
        "{name}\t{qlen}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\ttp:A:P\tNM:i:{}\tAS:i:{}\tnv:i:{}\trv:i:{}\tnc:i:{}\tnu:i:{}\tnr:i:{}\tsb:i:{}\tu1:i:{}\tmo:i:{}\tro:i:{}\tso:i:{}\tuo:i:{}\tde:f:{:.5}\ter:f:{:.5}",
        h.qs,
        h.qe,
        if h.reverse { '-' } else { '+' },
        ix.names()[h.rid as usize],
        ix.seq_len(h.rid as usize),
        h.ts,
        h.te,
        matches,
        mlen + indel,
        h.mapq,
        h.edits,
        h.score,
        h.votes,
        h.rival,
        h.cast,
        h.untried,
        h.close,
        h.second,
        h.unique,
        h.min_occ,
        h.rival_over,
        h.second_over,
        h.untried_over,
        gap_compressed(&h.ops),
        h.error,
    );
    if let Some(lead) = h.edit_lead {
        let _ = write!(out, "\tel:i:{lead}");
    }
    let _ = write!(out, "\tnp:i:{}\tnt:i:{}", h.peers, h.tries);
    out.extend_from_slice(b"\tcg:Z:");
    for (l, op) in merged(&h.ops) {
        cigar_op(l, b"MID"[op as usize], out);
    }
    out.push(b'\n');
}

/// The SAM records of a read's hits: soft clips, the sequence on every record, `NM`, `AS`, and
/// `SA` when the read has more than one record.
pub fn sam_lines(
    ix: &GenomeIndex,
    name: &str,
    read: &[u8],
    qual: Option<&[u8]>,
    hits: &[DnaHit],
    out: &mut Vec<u8>,
) {
    sam_lines_with(
        ix,
        name,
        read,
        qual,
        hits,
        &crate::dna_tags::RecordExtras::default(),
        out,
    );
}

/// [`sam_lines`] with the optional parts of `x`: hard clips on supplementary records (their
/// sequence and qualities then hold only the aligned bases), `MD`, `cs`, `RG` and copied tags.
pub fn sam_lines_with(
    ix: &GenomeIndex,
    name: &str,
    full_read: &[u8],
    full_qual: Option<&[u8]>,
    hits: &[DnaHit],
    x: &crate::dna_tags::RecordExtras,
    out: &mut Vec<u8>,
) {
    use std::io::Write as _;
    let qlen = full_read.len() as u32;
    for (i, h) in hits.iter().enumerate() {
        let flag = if h.reverse { 16 } else { 0 } | if h.supplementary { 2048 } else { 0 };
        let _ = write!(
            out,
            "{name}\t{flag}\t{}\t{}\t{}\t",
            ix.names()[h.rid as usize],
            h.ts + 1,
            h.mapq
        );
        let hard = x.hard(h);
        let (read, qual) = if hard {
            let (s, e) = (h.qs as usize, h.qe as usize);
            (
                &full_read[s..e],
                full_qual.filter(|q| q.len() == full_read.len()).map(|q| &q[s..e]),
            )
        } else {
            (full_read, full_qual)
        };
        cigar_text(h, qlen, if hard { (b'H', b'H') } else { (b'S', b'S') }, out);
        out.extend_from_slice(b"\t*\t0\t0\t");
        if h.reverse {
            // (complemented in place of the copy, then turned around: two passes of vector
            // code, where one pass from the end goes a base at a time)
            let at = out.len();
            out.extend(read.iter().map(|&b| {
                let l = b | 0x20;
                if (l == b'a') | (l == b't') {
                    (b & 0xdf) ^ 0x15
                } else if (l == b'c') | (l == b'g') {
                    (b & 0xdf) ^ 0x04
                } else {
                    b'N'
                }
            }));
            out[at..].reverse();
        } else {
            out.extend_from_slice(read);
        }
        out.push(b'\t');
        match qual.filter(|q| q.len() == read.len()) {
            Some(q) if h.reverse => {
                let at = out.len();
                out.extend_from_slice(q);
                out[at..].reverse();
            }
            Some(q) => out.extend_from_slice(q),
            None => out.push(b'*'),
        }
        let _ = write!(out, "\tNM:i:{}\tAS:i:{}", h.edits, h.score);
        if hits.len() > 1 {
            out.extend_from_slice(b"\tSA:Z:");
            sa_text(ix, qlen, hits, i, out);
        }
        crate::dna_tags::sam_tags(ix, full_read, h, x, out);
        out.push(b'\n');
    }
}

/// The value of the `SA` tag of record `i` of a read: its other records as minimap2 writes
/// them (sequence, position, strand, a short CIGAR of clip, aligned bases and the length
/// difference, mapping quality, edits).
pub fn sa_text(ix: &GenomeIndex, qlen: u32, hits: &[DnaHit], i: usize, out: &mut Vec<u8>) {
    use std::io::Write as _;
    for (j, o) in hits.iter().enumerate() {
        if j == i {
            continue;
        }
        let (qspan, tspan) = spans(&o.ops);
        let (head, tail) = if o.reverse {
            (qlen - o.qe, o.qs)
        } else {
            (o.qs, qlen - o.qe)
        };
        let _ = write!(
            out,
            "{},{},{},",
            ix.names()[o.rid as usize],
            o.ts + 1,
            if o.reverse { '-' } else { '+' }
        );
        if head > 0 {
            let _ = write!(out, "{head}S");
        }
        let _ = write!(out, "{}M", qspan.min(tspan));
        if tspan > qspan {
            let _ = write!(out, "{}D", tspan - qspan);
        } else if qspan > tspan {
            let _ = write!(out, "{}I", qspan - tspan);
        }
        if tail > 0 {
            let _ = write!(out, "{tail}S");
        }
        let _ = write!(out, ",{},{};", o.mapq, o.edits);
    }
}

/// The operations of a record with its clips (soft, or `hard`), for a BAM record.
pub fn bam_ops(h: &DnaHit, qlen: u32, hard: bool, out: &mut Vec<u32>) {
    out.clear();
    let (head, tail) = if h.reverse {
        (qlen - h.qe, h.qs)
    } else {
        (h.qs, qlen - h.qe)
    };
    // (BAM's hard clip, `H`, is the operation after the soft clip)
    let clip = if hard { S + 1 } else { S };
    if head > 0 {
        out.push(head << 4 | clip);
    }
    out.extend(merged(&h.ops).map(|(l, op)| l << 4 | op));
    if tail > 0 {
        out.push(tail << 4 | clip);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::index::BuildOptions;

    /// A reproducible random sequence.
    fn random(n: usize, mut x: u64) -> Vec<u8> {
        (0..n)
            .map(|_| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                b"ACGT"[(x >> 33) as usize & 3]
            })
            .collect()
    }

    fn revcomp(s: &[u8]) -> Vec<u8> {
        s.iter()
            .rev()
            .map(|&b| match b {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                _ => b'A',
            })
            .collect()
    }

    fn mapper(genome: &[u8]) -> DnaMapper {
        let mut fa = b">g\n".to_vec();
        fa.extend_from_slice(genome);
        fa.push(b'\n');
        let ix = GenomeIndex::build_from_reader(&fa[..], &BuildOptions::default()).unwrap();
        DnaMapper::new(Arc::new(ix), DnaOptions::default())
    }

    /// Read and genome bases of the operations, and the edits recounted on the sequences.
    fn check(h: &DnaHit, read: &[u8], genome: &[u8]) {
        let seg = if h.reverse {
            revcomp(&read[h.qs as usize..h.qe as usize])
        } else {
            read[h.qs as usize..h.qe as usize].to_vec()
        };
        let g = &genome[h.ts as usize..h.te as usize];
        let (mut q, mut t, mut e) = (0usize, 0usize, 0u32);
        for &c in &h.ops {
            let l = (c >> 4) as usize;
            match c & 15 {
                M => {
                    assert_eq!(&seg[q..q + l], &g[t..t + l], "a run of matches that is not one");
                    q += l;
                    t += l;
                }
                X => {
                    assert!(seg[q..q + l].iter().zip(&g[t..t + l]).all(|(a, b)| a != b));
                    e += l as u32;
                    q += l;
                    t += l;
                }
                I => {
                    e += l as u32;
                    q += l;
                }
                _ => {
                    e += l as u32;
                    t += l;
                }
            }
        }
        assert_eq!((q, t, e), (seg.len(), g.len(), h.edits));
    }

    #[test]
    fn cigar_operations_and_the_other_strand_in_sam() {
        let mut out = Vec::new();
        for n in [0, 7, 10, 99, 100, 65_535, 1_000_000, u32::MAX] {
            out.clear();
            cigar_op(n, b'M', &mut out);
            assert_eq!(String::from_utf8(out.clone()).unwrap(), format!("{n}M"));
        }
        // a reverse record carries the other strand, its symbols that are no bases as N
        let g = random(3000, 11);
        let m = mapper(&g);
        let mut read = revcomp(&g[500..2500]);
        read[1000] = b'n';
        read[3] = b'c';
        let qual: Vec<u8> = (0..read.len()).map(|i| b'!' + (i % 40) as u8).collect();
        let hits = m.map(&read, &mut DnaScratch::default());
        assert!(hits.len() == 1 && hits[0].reverse);
        out.clear();
        sam_lines(&m.index, "r", &read, Some(&qual), &hits, &mut out);
        let text = String::from_utf8(out).unwrap();
        let fields: Vec<&str> = text.trim_end().split('\t').collect();
        let want: Vec<u8> = read
            .iter()
            .rev()
            .map(|&b| match b {
                b'A' | b'a' => b'T',
                b'C' | b'c' => b'G',
                b'G' | b'g' => b'C',
                b'T' | b't' => b'A',
                _ => b'N',
            })
            .collect();
        assert_eq!(fields[9].as_bytes(), &want[..]);
        assert!(fields[10].bytes().eq(qual.iter().rev().copied()));
    }

    #[test]
    fn a_place_is_scored_by_its_operations() {
        // 100 matches, 2 mismatches, an insertion of 10, 100 matches, a deletion of 800
        let ops = [100 << 4 | M, 2 << 4 | X, 10 << 4 | I, 100 << 4 | M, 800 << 4 | D];
        assert_eq!(place_gap(10), 10);
        assert_eq!(place_gap(50), 50);
        assert_eq!(place_gap(800), 50 + 10 * 4);
        assert_eq!(score_of(&ops, 4), 202 - 4 * (2 + 10 + 90));
        // a long gap costs less than as many mismatches, and more than a short one
        assert!(place_gap(800) < 800 && place_gap(800) > place_gap(100));
    }

    #[test]
    fn codes_by_arithmetic_are_the_table() {
        for b in 0..=255u8 {
            assert_eq!(code_of(b), crate::index::code(b), "symbol {b}");
        }
    }

    #[test]
    fn both_strands_of_a_read_of_any_length() {
        let m = mapper(&random(2000, 9));
        let mut sc = DnaScratch::default();
        for n in [52, 57, 64, 71, 200, 333] {
            let mut read = random(n, n as u64);
            read[n / 3] = b'N';
            read[n - 1] = b'n';
            assert!(m.prepare(&read, &mut sc));
            let want: Vec<u8> = read.iter().map(|&b| crate::index::code(b)).collect();
            assert_eq!(sc.codes[0], want);
            let other: Vec<u8> = want
                .iter()
                .rev()
                .map(|&c| if c < 4 { 3 - c } else { 4 })
                .collect();
            assert_eq!(sc.codes[1], other);
            assert!(sc.masked && sc.pcodes[1].iter().zip(&other).all(|(&p, &c)| p == c & 3));
        }
        assert!(!m.prepare(&vec![b'N'; 500], &mut sc));
    }

    #[test]
    fn votes_sort_by_place_whatever_their_number() {
        // (a short list is sorted by comparisons, a long one by counting: the same order)
        let mut x = 88172645463325252u64;
        for n in [0, 1, 7, RADIX_FROM - 1, RADIX_FROM, 5 * RADIX_FROM + 3] {
            // votes as seeds cast them: by seed number, each seed's by diagonal
            let mut v: Vec<u64> = Vec::new();
            let mut id = 0u64;
            while v.len() < n {
                id += 1;
                let mut places: Vec<u64> = (0..1 + id % 5)
                    .map(|_| {
                        x ^= x << 13;
                        x ^= x >> 7;
                        x ^= x << 17;
                        (x >> 40) % (3 << 20)
                    })
                    .collect();
                places.sort_unstable();
                places.dedup();
                let o = id & 1;
                v.extend(
                    places
                        .iter()
                        .map(|d| o << 63 | (d >> 10) << VOTE_PLACE | id << 10 | (d & 1023)),
                );
            }
            v.sort_by_key(|x| x >> 63);
            let mut want = v.clone();
            want.sort_unstable();
            sort_votes(&mut v, &mut Vec::new());
            assert_eq!(v, want, "{n} votes");
        }
    }

    #[test]
    fn extension_finds_the_fewest_edits() {
        let g = random(600, 7);
        let mut a = g[..500].to_vec();
        a[100] = if a[100] == b'A' { b'C' } else { b'A' };
        a.remove(300);
        a.insert(200, b'T');
        let code = |s: &[u8]| s.iter().map(|&b| crate::index::code(b)).collect::<Vec<_>>();
        let (mut waves, mut ops) = (Vec::new(), Vec::new());
        let end = End::Free {
            edit_cost: 8,
            drop: 100,
        };
        let (qu, gu, e, complete) = extend(&code(&a), &code(&g), end, 500, &mut waves, &mut ops).unwrap();
        assert!(complete);
        assert_eq!((qu, gu), (500, 500));
        assert!(e <= 3, "{e} edits for a mismatch, an insertion and a deletion");
        assert_eq!(spans(&ops), (500, 500));
        // (an extension into unrelated sequence stops where the two stopped matching)
        let mut b = g[..200].to_vec();
        b.extend(random(300, 99));
        ops.clear();
        let (qu, _, _, complete) = extend(&code(&b), &code(&g), end, 500, &mut waves, &mut ops).unwrap();
        assert!(!complete && (195..=215).contains(&qu), "stopped at {qu}");
    }

    #[test]
    fn a_read_maps_to_where_it_is_from_on_either_strand() {
        let g = random(60_000, 1);
        let m = mapper(&g);
        let mut sc = DnaScratch::default();
        let mut read = g[20_000..26_000].to_vec();
        read[1000] = if read[1000] == b'G' { b'T' } else { b'G' };
        for (rd, reverse) in [(read.clone(), false), (revcomp(&read), true)] {
            let hits = m.map(&rd, &mut sc);
            assert_eq!(hits.len(), 1);
            let h = &hits[0];
            assert_eq!(
                (h.ts, h.te, h.qs, h.qe, h.reverse, h.edits),
                (20_000, 26_000, 0, 6000, reverse, 1)
            );
            assert!(!h.supplementary && h.mapq >= 30);
            check(h, &rd, &g);
        }
    }

    #[test]
    fn an_adapter_at_an_end_is_clipped_and_a_variant_near_an_end_is_not() {
        let g = random(60_000, 1);
        let m = mapper(&g);
        let mut sc = DnaScratch::default();
        // sequence of another kind at both ends of the read, as an adapter left on it
        let mut read = random(30, 7);
        read.extend_from_slice(&g[20_000..24_000]);
        read.extend(random(40, 9));
        for (rd, reverse) in [(read.clone(), false), (revcomp(&read), true)] {
            let hits = m.map(&rd, &mut sc);
            assert_eq!(hits.len(), 1);
            let h = &hits[0];
            let (qs, qe) = if reverse { (40, 4040) } else { (30, 4030) };
            // (a few bases of the adapter may match by chance, at the price of a mismatch)
            assert!(
                h.qs.abs_diff(qs) <= 8 && h.qe.abs_diff(qe) <= 8,
                "{} {}",
                h.qs,
                h.qe
            );
            assert!(h.ts.abs_diff(20_000) <= 8 && h.te.abs_diff(24_000) <= 8);
            assert!(h.edits <= 2 && h.reverse == reverse);
            assert!(matches!(h.ops[0] & 15, M) && matches!(h.ops[h.ops.len() - 1] & 15, M));
            check(h, &rd, &g);
        }
        // one changed base three from an end, and a base missing five from the other: the
        // read's own differences, which stay in the alignment
        let mut read = g[30_000..30_005].to_vec();
        read.extend_from_slice(&g[30_006..34_000]);
        let n = read.len();
        read[n - 4] = if read[n - 4] == b'G' { b'T' } else { b'G' };
        let hits = m.map(&read, &mut sc);
        let h = &hits[0];
        assert_eq!(
            (h.qs, h.qe, h.ts, h.te, h.edits),
            (0, n as u32, 30_000, 34_000, 2)
        );
        check(h, &read, &g);
        // the rule itself: an end is cut where its score is lowest, within the reach
        let ops = |v: &[(u32, u32)]| v.iter().map(|&(l, op)| l << 4 | op).collect::<Vec<u32>>();
        let x = ops(&[
            (3, M),
            (2, X),
            (1, M),
            (1, I),
            (2, M),
            (3, D),
            (900, M),
            (1, X),
            (2, M),
        ]);
        assert_eq!(clip(&x), [(6, 9, 11), (0, 0, 0)]);
        // (a bad stretch further in than the reach is not an end)
        let x = ops(&[(600, M), (40, X), (600, M)]);
        assert_eq!(clip(&x), [(0, 0, 0), (0, 0, 0)]);
        // a read that fits badly throughout stays whole
        let mut read = g[40_000..40_150].to_vec();
        read.extend(random(140, 11));
        let hits = m.map(&read, &mut sc);
        assert!(hits.is_empty() || hits[0].qe - hits[0].qs >= 150);
    }

    #[test]
    fn a_short_read_is_sure_of_a_place_only_when_it_has_no_copy() {
        // A stretch that the genome holds twice, a base apart in two hundred: a short read
        // of one copy matches it exactly and the other nearly, so its place is in doubt
        // whichever it is given; a short read from elsewhere has one place.
        let mut g = random(80_000, 3);
        let copy: Vec<u8> = g[10_000..12_000].to_vec();
        g[50_000..52_000].copy_from_slice(&copy);
        for k in (50_100..52_000).step_by(200) {
            g[k] = if g[k] == b'A' { b'C' } else { b'A' };
        }
        let m = mapper(&g);
        let mut sc = DnaScratch::default();
        let alone = m.map(&g[30_000..30_400], &mut sc);
        assert_eq!((alone[0].ts, alone[0].te, alone[0].edits), (30_000, 30_400, 0));
        assert_eq!(alone[0].mapq, 60);
        assert!(alone[0].rival == 0 && alone[0].second == 0 && alone[0].unique > 0);
        let twin = m.map(&g[10_500..10_900], &mut sc);
        assert_eq!((twin[0].ts, twin[0].te, twin[0].edits), (10_500, 10_900, 0));
        // (the other copy was tried, and reached nearly the same score)
        assert!(twin[0].rival > 0 && twin[0].second > 0);
        assert!(twin[0].mapq < alone[0].mapq);
    }

    #[test]
    fn one_quality_at_every_base_says_nothing_of_the_read() {
        let g = random(60_000, 5);
        let m = mapper(&g);
        let mut sc = DnaScratch::default();
        let read = &g[20_000..23_000];
        let same = vec![b'I'; read.len()];
        let hits = m.map_with_qualities(read, Some(&same), &mut sc);
        assert_eq!(sc.quality_error(), None);
        assert_eq!(hits[0].error, m.opt.typical_error);
        let mut mixed = same.clone();
        mixed[7] = b'5';
        let hits = m.map_with_qualities(read, Some(&mixed), &mut sc);
        assert!(sc.quality_error().is_some_and(|e| e > 0.0));
        assert!(hits[0].error > 0.0 && hits[0].error != m.opt.typical_error);
    }

    #[test]
    fn a_read_with_another_symbol_aligns_as_one_with_a_mismatch_there() {
        // A read of the four bases is compared as packed words, any other through the
        // byte-wise search: the two must align alike, with the other symbol a mismatch.
        let g = random(60_000, 5);
        let m = mapper(&g);
        let mut sc = DnaScratch::default();
        let mut read = g[30_000..37_000].to_vec();
        read.remove(5000);
        read.insert(2500, b'A');
        read[4000] = if read[4000] == b'C' { b'G' } else { b'C' };
        read[1000] = if read[1000] == b'A' { b'T' } else { b'A' };
        for reverse in [false, true] {
            let rd = if reverse { revcomp(&read) } else { read.clone() };
            let mut ot = rd.clone();
            ot[if reverse { rd.len() - 1001 } else { 1000 }] = b'N';
            let hits = m.map(&rd, &mut sc);
            assert!(sc.clean);
            let hits_other = m.map(&ot, &mut sc);
            assert!(!sc.clean);
            assert_eq!((hits.len(), hits_other.len()), (1, 1));
            let (h, o) = (&hits[0], &hits_other[0]);
            assert_eq!(
                (h.ts, h.te, h.qs, h.qe, h.reverse),
                (30_000, 37_000, 0, 7000, reverse)
            );
            assert_eq!(
                (h.ts, h.te, h.qs, h.qe, h.reverse, h.edits, &h.ops),
                (o.ts, o.te, o.qs, o.qe, o.reverse, o.edits, &o.ops)
            );
            check(h, &rd, &g);
            // (the other read has the same operations, which were just checked)
        }
    }

    #[test]
    fn a_deletion_and_an_insertion_stay_in_one_record() {
        let g = random(80_000, 2);
        let m = mapper(&g);
        let mut sc = DnaScratch::default();
        // 3 kb, then 700 genome bases skipped, 3 kb, 400 bases that are not in the genome, 3 kb
        let mut read = g[10_000..13_000].to_vec();
        read.extend_from_slice(&g[13_700..16_700]);
        read.extend(random(400, 5));
        read.extend_from_slice(&g[16_700..19_700]);
        let hits = m.map(&read, &mut sc);
        assert_eq!(hits.len(), 1, "{hits:?}");
        let h = &hits[0];
        assert_eq!((h.ts, h.te, h.qs, h.qe), (10_000, 19_700, 0, 9400));
        check(h, &read, &g);
        let long: Vec<(u32, u32)> = h
            .ops
            .iter()
            .filter(|c| *c >> 4 >= 100 && *c & 15 != M)
            .map(|c| (c >> 4, c & 15))
            .collect();
        assert_eq!(long, [(700, D), (400, I)]);
    }

    #[test]
    fn the_far_side_of_a_long_deletion_is_no_other_place() {
        let g = random(120_000, 7);
        let m = mapper(&g);
        let mut sc = DnaScratch::default();
        // 5 kb, 6 kb of the genome skipped, 5 kb: the two sides vote in bins far apart
        let mut read = g[20_000..25_000].to_vec();
        read.extend_from_slice(&g[31_000..36_000]);
        let hits = m.map(&read, &mut sc);
        assert_eq!(hits.len(), 1, "{hits:?}");
        let h = &hits[0];
        assert_eq!((h.ts, h.te, h.qs, h.qe), (20_000, 36_000, 0, 10_000));
        assert_eq!((h.rival, h.second, h.untried), (0, 0, 0), "{h:?}");
        assert_eq!(h.mapq, 60);
    }

    #[test]
    fn an_inversion_and_a_distant_part_get_records_of_their_own() {
        let g = random(200_000, 3);
        let m = mapper(&g);
        let mut sc = DnaScratch::default();
        // 4 kb, 2 kb of the other strand in place, 4 kb, then 3 kb from 100 kb away
        let mut read = g[30_000..34_000].to_vec();
        read.extend(revcomp(&g[34_000..36_000]));
        read.extend_from_slice(&g[36_000..40_000]);
        read.extend_from_slice(&g[140_000..143_000]);
        let mut hits = m.map(&read, &mut sc);
        assert_eq!(hits.iter().filter(|h| !h.supplementary).count(), 1);
        for h in &hits {
            check(h, &read, &g);
        }
        hits.sort_by_key(|h| h.qs);
        let want = [
            (0, 4000, 30_000, 34_000, false),
            (4000, 6000, 34_000, 36_000, true),
            (6000, 10_000, 36_000, 40_000, false),
            (10_000, 13_000, 140_000, 143_000, false),
        ];
        assert_eq!(hits.len(), want.len());
        // (a breakpoint may sit a base or two either way where the two sides share bases)
        for (h, w) in hits.iter().zip(want) {
            let near = |a: u32, b: u32| a.abs_diff(b) <= 3;
            assert!(
                near(h.qs, w.0) && near(h.qe, w.1) && near(h.ts, w.2) && near(h.te, w.3) && h.reverse == w.4,
                "{h:?}"
            );
        }
        // SAM: every record names the three others.
        let mut sam = Vec::new();
        sam_lines(&m.index, "r", &read, None, &hits, &mut sam);
        let text = String::from_utf8(sam).unwrap();
        assert_eq!(text.lines().count(), 4);
        assert!(text.lines().all(|l| {
            l.split("SA:Z:")
                .nth(1)
                .is_some_and(|sa| sa.matches(';').count() == 3)
        }));
    }

    /// A read of a sample 3% from the genome: every thirty-third base changed.
    fn diverged(seq: &[u8]) -> Vec<u8> {
        let mut read = seq.to_vec();
        for i in (7..read.len()).step_by(33) {
            read[i] = match read[i] {
                b'A' => b'C',
                b'C' => b'G',
                b'G' => b'T',
                _ => b'A',
            };
        }
        read
    }

    #[test]
    fn divergence_is_held_against_a_place_only_beyond_the_sample_s() {
        let g = random(120_000, 9);
        let m = mapper(&g);
        let mut sc = DnaScratch::default();
        // A read with no other place counts when a run measures the sample.
        let whole = diverged(&g[40_000..52_000]);
        let hits = m.map(&whole, &mut sc);
        assert_eq!(hits.len(), 1);
        check(&hits[0], &whole, &g);
        let excess = sample_excess(&hits[0]).expect("a place beyond doubt");
        assert!((0.02..0.04).contains(&excess), "{excess}");
        // 8 kb of the genome 3% away, then 4 kb that the genome lacks. In a sample of the
        // genome's kind the divergence and the part left out are held against the place; in
        // one known to be 3% away they are what its reads look like.
        let mut read = diverged(&g[40_000..48_000]);
        read.extend(random(4000, 31));
        let hits = m.map(&read, &mut sc);
        assert_eq!((hits[0].qs, hits[0].ts), (0, 40_000));
        assert!(hits[0].mapq < 60, "{}", hits[0].mapq);
        sc.set_divergence(Some(0.03));
        assert_eq!(m.map(&read, &mut sc)[0].mapq, 60);
        // The same from the setting, and for records mapped before the value was known.
        let opt = DnaOptions {
            divergence: 0.03,
            ..Default::default()
        };
        let set = DnaMapper::new(m.index.clone(), opt);
        let mut fresh = DnaScratch::default();
        assert_eq!(set.map(&read, &mut fresh)[0].mapq, 60);
        fresh.set_pending(true);
        let mut held = m.map(&read, &mut fresh);
        assert!(held[0].mapq < 60);
        m.requalify(&mut held, read.len() as u32, 0.03);
        assert_eq!(held[0].mapq, 60);
        // A read that agrees with the genome is sure either way.
        sc.set_divergence(None);
        assert_eq!(m.map(&g[60_000..70_000], &mut sc)[0].mapq, 60);
    }

    #[test]
    fn a_part_of_the_read_elsewhere_is_no_rival_for_the_same_bases() {
        let g = random(300_000, 12);
        let m = mapper(&g);
        let mut sc = DnaScratch::default();
        // 6 kb from one place, then 4 kb from 150 kb away: two records
        let mut read = g[50_000..56_000].to_vec();
        read.extend_from_slice(&g[200_000..204_000]);
        let hits = m.map(&read, &mut sc);
        assert_eq!(hits.len(), 2);
        let h = &hits[0];
        assert_eq!((h.qs, h.ts), (0, 50_000));
        // (whatever the other part counts as a rival of the whole stretch, it holds none of
        // the bases of this record)
        assert_eq!((h.rival_over, h.second_over, h.untried_over), (0, 0, 0), "{h:?}");
    }

    #[test]
    fn a_part_of_the_read_with_a_record_of_its_own_is_no_rival() {
        let g = random(300_000, 12);
        let m = mapper(&g);
        let mut sc = DnaScratch::default();
        // a read that covers a place and then the same place on the other strand, and one
        // that covers two places: two records each, both sure
        let mut fold = g[50_000..53_000].to_vec();
        fold.extend(revcomp(&g[50_200..53_000]));
        let mut split = g[50_000..56_000].to_vec();
        split.extend_from_slice(&g[200_000..204_000]);
        for read in [&fold, &split] {
            let hits = m.map(read, &mut sc);
            assert_eq!(hits.len(), 2);
            for h in &hits {
                assert_eq!((h.rival, h.second), (0, 0), "{h:?}");
                assert_eq!(h.mapq, 60, "{h:?}");
                check(h, read, &g);
            }
        }
        // without the rule, the first record of the fold has the second as its rival
        let mut plain = mapper(&g);
        plain.opt.own_parts = false;
        let hits = plain.map(&fold, &mut sc);
        assert!(hits[0].rival > 0 && hits[0].mapq < 60);
    }

    /// A piece of `len` matched bases at read position `q` and genome position `t`.
    fn matched(q: u32, t: u32, len: u32) -> Piece {
        Piece {
            qa: q,
            qb: q + len,
            ts: t,
            te: t + len,
            ops: vec![len << 4 | M],
            score: len as i32,
            placed: len as i32,
            votes: 12,
            min_occ: 1,
            ..Default::default()
        }
    }

    #[test]
    fn a_place_for_another_part_that_is_not_on_record_is_the_rival() {
        let g = random(300_000, 14);
        let mut m = mapper(&g);
        let mut sc = DnaScratch::default();
        // 3 kb at one place and 2 kb at another: when the first part was placed, the second
        // was tried at its own place and, less well, at a third
        let mut read = g[50_000..53_000].to_vec();
        read.extend_from_slice(&g[200_000..202_000]);
        let other = |ts: u32, te: u32, rival: i32, votes: u32| Apart {
            o: 0,
            ts,
            te,
            qa: 3000,
            qb: 3000 + te - ts,
            rival,
            votes,
            line: false,
        };
        let pieces = || {
            let mut first = matched(0, 50_000, 3000);
            (first.rival, first.second_far) = (1500, 5);
            first.apart = vec![other(200_000, 202_000, 1500, 5), other(120_000, 121_000, 900, 3)];
            vec![first, matched(3000, 200_000, 2000)]
        };
        let mut records = |m: &DnaMapper| {
            assert!(m.prepare(&read, &mut sc));
            (sc.edit_cost, sc.error) = (4, 0.002);
            let hits = m.finish(&mut sc, read.len() as u32, &mut pieces());
            (hits[0].rival, hits[0].second)
        };
        // the part on record is no rival, the place that is not on record is
        assert_eq!(records(&m), (900, 3));
        m.opt.part_rivals = false;
        assert_eq!(records(&m), (1500, 5));
    }

    #[test]
    fn the_far_side_of_a_skip_joined_into_the_record_is_no_rival() {
        let g = random(300_000, 15);
        let mut m = mapper(&g);
        let mut sc = DnaScratch::default();
        // 3 kb, 200 bases of other sequence where the genome has 2 kb, then 2 kb: each
        // side was extended from on its own and credited with the other, so each stood
        // level with the other as its rival
        let mut read = g[50_000..53_000].to_vec();
        read.extend(random(200, 77));
        read.extend_from_slice(&g[55_000..57_000]);
        let side = |q: u32, t: u32, len: u32, other: (u32, u32, u32)| {
            let mut p = matched(q, t, len);
            (p.rival, p.credit) = (len as i32, 1500);
            p.apart = vec![Apart {
                o: 0,
                ts: other.1,
                te: other.1 + other.2,
                qa: other.0,
                qb: other.0 + other.2,
                rival: len as i32,
                votes: 0,
                line: true,
            }];
            p
        };
        let pieces = || {
            vec![
                side(0, 50_000, 3000, (3200, 55_000, 2000)),
                side(3200, 55_000, 2000, (0, 50_000, 3000)),
            ]
        };
        let mut record = |m: &DnaMapper| {
            assert!(m.prepare(&read, &mut sc));
            (sc.edit_cost, sc.error) = (4, 0.002);
            let hits = m.finish(&mut sc, read.len() as u32, &mut pieces());
            assert_eq!((hits.len(), hits[0].qs, hits[0].qe), (1, 0, 5200));
            (hits[0].rival, hits[0].score)
        };
        assert_eq!(record(&m).0, 0);
        // without the rule the record ties with a part of itself
        m.opt.joined_parts = false;
        let (rival, score) = record(&m);
        assert_eq!(rival, score);
    }

    #[test]
    fn a_record_that_is_mostly_an_insertion_holds_little_of_the_read() {
        let ops = |v: &[(u32, u32)]| v.iter().map(|&(l, op)| l << 4 | op).collect::<Vec<u32>>();
        let hit = |ops: Vec<u32>| DnaHit {
            te: spans(&ops).1,
            qe: spans(&ops).0,
            edits: edits_of(&ops),
            score: 600,
            ops,
            votes: 12,
            min_occ: 1,
            error: 0.001,
            edit_cost: 4,
            ..Default::default()
        };
        // two stretches of 300 bases around 6 kb that are not there, the same stretches
        // alone in a read as long, and a record with an insertion shorter than the rest
        let around = quality(&hit(ops(&[(300, M), (6000, I), (300, M)])), 6600, 0.0);
        let alone = quality(&hit(ops(&[(600, M)])), 6600, 0.0);
        let inside = quality(&hit(ops(&[(3600, M), (2700, I), (300, M)])), 6600, 0.0);
        assert!(around <= alone && around < inside, "{around} {alone} {inside}");
    }

    #[test]
    fn credit_for_a_line_past_a_skip_counts_only_if_it_came_true() {
        // a piece of 7,800 with 700 more thought to lie past a skip, against a rival of 8,000
        // (written, as `place` does, beside the piece alone: 7,800 - (8,500 - 8,000))
        assert_eq!(standing(7800, 7300, 700, 700), 500);
        assert_eq!(standing(7800, 7300, 700, 2000), 500);
        // the rest of the read went elsewhere: the rival is the better place of the two
        assert_eq!(standing(7800, 7300, 700, 0), 0);
        assert_eq!(standing(7800, 7300, 700, 400), 200);
        // (no credit, nothing to come true)
        assert_eq!(standing(7800, 7300, 0, 0), 500);
    }

    #[test]
    fn a_tie_of_a_piece_joined_into_a_record_is_kept() {
        let g = random(20_000, 5);
        let m = mapper(&g);
        let mut sc = DnaScratch {
            edit_cost: 4,
            ..Default::default()
        };
        let piece = |q: u32, t: u32, len: u32, rival: i32| Piece {
            qa: q,
            qb: q + len,
            ts: t,
            te: t + len,
            ops: vec![len << 4 | M],
            score: len as i32,
            placed: len as i32,
            rival,
            ..Default::default()
        };
        // 3 kb with no rival, then 1 kb with a rival as good; and the same with the rival
        // well behind
        let j = m
            .join(&mut sc, &piece(0, 1000, 3000, 0), &piece(3000, 4000, 1000, 1000))
            .unwrap();
        assert_eq!((j.qa, j.qb, j.rival, j.tied[0]), (0, 4000, 0, true));
        let j = m
            .join(&mut sc, &piece(0, 1000, 3000, 0), &piece(3000, 4000, 1000, 600))
            .unwrap();
        assert!(!j.tied[0]);
    }

    #[test]
    fn a_long_gap_taken_late_in_a_repeat_is_put_where_it_belongs() {
        // 2 kb, ten copies of a unit of 100 bases that differ in 8 bases each, 2 kb
        let unit = random(100, 21);
        let copy = |k: u64| {
            let mut u = unit.clone();
            let r = random(8, 100 + k);
            for (j, &b) in r.iter().enumerate() {
                let at = (j * 12 + (k as usize * 5) % 11) % 100;
                u[at] = if u[at] == b {
                    b"ACGT"[(b as usize + 1) & 3]
                } else {
                    b
                };
            }
            u
        };
        let mut g = random(2000, 22);
        for k in 0..10 {
            g.extend(copy(k));
        }
        g.extend(random(2000, 23));
        let m = mapper(&g);
        // the read has two more copies after the second
        let mut read = g[..2200].to_vec();
        read.extend(copy(50));
        read.extend(copy(51));
        read.extend_from_slice(&g[2200..]);
        let mut sc = DnaScratch::default();
        assert!(m.prepare(&read, &mut sc));
        sc.error = 0.01;
        // as an extension leaves it: on along the array a copy off, the insertion at its end
        let mut ops = vec![2200 << 4 | M];
        for k in 0..800 {
            push(&mut ops, 1, if read[2200 + k] == g[2200 + k] { M } else { X });
        }
        push(&mut ops, 200, I);
        push(&mut ops, 2000, M);
        let mut p = Piece {
            qa: 0,
            qb: read.len() as u32,
            ts: 0,
            te: g.len() as u32,
            ops,
            ..Default::default()
        };
        assert!(edits_of(&p.ops) > 250);
        m.regap(&mut sc, &mut p);
        // the two copies are the insertion, and nothing else differs
        // (the gap may sit a few bases on, where the new copies start as the next one does)
        assert_eq!(p.ops.len(), 3, "{:?}", p.ops);
        assert_eq!((p.ops[1], p.ops[0] & 15, p.ops[2] & 15), (200 << 4 | I, M, M));
        assert!((2200..2300).contains(&(p.ops[0] >> 4)));
        // a gap with nothing wrong beside it stays as it is
        let before = p.ops.clone();
        m.regap(&mut sc, &mut p);
        assert_eq!(p.ops, before);
    }

    /// Ten copies of a unit of 100 bases that differ in 8 bases each, between 2 kb of other
    /// sequence on each side; and copy `k` of the unit.
    fn copies() -> (Vec<u8>, impl Fn(u64) -> Vec<u8>) {
        let unit = random(100, 21);
        let copy = move |k: u64| {
            let mut u = unit.clone();
            let r = random(8, 100 + k);
            for (j, &b) in r.iter().enumerate() {
                let at = (j * 12 + (k as usize * 5) % 11) % 100;
                u[at] = if u[at] == b {
                    b"ACGT"[(b as usize + 1) & 3]
                } else {
                    b
                };
            }
            u
        };
        let mut g = random(2000, 22);
        for k in 0..10 {
            g.extend(copy(k));
        }
        g.extend(random(2000, 23));
        (g, copy)
    }

    /// The piece of a read over all of the genome, with these operations.
    fn whole(read: &[u8], g: &[u8], ops: Vec<u32>) -> Piece {
        Piece {
            qa: 0,
            qb: read.len() as u32,
            ts: 0,
            te: g.len() as u32,
            ops,
            ..Default::default()
        }
    }

    #[test]
    fn an_event_is_one_gap_at_one_place_wherever_the_extension_stopped() {
        let (g, copy) = copies();
        let m = mapper(&g);
        // the read has two more copies after the second
        let mut read = g[..2200].to_vec();
        read.extend(copy(50));
        read.extend(copy(51));
        read.extend_from_slice(&g[2200..]);
        let mut sc = DnaScratch::default();
        assert!(m.prepare(&read, &mut sc));
        sc.error = 0.002;
        // As extensions leave it: on along the array a copy off, and the insertion where
        // the extension stopped, which is a different place in each read.
        let mut placed = Vec::new();
        for stop in [450usize, 800] {
            let mut ops = vec![2200 << 4 | M];
            for k in 0..stop {
                push(&mut ops, 1, if read[2200 + k] == g[2200 + k] { M } else { X });
            }
            push(&mut ops, 200, I);
            push(&mut ops, (g.len() - 2200 - stop) as u32, M);
            let mut p = whole(&read, &g, ops);
            assert!(edits_of(&p.ops) > 220);
            assert!(m.stretches(&mut sc, &mut p));
            m.left_align(&mut sc, &mut p);
            // the two copies are the insertion, and nothing else differs
            assert_eq!(p.ops.len(), 3, "{:?}", p.ops);
            assert_eq!(p.ops[1], 200 << 4 | I);
            placed.push(p.ops[0] >> 4);
            // (as it is now, it stays)
            let before = p.ops.clone();
            assert!(!m.stretches(&mut sc, &mut p));
            assert_eq!(p.ops, before);
        }
        assert_eq!(placed[0], placed[1]);
        assert!((2190..2300).contains(&placed[0]));
    }

    #[test]
    fn an_insertion_beside_a_deletion_is_the_gap_between_them() {
        // The read lacks 300 bases of the genome. Two pieces that met there left 60 read
        // bases and 360 genome bases between them unaligned.
        let g = random(6000, 31);
        let mut read = g[..3000].to_vec();
        read.extend_from_slice(&g[3300..]);
        let m = mapper(&g);
        let mut sc = DnaScratch::default();
        assert!(m.prepare(&read, &mut sc));
        sc.error = 0.002;
        let ops = vec![2970 << 4 | M, 60 << 4 | I, 360 << 4 | D, 2670 << 4 | M];
        let mut p = whole(&read, &g, ops);
        assert!(m.stretches(&mut sc, &mut p));
        assert_eq!(p.ops, [3000 << 4 | M, 300 << 4 | D, 2700 << 4 | M]);
    }

    #[test]
    fn two_events_that_a_cut_made_one_are_two_again() {
        // The read lacks 30 bases at one place and 40 bases 150 further on. The pieces
        // that met past both were cut there: one gap of 70, and the bases between the two
        // places on a diagonal where they do not match.
        let g = random(6000, 41);
        let mut read = g[..3000].to_vec();
        read.extend_from_slice(&g[3030..3180]);
        read.extend_from_slice(&g[3220..]);
        let m = mapper(&g);
        let mut sc = DnaScratch::default();
        assert!(m.prepare(&read, &mut sc));
        sc.error = 0.002;
        let mut ops = vec![3000 << 4 | M];
        for k in 0..150 {
            push(&mut ops, 1, if read[3000 + k] == g[3000 + k] { M } else { X });
        }
        push(&mut ops, 70, D);
        push(&mut ops, (g.len() - 3220) as u32, M);
        let mut p = whole(&read, &g, ops);
        assert!(m.stretches(&mut sc, &mut p));
        m.left_align(&mut sc, &mut p);
        let gaps: Vec<u32> = p.ops.iter().filter(|&&c| c & 15 == D).map(|c| c >> 4).collect();
        assert_eq!(gaps, [30, 40], "{:?}", p.ops);
        assert_eq!(edits_of(&p.ops), 70);
    }

    #[test]
    fn a_long_gap_that_is_two_events_is_two_gaps_with_wide_events() {
        // The read has 300 bases more at one place and 300 more again 300 bases on. The
        // pieces that met past both were cut there: one gap of 600, and the bases between
        // the two places on a diagonal where they do not match.
        let g = random(4300, 61);
        let mut read = g[..2000].to_vec();
        read.extend(random(300, 62));
        read.extend_from_slice(&g[2000..2300]);
        read.extend(random(300, 63));
        read.extend_from_slice(&g[2300..]);
        let gaps = |on: bool| {
            let mut m = mapper(&g);
            m.opt.wide_events = on;
            let mut sc = DnaScratch::default();
            assert!(m.prepare(&read, &mut sc));
            sc.error = 0.002;
            let mut ops = vec![2000 << 4 | M, 600 << 4 | I];
            for k in 0..300 {
                push(&mut ops, 1, if read[2600 + k] == g[2000 + k] { M } else { X });
            }
            push(&mut ops, 2000, M);
            let mut p = whole(&read, &g, ops);
            m.stretches(&mut sc, &mut p);
            m.left_align(&mut sc, &mut p);
            let long = |c: &&u32| **c & 15 == I && **c >> 4 >= 50;
            p.ops.iter().filter(long).map(|c| c >> 4).collect::<Vec<_>>()
        };
        // (with the diagonals between the two ends of the gap in the table, the bases
        // between the two places are found on theirs)
        assert_eq!(gaps(true), [300, 300]);
        // (without them the event stays one long gap)
        assert_eq!(gaps(false).len(), 1);
    }

    #[test]
    fn a_gap_alone_among_matches_stays_as_it_is() {
        let g = random(6000, 51);
        let mut read = g[..3000].to_vec();
        read.extend_from_slice(&g[3300..]);
        let m = mapper(&g);
        let mut sc = DnaScratch::default();
        assert!(m.prepare(&read, &mut sc));
        let ops = vec![3000 << 4 | M, 300 << 4 | D, 2700 << 4 | M];
        let mut p = whole(&read, &g, ops.clone());
        assert!(!m.stretches(&mut sc, &mut p));
        assert_eq!(p.ops, ops);
    }

    #[test]
    fn events_aligned_again_change_the_gaps_of_a_record_and_nothing_else() {
        let (g, copy) = copies();
        // the read has two more copies after the second
        let mut read = g[500..2200].to_vec();
        read.extend(copy(50));
        read.extend(copy(51));
        read.extend_from_slice(&g[2200..3700]);
        let map = |on: bool| {
            let mut m = mapper(&g);
            m.opt.event_stretches = on;
            let mut sc = DnaScratch::default();
            let hits = m.map(&read, &mut sc);
            for h in &hits {
                check(h, &read, &g);
            }
            hits
        };
        let (off, on) = (map(false), map(true));
        let place = |h: &DnaHit| (h.rid, h.ts, h.te, h.qs, h.qe, h.reverse, h.score, h.rival, h.mapq);
        assert_eq!(
            off.iter().map(place).collect::<Vec<_>>(),
            on.iter().map(place).collect::<Vec<_>>()
        );
        assert_eq!(on.len(), 1);
        // one gap for the event, and no other difference
        let gaps = |h: &DnaHit| -> Vec<u32> { h.ops.iter().filter(|&&c| c & 15 != M).copied().collect() };
        assert_eq!(gaps(&on[0]), [200 << 4 | I], "{:?}", on[0].ops);
        // (where that is not how the extensions left it, the quality still counts what they left)
        assert_eq!(on[0].fit.is_some(), on[0].ops != off[0].ops);
        if let Some(fit) = on[0].fit {
            assert_eq!(fit, Fit::of(&off[0].ops, off[0].edits));
        }
    }

    #[test]
    fn the_mapping_quality_counts_the_alignment_as_it_was_compared() {
        // A record with a stretch thick with mismatches beside a long gap, and the same
        // record with its event aligned again: fewer differences, the same quality.
        let mut h = rivalled(8000, 400, 30);
        let was = quality(&h, 8000, 0.0);
        let before = Fit::of(&h.ops, h.edits);
        let ops = std::mem::take(&mut h.ops);
        h.ops = ops
            .iter()
            .map(|&c| if c & 15 == X { (c >> 4) << 4 | M } else { c })
            .collect();
        h.edits = edits_of(&h.ops);
        assert!(h.fit().divergence < before.divergence);
        h.fit = Some(before);
        assert_eq!(h.fit(), before);
        assert_eq!(quality(&h, 8000, 0.0), was);
    }

    /// A record of `len` read bases with a mismatch every `every` bases and a rival `lead`
    /// edits behind, in a place with no lead in votes.
    fn rivalled(len: u32, every: u32, lead: i32) -> DnaHit {
        let mut ops = Vec::new();
        for _ in 0..len / every {
            push(&mut ops, every - 1, M);
            push(&mut ops, 1, X);
        }
        let edits = edits_of(&ops);
        let score = score_of(&ops, 4);
        DnaHit {
            te: len,
            qe: len,
            ops,
            edits,
            score,
            votes: 12,
            second: 12,
            second_over: 12,
            min_occ: 1,
            rival: score - 4 * lead,
            rival_over: score - 4 * lead,
            error: 0.001,
            edit_cost: 4,
            ..Default::default()
        }
    }

    #[test]
    fn a_lead_in_score_alone_is_a_toss_in_a_divergent_sample() {
        // 12 kb, 3% from the genome, and a rival 200 edits behind in score.
        let mut h = rivalled(12_000, 33, 200);
        let clear = quality(&h, 12_000, 0.03);
        assert!(clear >= 30, "{clear}");
        // The same lead with none in unmatched bases is what the cut of a long gap makes.
        h.edit_lead = Some(0);
        assert!(quality(&h, 12_000, 0.03) <= 3);
        h.edit_lead = Some(-40);
        assert!(quality(&h, 12_000, 0.03) <= 3);
        // (a lead in both stands; and a sample of the genome's own kind goes by the score)
        h.edit_lead = Some(150);
        assert_eq!(quality(&h, 12_000, 0.03), clear);
        h.edit_lead = Some(0);
        let mut plain = h.clone();
        plain.edit_lead = None;
        assert_eq!(quality(&h, 12_000, 0.0), quality(&plain, 12_000, 0.0));
    }

    #[test]
    fn a_read_that_fits_a_copy_badly_may_be_from_a_copy_that_is_not_there() {
        // 12 kb with a rival 300 edits behind: a clear lead. At 0.2% from the genome the
        // place is sure. At 2% the lead is as clear, and the read is 2% from the nearest
        // copy the genome has: its own copy may be missing.
        let clean = quality(&rivalled(12_000, 500, 300), 12_000, 0.0);
        let far = rivalled(12_000, 50, 300);
        let doubted = quality(&far, 12_000, 0.0);
        assert!(clean >= 30 && doubted < 10, "{clean} {doubted}");
        // Without a copy near in score the same divergence is doubted as it always was.
        let mut alone = far.clone();
        alone.rival = alone.score / 2;
        assert_eq!(
            quality(&alone, 12_000, 0.0),
            quality_with(&alone, 12_000, 0.0, (false, true, false))
        );
        assert!(quality_with(&far, 12_000, 0.0, (false, true, false)) > doubted);
        // In a sample that is 2% from the genome everywhere, 2% is what the right place
        // looks like.
        assert!(quality(&far, 12_000, 0.02) >= 30);
    }

    #[test]
    fn a_long_gap_can_count_as_one_event_against_a_lead() {
        // A rival 40 edits behind a clean place: clear. With a deletion of 3,000 bases in the
        // read's alignment the lead is the same, and counted against 3,000 more edits it is
        // nothing; counted against one more event it is worth more.
        let mut h = rivalled(12_000, 500, 40);
        let clear = quality(&h, 12_000, 0.0);
        push(&mut h.ops, 3000, D);
        h.edits += 3000;
        h.te += 3000;
        let by_bases = quality_with(&h, 12_000, 0.0, (true, true, false));
        let by_events = quality_with(&h, 12_000, 0.0, (true, true, true));
        assert!(
            clear >= 30 && by_bases < by_events,
            "{clear} {by_bases} {by_events}"
        );
        // In a read that fits its place badly throughout, the gap counts by its bases
        // either way.
        let mut poor = rivalled(12_000, 50, 400);
        push(&mut poor.ops, 3000, D);
        poor.edits += 3000;
        poor.te += 3000;
        assert_eq!(
            quality_with(&poor, 12_000, 0.0, (true, true, true)),
            quality_with(&poor, 12_000, 0.0, (true, true, false))
        );
    }

    #[test]
    fn a_lead_over_a_few_of_many_equal_candidates_says_little() {
        // A clear lead over the rival tried, in a place that another led in votes.
        let mut h = rivalled(12_000, 500, 300);
        h.second = 14;
        let few = quality(&h, 12_000, 0.0);
        // The same with six more places of equal votes that were never compared.
        h.peers = 6;
        let many = quality(&h, 12_000, 0.0);
        assert!(few >= 10 && many < 10, "{few} {many}");
        // Where this place has the most votes, the others are not its equals.
        h.second = 12;
        assert_eq!(
            quality(&h, 12_000, 0.0),
            quality(&rivalled(12_000, 500, 300), 12_000, 0.0)
        );
    }

    #[test]
    fn the_differences_of_the_sample_are_no_noise_in_a_lead() {
        // A rival 40 edits behind a place 3% away: among 360 edits that fall at random a
        // lead of 40 is little, and in a sample known to be 3% away it is 40 differences
        // between two copies that the read has all on one side.
        let h = rivalled(12_000, 33, 40);
        let unknown = quality(&h, 12_000, 0.001);
        let known = quality(&h, 12_000, 0.03);
        assert!(unknown < 10 && known >= 30, "{unknown} {known}");
        // Not for a record of under half the read, nor for one with much of it in gaps.
        assert!(quality(&h, 30_000, 0.03) < 10);
        let mut gapped = h.clone();
        push(&mut gapped.ops, 900, D);
        gapped.edits += 900;
        gapped.te += 900;
        assert!(quality(&gapped, 12_000, 0.03) < 10);
        // In a sample of the genome's own kind every edit counts.
        assert!(quality(&h, 12_000, 0.0) < 10);
    }

    #[test]
    fn the_lead_in_unmatched_bases_is_none_without_a_rival_of_the_same_length() {
        let g = random(300_000, 12);
        let m = mapper(&g);
        let mut sc = DnaScratch::default();
        let hits = m.map(&g[50_000..60_000], &mut sc);
        assert_eq!(hits.len(), 1);
        assert_eq!(hits[0].edit_lead, None);
        // Two copies of 8 kb, the second with a base changed every 1000: a read of the first
        // leads the second by those bases, in score and in unmatched bases alike.
        let mut g2 = random(200_000, 5);
        let mut copy = g2[40_000..48_000].to_vec();
        for i in (100..8000).step_by(1000) {
            copy[i] = if copy[i] == b'A' { b'C' } else { b'A' };
        }
        g2[140_000..148_000].copy_from_slice(&copy);
        let m2 = mapper(&g2);
        let hits = m2.map(&g2[40_500..47_500], &mut sc);
        assert_eq!(hits[0].ts, 40_500);
        let lead = hits[0].edit_lead.expect("the other copy was tried");
        assert_eq!(lead, 7, "{:?}", hits[0]);
        assert_eq!(hits[0].score - hits[0].rival_over, 4 * lead);
    }

    #[test]
    fn short_records_at_a_toss_are_dropped_unless_beside_the_read() {
        let hit = |rid: u32, ts: u32, len: u32, mapq: u8, supplementary: bool| DnaHit {
            rid,
            ts,
            te: ts + len,
            qs: 0,
            qe: len,
            mapq,
            supplementary,
            ..Default::default()
        };
        let mut hits = vec![
            hit(0, 100_000, 9000, 60, false),
            hit(0, 5_000_000, 300, 1, true), // short, a toss, far away: dropped
            hit(1, 100_500, 300, 0, true),   // on another sequence: dropped
            hit(0, 110_000, 300, 1, true),   // beside the first record: kept
            hit(0, 7_000_000, 300, 30, true), // sure of its place: kept
            hit(0, 9_000_000, 800, 0, true), // long enough: kept
        ];
        prune(&mut hits, 500, 20_000);
        let left: Vec<u32> = hits.iter().map(|h| h.ts).collect();
        assert_eq!(left, [100_000, 110_000, 7_000_000, 9_000_000]);
        // a lone record is the read's first, and stays
        let mut one = vec![hit(0, 1000, 200, 0, false)];
        prune(&mut one, 500, 20_000);
        assert_eq!(one.len(), 1);
    }

    /// A genome with a stretch and, far away on the other strand, a poorer copy of most of
    /// it that has an insertion the stretch lacks; and a read of the stretch with that
    /// insertion.
    fn copy_with_insertion() -> (Vec<u8>, Vec<u8>) {
        let mut g = random(200_000, 5);
        let mut read = g[30_000..34_000].to_vec();
        // (the insertion: short runs of the sequence just past it on either side, a little
        // off the line. Each is a seed match beyond the stop, from whichever side the
        // extension comes, that extends for a few dozen bases and leads nowhere)
        for (k, shift) in [100, 160, 60, 130, 90, 110, 70, 150, 80].into_iter().enumerate() {
            let after = 34_000 + 180 * k + shift;
            read.extend_from_slice(&g[after..after + 90]);
            let before = 32_300 + 180 * k + 90 - shift;
            read.extend_from_slice(&g[before..before + 90]);
        }
        read.extend_from_slice(&g[34_000..39_000]);
        let mut copy = read[3000..].to_vec();
        for i in (5..copy.len()).step_by(16) {
            copy[i] = if copy[i] == b'A' { b'C' } else { b'A' };
        }
        let copy = revcomp(&copy);
        g.splice(120_000..120_000 + copy.len(), copy);
        (g, read)
    }

    #[test]
    fn a_read_split_onto_a_copy_is_tried_through_on_its_own_line() {
        let (g, read) = copy_with_insertion();
        let mut m = mapper(&g);
        let mut sc = DnaScratch::default();
        let hits = m.map(&read, &mut sc);
        for h in &hits {
            check(h, &read, &g);
        }
        assert_eq!(hits.len(), 1, "{hits:?}");
        let h = &hits[0];
        assert!(!h.reverse && h.qs == 0 && h.qe == read.len() as u32, "{h:?}");
        assert!(h.ts == 30_000 && h.te == 39_000, "{h:?}");
        assert!(
            h.ops.iter().any(|c| c & 15 == I && (c >> 4).abs_diff(1620) <= 8),
            "{h:?}"
        );
        // (the copy was a place for most of those bases, and is the rival)
        assert!(h.rival > 0 && h.rival < h.score, "{h:?}");
        // Without the second look the copy holds most of the read, and the read is split.
        m.opt.through = false;
        let hits = m.map(&read, &mut sc);
        assert!(hits.len() > 1 && hits[0].reverse, "{hits:?}");
    }

    #[test]
    fn a_record_is_tried_on_with_the_records_further_along_its_line() {
        let g = random(200_000, 31);
        let mut m = mapper(&g);
        m.opt.through_ends = false;
        // 2 kb, 600 bases that lie elsewhere, 2 kb more along the line
        let read = [&g[30_000..32_000], &g[150_000..150_600], &g[32_000..34_000]].concat();
        let mut sc = DnaScratch::default();
        assert!(m.prepare(&read, &mut sc));
        m.tune(&mut sc, 0.0);
        // (nothing is left to spend, so no seed match past a stop extends: the far side
        // is known only as a record)
        (sc.cells, sc.budget) = (0, 0);
        let parts = || {
            vec![
                matched(0, 30_000, 2000),
                matched(2000, 150_000, 600),
                matched(2600, 32_000, 2000),
            ]
        };
        let mut out = parts();
        m.through(&mut sc, read.len() as u32, &mut out);
        assert_eq!(out.len(), 1);
        assert_eq!(out[0].ops, vec![2000 << 4 | M, 600 << 4 | I, 2000 << 4 | M]);
        // (the place of the bases between was a place for a part of the read: the rival)
        assert!(out[0].rival_over > 0 && out[0].rival_over < out[0].score);
        m.opt.through_records = false;
        let mut out = parts();
        m.through(&mut sc, read.len() as u32, &mut out);
        assert_eq!(out.len(), 3);
    }

    #[test]
    fn a_record_is_tried_on_toward_read_bases_that_no_record_holds() {
        let g = random(200_000, 37);
        let mut m = mapper(&g);
        // 3 kb, 1.5 kb that the genome lacks, 3 kb more along the line
        let read = [&g[30_000..33_000], &random(1500, 38)[..], &g[33_000..36_000]].concat();
        let mut sc = DnaScratch::default();
        assert!(m.prepare(&read, &mut sc));
        m.tune(&mut sc, 0.0);
        // the placements spent what the read had, and only its first part is on record
        (sc.cells, sc.budget) = (1000, 1000);
        let mut out = vec![matched(0, 30_000, 3000)];
        m.through(&mut sc, read.len() as u32, &mut out);
        assert_eq!(out.len(), 1);
        let p = &out[0];
        assert_eq!((p.qa, p.qb, p.ts, p.te), (0, 7500, 30_000, 36_000));
        assert_eq!(p.ops, vec![3000 << 4 | M, 1500 << 4 | I, 3000 << 4 | M]);
        // without it, and in the second try of a read as a noisy one, the record stays
        m.opt.through_ends = false;
        let mut out = vec![matched(0, 30_000, 3000)];
        m.through(&mut sc, read.len() as u32, &mut out);
        assert_eq!(out[0].qb, 3000);
        m.opt.through_ends = true;
        sc.again = true;
        m.through(&mut sc, read.len() as u32, &mut out);
        assert_eq!(out[0].qb, 3000);
        // a far side past a stretch that read and genome both skip is not taken where no
        // record holds the stretch: here it is an inversion in place, not yet placed
        let read = [
            &g[30_000..33_000],
            &revcomp(&g[33_000..35_000])[..],
            &g[35_000..38_000],
        ]
        .concat();
        let mut sc = DnaScratch::default();
        assert!(m.prepare(&read, &mut sc));
        m.tune(&mut sc, 0.0);
        let mut out = vec![matched(0, 30_000, 3000)];
        m.through(&mut sc, read.len() as u32, &mut out);
        assert_eq!((out.len(), out[0].qb), (1, 3000));
    }

    #[test]
    fn copies_that_the_read_has_more_of_can_be_an_insertion() {
        let g = random(20_000, 41);
        let mut m = mapper(&g);
        let mut sc = DnaScratch {
            edit_cost: 4,
            ..Default::default()
        };
        // the read holds 1.5 kb of the genome twice in a row: its first part ends with
        // them and its second begins with them
        let (x, y) = (matched(0, 1000, 3500), matched(3500, 3000, 3500));
        m.opt.more_copies = false;
        assert!(m.join(&mut sc, &x, &y).is_none());
        m.opt.more_copies = true;
        let j = m.join(&mut sc, &x, &y).unwrap();
        assert_eq!(j.ops, vec![3500 << 4 | M, 1500 << 4 | I, 2000 << 4 | M]);
        assert_eq!((j.qa, j.qb, j.ts, j.te), (0, 7000, 1000, 6500));
        // a second part that lies whole on genome the first holds is no continuation
        assert!(m.join(&mut sc, &x, &matched(3500, 2000, 1500)).is_none());
    }

    #[test]
    fn a_poor_stretch_between_two_parts_of_one_line_is_no_break() {
        let g = random(200_000, 11);
        let m = mapper(&g);
        let mut sc = DnaScratch::default();
        // 4 kb, then 300 bases that fit another place less well where the genome has 300 others,
        // then 4 kb more along the line
        let mut between = g[150_000..150_300].to_vec();
        for i in (3..between.len()).step_by(40) {
            between[i] = if between[i] == b'A' { b'C' } else { b'A' };
        }
        let read = [&g[30_000..34_000], &between, &g[34_300..38_300]].concat();
        let hits = m.map(&read, &mut sc);
        assert_eq!(hits.len(), 1, "{hits:?}");
        let h = &hits[0];
        check(h, &read, &g);
        assert!(
            h.qs == 0 && h.qe == 8300 && h.ts == 30_000 && h.te == 38_300,
            "{h:?}"
        );
        // (the same stretch on the other strand in place is an inversion, and keeps its
        // record: `an_inversion_and_a_distant_part_get_records_of_their_own`)
        let mut apart = mapper(&g);
        apart.opt.through = false;
        assert_eq!(apart.map(&read, &mut sc).len(), 3);
    }

    #[test]
    fn a_read_from_nowhere_is_unmapped() {
        let g = random(60_000, 4);
        let m = mapper(&g);
        let mut sc = DnaScratch::default();
        assert!(m.map(&random(5000, 77), &mut sc).is_empty());
        assert!(m.map(&vec![b'N'; 3000], &mut sc).is_empty());
        assert!(m.map(b"ACGT", &mut sc).is_empty());
    }
}
