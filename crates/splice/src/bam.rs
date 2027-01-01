//! BAM output: records encoded here, BGZF blocks compressed by whichever thread made them.
//!
//! A BGZF file is a series of independent gzip members, so worker threads can each turn their
//! records into complete blocks and the writer only has to append bytes in order. The DEFLATE
//! engine is chosen at build time: `zflate` (a Rust port of libdeflate) as the `spearfish` crate
//! builds it, `zlib-rs` through flate2 without a feature or with `zlib-rs`, or `libdeflate` (the C
//! library). The record encoder does not
//! depend on the engine, so their outputs decompress to the same bytes.

use crate::index::GenomeIndex;
use crate::map::{Block, SplicedHit};

/// Uncompressed bytes per BGZF block (the format's limit is 64 KiB per member).
const BLOCK: usize = 0xff00;

/// Compression level: 0 stores, 1 is fast, higher is smaller.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Level(pub u8);

/// The name of the DEFLATE engine this build uses.
pub fn engine() -> &'static str {
    if cfg!(feature = "zlib-rs") {
        "zlib-rs"
    } else if cfg!(feature = "libdeflate") {
        "libdeflate"
    } else if cfg!(feature = "zflate") {
        "zflate"
    } else {
        "zlib-rs"
    }
}

// Each engine keeps one compressor per thread and level: making one costs an allocation of
// a few hundred kilobytes, and a block is compressed every 64 KiB of records.

#[cfg(all(feature = "zflate", not(any(feature = "zlib-rs", feature = "libdeflate"))))]
fn deflate(src: &[u8], level: Level, dst: &mut [u8]) -> (usize, u32) {
    thread_local! {
        static C: std::cell::RefCell<Option<(u8, zflate::Compressor)>> = const { std::cell::RefCell::new(None) };
    }
    C.with_borrow_mut(|c| {
        if c.as_ref().is_none_or(|x| x.0 != level.0) {
            let l = zflate::CompressionLevel::new(level.0).expect("level 0 to 12");
            *c = Some((
                level.0,
                zflate::Compressor::try_new(l).expect("allocating the compressor"),
            ));
        }
        let n = c
            .as_mut()
            .unwrap()
            .1
            .deflate_compress(src, dst)
            .expect("output buffer large enough");
        (n, zflate::crc32(0, src))
    })
}

#[cfg(all(feature = "libdeflate", not(feature = "zlib-rs")))]
fn deflate(src: &[u8], level: Level, dst: &mut [u8]) -> (usize, u32) {
    thread_local! {
        static C: std::cell::RefCell<Option<(u8, libdeflater::Compressor)>> = const { std::cell::RefCell::new(None) };
    }
    C.with_borrow_mut(|c| {
        if c.as_ref().is_none_or(|x| x.0 != level.0) {
            let l = libdeflater::CompressionLvl::new(level.0 as i32).expect("level 0 to 12");
            *c = Some((level.0, libdeflater::Compressor::new(l)));
        }
        let n = c
            .as_mut()
            .unwrap()
            .1
            .deflate_compress(src, dst)
            .expect("output buffer large enough");
        (n, libdeflater::crc32(src))
    })
}

#[cfg(any(feature = "zlib-rs", not(any(feature = "zflate", feature = "libdeflate"))))]
fn deflate(src: &[u8], level: Level, dst: &mut [u8]) -> (usize, u32) {
    thread_local! {
        static C: std::cell::RefCell<Option<(u8, flate2::Compress)>> = const { std::cell::RefCell::new(None) };
    }
    C.with_borrow_mut(|c| {
        if c.as_ref().is_none_or(|x| x.0 != level.0) {
            let l = flate2::Compression::new(level.0.min(9) as u32);
            *c = Some((level.0, flate2::Compress::new(l, false)));
        }
        let c = &mut c.as_mut().unwrap().1;
        c.reset();
        c.compress(src, dst, flate2::FlushCompress::Finish)
            .expect("output buffer large enough");
        let mut h = flate2::Crc::new();
        h.update(src);
        (c.total_out() as usize, h.sum())
    })
}

// Inflating, for BAM input: one decompressor per thread, as for compressing. Each returns the
// length written and the CRC-32 of what it wrote, or `None` for data that is not valid or does
// not fit.

#[cfg(all(feature = "zflate", not(any(feature = "zlib-rs", feature = "libdeflate"))))]
fn inflate_raw(src: &[u8], dst: &mut [u8]) -> Option<(usize, u32)> {
    thread_local! {
        static D: std::cell::RefCell<Option<zflate::Decompressor>> = const { std::cell::RefCell::new(None) };
    }
    D.with_borrow_mut(|d| {
        let d = d.get_or_insert_with(zflate::Decompressor::new);
        let n = d.deflate_decompress(src, dst).ok()?;
        Some((n, zflate::crc32(0, &dst[..n])))
    })
}

#[cfg(all(feature = "libdeflate", not(feature = "zlib-rs")))]
fn inflate_raw(src: &[u8], dst: &mut [u8]) -> Option<(usize, u32)> {
    thread_local! {
        static D: std::cell::RefCell<Option<libdeflater::Decompressor>> = const { std::cell::RefCell::new(None) };
    }
    D.with_borrow_mut(|d| {
        let d = d.get_or_insert_with(libdeflater::Decompressor::new);
        let n = d.deflate_decompress(src, dst).ok()?;
        Some((n, libdeflater::crc32(&dst[..n])))
    })
}

#[cfg(any(feature = "zlib-rs", not(any(feature = "zflate", feature = "libdeflate"))))]
fn inflate_raw(src: &[u8], dst: &mut [u8]) -> Option<(usize, u32)> {
    let mut d = flate2::Decompress::new(false);
    match d.decompress(src, dst, flate2::FlushDecompress::Finish) {
        Ok(flate2::Status::StreamEnd) => {}
        _ => return None,
    }
    let n = d.total_out() as usize;
    let mut h = flate2::Crc::new();
    h.update(&dst[..n]);
    Some((n, h.sum()))
}

/// The length of the BGZF block at the start of `head` (its header and at least its first 18
/// bytes), or `None` if `head` does not start a BGZF block.
pub fn bgzf_block_len(head: &[u8]) -> Option<usize> {
    if head.len() < 12 || head[..4] != [0x1f, 0x8b, 8, 4] {
        return None;
    }
    let xlen = u16::from_le_bytes([head[10], head[11]]) as usize;
    let extra = head.get(12..12 + xlen)?;
    // (the extra field is a list of subfields: two letters, a length, the data; BGZF's is
    // `BC`, with the block's length less one)
    let mut at = 0;
    while at + 4 <= extra.len() {
        let n = u16::from_le_bytes([extra[at + 2], extra[at + 3]]) as usize;
        if extra[at..at + 2] == *b"BC" && n == 2 && at + 6 <= extra.len() {
            return Some(u16::from_le_bytes([extra[at + 4], extra[at + 5]]) as usize + 1);
        }
        at += 4 + n;
    }
    None
}

/// The uncompressed length of a whole BGZF block (`block`, as [`bgzf_block_len`] measures
/// it), from its footer.
pub fn bgzf_block_size(block: &[u8]) -> usize {
    u32::from_le_bytes(block[block.len() - 4..].try_into().unwrap()) as usize
}

/// Inflate one whole BGZF block (`block`, as [`bgzf_block_len`] measures it) into `out`, which
/// must be [`bgzf_block_size`] long, checking its length and CRC-32. Fails for a block that is
/// not valid.
pub fn inflate_block(block: &[u8], out: &mut [u8]) -> Result<(), &'static str> {
    let n = block.len();
    if n < 12 {
        return Err("a BGZF block too short");
    }
    let xlen = u16::from_le_bytes([block[10], block[11]]) as usize;
    if n < 12 + xlen + 8 {
        return Err("a BGZF block too short");
    }
    let data = &block[12 + xlen..n - 8];
    let crc = u32::from_le_bytes(block[n - 8..n - 4].try_into().unwrap());
    let size = bgzf_block_size(block);
    if size > 1 << 16 || out.len() != size {
        return Err("a BGZF block of more than 64 KiB");
    }
    match inflate_raw(data, out) {
        Some((m, c)) if m == size && c == crc => Ok(()),
        Some(_) => Err("a BGZF block whose length or checksum does not match"),
        None => Err("a BGZF block that does not decompress"),
    }
}

/// Append `data` to `out` as complete BGZF blocks.
pub fn bgzf(data: &[u8], level: Level, out: &mut Vec<u8>) {
    /// The most a block's compressed bytes can take.
    const ROOM: usize = BLOCK + BLOCK / 8 + 1024;
    out.reserve(data.len() / 3 + 64);
    for blk in data.chunks(BLOCK) {
        // (each block is compressed into its place in `out`: header, then room for the
        // bytes, cut back to what the compressor wrote)
        let at = out.len();
        out.extend_from_slice(&[
            0x1f, 0x8b, 8, 4, 0, 0, 0, 0, 0, 0xff, 6, 0, b'B', b'C', 2, 0, 0, 0,
        ]);
        out.resize(at + 18 + ROOM, 0);
        let (n, crc) = deflate(blk, level, &mut out[at + 18..]);
        out[at + 16..at + 18].copy_from_slice(&((n + 25) as u16).to_le_bytes());
        out.truncate(at + 18 + n);
        out.extend_from_slice(&crc.to_le_bytes());
        out.extend_from_slice(&(blk.len() as u32).to_le_bytes());
    }
}

/// The empty block that ends a BGZF file.
pub const EOF: [u8; 28] = [
    0x1f, 0x8b, 8, 4, 0, 0, 0, 0, 0, 0xff, 6, 0, b'B', b'C', 2, 0, 0x1b, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0,
];

/// The uncompressed BAM header (magic, SAM text, reference list) for the index's sequences.
/// `program` is as for [`crate::map::sam_header`].
pub fn header(ix: &GenomeIndex, program: Option<(&str, &str)>, out: &mut Vec<u8>) {
    header_with_description(ix, program, None, out);
}

/// As [`header`], with an optional `DS:` description field on the `@PG` line.
pub fn header_with_description(
    ix: &GenomeIndex,
    program: Option<(&str, &str)>,
    description: Option<&str>,
    out: &mut Vec<u8>,
) {
    let mut text = Vec::new();
    crate::map::sam_header_with_description(ix, program, description, &mut text);
    header_from_text(ix, &text, out);
}

/// The uncompressed BAM header with SAM header text `text`, whose `@SQ` lines must name the
/// index's sequences in order.
pub fn header_from_text(ix: &GenomeIndex, text: &[u8], out: &mut Vec<u8>) {
    out.extend_from_slice(b"BAM\x01");
    out.extend_from_slice(&(text.len() as u32).to_le_bytes());
    out.extend_from_slice(text);
    out.extend_from_slice(&(ix.names().len() as u32).to_le_bytes());
    for (i, n) in ix.names().iter().enumerate() {
        out.extend_from_slice(&(n.len() as u32 + 1).to_le_bytes());
        out.extend_from_slice(n.as_bytes());
        out.push(0);
        out.extend_from_slice(&(ix.offsets()[i + 1] - ix.offsets()[i]).to_le_bytes());
    }
}

/// The UCSC bin of `[beg, end)`.
fn reg2bin(beg: u32, end: u32) -> u16 {
    let end = end.saturating_sub(1);
    for (shift, off) in [(14, 4681), (17, 585), (20, 73), (23, 9), (26, 1)] {
        if beg >> shift == end >> shift {
            return (off + (beg >> shift)) as u16;
        }
    }
    0
}

/// CIGAR operations of a hit, as `len << 4 | op`: `M` per block, `I`/`D` for a length
/// difference inside it, `N` for introns, `S` for unaligned read ends.
fn cigar(blocks: &[Block], qlen: u32, out: &mut Vec<u32>) {
    let (m, ins, del, skip, clip) = (0u32, 1u32, 2u32, 3u32, 4u32);
    out.clear();
    let (first, last) = (blocks[0], blocks[blocks.len() - 1]);
    if first.qs > 0 {
        out.push(first.qs << 4 | clip);
    }
    for (i, b) in blocks.iter().enumerate() {
        if i > 0 {
            out.push((b.ts - blocks[i - 1].te) << 4 | skip);
        }
        let (lq, lt) = (b.qe - b.qs, b.te - b.ts);
        let mm = lq.min(lt);
        if mm > 0 {
            out.push(mm << 4 | m);
        }
        if lq > lt {
            out.push((lq - lt) << 4 | ins);
        } else if lt > lq {
            out.push((lt - lq) << 4 | del);
        }
    }
    if last.qe < qlen {
        out.push((qlen - last.qe) << 4 | clip);
    }
}

/// The 4-bit code of each byte as a base (`=ACMGRSVTWYHKDBN`; anything but A, C, G, T and U
/// is N), and the code of its complement.
const fn codes(complement: bool) -> [u8; 256] {
    let mut t = [15u8; 256];
    let pairs = [
        (b'A', 1u8, 8u8),
        (b'C', 2, 4),
        (b'G', 4, 2),
        (b'T', 8, 1),
        (b'U', 8, 1),
    ];
    let mut i = 0;
    while i < pairs.len() {
        let (b, code, comp) = pairs[i];
        let c = if complement { comp } else { code };
        t[b as usize] = c;
        t[b.to_ascii_lowercase() as usize] = c;
        i += 1;
    }
    t
}
static CODE: [u8; 256] = codes(false);
static COMP: [u8; 256] = codes(true);

/// The fixed fields, name, CIGAR, bases and qualities of a record; returns where the record
/// starts, for [`finish`]. `seq` and `qual` are as sequenced, and reversed here for a
/// reverse-strand record.
#[allow(clippy::too_many_arguments)]
fn start(
    name: &str,
    rid: i32,
    pos: i32,
    mapq: u8,
    bin: u16,
    flag: u16,
    ops: &[u32],
    seq: &[u8],
    qual: Option<&[u8]>,
    reverse: bool,
    out: &mut Vec<u8>,
) -> usize {
    let start = out.len();
    out.extend_from_slice(&[0; 4]);
    out.extend_from_slice(&rid.to_le_bytes());
    out.extend_from_slice(&pos.to_le_bytes());
    out.push(name.len().min(254) as u8 + 1);
    out.push(mapq);
    out.extend_from_slice(&bin.to_le_bytes());
    out.extend_from_slice(&(ops.len().min(65535) as u16).to_le_bytes());
    out.extend_from_slice(&flag.to_le_bytes());
    out.extend_from_slice(&(seq.len() as u32).to_le_bytes());
    out.extend_from_slice(&(-1i32).to_le_bytes());
    out.extend_from_slice(&(-1i32).to_le_bytes());
    out.extend_from_slice(&0i32.to_le_bytes());
    out.extend_from_slice(&name.as_bytes()[..name.len().min(254)]);
    out.push(0);
    for &c in ops.iter().take(65535) {
        out.extend_from_slice(&c.to_le_bytes());
    }
    // 4-bit bases, in the orientation the read maps in, two to a byte
    let at = out.len();
    out.resize(at + seq.len().div_ceil(2), 0);
    let packed = &mut out[at..];
    if reverse {
        for (o, p) in packed.iter_mut().zip(seq.rchunks(2)) {
            *o = COMP[p[p.len() - 1] as usize] << 4 | if p.len() == 2 { COMP[p[0] as usize] } else { 0 };
        }
    } else {
        for (o, p) in packed.iter_mut().zip(seq.chunks(2)) {
            *o = CODE[p[0] as usize] << 4 | if p.len() == 2 { CODE[p[1] as usize] } else { 0 };
        }
    }
    // Phred qualities (0xff: none)
    let at = out.len();
    match qual.filter(|q| q.len() == seq.len()) {
        Some(q) => {
            out.resize(at + q.len(), 0);
            let dst = &mut out[at..];
            if reverse {
                for (o, &c) in dst.iter_mut().zip(q.iter().rev()) {
                    *o = c.saturating_sub(33);
                }
            } else {
                for (o, &c) in dst.iter_mut().zip(q) {
                    *o = c.saturating_sub(33);
                }
            }
        }
        None => out.resize(at + seq.len(), 0xff),
    }
    start
}

/// Write the length of the record that began at `start`.
fn finish(start: usize, out: &mut [u8]) {
    let n = (out.len() - start - 4) as u32;
    out[start..start + 4].copy_from_slice(&n.to_le_bytes());
}

/// Append the BAM record of a hit. `read` is the read as sequenced and `qual` its base
/// qualities (Phred+33), if it has them; secondary records carry neither. Tags: `AS`, `cm`,
/// `XS` (genomic transcript strand) and `ts` (minimap2 read-relative transcript strand) when
/// known. With `edits`, `ops` already holds the hit's base-level CIGAR (from
/// [`crate::base::Aligner::cigar`]) and an `NM` tag is written; otherwise the block-level CIGAR
/// is made here.
#[allow(clippy::too_many_arguments)]
pub fn record(
    ix: &GenomeIndex,
    name: &str,
    read: &[u8],
    qual: Option<&[u8]>,
    h: &SplicedHit,
    mapq: u8,
    ops: &mut Vec<u32>,
    edits: Option<u32>,
    out: &mut Vec<u8>,
) {
    let qlen = read.len() as u32;
    let (first, last) = (h.blocks[0], h.blocks[h.blocks.len() - 1]);
    let (rid, pos) = ix.locate(first.ts);
    let ref_end = pos + (last.te - first.ts);
    // (a record holds 65535 operations at most; a longer alignment falls back to blocks)
    let edits = edits.filter(|_| ops.len() <= 65535);
    if edits.is_none() {
        cigar(&h.blocks, qlen, ops);
    }
    let (seq, qual): (&[u8], Option<&[u8]>) = if h.primary { (read, qual) } else { (b"", None) };
    let flag: u16 = if h.reverse { 16 } else { 0 } | if h.primary { 0 } else { 256 };
    let start = start(
        name,
        rid as i32,
        pos as i32,
        mapq,
        reg2bin(pos, ref_end),
        flag,
        ops,
        seq,
        qual,
        h.reverse,
        out,
    );
    out.extend_from_slice(b"ASi");
    out.extend_from_slice(&h.score.to_le_bytes());
    out.extend_from_slice(b"cmi");
    out.extend_from_slice(&(h.anchors as i32).to_le_bytes());
    if h.primary {
        out.extend_from_slice(b"cqC");
        out.push(h.calibrated);
    }
    if h.tx_strand != b'.' {
        out.extend_from_slice(b"XSA");
        out.push(h.tx_strand);
        // Minimap2 convention for SAM/BAM `ts:A`: `+` if the transcript is on the same strand
        // as the read's alignment orientation, `-` if opposite.
        let ts = if (h.tx_strand == b'-') == h.reverse {
            b'+'
        } else {
            b'-'
        };
        out.extend_from_slice(b"tsA");
        out.push(ts);
    }
    if let Some(e) = edits {
        out.extend_from_slice(b"NMi");
        out.extend_from_slice(&(e as i32).to_le_bytes());
    }
    finish(start, out);
}

/// Append the BAM record of a read that did not map (flag 4), with its sequence and
/// qualities.
pub fn unmapped(name: &str, read: &[u8], qual: Option<&[u8]>, out: &mut Vec<u8>) {
    unmapped_with_tags(name, read, qual, &[], out);
}

/// [`unmapped`] with tags (`tags`, in BAM form, one after the other).
pub fn unmapped_with_tags(name: &str, read: &[u8], qual: Option<&[u8]>, tags: &[u8], out: &mut Vec<u8>) {
    // (bin 4680 is that of a record without a position)
    let start = start(name, -1, -1, 0, 4680, 4, &[], read, qual, false, out);
    out.extend_from_slice(tags);
    finish(start, out);
}

/// Append the BAM record of a DNA read's hit ([`crate::dna::DnaHit`]): soft clips (or, with
/// `hard`, hard clips, and then only the aligned bases and their qualities), the read's
/// sequence and qualities, `NM`, `AS`, `SA` when `sa` is not empty, then `tags` (in BAM form).
/// `ops` is working memory. A CIGAR of more than 65,535 operations goes to the `CG` tag, with
/// `<sequence length>S<reference span>N` in its place, as the format prescribes.
#[allow(clippy::too_many_arguments)]
pub fn record_dna(
    ix: &GenomeIndex,
    name: &str,
    read: &[u8],
    qual: Option<&[u8]>,
    h: &crate::dna::DnaHit,
    sa: &[u8],
    hard: bool,
    tags: &[u8],
    ops: &mut Vec<u32>,
    out: &mut Vec<u8>,
) {
    let _ = ix;
    crate::dna::bam_ops(h, read.len() as u32, hard, ops);
    let (read, qual) = if hard {
        let (s, e) = (h.qs as usize, h.qe as usize);
        (
            &read[s..e],
            qual.filter(|q| q.len() == read.len()).map(|q| &q[s..e]),
        )
    } else {
        (read, qual)
    };
    let long = ops.len() > 65535;
    let short = [(read.len() as u32) << 4 | 4, (h.te - h.ts) << 4 | 3];
    let flag: u16 = if h.reverse { 16 } else { 0 } | if h.supplementary { 2048 } else { 0 };
    let start = start(
        name,
        h.rid as i32,
        h.ts as i32,
        h.mapq,
        reg2bin(h.ts, h.te),
        flag,
        if long { &short } else { ops },
        read,
        qual,
        h.reverse,
        out,
    );
    out.extend_from_slice(b"NMi");
    out.extend_from_slice(&(h.edits as i32).to_le_bytes());
    out.extend_from_slice(b"ASi");
    out.extend_from_slice(&h.score.to_le_bytes());
    if !sa.is_empty() {
        out.extend_from_slice(b"SAZ");
        out.extend_from_slice(sa);
        out.push(0);
    }
    out.extend_from_slice(tags);
    if long {
        out.extend_from_slice(b"CGBI");
        out.extend_from_slice(&(ops.len() as u32).to_le_bytes());
        for &c in ops.iter() {
            out.extend_from_slice(&c.to_le_bytes());
        }
    }
    finish(start, out);
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dna::DnaHit;

    /// Fields of a record made by [`record_dna`]: CIGAR operations, sequence length, and the
    /// operations of the `CG` tag if there is one.
    fn fields(rec: &[u8]) -> (Vec<u32>, usize, Option<Vec<u32>>) {
        let u32_at = |i: usize| u32::from_le_bytes(rec[i..i + 4].try_into().unwrap());
        assert_eq!(u32_at(0) as usize, rec.len() - 4);
        let r = &rec[4..];
        let l_name = r[8] as usize;
        let n_cigar = u16::from_le_bytes([r[12], r[13]]) as usize;
        let l_seq = u32::from_le_bytes(r[16..20].try_into().unwrap()) as usize;
        let at = 32 + l_name;
        let ops: Vec<u32> = (0..n_cigar)
            .map(|i| u32::from_le_bytes(r[at + 4 * i..at + 4 * i + 4].try_into().unwrap()))
            .collect();
        let mut aux = &r[at + 4 * n_cigar + l_seq.div_ceil(2) + l_seq..];
        let mut cg = None;
        while !aux.is_empty() {
            let n = crate::dna_tags::aux_len(aux).expect("whole tags");
            if &aux[..3] == b"CGB" {
                let k = u32::from_le_bytes(aux[4..8].try_into().unwrap()) as usize;
                cg = Some(
                    (0..k)
                        .map(|i| u32::from_le_bytes(aux[8 + 4 * i..12 + 4 * i].try_into().unwrap()))
                        .collect(),
                );
            }
            aux = &aux[n..];
        }
        (ops, l_seq, cg)
    }

    /// A CIGAR of more than 65,535 operations goes to the `CG` tag, with soft or hard clips.
    #[test]
    fn long_cigars_go_to_the_cg_tag() {
        let mut fa = b">g\n".to_vec();
        fa.extend((0..100_000).map(|i| b"ACGT"[(i * 7 + i / 3) % 4]));
        fa.push(b'\n');
        let ix = GenomeIndex::build_from_reader(&fa[..], &crate::index::BuildOptions::default()).unwrap();
        // 35,000 times a matched and an inserted base: 70,000 operations, 70,000 read bases over
        // 35,000 reference bases; 10 clipped read bases before, 5 after.
        let ops: Vec<u32> = (0..70_000).map(|i| 1 << 4 | (i % 2) as u32).collect();
        let read = vec![b'A'; 70_015];
        let mut h = DnaHit {
            ts: 100,
            te: 35_100,
            qs: 10,
            qe: 70_010,
            ops,
            ..Default::default()
        };
        let mut work = Vec::new();
        for (hard, supplementary) in [(false, false), (true, true), (true, false)] {
            h.supplementary = supplementary;
            let hard = hard && supplementary;
            let mut out = Vec::new();
            record_dna(&ix, "r", &read, None, &h, b"", hard, b"", &mut work, &mut out);
            let (ops, l_seq, cg) = fields(&out);
            let seq = if hard { 70_000 } else { 70_015 };
            assert_eq!(l_seq, seq);
            assert_eq!(ops, vec![(seq as u32) << 4 | 4, 35_000 << 4 | 3]);
            let cg = cg.expect("a CG tag");
            let clip = if hard { 5 } else { 4 };
            assert_eq!(cg.len(), 70_002);
            assert_eq!((cg[0], cg[70_001]), (10 << 4 | clip, 5 << 4 | clip));
            assert_eq!(&cg[1..70_001], &h.ops[..]);
        }
        // A short CIGAR stays in its place.
        h.ops.truncate(1000);
        h.qe = 10 + 1000;
        h.te = 100 + 500;
        let read = vec![b'A'; 1015];
        let mut out = Vec::new();
        record_dna(&ix, "r", &read, None, &h, b"", false, b"", &mut work, &mut out);
        let (ops, _, cg) = fields(&out);
        assert!(cg.is_none() && ops.len() == 1002);
    }

    #[test]
    fn spliced_bam_emits_xs_and_read_relative_ts_tags() {
        let mut fa = b">g\n".to_vec();
        fa.extend((0..10_000).map(|i| b"ACGT"[(i * 7 + i / 3) % 4]));
        fa.push(b'\n');
        let ix = GenomeIndex::build_from_reader(&fa[..], &crate::index::BuildOptions::default()).unwrap();
        let read = vec![b'A'; 100];
        let mut ops = Vec::new();

        let extract_char_tags = |rec: &[u8]| -> (Option<u8>, Option<u8>) {
            let r = &rec[4..];
            let l_name = r[8] as usize;
            let n_cigar = u16::from_le_bytes([r[12], r[13]]) as usize;
            let l_seq = u32::from_le_bytes(r[16..20].try_into().unwrap()) as usize;
            let mut aux = &r[32 + l_name + 4 * n_cigar + l_seq.div_ceil(2) + l_seq..];
            let (mut xs, mut ts) = (None, None);
            while !aux.is_empty() {
                let n = crate::dna_tags::aux_len(aux).expect("whole tags");
                if &aux[..3] == b"XSA" {
                    xs = Some(aux[3]);
                }
                if &aux[..3] == b"tsA" {
                    ts = Some(aux[3]);
                }
                aux = &aux[n..];
            }
            (xs, ts)
        };

        for (reverse, tx_strand, exp_xs, exp_ts) in [
            (false, b'+', Some(b'+'), Some(b'+')),
            (false, b'-', Some(b'-'), Some(b'-')),
            (true, b'+', Some(b'+'), Some(b'-')),
            (true, b'-', Some(b'-'), Some(b'+')),
            (false, b'.', None, None),
            (true, b'.', None, None),
        ] {
            let h = SplicedHit {
                reverse,
                tx_strand,
                primary: true,
                blocks: vec![
                    Block {
                        qs: 0,
                        qe: 50,
                        ts: 100,
                        te: 150,
                    },
                    Block {
                        qs: 50,
                        qe: 100,
                        ts: 400,
                        te: 450,
                    },
                ],
                score: 200,
                anchors: 5,
                edits: 0,
                calibrated: 60,
                unseen: 0,
                origins: Vec::new(),
                seeds: Vec::new(),
            };
            let mut out = Vec::new();
            record(&ix, "r", &read, None, &h, 60, &mut ops, None, &mut out);
            assert_eq!(extract_char_tags(&out), (exp_xs, exp_ts));

            // SAM line must agree with BAM on both XS:A and ts:A.
            let mut sam = Vec::new();
            crate::map::sam_line(&ix, "r", &read, None, &h, 60, None, &mut sam);
            let sam = String::from_utf8(sam).unwrap();
            match (exp_xs, exp_ts) {
                (Some(xs), Some(ts)) => {
                    assert!(sam.contains(&format!("\tXS:A:{}", xs as char)), "{sam}");
                    assert!(sam.contains(&format!("\tts:A:{}", ts as char)), "{sam}");
                }
                _ => {
                    assert!(!sam.contains("\tXS:A:") && !sam.contains("\tts:A:"), "{sam}");
                }
            }
        }
    }
}
