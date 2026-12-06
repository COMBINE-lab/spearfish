//! Optional parts of DNA records: the `MD` and `cs` tags, hard clips on supplementary records,
//! a read group, and tags copied from the input reads.
//!
//! `MD` and `cs` both describe the alignment against the reference: where the read matches,
//! which reference base a mismatch replaces, and what an insertion or deletion holds. The
//! operations of a [`DnaHit`] already tell matches (`M`) from mismatches (`X`), so the tags
//! need only the reference bases of mismatches and deletions (and, for the long form of `cs`,
//! the read's bases). A reference position that holds another symbol than A, C, G or T matches
//! nothing, as in `NM`, and is written as `N`.
//!
//! Copied tags are kept in the binary form of BAM, whatever the input: BAM input gives them
//! that way, and SAM text tags in a FASTQ comment are converted once. Every output writes them
//! from that form.

use crate::dna::DnaHit;
use crate::index::GenomeIndex;

/// CIGAR operation codes (BAM numbering), as [`DnaHit::ops`] holds them.
const M: u32 = 0;
const I: u32 = 1;
const D: u32 = 2;
const X: u32 = 8;

/// The two forms of the `cs` tag, as minimap2 writes them.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CsForm {
    /// Runs of matches as their length (`:120`).
    Short,
    /// Runs of matches as their bases (`=ACGT...`).
    Long,
}

/// What a record carries beyond the default fields.
#[derive(Clone, Copy, Debug, Default)]
pub struct RecordExtras<'a> {
    /// Write the `MD` tag.
    pub md: bool,
    /// Write the `cs` tag, in this form.
    pub cs: Option<CsForm>,
    /// Supplementary records are hard-clipped: their sequence and qualities hold only the
    /// aligned bases (SAM and BAM).
    pub hard_clip: bool,
    /// The read group of every record (`RG:Z`, SAM and BAM).
    pub rg: Option<&'a [u8]>,
    /// Tags copied from the input read, as BAM holds them (one entry after the other).
    pub tags: &'a [u8],
}

impl RecordExtras<'_> {
    /// Whether the record of `h` is hard-clipped.
    pub fn hard(&self, h: &DnaHit) -> bool {
        self.hard_clip && h.supplementary
    }

    /// Whether anything beyond the default fields is asked for.
    pub fn any(&self) -> bool {
        self.md || self.cs.is_some() || self.hard_clip || self.rg.is_some() || !self.tags.is_empty()
    }
}

/// The letter of reference position `p` (on the index's concatenated axis), as a walk from left
/// to right asks for them: the runs of other symbols are passed over once.
struct RefLetters<'a> {
    ix: &'a GenomeIndex,
    runs: &'a [[u32; 2]],
    at: usize,
}

impl<'a> RefLetters<'a> {
    fn new(ix: &'a GenomeIndex, from: u32) -> Self {
        let runs = ix.n_runs().as_chunks::<2>().0;
        let at = runs.partition_point(|r| r[1] <= from);
        RefLetters { ix, runs, at }
    }

    #[inline]
    fn get(&mut self, p: u32) -> u8 {
        while self.runs.get(self.at).is_some_and(|r| r[1] <= p) {
            self.at += 1;
        }
        if self.runs.get(self.at).is_some_and(|r| r[0] <= p) {
            b'N'
        } else {
            b"ACGT"[self.ix.base(p) as usize]
        }
    }
}

/// The read base at offset `k` of the aligned part of `h`, in the orientation of the reference:
/// an upper-case A, C, G or T, or N for any other symbol.
#[inline]
fn query_letter(read: &[u8], h: &DnaHit, k: u32) -> u8 {
    let up = |b: u8| match b | 0x20 {
        b'a' => b'A',
        b'c' => b'C',
        b'g' => b'G',
        b't' | b'u' => b'T',
        _ => b'N',
    };
    if h.reverse {
        match up(read[(h.qe - 1 - k) as usize]) {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            _ => b'N',
        }
    } else {
        up(read[(h.qs + k) as usize])
    }
}

fn number(n: u32, out: &mut Vec<u8>) {
    let mut text = [0u8; 10];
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

/// The value of the `MD` tag of `h`: matched bases counted, the reference base of each
/// mismatch, and `^` with the reference bases of each deletion (insertions are left out).
pub fn md(ix: &GenomeIndex, h: &DnaHit, out: &mut Vec<u8>) {
    let mut t = ix.offsets()[h.rid as usize] + h.ts;
    let mut letters = RefLetters::new(ix, t);
    let mut run = 0u32;
    for &c in &h.ops {
        let l = c >> 4;
        match c & 15 {
            M => {
                run += l;
                t += l;
            }
            X => {
                for _ in 0..l {
                    number(run, out);
                    out.push(letters.get(t));
                    run = 0;
                    t += 1;
                }
            }
            D => {
                number(run, out);
                out.push(b'^');
                for _ in 0..l {
                    out.push(letters.get(t));
                    t += 1;
                }
                run = 0;
            }
            _ => {}
        }
    }
    number(run, out);
}

/// The value of the `cs` tag of `h` for the read as sequenced (`read`): `:n` (or `=` and the
/// bases) for matches, `*` with the reference and the read base for a mismatch, `+` with the
/// inserted bases, `-` with the deleted ones; read bases in the orientation of the reference.
pub fn cs(ix: &GenomeIndex, read: &[u8], h: &DnaHit, form: CsForm, out: &mut Vec<u8>) {
    let mut t = ix.offsets()[h.rid as usize] + h.ts;
    let mut letters = RefLetters::new(ix, t);
    let mut q = 0u32;
    // (matches of adjacent `M` operations are written as one run)
    let mut matched = 0u32;
    let mut in_eq = false;
    let flush = |matched: &mut u32, out: &mut Vec<u8>| {
        if *matched > 0 {
            out.push(b':');
            number(*matched, out);
            *matched = 0;
        }
    };
    for &c in &h.ops {
        let l = c >> 4;
        let op = c & 15;
        if op == M {
            match form {
                CsForm::Short => matched += l,
                CsForm::Long => {
                    if !in_eq {
                        out.push(b'=');
                        in_eq = true;
                    }
                    out.extend((q..q + l).map(|k| query_letter(read, h, k)));
                }
            }
            q += l;
            t += l;
            continue;
        }
        flush(&mut matched, out);
        in_eq = false;
        match op {
            X => {
                for _ in 0..l {
                    out.push(b'*');
                    out.push(letters.get(t) | 0x20);
                    out.push(query_letter(read, h, q) | 0x20);
                    q += 1;
                    t += 1;
                }
            }
            I => {
                out.push(b'+');
                out.extend((q..q + l).map(|k| query_letter(read, h, k) | 0x20));
                q += l;
            }
            D => {
                out.push(b'-');
                for _ in 0..l {
                    out.push(letters.get(t) | 0x20);
                    t += 1;
                }
            }
            _ => {}
        }
    }
    flush(&mut matched, out);
}

// ─── Tags as BAM holds them ─────────────────────────────────────────────────────────────────

/// Bytes of one value of each type of number.
fn number_size(t: u8) -> Option<usize> {
    match t {
        b'A' | b'c' | b'C' => Some(1),
        b's' | b'S' => Some(2),
        b'i' | b'I' | b'f' => Some(4),
        _ => None,
    }
}

/// The length of the tag at the start of `a` (name, type and value), if it is whole and of a
/// known type.
pub fn aux_len(a: &[u8]) -> Option<usize> {
    let t = *a.get(2)?;
    let n = match t {
        b'Z' | b'H' => a[3..].iter().position(|&b| b == 0)? + 1,
        b'B' => {
            let size = number_size(*a.get(3)?).filter(|_| a[3] != b'A')?;
            let count = u32::from_le_bytes(a.get(4..8)?.try_into().ok()?) as usize;
            5 + count.checked_mul(size)?
        }
        _ => number_size(t)?,
    };
    (a.len() >= 3 + n).then_some(3 + n)
}

/// The tags of `a` one by one, each with its name and type; a malformed tail is left out.
pub fn aux_entries(mut a: &[u8]) -> impl Iterator<Item = &[u8]> {
    std::iter::from_fn(move || {
        let n = aux_len(a)?;
        let (e, rest) = a.split_at(n);
        a = rest;
        Some(e)
    })
}

/// Tags that describe the read's bases position by position, which a hard-clipped record
/// would make wrong: base modifications (`MM`, `ML`, their older names `Mm`, `Ml`, and the
/// sequence length they were made for, `MN`).
pub fn is_base_modification(tag: &[u8]) -> bool {
    matches!(&tag[..2], b"MM" | b"ML" | b"Mm" | b"Ml" | b"MN")
}

/// Append one tag in SAM text (`XX:T:value`), from its BAM form.
pub fn aux_text(e: &[u8], out: &mut Vec<u8>) {
    use std::io::Write as _;
    out.extend_from_slice(&e[..2]);
    out.push(b':');
    let v = &e[3..];
    let int = |t: u8, b: &[u8]| -> i64 {
        match t {
            b'c' => b[0] as i8 as i64,
            b'C' => b[0] as i64,
            b's' => i16::from_le_bytes([b[0], b[1]]) as i64,
            b'S' => u16::from_le_bytes([b[0], b[1]]) as i64,
            b'i' => i32::from_le_bytes([b[0], b[1], b[2], b[3]]) as i64,
            _ => u32::from_le_bytes([b[0], b[1], b[2], b[3]]) as i64,
        }
    };
    let float = |b: &[u8]| f32::from_le_bytes([b[0], b[1], b[2], b[3]]);
    match e[2] {
        b'A' => {
            out.extend_from_slice(b"A:");
            out.push(v[0]);
        }
        b'f' => {
            let _ = write!(out, "f:{}", float(v));
        }
        b'Z' | b'H' => {
            out.push(e[2]);
            out.push(b':');
            out.extend_from_slice(&v[..v.len() - 1]);
        }
        b'B' => {
            let t = v[0];
            let size = number_size(t).unwrap_or(1);
            out.extend_from_slice(b"B:");
            out.push(t);
            for x in v[5..].chunks_exact(size) {
                if t == b'f' {
                    let _ = write!(out, ",{}", float(x));
                } else {
                    let _ = write!(out, ",{}", int(t, x));
                }
            }
        }
        t => {
            let _ = write!(out, "i:{}", int(t, v));
        }
    }
}

/// The smallest BAM type of an integer, and its bytes.
fn int_bytes(v: i64, out: &mut Vec<u8>) -> bool {
    if v < 0 {
        if v >= i8::MIN as i64 {
            out.push(b'c');
            out.push(v as i8 as u8);
        } else if v >= i16::MIN as i64 {
            out.push(b's');
            out.extend_from_slice(&(v as i16).to_le_bytes());
        } else if v >= i32::MIN as i64 {
            out.push(b'i');
            out.extend_from_slice(&(v as i32).to_le_bytes());
        } else {
            return false;
        }
    } else if v <= u8::MAX as i64 {
        out.push(b'C');
        out.push(v as u8);
    } else if v <= u16::MAX as i64 {
        out.push(b'S');
        out.extend_from_slice(&(v as u16).to_le_bytes());
    } else if v <= u32::MAX as i64 {
        out.push(b'I');
        out.extend_from_slice(&(v as u32).to_le_bytes());
    } else {
        return false;
    }
    true
}

/// Append the BAM form of a tag in SAM text (`XX:T:value`); false, with `out` as it was, for
/// text that is not a valid tag.
pub fn parse_text_tag(f: &[u8], out: &mut Vec<u8>) -> bool {
    let at = out.len();
    let ok = parse_into(f, out);
    if !ok {
        out.truncate(at);
    }
    ok
}

fn parse_into(f: &[u8], out: &mut Vec<u8>) -> bool {
    if f.len() < 5 || f[2] != b':' || f[4] != b':' {
        return false;
    }
    if !f[0].is_ascii_alphabetic() || !f[1].is_ascii_alphanumeric() {
        return false;
    }
    let v = &f[5..];
    fn text(b: &[u8]) -> Option<&str> {
        std::str::from_utf8(b).ok().map(str::trim)
    }
    out.extend_from_slice(&f[..2]);
    match f[3] {
        b'A' if v.len() == 1 && (b'!'..=b'~').contains(&v[0]) => {
            out.push(b'A');
            out.push(v[0]);
            true
        }
        b'i' => text(v)
            .and_then(|s| s.parse::<i64>().ok())
            .is_some_and(|x| int_bytes(x, out)),
        b'f' => match text(v).and_then(|s| s.parse::<f32>().ok()) {
            Some(x) => {
                out.push(b'f');
                out.extend_from_slice(&x.to_le_bytes());
                true
            }
            None => false,
        },
        t @ (b'Z' | b'H') if !v.contains(&0) => {
            out.push(t);
            out.extend_from_slice(v);
            out.push(0);
            true
        }
        b'B' => {
            let Some(s) = text(v) else { return false };
            let mut parts = s.split(',');
            let t = match parts.next() {
                Some(t) if t.len() == 1 && b"cCsSiIf".contains(&t.as_bytes()[0]) => t.as_bytes()[0],
                _ => return false,
            };
            out.push(b'B');
            out.push(t);
            let count_at = out.len();
            out.extend_from_slice(&[0; 4]);
            let mut n = 0u32;
            for p in parts {
                let ok = match t {
                    b'f' => p
                        .parse::<f32>()
                        .map(|x| out.extend_from_slice(&x.to_le_bytes()))
                        .is_ok(),
                    _ => match p.parse::<i64>() {
                        Ok(x) => {
                            let fits = match t {
                                b'c' => i8::try_from(x).map(|x| out.push(x as u8)).is_ok(),
                                b'C' => u8::try_from(x).map(|x| out.push(x)).is_ok(),
                                b's' => i16::try_from(x)
                                    .map(|x| out.extend_from_slice(&x.to_le_bytes()))
                                    .is_ok(),
                                b'S' => u16::try_from(x)
                                    .map(|x| out.extend_from_slice(&x.to_le_bytes()))
                                    .is_ok(),
                                b'i' => i32::try_from(x)
                                    .map(|x| out.extend_from_slice(&x.to_le_bytes()))
                                    .is_ok(),
                                _ => u32::try_from(x)
                                    .map(|x| out.extend_from_slice(&x.to_le_bytes()))
                                    .is_ok(),
                            };
                            fits
                        }
                        Err(_) => false,
                    },
                };
                if !ok {
                    return false;
                }
                n += 1;
            }
            out[count_at..count_at + 4].copy_from_slice(&n.to_le_bytes());
            true
        }
        _ => false,
    }
}

// ─── The tags of a record ───────────────────────────────────────────────────────────────────

/// The copied tags a record carries: all of them, but no base modifications on a hard-clipped
/// one.
fn copied<'a>(x: &RecordExtras<'a>, hard: bool) -> impl Iterator<Item = &'a [u8]> {
    aux_entries(x.tags).filter(move |e| !(hard && is_base_modification(e)))
}

/// Append the optional tags of the SAM record of `h`, each after a tab: `MD`, `cs`, `RG`, then
/// the copied tags.
pub fn sam_tags(ix: &GenomeIndex, read: &[u8], h: &DnaHit, x: &RecordExtras, out: &mut Vec<u8>) {
    if x.md {
        out.extend_from_slice(b"\tMD:Z:");
        md(ix, h, out);
    }
    if let Some(form) = x.cs {
        out.extend_from_slice(b"\tcs:Z:");
        cs(ix, read, h, form, out);
    }
    if let Some(rg) = x.rg {
        out.extend_from_slice(b"\tRG:Z:");
        out.extend_from_slice(rg);
    }
    for e in copied(x, x.hard(h)) {
        out.push(b'\t');
        aux_text(e, out);
    }
}

/// Append the optional tags of the PAF line of `h`, each after a tab: `MD`, `cs`, then the
/// copied tags.
pub fn paf_tags(ix: &GenomeIndex, read: &[u8], h: &DnaHit, x: &RecordExtras, out: &mut Vec<u8>) {
    if x.md {
        out.extend_from_slice(b"\tMD:Z:");
        md(ix, h, out);
    }
    if let Some(form) = x.cs {
        out.extend_from_slice(b"\tcs:Z:");
        cs(ix, read, h, form, out);
    }
    for e in copied(x, false) {
        out.push(b'\t');
        aux_text(e, out);
    }
}

/// Append the optional tags of the BAM record of `h`, in BAM form: `MD`, `cs`, `RG`, then the
/// copied tags.
pub fn bam_tags(ix: &GenomeIndex, read: &[u8], h: &DnaHit, x: &RecordExtras, out: &mut Vec<u8>) {
    if x.md {
        out.extend_from_slice(b"MDZ");
        md(ix, h, out);
        out.push(0);
    }
    if let Some(form) = x.cs {
        out.extend_from_slice(b"csZ");
        cs(ix, read, h, form, out);
        out.push(0);
    }
    if x.hard(h) {
        if let Some(rg) = x.rg {
            out.extend_from_slice(b"RGZ");
            out.extend_from_slice(rg);
            out.push(0);
        }
        for e in copied(x, true) {
            out.extend_from_slice(e);
        }
    } else {
        unmapped_bam_tags(x, out);
    }
}

/// Append the tags of a record of a read that did not map, in BAM form: `RG`, then the copied
/// tags.
pub fn unmapped_bam_tags(x: &RecordExtras, out: &mut Vec<u8>) {
    if let Some(rg) = x.rg {
        out.extend_from_slice(b"RGZ");
        out.extend_from_slice(rg);
        out.push(0);
    }
    out.extend_from_slice(x.tags);
}

/// Append the tags of the SAM record of a read that did not map, each after a tab.
pub fn unmapped_sam_tags(x: &RecordExtras, out: &mut Vec<u8>) {
    if let Some(rg) = x.rg {
        out.extend_from_slice(b"\tRG:Z:");
        out.extend_from_slice(rg);
    }
    for e in aux_entries(x.tags) {
        out.push(b'\t');
        aux_text(e, out);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::index::BuildOptions;

    fn genome() -> Vec<u8> {
        let mut x = 7u64;
        let mut g: Vec<u8> = (0..4000)
            .map(|_| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                b"ACGT"[(x >> 33) as usize & 3]
            })
            .collect();
        g[1000..1010].fill(b'N');
        g
    }

    fn other(b: u8) -> u8 {
        if b == b'A' { b'C' } else { b'A' }
    }

    fn revcomp(s: &[u8]) -> Vec<u8> {
        s.iter()
            .rev()
            .map(|&b| match b {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                b'T' => b'A',
                _ => b'N',
            })
            .collect()
    }

    /// MD and cs of a record over a mismatch, a run of reference N, a deletion and an
    /// insertion, on both strands.
    #[test]
    fn md_and_cs_on_both_strands() {
        let g = genome();
        let mut fa = b">g\n".to_vec();
        fa.extend_from_slice(&g);
        fa.push(b'\n');
        let ix = GenomeIndex::build_from_reader(&fa[..], &BuildOptions::default()).unwrap();
        // The aligned read, in the orientation of the reference.
        let mut q = g[990..995].to_vec();
        q.push(other(g[995]));
        q.extend_from_slice(&g[996..1000]);
        q.extend_from_slice(&[b'A'; 10]);
        q.extend_from_slice(b"GGT");
        q.extend_from_slice(&g[1012..1017]);
        let ops = vec![
            5 << 4 | M,
            1 << 4 | X,
            4 << 4 | M,
            10 << 4 | X,
            2 << 4 | D,
            3 << 4 | I,
            5 << 4 | M,
        ];
        let r = |p: usize| g[p] as char;
        let lr = |p: usize| (g[p] as char).to_ascii_lowercase();
        let want_md = format!("5{}4N0N0N0N0N0N0N0N0N0N0^{}{}5", r(995), r(1010), r(1011));
        let want_cs = format!(
            ":5*{}{}:4{}-{}{}+ggt:5",
            lr(995),
            (other(g[995]) as char).to_ascii_lowercase(),
            "*na".repeat(10),
            lr(1010),
            lr(1011)
        );
        let long = format!(
            "={}*{}{}={}{}-{}{}+ggt={}",
            std::str::from_utf8(&g[990..995]).unwrap(),
            lr(995),
            (other(g[995]) as char).to_ascii_lowercase(),
            std::str::from_utf8(&g[996..1000]).unwrap(),
            "*na".repeat(10),
            lr(1010),
            lr(1011),
            std::str::from_utf8(&g[1012..1017]).unwrap()
        );
        for reverse in [false, true] {
            // 7 clipped bases before the aligned part of the read as sequenced, 4 after.
            let mut read = b"ACGTACG".to_vec();
            read.extend(if reverse { revcomp(&q) } else { q.clone() });
            read.extend_from_slice(b"TTTT");
            let h = DnaHit {
                rid: 0,
                ts: 990,
                te: 1017,
                qs: 7,
                qe: 7 + q.len() as u32,
                reverse,
                ops: ops.clone(),
                edits: 16,
                ..Default::default()
            };
            let mut out = Vec::new();
            md(&ix, &h, &mut out);
            assert_eq!(String::from_utf8(out).unwrap(), want_md);
            let mut out = Vec::new();
            cs(&ix, &read, &h, CsForm::Short, &mut out);
            assert_eq!(String::from_utf8(out).unwrap(), want_cs, "reverse {reverse}");
            let mut out = Vec::new();
            cs(&ix, &read, &h, CsForm::Long, &mut out);
            assert_eq!(String::from_utf8(out).unwrap(), long, "reverse {reverse}");
        }
        // Adjacent mismatches and a deletion at the start: MD keeps a number between them.
        let h = DnaHit {
            ts: 0,
            te: 6,
            qs: 0,
            qe: 4,
            ops: vec![2 << 4 | D, 2 << 4 | X, 2 << 4 | M],
            ..Default::default()
        };
        let mut out = Vec::new();
        md(&ix, &h, &mut out);
        assert_eq!(
            String::from_utf8(out).unwrap(),
            format!("0^{}{}0{}0{}2", r(0), r(1), r(2), r(3))
        );
    }

    #[test]
    fn tags_in_text_and_binary() {
        let fields: [&[u8]; 9] = [
            b"XA:A:x",
            b"np:i:3",
            b"zm:i:264046939",
            b"ng:i:-40000",
            b"rq:f:0.991724",
            b"MM:Z:C+m?,1,0;",
            b"hx:H:1AE301",
            b"ML:B:C,255,0,7",
            b"sn:B:f,12.5596,-1.5",
        ];
        for f in fields {
            let mut bin = Vec::new();
            assert!(parse_text_tag(f, &mut bin), "{}", String::from_utf8_lossy(f));
            assert_eq!(aux_len(&bin), Some(bin.len()));
            let mut text = Vec::new();
            aux_text(&bin, &mut text);
            assert_eq!(text, f);
        }
        // the smallest type of an integer
        let mut bin = Vec::new();
        parse_text_tag(b"np:i:3", &mut bin);
        parse_text_tag(b"ng:i:-200", &mut bin);
        parse_text_tag(b"zm:i:70000", &mut bin);
        assert_eq!(bin, b"npC\x03ngs\x38\xffzmI\x70\x11\x01\x00");
        assert_eq!(aux_entries(&bin).count(), 3);
        // not tags: left out, `out` unchanged
        for f in [
            &b"runid=abc"[..],
            b"1:N:0:ACGT",
            b"xx:i:abc",
            b"ML:B:C,256",
            b"ML:B:q,1",
            b"XA:A:xy",
            b"x:i:1",
        ] {
            let mut out = b"keep".to_vec();
            assert!(!parse_text_tag(f, &mut out), "{}", String::from_utf8_lossy(f));
            assert_eq!(out, b"keep");
        }
        // A cut entry ends the list.
        assert_eq!(aux_entries(&bin[..bin.len() - 1]).count(), 2);
        assert!(is_base_modification(b"MMZ") && is_base_modification(b"Ml") && !is_base_modification(b"mm"));
    }
}
