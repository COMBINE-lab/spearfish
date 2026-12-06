//! Reads from BAM: the unaligned BAM that PacBio and ONT deliver (with base modifications and
//! other tags), or an aligned BAM, whose primary records hold every read once.
//!
//! A BAM file is a series of BGZF blocks, each a gzip member of at most 64 KiB, and records
//! cross block boundaries. Inflating them takes about as long per base as mapping the reads on a
//! few threads, so one thread reads the compressed blocks, a few threads inflate a group of
//! them at a time, and the same thread cuts the bytes into records. Mapping threads take batches
//! of whole records and decode them (bases from four bits a base, qualities, tags) on their own.

use std::io::Read;
use std::path::Path;

use anyhow::{Context, Result, bail, ensure};

/// Blocks a thread inflates at a time (about 4 MiB of BAM).
const GROUP: usize = 64;

/// Fill `buf` from `src`; the bytes read (fewer than `buf.len()` only at the end).
fn read_full(src: &mut dyn Read, buf: &mut [u8]) -> std::io::Result<usize> {
    let mut n = 0;
    while n < buf.len() {
        match src.read(&mut buf[n..]) {
            Ok(0) => break,
            Ok(k) => n += k,
            Err(e) if e.kind() == std::io::ErrorKind::Interrupted => {}
            Err(e) => return Err(e),
        }
    }
    Ok(n)
}

/// What the start of the input is.
pub(crate) enum Sniffed {
    /// BAM: the whole input, from its first byte.
    Bam(Box<dyn Read + Send>),
    /// Something else, from a file to open again (`None`) or from stdin, the bytes read so far
    /// put back in front.
    Other(Option<Box<dyn Read + Send>>),
}

/// Whether the input (`None`: stdin) is BAM: a BGZF block that inflates to the BAM magic.
pub(crate) fn sniff(path: Option<&Path>) -> Result<Sniffed> {
    let mut src: Box<dyn Read + Send> = match path {
        Some(p) => Box::new(std::fs::File::open(p).with_context(|| format!("opening {}", p.display()))?),
        None => Box::new(std::io::stdin()),
    };
    let mut head = vec![0u8; 12];
    let mut n = read_full(&mut *src, &mut head)?;
    let mut bam = false;
    if n == 12 && head[..4] == [0x1f, 0x8b, 8, 4] {
        let xlen = u16::from_le_bytes([head[10], head[11]]) as usize;
        head.resize(12 + xlen, 0);
        n += read_full(&mut *src, &mut head[12..])?;
        if let Some(len) = splice::bam::bgzf_block_len(&head[..n]) {
            head.resize(len.max(n), 0);
            n += read_full(&mut *src, &mut head[n..])?;
            let mut out = Vec::new();
            bam = n == len
                && splice::bam::inflate_block(&head, &mut out).is_ok()
                && out.starts_with(b"BAM\x01");
        }
    }
    head.truncate(n);
    Ok(match (path, bam) {
        (Some(p), true) => Sniffed::Bam(Box::new(std::fs::File::open(p)?)),
        (Some(_), false) => Sniffed::Other(None),
        (None, true) => Sniffed::Bam(Box::new(std::io::Cursor::new(head).chain(src))),
        (None, false) => Sniffed::Other(Some(Box::new(std::io::Cursor::new(head).chain(src)))),
    })
}

/// Whole BAM records, as stored after their length, one after the other.
#[derive(Default)]
pub(crate) struct Batch {
    pub data: Vec<u8>,
    pub ends: Vec<usize>,
}

impl Batch {
    pub fn records(&self) -> impl Iterator<Item = &[u8]> {
        let mut at = 0;
        self.ends.iter().map(move |&e| {
            let r = &self.data[at..e];
            at = e;
            r
        })
    }
}

/// A BAM file being read: its header, then batches of records.
pub(crate) struct BamInput {
    src: std::io::BufReader<Box<dyn Read + Send>>,
    /// Compressed blocks read and not yet inflated, and where each ends.
    raw: Vec<u8>,
    raw_ends: Vec<usize>,
    /// Inflated bytes; those before `at` are used.
    data: Vec<u8>,
    at: usize,
    /// Threads that inflate.
    threads: usize,
    /// The SAM header text.
    pub text: Vec<u8>,
}

impl BamInput {
    /// Read the header of BAM `src`, with `threads` threads to inflate.
    pub fn open(src: Box<dyn Read + Send>, threads: usize) -> Result<Self> {
        let mut b = BamInput {
            src: std::io::BufReader::with_capacity(1 << 22, src),
            raw: Vec::new(),
            raw_ends: Vec::new(),
            data: Vec::new(),
            at: 0,
            threads: threads.max(1),
            text: Vec::new(),
        };
        b.need(8)?;
        ensure!(&b.data[..4] == b"BAM\x01", "not a BAM file");
        let l_text = b.u32_at(4) as usize;
        b.at = 8;
        b.need(l_text + 4)?;
        let text = &b.data[b.at..b.at + l_text];
        // (the text may end in NUL bytes)
        let end = text.iter().position(|&c| c == 0).unwrap_or(text.len());
        b.text = text[..end].to_vec();
        b.at += l_text;
        let n_ref = b.u32_at(b.at) as usize;
        b.at += 4;
        for _ in 0..n_ref {
            b.need(4)?;
            let l = b.u32_at(b.at) as usize;
            b.need(4 + l + 4)?;
            b.at += 4 + l + 4;
        }
        Ok(b)
    }

    fn u32_at(&self, i: usize) -> u32 {
        u32::from_le_bytes(self.data[i..i + 4].try_into().unwrap())
    }

    /// Make sure `n` bytes from `at` on are inflated; fails at the end of the file.
    fn need(&mut self, n: usize) -> Result<()> {
        while self.data.len() - self.at < n {
            if !self.fill()? {
                bail!("the BAM file ends inside a record (truncated?)");
            }
        }
        Ok(())
    }

    /// Whether `n` bytes from `at` on are inflated or can be; false at a clean end.
    fn more(&mut self, n: usize) -> Result<bool> {
        while self.data.len() - self.at < n {
            if !self.fill()? {
                ensure!(
                    self.data.len() == self.at,
                    "the BAM file ends inside a record (truncated?)"
                );
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// Read and inflate the next group of blocks; false if the file has none left.
    fn fill(&mut self) -> Result<bool> {
        // Keep what is not used yet.
        self.data.drain(..self.at);
        self.at = 0;
        self.raw.clear();
        self.raw_ends.clear();
        while self.raw_ends.len() < GROUP * self.threads {
            let at = self.raw.len();
            self.raw.resize(at + 12, 0);
            let n = read_full(&mut self.src, &mut self.raw[at..])?;
            if n == 0 {
                self.raw.truncate(at);
                break;
            }
            ensure!(n == 12, "the BAM file ends inside a block (truncated?)");
            let xlen = u16::from_le_bytes([self.raw[at + 10], self.raw[at + 11]]) as usize;
            self.raw.resize(at + 12 + xlen, 0);
            ensure!(
                read_full(&mut self.src, &mut self.raw[at + 12..])? == xlen,
                "the BAM file ends inside a block (truncated?)"
            );
            let Some(len) = splice::bam::bgzf_block_len(&self.raw[at..]).filter(|&l| l >= 12 + xlen + 8)
            else {
                bail!("not a BGZF block in the BAM file");
            };
            self.raw.resize(at + len, 0);
            ensure!(
                read_full(&mut self.src, &mut self.raw[at + 12 + xlen..])? == len - 12 - xlen,
                "the BAM file ends inside a block (truncated?)"
            );
            self.raw_ends.push(at + len);
        }
        if self.raw_ends.is_empty() {
            return Ok(false);
        }
        let blocks: Vec<&[u8]> = {
            let mut s = 0;
            self.raw_ends
                .iter()
                .map(|&e| {
                    let b = &self.raw[s..e];
                    s = e;
                    b
                })
                .collect()
        };
        let inflate = |bs: &[&[u8]], out: &mut Vec<u8>| -> Result<()> {
            for b in bs {
                splice::bam::inflate_block(b, out).map_err(|e| anyhow::anyhow!("BAM input: {e}"))?;
            }
            Ok(())
        };
        if self.threads == 1 || blocks.len() <= GROUP {
            inflate(&blocks, &mut self.data)?;
        } else {
            let parts: Vec<Result<Vec<u8>>> = std::thread::scope(|s| {
                let hs: Vec<_> = blocks
                    .chunks(blocks.len().div_ceil(self.threads))
                    .map(|c| {
                        s.spawn(move || {
                            let mut out = Vec::with_capacity(c.len() << 16);
                            inflate(c, &mut out).map(|_| out)
                        })
                    })
                    .collect();
                hs.into_iter()
                    .map(|h| h.join().expect("an inflating thread"))
                    .collect()
            });
            for p in parts {
                self.data.extend_from_slice(&p?);
            }
        }
        Ok(true)
    }

    /// Fill `batch` with up to `n` records; false if none are left.
    pub fn next_batch(&mut self, n: usize, batch: &mut Batch) -> Result<bool> {
        batch.data.clear();
        batch.ends.clear();
        while batch.ends.len() < n {
            if !self.more(4)? {
                break;
            }
            let len = self.u32_at(self.at) as usize;
            ensure!(len >= 32, "a BAM record too short");
            self.need(4 + len)?;
            batch
                .data
                .extend_from_slice(&self.data[self.at + 4..self.at + 4 + len]);
            batch.ends.push(batch.data.len());
            self.at += 4 + len;
        }
        Ok(!batch.ends.is_empty())
    }
}

/// One record of a BAM file, decoded.
pub(crate) struct Record<'a> {
    pub name: &'a [u8],
    pub flag: u16,
    /// The sequence had hard clips: it is not the whole read.
    pub clipped: bool,
    pub has_qual: bool,
    /// The tags, as BAM holds them.
    pub aux: &'a [u8],
}

/// Decode record `r` into its read as sequenced: bases into `seq`, qualities (Phred+33) into
/// `qual`. A reverse-strand record of an aligned file holds the other strand, which is turned
/// back. `None` for a record that is not valid.
pub(crate) fn decode<'a>(r: &'a [u8], seq: &mut Vec<u8>, qual: &mut Vec<u8>) -> Option<Record<'a>> {
    const LETTERS: &[u8; 16] = b"=ACMGRSVTWYHKDBN";
    let l_name = r[8] as usize;
    let n_cigar = u16::from_le_bytes([r[12], r[13]]) as usize;
    let flag = u16::from_le_bytes([r[14], r[15]]);
    let l_seq = u32::from_le_bytes(r[16..20].try_into().ok()?) as usize;
    let name_end = 32 + l_name;
    let cigar_end = name_end + 4 * n_cigar;
    let seq_end = cigar_end + l_seq.div_ceil(2);
    let qual_end = seq_end + l_seq;
    if r.len() < qual_end || l_name == 0 {
        return None;
    }
    let name = &r[32..name_end - 1];
    let clipped = r[name_end..cigar_end]
        .chunks_exact(4)
        .any(|c| u32::from_le_bytes(c.try_into().unwrap()) & 15 == 5);
    seq.clear();
    seq.reserve(l_seq + 1);
    for &b in &r[cigar_end..seq_end] {
        seq.push(LETTERS[(b >> 4) as usize]);
        seq.push(LETTERS[(b & 15) as usize]);
    }
    seq.truncate(l_seq);
    qual.clear();
    let q = &r[seq_end..qual_end];
    let has_qual = l_seq > 0 && q[0] != 0xff;
    if has_qual {
        qual.extend(q.iter().map(|&c| c.saturating_add(33)));
    }
    if flag & 16 != 0 {
        seq.reverse();
        for b in seq.iter_mut() {
            *b = match *b {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                b'T' => b'A',
                _ => b'N',
            };
        }
        qual.reverse();
    }
    Some(Record {
        name,
        flag,
        clipped,
        has_qual,
        aux: &r[qual_end..],
    })
}

/// The `@RG` lines of SAM header text, each with its line break.
pub(crate) fn read_group_lines(text: &[u8]) -> Vec<Vec<u8>> {
    text.split(|&c| c == b'\n')
        .filter(|l| l.starts_with(b"@RG\t"))
        .map(|l| {
            let mut l = l.strip_suffix(b"\r").unwrap_or(l).to_vec();
            l.push(b'\n');
            l
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A BAM record of `name` with bases `seq` (none of the letters `=` or IUPAC codes), no
    /// CIGAR, qualities `qual` (Phred+33) and tags `aux`.
    pub(crate) fn record(name: &str, flag: u16, seq: &[u8], qual: Option<&[u8]>, aux: &[u8]) -> Vec<u8> {
        let code = |b: u8| b"=ACMGRSVTWYHKDBN".iter().position(|&c| c == b).unwrap() as u8;
        let mut r = Vec::new();
        r.extend_from_slice(&(-1i32).to_le_bytes());
        r.extend_from_slice(&(-1i32).to_le_bytes());
        r.push(name.len() as u8 + 1);
        r.push(255);
        r.extend_from_slice(&4680u16.to_le_bytes());
        r.extend_from_slice(&0u16.to_le_bytes());
        r.extend_from_slice(&flag.to_le_bytes());
        r.extend_from_slice(&(seq.len() as u32).to_le_bytes());
        r.extend_from_slice(&(-1i32).to_le_bytes());
        r.extend_from_slice(&(-1i32).to_le_bytes());
        r.extend_from_slice(&0i32.to_le_bytes());
        r.extend_from_slice(name.as_bytes());
        r.push(0);
        for p in seq.chunks(2) {
            r.push(code(p[0]) << 4 | p.get(1).map_or(0, |&b| code(b)));
        }
        match qual {
            Some(q) => r.extend(q.iter().map(|c| c - 33)),
            None => r.extend(std::iter::repeat_n(0xff, seq.len())),
        }
        r.extend_from_slice(aux);
        r
    }

    #[test]
    fn records_decode_and_reverse_ones_turn_back() {
        let (mut s, mut q) = (Vec::new(), Vec::new());
        let r = record("r1", 4, b"ACGTN", Some(b"!+5?I"), b"XYZab\0");
        let d = decode(&r, &mut s, &mut q).unwrap();
        assert_eq!(
            (d.name, d.flag, d.has_qual, d.clipped),
            (&b"r1"[..], 4, true, false)
        );
        assert_eq!(
            (&s[..], &q[..], d.aux),
            (&b"ACGTN"[..], &b"!+5?I"[..], &b"XYZab\0"[..])
        );
        let r = record("r2", 16, b"AACGT", None, b"");
        let d = decode(&r, &mut s, &mut q).unwrap();
        assert!(!d.has_qual && q.is_empty());
        assert_eq!(&s[..], b"ACGTT");
    }

    #[test]
    fn a_bam_file_in_blocks_reads_back() {
        // Records spread over many blocks: a header, then 3,000 records of 300 bases.
        let mut raw = b"BAM\x01".to_vec();
        let text = b"@HD\tVN:1.6\n@RG\tID:a\tSM:x\n";
        raw.extend_from_slice(&(text.len() as u32).to_le_bytes());
        raw.extend_from_slice(text);
        raw.extend_from_slice(&0u32.to_le_bytes());
        let mut names = Vec::new();
        for i in 0..3000 {
            let seq: Vec<u8> = (0..300).map(|k| b"ACGT"[(i * 7 + k * 3) % 4]).collect();
            let r = record(&format!("read{i}"), 4, &seq, None, b"");
            raw.extend_from_slice(&(r.len() as u32).to_le_bytes());
            raw.extend_from_slice(&r);
            names.push(format!("read{i}"));
        }
        let mut z = Vec::new();
        splice::bam::bgzf(&raw, splice::bam::Level(1), &mut z);
        z.extend_from_slice(&splice::bam::EOF);
        for threads in [1, 3] {
            let mut b = BamInput::open(Box::new(std::io::Cursor::new(z.clone())), threads).unwrap();
            assert_eq!(read_group_lines(&b.text), vec![b"@RG\tID:a\tSM:x\n".to_vec()]);
            let mut batch = Batch::default();
            let mut got = Vec::new();
            let (mut s, mut q) = (Vec::new(), Vec::new());
            while b.next_batch(1000, &mut batch).unwrap() {
                for r in batch.records() {
                    got.push(String::from_utf8(decode(r, &mut s, &mut q).unwrap().name.to_vec()).unwrap());
                }
            }
            assert_eq!(got, names);
        }
        // A file cut short fails.
        let cut = z[..z.len() / 2].to_vec();
        let mut b = BamInput::open(Box::new(std::io::Cursor::new(cut)), 1).unwrap();
        let mut batch = Batch::default();
        let mut r = Ok(true);
        while matches!(r, Ok(true)) {
            r = b.next_batch(1000, &mut batch);
        }
        assert!(r.is_err());
    }
}
