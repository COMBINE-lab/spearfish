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
use std::sync::Arc;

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
            let mut out = vec![0; splice::bam::bgzf_block_size(&head[..n]).min(1 << 16)];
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

/// Whole BAM records (as stored after their length) in a stretch of inflated bytes.
#[derive(Default)]
pub(crate) struct Batch {
    buf: Arc<Vec<u8>>,
    spans: Vec<(usize, usize)>,
}

impl Batch {
    pub fn records(&self) -> impl Iterator<Item = &[u8]> {
        self.spans.iter().map(|&(a, b)| &self.buf[a..b])
    }
}

/// Compressed BGZF blocks one after the other, and where each ends.
#[derive(Default)]
struct RawGroup {
    raw: Vec<u8>,
    ends: Vec<usize>,
}

/// Read up to `n` whole BGZF blocks from `src` into `g` (cleared first).
fn read_group(src: &mut dyn Read, n: usize, g: &mut RawGroup) -> Result<()> {
    g.raw.clear();
    g.ends.clear();
    let truncated = "the BAM file ends inside a block (truncated?)";
    while g.ends.len() < n {
        let at = g.raw.len();
        g.raw.resize(at + 12, 0);
        let k = read_full(src, &mut g.raw[at..])?;
        if k == 0 {
            g.raw.truncate(at);
            break;
        }
        ensure!(k == 12, truncated);
        let xlen = u16::from_le_bytes([g.raw[at + 10], g.raw[at + 11]]) as usize;
        g.raw.resize(at + 12 + xlen, 0);
        ensure!(read_full(src, &mut g.raw[at + 12..])? == xlen, truncated);
        let Some(len) = splice::bam::bgzf_block_len(&g.raw[at..]).filter(|&l| l >= 12 + xlen + 8) else {
            bail!("not a BGZF block in the BAM file");
        };
        g.raw.resize(at + len, 0);
        ensure!(
            read_full(src, &mut g.raw[at + 12 + xlen..])? == len - 12 - xlen,
            truncated
        );
        g.ends.push(at + len);
    }
    Ok(())
}

/// Inflate the blocks of `g` into one buffer.
fn inflate_group(g: &RawGroup) -> Result<Vec<u8>> {
    let mut s = 0;
    let blocks: Vec<&[u8]> = g
        .ends
        .iter()
        .map(|&e| {
            let b = &g.raw[s..e];
            s = e;
            b
        })
        .collect();
    let total = blocks.iter().map(|b| splice::bam::bgzf_block_size(b)).sum();
    let mut out = vec![0u8; total];
    let mut rest = &mut out[..];
    for b in blocks {
        let (here, r) = rest.split_at_mut(splice::bam::bgzf_block_size(b));
        splice::bam::inflate_block(b, here).map_err(|e| anyhow::anyhow!("BAM input: {e}"))?;
        rest = r;
    }
    Ok(out)
}

/// A BAM file being read: its header, then batches of records.
///
/// One thread reads groups of compressed blocks, a few threads inflate a group each at a time,
/// and the caller cuts the inflated groups, in order, into batches of records. A batch points
/// into its group's buffer, so that bytes are not copied after inflating; only a record that
/// crosses from one group into the next is gathered into a buffer of its own.
pub(crate) struct BamInput {
    inflated: std::sync::mpsc::Receiver<(u64, Result<Vec<u8>>)>,
    /// Groups inflated ahead of their turn, and the number of the next.
    ahead: std::collections::BTreeMap<u64, Result<Vec<u8>>>,
    next: u64,
    /// The group being cut; bytes before `at` are used.
    data: Arc<Vec<u8>>,
    at: usize,
    /// The SAM header text.
    pub text: Vec<u8>,
}

impl BamInput {
    /// Read the header of BAM `src`, with `threads` threads to inflate.
    pub fn open(src: Box<dyn Read + Send>, threads: usize) -> Result<Self> {
        use std::sync::mpsc::sync_channel;
        let threads = threads.max(1);
        let (to_inflate, raw) = sync_channel::<(u64, Result<RawGroup>)>(threads);
        let (to_cut, inflated) = sync_channel::<(u64, Result<Vec<u8>>)>(2 * threads);
        // (each thread stops at the end of its input, or once nothing takes what it makes;
        // an error goes on in its place in the order)
        std::thread::spawn(move || {
            let mut src = std::io::BufReader::with_capacity(1 << 22, src);
            for n in 0.. {
                let mut g = RawGroup::default();
                let r = read_group(&mut src, GROUP, &mut g);
                let end = r.is_err() || g.ends.is_empty();
                if end && r.is_ok() {
                    return;
                }
                if to_inflate.send((n, r.map(|_| g))).is_err() || end {
                    return;
                }
            }
        });
        let raw = Arc::new(std::sync::Mutex::new(raw));
        for _ in 0..threads {
            let (raw, to_cut) = (raw.clone(), to_cut.clone());
            std::thread::spawn(move || {
                loop {
                    let next = raw.lock().unwrap().recv();
                    let Ok((n, g)) = next else { return };
                    let out = g.and_then(|g| inflate_group(&g));
                    if to_cut.send((n, out)).is_err() {
                        return;
                    }
                }
            });
        }
        let mut b = BamInput {
            inflated,
            ahead: Default::default(),
            next: 0,
            data: Arc::new(Vec::new()),
            at: 0,
            text: Vec::new(),
        };
        let mut h = Vec::new();
        let truncated = "the BAM file ends inside its header (truncated?)";
        ensure!(b.gather(8, &mut h)?, truncated);
        ensure!(&h[..4] == b"BAM\x01", "not a BAM file");
        let l_text = u32::from_le_bytes(h[4..8].try_into().unwrap()) as usize;
        h.clear();
        ensure!(b.gather(l_text + 4, &mut h)?, truncated);
        // (the text may end in NUL bytes)
        let end = h[..l_text].iter().position(|&c| c == 0).unwrap_or(l_text);
        b.text = h[..end].to_vec();
        let n_ref = u32::from_le_bytes(h[l_text..].try_into().unwrap());
        for _ in 0..n_ref {
            h.clear();
            ensure!(b.gather(4, &mut h)?, truncated);
            let l = u32::from_le_bytes(h[..4].try_into().unwrap()) as usize;
            ensure!(b.gather(l + 4, &mut h)?, truncated);
        }
        Ok(b)
    }

    /// Move on to the next group; false at the end of the file.
    fn advance(&mut self) -> Result<bool> {
        while !self.ahead.contains_key(&self.next) {
            match self.inflated.recv() {
                Ok((n, g)) => {
                    self.ahead.insert(n, g);
                }
                // (every group was handed over before the threads stopped)
                Err(_) => return Ok(false),
            }
        }
        let g = self.ahead.remove(&self.next).unwrap()?;
        self.next += 1;
        self.data = Arc::new(g);
        self.at = 0;
        Ok(true)
    }

    /// Append the next `n` bytes to `out`, across groups; false if the file ended before the
    /// first of them, an error if it ended among them.
    fn gather(&mut self, n: usize, out: &mut Vec<u8>) -> Result<bool> {
        let mut left = n;
        while left > 0 {
            if self.at == self.data.len() && !self.advance()? {
                ensure!(left == n, "the BAM file ends inside a record (truncated?)");
                return Ok(false);
            }
            let k = left.min(self.data.len() - self.at);
            out.extend_from_slice(&self.data[self.at..self.at + k]);
            self.at += k;
            left -= k;
        }
        Ok(true)
    }

    /// Fill `batch` with up to `n` records; false if none are left. The records of a batch are
    /// in one buffer, so a batch holds fewer where a group ends.
    pub fn next_batch(&mut self, n: usize, batch: &mut Batch) -> Result<bool> {
        batch.spans.clear();
        while batch.spans.len() < n {
            let left = self.data.len() - self.at;
            let len = (left >= 4)
                .then(|| u32::from_le_bytes(self.data[self.at..self.at + 4].try_into().unwrap()) as usize);
            if let Some(len) = len.filter(|&l| left >= 4 + l) {
                ensure!(len >= 32, "a BAM record too short");
                if batch.spans.is_empty() {
                    batch.buf = self.data.clone();
                }
                batch.spans.push((self.at + 4, self.at + 4 + len));
                self.at += 4 + len;
                continue;
            }
            if !batch.spans.is_empty() {
                break;
            }
            // A record that crosses into the next group, alone in its batch.
            let mut rec = Vec::new();
            if !self.gather(4, &mut rec)? {
                return Ok(false);
            }
            let len = u32::from_le_bytes(rec[..4].try_into().unwrap()) as usize;
            ensure!(len >= 32, "a BAM record too short");
            ensure!(
                self.gather(len, &mut rec)?,
                "the BAM file ends inside a record (truncated?)"
            );
            batch.buf = Arc::new(rec);
            batch.spans.push((4, 4 + len));
            break;
        }
        Ok(!batch.spans.is_empty())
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
        .as_chunks::<4>()
        .0
        .iter()
        .any(|c| u32::from_le_bytes(*c) & 15 == 5);
    // (two letters a byte from a table: a step per byte where pushing them costs several)
    static PAIRS: [[u8; 2]; 256] = {
        let mut t = [[0u8; 2]; 256];
        let mut i = 0;
        while i < 256 {
            t[i] = [LETTERS[i >> 4], LETTERS[i & 15]];
            i += 1;
        }
        t
    };
    seq.clear();
    seq.resize(2 * l_seq.div_ceil(2), 0);
    for (o, &b) in seq.as_chunks_mut::<2>().0.iter_mut().zip(&r[cigar_end..seq_end]) {
        *o = PAIRS[b as usize];
    }
    seq.truncate(l_seq);
    qual.clear();
    let q = &r[seq_end..qual_end];
    let has_qual = l_seq > 0 && q[0] != 0xff;
    if has_qual {
        qual.extend(q.iter().map(|&c| c.min(93) + 33));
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

/// The `@PG` lines of SAM header text, each with its line break.
pub(crate) fn program_lines(text: &[u8]) -> Vec<Vec<u8>> {
    text.split(|&c| c == b'\n')
        .filter(|l| l.starts_with(b"@PG\t"))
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
        // Records spread over many blocks and more than one group: a header, then 20,000
        // records of 400 bases.
        let mut raw = b"BAM\x01".to_vec();
        let text = b"@HD\tVN:1.6\n@RG\tID:a\tSM:x\n";
        raw.extend_from_slice(&(text.len() as u32).to_le_bytes());
        raw.extend_from_slice(text);
        raw.extend_from_slice(&0u32.to_le_bytes());
        let mut names = Vec::new();
        for i in 0..20_000 {
            let seq: Vec<u8> = (0..400).map(|k| b"ACGT"[(i * 7 + k * 3) % 4]).collect();
            let r = record(&format!("read{i}"), 4, &seq, None, b"");
            raw.extend_from_slice(&(r.len() as u32).to_le_bytes());
            raw.extend_from_slice(&r);
            names.push(format!("read{i}"));
        }
        let mut z = Vec::new();
        splice::bam::bgzf(&raw, splice::bam::Level(1), &mut z);
        z.extend_from_slice(&splice::bam::EOF);
        assert!(raw.len() > 2 * GROUP * 0xff00);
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
