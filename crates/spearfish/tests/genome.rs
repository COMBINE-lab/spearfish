//! Library API of the genome mode: build a genome index in memory and map the toy
//! transcripts to it, spliced, on both strands, with and without the annotation.

use std::collections::HashMap;
use std::path::PathBuf;

use lcp_core::encode::revcomp;
use spearfish::genome::{
    BaseLevel, CigarOp, GenomeIndex, GenomeIndexOptions, ShortIntrons, SpliceOptions, SplicedMapper,
    TranscriptModel, TranscriptStrand, output,
};
use spearfish::{IndexKind, Preset, read_transcripts};

fn toy(file: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../fixtures/toy")
        .join(file)
}

/// The toy annotation's transcripts as sorted, 0-based, half-open exons.
fn annotated_exons() -> HashMap<String, Vec<(u32, u32)>> {
    let mut m: HashMap<String, Vec<(u32, u32)>> = HashMap::new();
    for line in std::fs::read_to_string(toy("annotation.gtf")).unwrap().lines() {
        let p: Vec<&str> = line.split('\t').collect();
        if p.len() == 9 && p[2] == "exon" {
            let id = p[8]
                .split("transcript_id \"")
                .nth(1)
                .unwrap()
                .split('"')
                .next()
                .unwrap();
            m.entry(id.to_string())
                .or_default()
                .push((p[3].parse::<u32>().unwrap() - 1, p[4].parse().unwrap()));
        }
    }
    m.values_mut().for_each(|v| v.sort_unstable());
    m
}

fn assert_send_sync<T: Send + Sync>() {}

#[test]
fn map_toy_transcripts_to_the_genome() {
    assert_send_sync::<SplicedMapper>();
    let truth = annotated_exons();
    let txs = read_transcripts(&toy("transcripts.fa")).unwrap();
    let plain = GenomeIndex::build_from_fasta(&toy("genome.fa"), &GenomeIndexOptions::default()).unwrap();
    assert_eq!(plain.n_sequences(), 1);
    assert_eq!(plain.seq_name(0), "toy");
    assert_eq!(plain.total_len(), plain.seq_len(0) as u64);
    let mut annotated = plain.clone();
    // The clone shares the index: an annotation goes into an index nobody else holds.
    assert!(annotated.load_annotation(&toy("annotation.gtf")).is_err());
    drop(annotated);
    let mut annotated =
        GenomeIndex::build_from_fasta(&toy("genome.fa"), &GenomeIndexOptions::default()).unwrap();
    let sum = annotated.load_annotation(&toy("annotation.gtf")).unwrap();
    assert_eq!((sum.format, sum.transcripts), ("gtf", txs.len()));

    for (known, index) in [(false, plain), (true, annotated)] {
        let mapper = SplicedMapper::new(index, &SpliceOptions::preset(Preset::Ont));
        for (name, _, seq) in &txs {
            let exons = &truth[name];
            for rev in [false, true] {
                let read = if rev { revcomp(seq) } else { seq.clone() };
                let r = mapper.map(&read);
                assert_eq!(r.len as usize, read.len());
                let a = &r.alignments[0];
                assert!(a.primary && a.reverse == rev, "{name} rev {rev}");
                // An exact read of an annotated transcript: its exons, base for base, when
                // the annotation is given. Without it the toy genome leaves a junction free
                // to slide: its introns are random sequence, with a GT or an AG only by
                // chance, so the nearest motif a few bases away wins.
                let blocks: Vec<(u32, u32)> = a.blocks().map(|b| (b.target_start, b.target_end)).collect();
                assert_eq!(blocks.len(), exons.len(), "{name} rev {rev}");
                if known {
                    assert_eq!(&blocks, exons, "{name} rev {rev}");
                }
                for (b, e) in blocks.iter().zip(exons) {
                    assert!(
                        b.0.abs_diff(e.0) <= 8 && b.1.abs_diff(e.1) <= 8,
                        "{name} rev {rev}: {b:?} {e:?}"
                    );
                }
                assert_eq!(
                    (a.target_start, a.target_end),
                    (exons[0].0, exons[exons.len() - 1].1)
                );
                assert_eq!((a.query_start, a.query_end), (0, r.len));
                assert_eq!(a.transcript_strand, TranscriptStrand::Forward);
                assert_eq!(a.introns().count(), exons.len() - 1);
                assert!(a.spliced());
                // One M per exon and one N per intron.
                let cigar = a.cigar(r.len);
                if known {
                    assert_eq!(cigar.len(), 2 * exons.len() - 1);
                }
                assert!(matches!(cigar[1], CigarOp::Intron(n) if n == blocks[1].0 - blocks[0].1));
                let mut paf = Vec::new();
                output::paf_lines(&mut paf, name, &r, mapper.index());
                let paf = String::from_utf8(paf).unwrap();
                assert!(
                    paf.starts_with(&format!("{name}\t{}\t0\t{}\t", r.len, r.len)),
                    "{paf}"
                );
                assert!(paf.contains("\ttoy\t") && paf.contains("\tts:A:+"), "{paf}");
            }
        }
    }
}

/// The thresholds that are settings: their names and defaults, and one whose effect the toy
/// genome shows.
#[test]
fn tuning_settings_have_their_defaults_and_take_effect() {
    let d = SpliceOptions::default();
    assert_eq!(
        (
            d.noncanonical_cost,
            d.gc_ag_cost,
            d.at_ac_cost,
            d.splice_flank_cost
        ),
        (26, 11, 14, 5)
    );
    assert_eq!((d.novel_site_cost, d.novel_site_cost_noisy), (5, 20));
    assert_eq!(d.known_site_flank_cost, 5);
    assert_eq!(
        (d.sure_intron, d.short_introns, d.max_chains),
        (60, ShortIntrons::Auto, None)
    );
    assert_eq!((d.repeat_seed_cap, d.chance_anchors, d.few_anchors), (256, 4, 8));
    // every setting has its own name in the serialized form, and reads back
    let mut j = serde_json::to_value(&d).unwrap();
    j["short_introns"] = "never".into();
    j["max_chains"] = 20.into();
    let o: SpliceOptions = serde_json::from_value(j).unwrap();
    assert_eq!((o.short_introns, o.max_chains), (ShortIntrons::Never, Some(20)));

    // The toy genome's introns are random sequence, with a GT or an AG only by chance. With
    // the default costs and no annotation, a junction of an exact read slides to the nearest
    // usual site; with every site free, each read gives its transcript's exons exactly.
    let txs = read_transcripts(&toy("transcripts.fa")).unwrap();
    let truth = annotated_exons();
    let build = || GenomeIndex::build_from_fasta(&toy("genome.fa"), &GenomeIndexOptions::default()).unwrap();
    let free = SpliceOptions::builder()
        .noncanonical_cost(0)
        .gc_ag_cost(0)
        .at_ac_cost(0)
        .splice_flank_cost(0)
        .build();
    let exact = |opts: &SpliceOptions| {
        let mapper = SplicedMapper::new(build(), opts);
        txs.iter()
            .filter(|(name, _, seq)| {
                let r = mapper.map(seq);
                let blocks: Vec<(u32, u32)> = r.alignments[0]
                    .blocks()
                    .map(|b| (b.target_start, b.target_end))
                    .collect();
                blocks == truth[name]
            })
            .count()
    };
    let (by_default, with_free_sites) = (exact(&d), exact(&free));
    assert!(with_free_sites > by_default, "{with_free_sites} {by_default}");
}

#[test]
fn direct_rna_reads_map_in_sense_only_and_base_level_alignments_are_exact() {
    let txs = read_transcripts(&toy("transcripts.fa")).unwrap();
    let mut index = GenomeIndex::build_from_fasta(&toy("genome.fa"), &GenomeIndexOptions::default()).unwrap();
    index.load_annotation(&toy("annotation.gtf")).unwrap();
    let mut opts = SpliceOptions::preset(Preset::Drna);
    assert!(opts.sense_reads);
    opts.base_level = BaseLevel::Affine;
    opts.max_hits = 3;
    let mapper = SplicedMapper::new(index, &opts);
    let (name, _, seq) = &txs[0];
    let r = mapper.map(seq);
    let a = &r.alignments[0];
    assert_eq!(a.edits, Some(0), "{name}");
    assert!(
        a.cigar(r.len)
            .iter()
            .all(|op| matches!(op, CigarOp::Match(_) | CigarOp::Intron(_)))
    );
    let (mut sam, mut bam, mut z) = (Vec::new(), Vec::new(), Vec::new());
    output::sam_header(&mut sam, mapper.index(), "test");
    let qual = vec![b'I'; seq.len()];
    output::sam_records(&mut sam, name, seq, Some(&qual), &r, mapper.index());
    output::sam_unmapped(&mut sam, "lost", b"ACGT", Some(b"!!II"));
    let sam = String::from_utf8(sam).unwrap();
    assert!(
        sam.contains("@SQ\tSN:toy\tLN:18090") && sam.contains("\tCL:test\n"),
        "{sam}"
    );
    assert!(sam.contains("\tNM:i:0") && sam.contains("\tXS:A:+"), "{sam}");
    assert!(
        sam.contains(&format!("\t{}\tAS:i:", "I".repeat(seq.len()))),
        "qualities"
    );
    assert!(
        sam.ends_with("lost\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\t!!II\n"),
        "{sam}"
    );
    output::bam_header(&mut bam, mapper.index(), "test");
    output::bam_records(&mut bam, name, seq, Some(&qual), &r, mapper.index());
    output::bam_unmapped(&mut bam, "lost", b"ACGT", None);
    output::bgzf(&bam, 1, &mut z);
    assert_eq!(&z[..4], &[0x1f, 0x8b, 8, 4]);
    // A sense read that maps as its reverse complement is of a reverse-strand transcript:
    // the antisense copy of this read is never placed on the forward-strand transcript.
    let r = mapper.map(&revcomp(seq));
    assert!(
        r.alignments
            .iter()
            .all(|a| a.reverse && a.transcript_strand != TranscriptStrand::Forward),
        "{:?}",
        r.alignments
    );
}

#[test]
fn index_files_say_what_they_are() {
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("genome-api");
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("toy.sfg");
    let (index, bytes, manifest) = GenomeIndex::build_to_file(
        &toy("genome.fa"),
        &GenomeIndexOptions::default(),
        &path,
        vec!["test".into()],
    )
    .unwrap();
    assert!(bytes > 0);
    assert_eq!(manifest.kind, "spearfish-genome-index");
    assert_eq!((manifest.sequences, manifest.bases), (1, 18090));
    assert_eq!(spearfish::index_kind(&path).unwrap(), IndexKind::Genome);
    let opened = GenomeIndex::open(&path).unwrap();
    assert_eq!(opened.manifest().unwrap(), manifest);
    assert_eq!(opened.id(), manifest.index_id);
    assert_eq!(index.n_sequences(), opened.n_sequences());
    assert!(dir.join("toy.sfg.json").exists());
    // Each kind of index refuses the other's file, and says what the file is.
    let e = spearfish::Index::open(&path).err().unwrap().to_string();
    assert!(e.contains("is a genome index"), "{e}");
    let tx = dir.join("toy.sfi");
    spearfish::Index::build_to_file(
        read_transcripts(&toy("transcripts.fa")).unwrap(),
        &Default::default(),
        &tx,
    )
    .unwrap();
    assert_eq!(spearfish::index_kind(&tx).unwrap(), IndexKind::Transcriptome);
    let e = GenomeIndex::open(&tx).err().unwrap().to_string();
    assert!(e.contains("is a transcriptome index"), "{e}");
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn annotation_from_models_and_bad_annotations() {
    let mut index = GenomeIndex::build_from_fasta(&toy("genome.fa"), &GenomeIndexOptions::default()).unwrap();
    let models: Vec<TranscriptModel> = annotated_exons()
        .into_values()
        .map(|exons| TranscriptModel {
            seq: 0,
            reverse: false,
            exons,
        })
        .collect();
    let n = models.len();
    let sum = index.set_annotation(models).unwrap().clone();
    assert_eq!(sum.transcripts, n);
    assert_eq!(index.annotation().unwrap().introns, 11);
    // A model off the end of the sequence is an error, not a silent skip.
    let off = TranscriptModel {
        seq: 0,
        reverse: false,
        exons: vec![(18_000, 19_000)],
    };
    assert!(index.set_annotation([off]).is_err());
    // An annotation of another assembly (no sequence name in common) is an error that names
    // both.
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("genome-ann");
    std::fs::create_dir_all(&dir).unwrap();
    let gtf = dir.join("other.gtf");
    std::fs::write(&gtf, "chr1\tx\texon\t10\t50\t.\t+\t.\ttranscript_id \"t1\";\n").unwrap();
    let e = index.load_annotation(&gtf).err().unwrap().to_string();
    assert!(e.contains("chr1") && e.contains("toy"), "{e}");
    std::fs::remove_dir_all(&dir).unwrap();
}

/// Random bases from a fixed seed.
fn random_bases(n: usize, seed: u64) -> Vec<u8> {
    let mut s = seed;
    (0..n)
        .map(|_| {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            b"ACGT"[(s >> 33) as usize & 3]
        })
        .collect()
}

/// Reference span and read length a CIGAR covers.
fn cigar_spans(cigar: &[CigarOp]) -> (u32, u32) {
    cigar.iter().fold((0, 0), |(t, q), op| match *op {
        CigarOp::Match(n) => (t + n, q + n),
        CigarOp::Insertion(n) | CigarOp::SoftClip(n) => (t, q + n),
        CigarOp::Deletion(n) | CigarOp::Intron(n) => (t + n, q),
    })
}

#[test]
fn alignments_stay_on_their_sequence() {
    // Sequences lie end to end in the index. A read made of the end of one sequence and the
    // start of the next must not align across the join: what belongs to the other sequence
    // is clipped, in every output and at either end of a sequence.
    let seqs = [
        ("s0", random_bases(5000, 1)),
        ("s1", random_bases(4000, 2)),
        ("s2", random_bases(5000, 3)),
    ];
    let mut fasta = String::new();
    for (name, s) in &seqs {
        fasta += &format!(">{name}\n{}\n", std::str::from_utf8(s).unwrap());
    }
    let index = GenomeIndex::build_from_reader(fasta.as_bytes(), &GenomeIndexOptions::default()).unwrap();
    let cat = |a: &[u8], b: &[u8]| [a, b].concat();
    let (s0, s1, s2) = (&seqs[0].1, &seqs[1].1, &seqs[2].1);
    // (read, sequence, start, end and clipped bases before and after of the expected primary;
    // where a junction is placed, a few bases either side can go to either exon)
    let reads: Vec<(&str, Vec<u8>, [u32; 5])> = vec![
        // past the end of s0 into s1
        ("end", cat(&s0[3500..], &s1[..200]), [0, 3500, 5000, 0, 200]),
        // mostly the start of s1, with the end of s0 before it
        ("start", cat(&s0[4800..], &s1[..1500]), [1, 0, 1500, 200, 0]),
        // the end of s1 and, after a stretch as long as an intron, the start of s2
        (
            "apart",
            cat(&s1[2000..3000], &s2[1000..1700]),
            [1, 2000, 3000, 0, 700],
        ),
    ];
    for base_level in [BaseLevel::Blocks, BaseLevel::Edits, BaseLevel::Affine] {
        let mut opts = SpliceOptions::preset(Preset::Ont);
        opts.base_level = base_level;
        opts.max_hits = 3;
        let mapper = SplicedMapper::new(index.clone(), &opts);
        for (name, seq, [rid, ts, te, clip_l, clip_r]) in &reads {
            for rev in [false, true] {
                let what = format!("{name} rev {rev} {base_level:?}");
                let read = if rev { revcomp(seq) } else { seq.clone() };
                let r = mapper.map(&read);
                assert!(!r.alignments.is_empty(), "{what}");
                for a in &r.alignments {
                    let len = mapper.index().seq_len(a.seq);
                    assert!(
                        a.target_start < a.target_end && a.target_end <= len,
                        "{what}: {a:?}"
                    );
                    assert!(a.blocks().all(|b| b.target_end <= len), "{what}: {a:?}");
                    let (t, q) = cigar_spans(&a.cigar(r.len));
                    assert_eq!((t, q), (a.target_end - a.target_start, r.len), "{what}: {a:?}");
                }
                let a = &r.alignments[0];
                let slack = if *name == "apart" { 10 } else { 0 };
                assert_eq!((a.seq, a.target_start, a.reverse), (*rid, *ts, rev), "{what}");
                assert!(
                    a.target_end <= *te && a.target_end + slack >= *te,
                    "{what}: {a:?}"
                );
                // the clipped bases, on the read as sequenced
                let (l, rr) = if rev {
                    (*clip_r, *clip_l)
                } else {
                    (*clip_l, *clip_r)
                };
                let (cl, cr) = (a.query_start, r.len - a.query_end);
                assert!(
                    cl >= l && cl <= l + slack && cr >= rr && cr <= rr + slack,
                    "{what}: {a:?}"
                );
                // PAF: target end within the target length
                let mut paf = Vec::new();
                output::paf_lines(&mut paf, name, &r, mapper.index());
                for line in String::from_utf8(paf).unwrap().lines() {
                    let f: Vec<u32> = line
                        .split('\t')
                        .skip(6)
                        .take(3)
                        .map(|x| x.parse().unwrap())
                        .collect();
                    assert!(f[1] < f[2] && f[2] <= f[0], "{what}: {line}");
                }
                // SAM: the position and CIGAR stay within the sequence's length
                let mut sam = Vec::new();
                output::sam_records(&mut sam, name, &read, None, &r, mapper.index());
                for line in String::from_utf8(sam).unwrap().lines() {
                    let f: Vec<&str> = line.split('\t').collect();
                    let rid = seqs.iter().position(|s| s.0 == f[2]).unwrap();
                    let pos: u32 = f[3].parse().unwrap();
                    let (mut span, mut n) = (0u32, 0u32);
                    for c in f[5].bytes() {
                        match c {
                            b'0'..=b'9' => n = 10 * n + (c - b'0') as u32,
                            _ => {
                                if matches!(c, b'M' | b'D' | b'N' | b'=' | b'X') {
                                    span += n;
                                }
                                n = 0;
                            }
                        }
                    }
                    assert!(pos - 1 + span <= seqs[rid].1.len() as u32, "{what}: {line}");
                }
            }
        }
    }
}
