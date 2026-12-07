"""Tests for the spearfish Python bindings, on the toy transcriptome in fixtures/toy."""

import gzip
import os
import subprocess
import threading
from pathlib import Path

import numpy as np
import pytest

import spearfish

TOY = Path(__file__).resolve().parents[3] / "fixtures" / "toy" / "transcripts.fa"
COMP = str.maketrans("ACGT", "TGCA")


def revcomp(s):
    return s.translate(COMP)[::-1]


def read_fasta(path):
    recs, name, seq = [], None, []
    for line in open(path):
        line = line.rstrip()
        if line.startswith(">"):
            if name is not None:
                recs.append((name, "".join(seq)))
            name, seq = line[1:], []
        else:
            seq.append(line)
    recs.append((name, "".join(seq)))
    return recs


@pytest.fixture(scope="module")
def records():
    return read_fasta(TOY)


@pytest.fixture(scope="module")
def index():
    return spearfish.Index.build(TOY, threads=2)


@pytest.fixture(scope="module")
def mapper(index):
    return spearfish.Mapper(index, "ont", threads=2)


@pytest.fixture(scope="module")
def reads(records):
    """Reads cut from each transcript, forward and reverse complemented, with their origin."""
    out = []
    for i, (_, s) in enumerate(records):
        for start in (0, 150):
            r = s[start:start + 600]
            out.append((f"t{i}_{start}_fw", r, i, False))
            out.append((f"t{i}_{start}_rc", revcomp(r), i, True))
    return out


# ─── Index ──────────────────────────────────────────────────────────────────────────────────


def test_index_metadata(index, records):
    assert index.num_transcripts == len(records) == len(index)
    names = [h.split("|")[0] for h, _ in records]
    assert index.transcript_names() == names
    assert list(index.transcript_lengths()) == [len(s) for _, s in records]
    assert index.transcript_lengths().dtype == np.uint32
    genes = [h.split("|")[1] for h, _ in records]
    assert [index.transcript_gene(i) for i in range(len(records))] == genes
    assert index.num_genes == len(set(genes)) == len(index.gene_names())
    gid = index.transcript_gene_ids()
    assert [index.gene_names()[g] for g in gid] == genes
    assert index.transcript_id(names[2]) == 2
    assert index.transcript_name(1) == names[1]
    assert index.scheme == "lcp:K=3" and index.hpc and index.has_raw_sequence
    assert index.has_gene_groups
    assert index.path is None
    rep = index.build_report
    assert rep["transcripts"] == len(records) and rep["genes"] == index.num_genes
    assert "seconds" in rep
    assert index.manifest["kind"] == "spearfish-index"
    assert "Index(transcripts=6" in repr(index)


def test_index_errors(index, tmp_path):
    with pytest.raises(IndexError):
        index.transcript_name(index.num_transcripts)
    with pytest.raises(KeyError):
        index.transcript_id("nope")
    with pytest.raises(OSError):
        spearfish.Index.load(tmp_path / "missing.sfi")
    with pytest.raises(ValueError):
        spearfish.Index.build(TOY, collapse="nope")
    with pytest.raises(ValueError):
        spearfish.Index.build([])
    with pytest.raises(ValueError):
        spearfish.Index.build(TOY, t2g={"a": "b"}, infer_genes=True)


def test_build_to_file_and_load(index, tmp_path):
    out = tmp_path / "toy.sfi"
    built = spearfish.Index.build(str(TOY), out, threads=1)
    assert out.exists() and (tmp_path / "toy.sfi.json").exists()
    assert built.path == str(out.resolve())
    loaded = spearfish.Index.load(out)
    assert loaded.id == built.id == index.id
    assert loaded.build_report is None
    assert loaded.manifest["input"]["genes_from"] == "fasta"
    assert loaded.manifest["input"]["path"] == str(TOY)


def test_build_from_sequences(index, records):
    # The same transcripts as tuples or a dict build the same index (the id hashes the input).
    assert spearfish.Index.build(records).id == index.id
    assert spearfish.Index.build(dict(records)).id == index.id
    with_genes = [(h.split("|")[0], h.split("|")[1], s) for h, s in records]
    assert spearfish.Index.build(with_genes).id == index.id
    assert spearfish.Index.build([(h, s.encode()) for h, s in records]).id == index.id


def test_genes(records):
    # A table puts every transcript in one gene.
    names = [h.split("|")[0] for h, _ in records]
    one = spearfish.Index.build(TOY, t2g={n: "G" for n in names})
    assert one.num_genes == 1 and one.manifest["input"]["genes_from"] == "t2g"
    assert one.has_gene_groups
    plain = [(n, s) for n, (_, s) in zip(names, records)]
    alone = spearfish.Index.build(plain)
    assert alone.num_genes == len(records)
    assert alone.manifest["input"]["genes_from"] == "none" and not alone.has_gene_groups
    inferred = spearfish.Index.build(plain, infer_genes=True)
    assert inferred.num_genes < len(records) and inferred.has_gene_groups
    assert spearfish.Index.build(plain, infer_genes={"span": 12}).num_genes == inferred.num_genes


def test_t2g_file(tmp_path, records):
    t2g = tmp_path / "t2g.tsv"
    t2g.write_text("".join(f"{h.split('|')[0]}\tG\n" for h, _ in records))
    idx = spearfish.Index.build(TOY, t2g=t2g)
    assert idx.num_genes == 1


# ─── Mapping ────────────────────────────────────────────────────────────────────────────────


def test_map_one(mapper, reads, index):
    for name, seq, tx, rev in reads:
        r = mapper.map(seq, name=name)
        assert r.name == name and r.length == len(seq) and r.is_mapped
        best = r.best
        assert best is r.hits[0] and best.rank == 0
        # The read's own transcript is among the best-scoring hits (isoforms share sequence).
        top = [h.transcript_id for h in r.hits if h.score == best.score]
        assert tx in top, (name, r)
        h = next(h for h in r.hits if h.transcript_id == tx)
        assert h.reverse == rev and h.strand == ("-" if rev else "+")
        assert 0 <= h.query_start < h.query_end <= len(seq)
        assert 0 <= h.target_start < h.target_end <= h.transcript_length
        assert h.transcript == index.transcript_name(tx)
        assert h.gene == index.transcript_gene(tx)
        assert [h.rank for h in r] == list(range(r.num_hits))
        p = r.probabilities()
        assert len(p) == r.num_hits and abs(sum(p) - 1) < 1e-9 and p[0] == max(p)


def test_sequence_types(mapper, reads):
    _, seq, _, _ = reads[0]
    a, b, c = mapper.map(seq), mapper.map(seq.encode()), mapper.map(bytearray(seq.encode()))
    key = lambda r: [(h.transcript_id, h.score, h.query_start, h.target_end) for h in r.hits]
    assert key(a) == key(b) == key(c)
    # Direct RNA spells T as U.
    drna = spearfish.Mapper(mapper.index, "drna")
    assert key(drna.map(seq.replace("T", "U"))) == key(drna.map(seq))
    with pytest.raises(TypeError):
        mapper.map(1234)


def test_unmapped(mapper):
    r = mapper.map("ACGT" * 10)
    assert not r.is_mapped and r.best is None and r.hits == () and r.probabilities() == []
    assert mapper.map("").length == 0


def same(a, b):
    return [(h.transcript_id, h.reverse, h.score, h.query_start, h.query_end, h.target_start,
             h.target_end, h.anchors, h.extended) for h in a.hits] == \
           [(h.transcript_id, h.reverse, h.score, h.query_start, h.query_end, h.target_start,
             h.target_end, h.anchors, h.extended) for h in b.hits]


def test_batch_matches_single(mapper, reads):
    seqs = [s for _, s, _, _ in reads] + ["ACGT" * 10]
    names = [n for n, _, _, _ in reads] + ["junk"]
    batch = mapper.map_batch(seqs, names=names)
    assert len(batch) == len(seqs) and batch.names == names
    assert batch.num_mapped == len(seqs) - 1
    for i, s in enumerate(seqs):
        assert batch[i].name == names[i]
        assert same(batch[i], mapper.map(s))
    assert batch[-1].name == "junk" and not batch[-1].is_mapped
    assert [r.name for r in batch] == names
    with pytest.raises(IndexError):
        batch[len(seqs)]
    with pytest.raises(ValueError):
        mapper.map_batch(seqs, names=names[:-1])
    unnamed = mapper.map_batch(iter(seqs))
    assert unnamed.names is None and unnamed[0].name is None
    assert len(mapper.map_batch([])) == 0


def test_columns(mapper, reads):
    seqs = [s for _, s, _, _ in reads] + ["ACGT" * 10]
    batch = mapper.map_batch(seqs)
    h, r = batch.hit_columns(), batch.read_columns()
    assert len(h["read"]) == batch.num_hits == r["hit_offset"][-1]
    assert list(r["num_hits"]) == [x.num_hits for x in batch]
    assert list(r["length"]) == [len(s) for s in seqs]
    for i, read in enumerate(batch):
        lo, hi = r["hit_offset"][i], r["hit_offset"][i + 1]
        assert (h["read"][lo:hi] == i).all()
        assert list(h["transcript_id"][lo:hi]) == [x.transcript_id for x in read.hits]
        assert list(h["rank"][lo:hi]) == list(range(read.num_hits))
        assert np.allclose(h["score"][lo:hi], [x.score for x in read.hits])
        assert np.allclose(h["quant_score"][lo:hi], [x.quant_score for x in read.hits])
        assert list(h["reverse"][lo:hi]) == [x.reverse for x in read.hits]
    assert h["transcript_id"].dtype == np.uint32 and h["reverse"].dtype == np.bool_


def test_to_pandas(mapper, reads, index):
    pd = pytest.importorskip("pandas")
    seqs = [s for _, s, _, _ in reads] + ["ACGT" * 10]
    names = [n for n, _, _, _ in reads] + ["junk"]
    batch = mapper.map_batch(seqs, names=names)
    df = batch.to_pandas()
    assert len(df) == batch.num_hits and "junk" not in set(df["read"])
    first = df.iloc[0]
    hit = batch[0].best
    assert first["read"] == names[0] and first["transcript"] == hit.transcript
    assert first["strand"] == hit.strand and first["query_end"] == hit.query_end
    assert first["quant_score"] == pytest.approx(hit.quant_score)
    assert isinstance(df["transcript"].dtype, pd.CategoricalDtype)
    full = batch.to_pandas(unmapped=True)
    assert len(full) == len(df) + 1
    junk = full[full["read"] == "junk"]
    assert len(junk) == 1 and not junk["mapped"].iloc[0] and pd.isna(junk["transcript"].iloc[0])
    assert list(full["read"].drop_duplicates()) == names
    unnamed = mapper.map_batch(seqs).to_pandas()
    assert unnamed["read"].iloc[0] == 0


def write_reads(path, reads, fastq):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "wt") as f:
        for name, seq, _, _ in reads:
            if fastq:
                f.write(f"@{name} some description\n{seq}\n+\n{'I' * len(seq)}\n")
            else:
                f.write(f">{name} some description\n{seq}\n")


@pytest.mark.parametrize("fname,fastq", [("r.fq", True), ("r.fa", False), ("r.fq.gz", True)])
def test_map_file(mapper, reads, tmp_path, fname, fastq):
    path = tmp_path / fname
    write_reads(path, reads, fastq)
    batches = list(mapper.map_file(path, chunk_size=3))
    assert [len(b) for b in batches] == [3] * (len(reads) // 3) + ([len(reads) % 3] if len(reads) % 3 else [])
    got = [r for b in batches for r in b]
    assert [r.name for r in got] == [n for n, _, _, _ in reads]
    for r, (_, seq, _, _) in zip(got, reads):
        assert same(r, mapper.map(seq))
    assert sum(len(b) for b in mapper.map_file(str(path))) == len(reads)


def test_map_file_errors(mapper, tmp_path):
    with pytest.raises(OSError):
        mapper.map_file(tmp_path / "missing.fq")
    with pytest.raises(ValueError):
        mapper.map_file(tmp_path / "missing.fq", chunk_size=0)
    bad = tmp_path / "bad.fq"
    bad.write_text("@r1\nACGT\n+\nII\n")
    with pytest.raises(OSError):
        list(mapper.map_file(bad))
    xz = tmp_path / "r.fq.xz"
    xz.write_bytes(b"\xfd7zXZ\x00\x00\x04 not really xz")
    with pytest.raises(OSError, match="xz-compressed input is not supported"):
        mapper.map_file(xz)


def test_map_records(mapper, reads):
    recs = [(n, s, "qual") for n, s, _, _ in reads]
    batches = list(mapper.map_records(iter(recs), chunk_size=5))
    assert sum(len(b) for b in batches) == len(reads)
    assert [r.name for b in batches for r in b] == [n for n, _, _, _ in reads]
    plain = list(mapper.map_records((s for _, s, _, _ in reads), chunk_size=100))
    assert len(plain) == 1 and plain[0].names is None
    for r, (_, s, _, _) in zip(plain[0], reads):
        assert same(r, mapper.map(s))
    with pytest.raises(TypeError):
        list(mapper.map_records([("only-a-name",)]))


def test_threads(index, reads):
    # One mapper, many Python threads: map() releases the GIL and gives the same results.
    m = spearfish.Mapper(index, "ont", threads=1)
    seqs = [s for _, s, _, _ in reads] * 5
    expect = [m.map(s) for s in seqs]
    out = [None] * len(seqs)

    def work(k):
        for i in range(k, len(seqs), 4):
            out[i] = m.map(seqs[i])

    ts = [threading.Thread(target=work, args=(k,)) for k in range(4)]
    for t in ts:
        t.start()
    for t in ts:
        t.join()
    assert all(same(a, b) for a, b in zip(out, expect))
    assert m.threads == 1
    assert spearfish.Mapper(index, threads=3).threads == 3


# ─── Settings ───────────────────────────────────────────────────────────────────────────────


def test_presets_and_settings(index):
    assert spearfish.presets() == ["ont", "drna", "hifi", "ont-fast", "drna-fast", "hifi-fast"]
    assert "extend_ends" in spearfish.SETTINGS and "preset" not in spearfish.SETTINGS
    m = spearfish.Mapper(index, "hifi", extend_ends=True, tie_kappa=5, rescue_window="10,50")
    assert m.preset == "hifi"
    assert m.settings == {"extend_ends": True, "tie_kappa": 5.0,
                          "rescue_window": {"window": {"pad": 10, "div": 50}}}
    o = m.options
    assert o["preset"] == "hifi" and o["params"]["ends"] is not None
    assert o["params"]["tiebreak"]["kappa"] == 5.0
    assert spearfish.resolve_settings("hifi")["params"]["rescue"] is None
    assert spearfish.resolve_settings("ont")["params"]["rescue"] is not None
    assert spearfish.resolve_settings("ont", rescue_window=(5, 20)) == \
        spearfish.resolve_settings("ont", rescue_window="5,20")
    full = spearfish.resolve_settings("ont", rescue_window="full")
    assert full["params"]["rescue"]["window"] is None
    assert spearfish.resolve_settings("ont", chainer="refine")["chainer"] == {"refine": {"beam": None}}
    assert spearfish.resolve_settings("ont", chainer=("refine", 8))["chainer"] == {"refine": {"beam": 8}}
    # None keeps the preset's value.
    assert spearfish.resolve_settings("ont", tie_kappa=None) == spearfish.resolve_settings("ont")
    # Every preset maps the toy reads.
    for p in spearfish.presets():
        assert index.mapper(p).map(index.transcript_name(0)) is not None
    assert index.mapper("drna", tiebreak=False).options["params"]["tiebreak"] is None


def test_setting_errors(index):
    with pytest.raises(TypeError, match="unknown field"):
        spearfish.Mapper(index, "ont", no_such_setting=1)
    with pytest.raises(ValueError):
        spearfish.Mapper(index, "nanopore")
    with pytest.raises(ValueError):
        spearfish.Mapper(index, "ont", tie_kappa="high")
    with pytest.raises(ValueError):
        spearfish.Mapper(index, "ont", pad_div=0)
    with pytest.raises(ValueError):
        spearfish.Mapper(index, "ont", rescue_other_always=True, rescue_other_margin=3.0)
    with pytest.raises(ValueError):
        spearfish.Mapper(index, "ont", strands="sideways")
    assert spearfish.Mapper(index, "ont", strands="fwd").options["params"]["strands"] == "fwd"


def test_end_fit_settings(index, reads):
    for k in ("end_fit", "end_fit_tol", "end_fit_chain"):
        assert k in spearfish.SETTINGS
    tb = lambda p, **kw: spearfish.resolve_settings(p, **kw)["params"]["tiebreak"]
    # The drna preset measures the end fit from the chain, the others align.
    assert tb("drna")["end_fit_chain"] is True
    assert tb("ont")["end_fit_chain"] is False and tb("hifi")["end_fit_chain"] is False
    assert tb("drna")["end_fit"] > 0 and tb("ont-fast")["end_fit"] == 0
    # The alignment instead of the chain, and the other way round.
    assert tb("drna", end_fit_chain=False)["end_fit_chain"] is False
    assert tb("ont", end_fit_chain=True)["end_fit_chain"] is True
    # Span extension measures by alignment unless the chain is asked for.
    assert tb("drna", extend_ends=True)["end_fit_chain"] is False
    assert tb("drna", extend_ends=True, end_fit_chain=True)["end_fit_chain"] is True
    t = tb("ont", end_fit=2.5, end_fit_tol=6)
    assert (t["end_fit"], t["end_fit_tol"]) == (2.5, 6)
    assert tb("drna", end_fit=None) == tb("drna")
    m = spearfish.Mapper(index, "drna", end_fit=3, end_fit_tol=2, end_fit_chain=False)
    assert m.settings == {"end_fit": 3.0, "end_fit_tol": 2, "end_fit_chain": False}
    with pytest.raises(ValueError):
        spearfish.Mapper(index, "ont", end_fit=-1)
    with pytest.raises(ValueError):
        spearfish.Mapper(index, "ont", end_fit_tol=-1)
    # Off, the quantification score is the score.
    assert "orient_quant" in spearfish.SETTINGS
    assert tb("ont")["orient_quant"] is True and tb("ont-fast")["orient_quant"] is False
    off = spearfish.Mapper(index, "ont", end_fit=0, orient_quant=False)
    seqs = [r[1] for r in reads]
    for r in off.map_batch(seqs):
        assert all(h.quant_score == h.score for h in r.hits)
    cols = spearfish.Mapper(index, "drna", end_fit_chain=False).map_batch(seqs).hit_columns()
    assert len(cols["quant_score"]) == len(cols["score"])
    assert (cols["quant_score"] >= cols["score"]).all()


def test_settings_change_results(index, reads):
    _, seq, tx, _ = reads[1]  # a reverse-complemented read
    assert all(not h.reverse for h in spearfish.Mapper(index, "ont", strands="fwd").map(seq).hits)
    assert any(h.reverse for h in spearfish.Mapper(index, "ont").map(seq).hits)
    ext = spearfish.Mapper(index, "hifi", extend_ends=True).map(seq)
    assert ext.best.extended


# ─── Pipelines (map_file / map_records map one chunk ahead) ────────────────────────────────


def test_records_read_ahead_is_bounded(mapper, reads):
    pulled = []

    def gen():
        for r in reads * 4:
            pulled.append(r)
            yield r[0], r[1]

    it = mapper.map_records(gen(), chunk_size=4)
    first = next(it)
    assert len(first) == 4
    # The returned chunk and the one mapping behind it, no more.
    assert len(pulled) == 8
    rest = list(it)
    assert sum(len(b) for b in rest) + 4 == len(reads) * 4 == len(pulled)
    names = [r.name for b in [first, *rest] for r in b]
    assert names == [r[0] for r in reads * 4]


def test_records_input_error(mapper, reads):
    def gen():
        for i, r in enumerate(reads):
            if i == 5:
                raise RuntimeError("bad input")
            yield r[0], r[1]

    it = mapper.map_records(gen(), chunk_size=2)
    with pytest.raises(RuntimeError, match="bad input"):
        list(it)
    assert list(it) == []


def test_pipelines_can_be_abandoned(mapper, reads, tmp_path):
    path = tmp_path / "r.fq"
    write_reads(path, reads * 20, True)
    for _ in range(5):
        it = mapper.map_file(path, chunk_size=2)
        next(it)
        del it
        it = mapper.map_records(((n, s) for n, s, _, _ in reads * 20), chunk_size=2)
        next(it)
        del it
    # The mapper still works, and full runs still see every read, in order.
    got = [r.name for b in mapper.map_file(path, chunk_size=1) for r in b]
    assert got == [n for n, _, _, _ in reads * 20]


# ─── Output (spearfish map's formats) ──────────────────────────────────────────────────────


def test_tsv_and_paf(mapper, reads, index, tmp_path):
    seqs = [s for _, s, _, _ in reads] + ["ACGT" * 10]
    names = [n for n, _, _, _ in reads] + ["junk"]
    batch = mapper.map_batch(seqs, names=names)
    tsv = batch.to_tsv().decode()
    lines = tsv.splitlines()
    assert len(lines) == batch.num_hits + 1  # the unmapped read's `*` line
    # The end fit is on in the default preset: a 15th column, `qscore` (0 when unmapped).
    assert lines[-1] == "junk\t40\t*\t0\t*\t0\t0\t0\t0\t0\t0\t0\t0\tunmapped\t0"
    best = batch[0].best
    f = lines[0].split("\t")
    assert f[:5] == [names[0], str(len(seqs[0])), best.strand, "0", best.transcript]
    assert f[5] == f"{best.score:.2f}"
    assert [int(x) for x in f[6:10]] == [best.query_start, best.query_end, best.target_start,
                                         best.target_end]
    assert f[14] == f"{best.quant_score:.2f}"
    assert batch.to_tsv(header=True).decode() == mapper.tsv_header + tsv
    assert mapper.tsv_header == spearfish.TSV_HEADER.replace("\n", "\tqscore\n")
    assert spearfish.TSV_HEADER.startswith("read\tread_len\t") and spearfish.TSV_HEADER.endswith("\n")
    # With quantification scores off (the end fit and the orientation evidence) the TSV is as
    # before.
    off = spearfish.Mapper(index, mapper.preset, end_fit=0, orient_quant=False)
    assert off.tsv_header == spearfish.TSV_HEADER
    ob = off.map_batch(seqs, names=names)
    assert ob.to_tsv(header=True).decode().startswith(spearfish.TSV_HEADER)
    assert ob.to_tsv().decode().splitlines()[-1].endswith("\tunmapped")
    paf = batch.to_paf().decode().splitlines()
    assert len(paf) == batch.num_hits and not any(l.startswith("junk\t") for l in paf)
    p = paf[0].split("\t")
    assert p[0] == names[0] and p[5] == best.transcript and "tp:A:P" in p
    # Files: binary and text, as written by to_tsv / to_paf.
    with open(tmp_path / "o.tsv", "wb") as fb:
        batch.write_tsv(fb, header=True)
    with open(tmp_path / "o.paf", "w") as ft:
        batch.write_paf(ft)
    assert (tmp_path / "o.tsv").read_text() == mapper.tsv_header + tsv
    assert (tmp_path / "o.paf").read_bytes() == batch.to_paf()
    # Unnamed reads are named by their position in the batch.
    assert mapper.map_batch(seqs[:2]).to_tsv().decode().startswith("0\t")


@pytest.mark.skipif(not os.environ.get("SPEARFISH_BIN"), reason="SPEARFISH_BIN not set")
def test_output_matches_cli(mapper, reads, tmp_path):
    """Byte for byte what `spearfish map` writes (one thread, so reads stay in input order)."""
    fq = tmp_path / "r.fq"
    write_reads(fq, reads, True)
    idx = tmp_path / "toy.sfi"
    spearfish.Index.build(TOY, idx)
    cli_tsv, cli_paf = tmp_path / "cli.tsv", tmp_path / "cli.paf"
    # The end-fit settings as keyword arguments and as flags.
    cases = [
        ("ont", {}, []),
        ("drna", {"end_fit_chain": False}, ["--no-end-fit-chain"]),
        ("ont", {"end_fit": 3, "end_fit_tol": 2, "end_fit_chain": True},
         ["--end-fit=3", "--end-fit-tol=2", "--end-fit-chain"]),
        ("ont", {"end_fit": 0}, ["--end-fit=0"]),
    ]
    for preset, kw, flags in cases:
        subprocess.run([os.environ["SPEARFISH_BIN"], "map", str(idx), str(fq), "-t", "1", "-q",
                        "--preset", preset, *flags, "-o", str(cli_tsv), "--paf", str(cli_paf)],
                       check=True)
        m = spearfish.Mapper(spearfish.Index.load(idx), preset, **kw)
        batches = list(m.map_file(fq, chunk_size=7))
        tsv = m.tsv_header.encode() + b"".join(b.to_tsv() for b in batches)
        assert tsv == cli_tsv.read_bytes(), (preset, kw)
        assert b"".join(b.to_paf() for b in batches) == cli_paf.read_bytes(), (preset, kw)


def test_rad_writer(mapper, reads, tmp_path, index):
    seqs = [s for _, s, _, _ in reads] + ["ACGT" * 10]
    path = tmp_path / "r.rad"
    with spearfish.RadWriter(path, mapper) as rad:
        for b in mapper.map_records(seqs, chunk_size=5):
            rad.write(b)
        assert rad.num_reads == len(seqs) and rad.num_mapped == len(seqs) - 1
        assert not path.exists()  # written under a temporary name until closed
    assert rad.closed and path.exists() and path.read_bytes()[:8] == b"RAD_FILE"
    assert (rad.num_reads, rad.num_mapped) == (len(seqs), len(seqs) - 1)
    with pytest.raises(ValueError, match="closed"):
        rad.write(mapper.map_batch(seqs[:1]))
    rad.close()  # closing twice does nothing
    # An exception inside the block leaves no file.
    bad = tmp_path / "bad.rad"
    with pytest.raises(RuntimeError):
        with spearfish.RadWriter(bad, mapper, codec="zstd") as rad:
            rad.write(mapper.map_batch(seqs))
            raise RuntimeError("stop")
    assert not bad.exists() and not list(tmp_path.glob("bad.rad*"))
    # A batch from another index can't go into this file.
    other = spearfish.Mapper(spearfish.Index.build(TOY), "ont")
    with spearfish.RadWriter(tmp_path / "x.rad", mapper) as rad:
        with pytest.raises(ValueError, match="another index"):
            rad.write(other.map_batch(seqs[:2]))
    with pytest.raises(ValueError, match="codec"):
        spearfish.RadWriter(tmp_path / "y.rad", mapper, codec="gzip")


# ─── Spliced mapping to a genome ────────────────────────────────────────────────────────────

TOY_GENOME = TOY.parent / "genome.fa"
TOY_GTF = TOY.parent / "annotation.gtf"


def annotated_exons():
    exons = {}
    for line in open(TOY_GTF):
        p = line.rstrip("\n").split("\t")
        if len(p) == 9 and p[2] == "exon":
            tid = p[8].split('transcript_id "')[1].split('"')[0]
            exons.setdefault(tid, []).append((int(p[3]) - 1, int(p[4])))
    return {t: sorted(e) for t, e in exons.items()}


@pytest.fixture(scope="module")
def genome():
    return spearfish.GenomeIndex.build(TOY_GENOME, annotation=TOY_GTF)


def test_genome_index(genome, tmp_path):
    assert genome.num_sequences == len(genome) == 1
    assert genome.sequence_names == ["toy"]
    assert genome.sequence_lengths == [18090] and genome.total_length == 18090
    assert genome.annotation["format"] == "gtf" and genome.annotation["transcripts"] == 6
    assert "GenomeIndex(sequences=1" in repr(genome)
    path = tmp_path / "toy.sfg"
    built = spearfish.GenomeIndex.build(TOY_GENOME, output=path)
    assert built.annotation is None and built.path == str(path)
    loaded = spearfish.GenomeIndex.load(path)
    assert loaded.manifest["kind"] == "spearfish-genome-index"
    assert loaded.id == loaded.manifest["index_id"] != "unknown"
    assert loaded.sequence_names == ["toy"]
    # A transcriptome index is not a genome index, and the other way round.
    tx = tmp_path / "toy.sfi"
    spearfish.Index.build(TOY, output=tx)
    with pytest.raises(OSError, match="transcriptome index"):
        spearfish.GenomeIndex.load(tx)
    with pytest.raises(OSError, match="genome index"):
        spearfish.Index.load(path)
    other = tmp_path / "other.gtf"
    other.write_text('chr1\tx\texon\t10\t50\t.\t+\t.\ttranscript_id "t1";\n')
    with pytest.raises(ValueError, match="no transcript or intron is on a sequence"):
        spearfish.GenomeIndex.load(path, annotation=other)


def test_spliced_mapping(genome, records):
    truth = annotated_exons()
    mapper = spearfish.SplicedMapper(genome, "ont", threads=2)
    assert mapper.preset == "ont-cdna" and mapper.threads == 2 and mapper.index is genome
    assert mapper.options["max_hits"] == 1 and mapper.options["sense_reads"] is False
    for header, seq in records:
        tid = header.split("|")[0]
        for strand, s in (("+", seq), ("-", revcomp(seq))):
            read = mapper.map(s, name=tid)
            assert read.is_mapped and read.name == tid and read.length == len(seq) and len(read) == 1
            a = read.best
            assert (a.sequence, a.sequence_id, a.strand) == ("toy", 0, strand)
            assert a.exons == truth[tid] and a.is_primary and a.is_spliced
            assert (a.start, a.end) == (truth[tid][0][0], truth[tid][-1][1])
            assert (a.query_start, a.query_end) == (0, len(seq))
            assert a.transcript_strand == "+" and a.mapq >= 50 and a.edits is None
            assert len(a.introns) == len(a.exons) - 1 == a.cigar.count("N")
            assert [b[2:] for b in a.blocks] == a.exons
            assert read.to_paf().decode().startswith(f"{tid}\t{len(seq)}\t0\t{len(seq)}\t{strand}\ttoy\t")
    names = [h.split("|")[0] for h, _ in records]
    batch = mapper.map_batch([s for _, s in records], names)
    assert [r.name for r in batch] == names
    assert [r.best.exons for r in batch] == [truth[n] for n in names]
    with pytest.raises(ValueError, match="names"):
        mapper.map_batch(["ACGT"], ["a", "b"])
    assert not mapper.map("ACGT" * 100).is_mapped and mapper.map("ACGT" * 100).best is None
    affine = spearfish.SplicedMapper(genome, "ont-drna", base_level="affine", secondary=2)
    a = affine.map(records[0][1]).best
    assert a.edits == 0 and affine.options["sense_reads"] is True and affine.options["max_hits"] == 3
    with pytest.raises(ValueError):
        spearfish.SplicedMapper(genome, "clr")
    with pytest.raises(ValueError, match="invalid setting"):
        spearfish.SplicedMapper(genome, base_level="full")
    # Every option is a setting under its own name; an unknown one is a TypeError.
    assert {"secondary", "max_intron", "seed_cap", "pair_seeds"} <= set(spearfish.SPLICE_SETTINGS)
    assert set(affine.options) == set(spearfish.SPLICE_SETTINGS) - {"secondary"}
    tuned = spearfish.SplicedMapper(genome, seed_cap=32, pair_seeds=False, max_loci=3, max_hits=2, min_score=None)
    o = tuned.options
    assert (o["seed_cap"], o["pair_seeds"], o["max_loci"], o["max_hits"], o["min_score"]) == (32, False, 3, 2, 100)
    assert tuned.map(records[0][1]).best.exons == truth[records[0][0].split("|")[0]]
    # The thresholds of the method are settings too, under the names of the command's options.
    costs = spearfish.SplicedMapper(genome, noncanonical_cost=15, short_introns="never", max_chains=20)
    o = costs.options
    assert (o["noncanonical_cost"], o["short_introns"], o["max_chains"]) == (15, "never", 20)
    assert (tuned.options["noncanonical_cost"], tuned.options["short_introns"]) == (26, "auto")
    assert tuned.options["max_chains"] is None
    with pytest.raises(ValueError, match="invalid setting"):
        spearfish.SplicedMapper(genome, short_introns="sometimes")
    # The wider search is a setting like the others, per mapper.
    wide = spearfish.SplicedMapper(genome, sensitive=True)
    assert wide.options["sensitive"] is True and tuned.options["sensitive"] is False
    b = wide.map(records[0][1]).best
    assert b.exons == truth[records[0][0].split("|")[0]] and 0 <= b.mapq <= b.calibrated <= 60
    with pytest.raises(TypeError, match='unknown setting "seed_kap"'):
        spearfish.SplicedMapper(genome, seed_kap=3)
    with pytest.raises(ValueError):
        spearfish.SplicedMapper(genome, max_intron="long")


def test_spliced_map_file(genome, records, tmp_path):
    fq = tmp_path / "reads.fq"
    with open(fq, "w") as f:
        for header, seq in records:
            f.write(f"@{header.split('|')[0]}\n{seq}\n+\n{'I' * len(seq)}\n")
        f.write(f"@junk\n{'ACGT' * 100}\n+\n{'#' * 400}\n")
    mapper = spearfish.SplicedMapper(genome, threads=2)
    paf, sam, bam = tmp_path / "o.paf", tmp_path / "o.sam", tmp_path / "o.bam"
    counts = mapper.map_file(fq, paf=paf, sam=sam, bam=bam)
    assert (counts["reads"], counts["mapped"], counts["unmapped"], counts["spliced"]) == (7, 6, 1, 6)
    assert len(paf.read_text().splitlines()) == 6
    lines = [l.split("\t") for l in sam.read_text().splitlines() if not l.startswith("@")]
    assert len(lines) == 7
    junk = next(l for l in lines if l[0] == "junk")
    assert junk[1] == "4" and junk[9] == "ACGT" * 100 and junk[10] == "#" * 400
    hit = next(l for l in lines if l[0] == "TOYT0000001")
    assert hit[5] == "400M1176N250M1114N120M1321N500M" and hit[10] == "I" * 1270
    data = bam.read_bytes()
    assert data[:4] == b"\x1f\x8b\x08\x04" and gzip.decompress(data)[:4] == b"BAM\x01"
    counts = mapper.map_file(fq, sam=sam, unmapped=False, qualities=False)
    lines = [l.split("\t") for l in sam.read_text().splitlines() if not l.startswith("@")]
    assert len(lines) == 6 and all(l[10] == "*" for l in lines) and counts["reads"] == 7
    with pytest.raises(ValueError, match="at least one"):
        mapper.map_file(fq)


# ─── Genomic DNA reads ──────────────────────────────────────────────────────────────────────


def toy_genome_seq():
    return "".join(l.strip().upper() for l in open(TOY_GENOME) if not l.startswith(">"))


def test_dna_mapping(genome):
    g = toy_genome_seq()
    mapper = spearfish.DnaMapper(genome, "ont", threads=2)
    assert mapper.preset == "ont" and mapper.threads == 2 and mapper.index is genome
    assert set(mapper.options) == set(spearfish.DNA_SETTINGS) and "max_gap" in spearfish.DNA_SETTINGS
    assert "DnaMapper(preset='ont'" in repr(mapper)
    # A read with a mismatch, an insertion and a deletion, on either strand (placed where
    # neither gap can shift).
    ins = next(b for b in "ACGT" if b not in (g[2999], g[3000]))
    d = next(i for i in range(3600, 3700) if g[i - 1] != g[i + 2] and g[i] != g[i + 3])
    sub = "A" if g[2500] != "A" else "C"
    s = g[2000:2500] + sub + g[2501:3000] + ins + g[3000:d] + g[d + 3 : 5000]
    for strand, seq in (("+", s), ("-", revcomp(s))):
        read = mapper.map(seq, name="r", qualities="I" * len(seq))
        assert read.is_mapped and len(read) == 1 and read.name == "r" and read.length == len(seq)
        a = read.best
        assert (a.sequence, a.sequence_id, a.strand, a.start, a.end) == ("toy", 0, strand, 2000, 5000)
        assert (a.query_start, a.query_end) == (0, len(seq)) and a.is_primary and not a.is_supplementary
        assert a.edits == 1 + 1 + 3 and a.mapq > 0 and a.score > 0 and a.votes > 0
        assert a.cigar == f"1000M1I{d - 3000}M3D{5000 - d - 3}M"
        assert sum(n for n, op in a.operations if op in "=X") == 2997
        assert [op for _, op in a.operations].count("X") == 1
        assert a.md() == f"500{g[2500]}{499 + d - 3000}^{g[d:d + 3]}{5000 - d - 3}"
        assert a.cs() == f":500*{g[2500].lower()}{sub.lower()}:499+{ins.lower()}:{d - 3000}-{g[d:d + 3].lower()}:{5000 - d - 3}"
        assert a.cs("long").startswith("=" + g[2000:2500] + "*")
        paf = read.to_paf().decode()
        assert paf.startswith(f"r\t{len(seq)}\t0\t{len(seq)}\t{strand}\ttoy\t18090\t2000\t5000\t") and "\tcg:Z:1000M1I" in paf
        sam = read.to_sam(md=True, cs="short").decode().split("\t")
        assert sam[1] == ("0" if strand == "+" else "16") and sam[3] == "2001" and f"MD:Z:{a.md()}" in sam
        assert sam[10] == "I" * len(seq)
        with pytest.raises(ValueError):
            a.cs("full")
    # Two parts far apart: a primary and a supplementary record.
    chim = g[1000:3000] + revcomp(g[10000:12000])
    read = mapper.map(chim)
    assert len(read) == 2 and read.alignments[1].is_supplementary
    assert sorted((a.query_start, a.query_end) for a in read.alignments) == [(0, 2000), (2000, 4000)]
    soft = read.to_sam().decode().splitlines()
    hard = read.to_sam(hard_clip=True).decode().splitlines()
    assert soft[0] == hard[0] and "2000H" in hard[1] and len(hard[1].split("\t")[9]) == 2000
    assert not mapper.map("ACGT" * 100).is_mapped and mapper.map("ACGT" * 100).best is None
    batch = mapper.map_batch([s, chim], ["a", "b"], ["I" * len(s), "5" * len(chim)])
    assert [r.name for r in batch] == ["a", "b"] and [len(r) for r in batch] == [1, 2]
    assert batch[0].best.cigar == mapper.map(s).best.cigar
    with pytest.raises(ValueError, match="names"):
        mapper.map_batch(["ACGT"], ["a", "b"])
    with pytest.raises(ValueError, match="qualities"):
        mapper.map("ACGT", qualities="II")
    with pytest.raises(ValueError, match="unknown preset"):
        spearfish.DnaMapper(genome, "clr")
    with pytest.raises(TypeError, match='unknown setting "max_gapp"'):
        spearfish.DnaMapper(genome, max_gapp=3)
    with pytest.raises(ValueError, match="invalid setting"):
        spearfish.DnaMapper(genome, max_gap="long")
    assert spearfish.DnaMapper(genome, max_gap=500).options["max_gap"] == 500


def test_dna_map_file(genome, tmp_path):
    g = toy_genome_seq()
    fq = tmp_path / "reads.fq"
    reads = [("a", g[1000:4000]), ("b", revcomp(g[6000:9000])), ("c", g[1000:3000] + revcomp(g[10000:12000]))]
    with open(fq, "w") as f:
        for i, (n, s) in enumerate(reads):
            f.write(f"@{n} zz:i:{i}\tMM:Z:C+m?,0;\tML:B:C,7\n{s}\n+\n{'I' * len(s)}\n")
        f.write(f"@junk zz:i:9\n{'ACGT' * 100}\n+\n{'#' * 400}\n")
    mapper = spearfish.DnaMapper(genome, "hifi", threads=2)
    paf, sam, bam = tmp_path / "o.paf", tmp_path / "o.sam", tmp_path / "o.bam"
    counts = mapper.map_file(fq, paf=paf, sam=sam, bam=bam, md=True, cs="long", read_group="@RG\\tID:g\\tSM:s", copy_tags=True)
    assert (counts["reads"], counts["mapped"], counts["unmapped"], counts["split"], counts["alignments"]) == (4, 3, 1, 1, 4)
    assert counts["noise"]["reads"] == 4
    # Too few reads to measure the sample's divergence: the value in use is 0.
    d = counts["divergence"]
    assert d["value"] == 0 and d["measured"] and d["reads"] == 4
    # A given value is used as it is; the reads' places do not depend on it.
    given = spearfish.DnaMapper(genome, "hifi", threads=2, divergence=0.02)
    assert "divergence" in spearfish.DNA_SETTINGS and abs(given.options["divergence"] - 0.02) < 1e-6
    p2 = tmp_path / "given.paf"
    d = given.map_file(fq, paf=p2)["divergence"]
    assert abs(d["value"] - 0.02) < 1e-6 and not d["measured"]
    cols = lambda path: sorted(l.split("\t")[:9] for l in open(path))
    assert cols(p2) == cols(paf)
    with pytest.raises(ValueError, match="invalid setting"):
        spearfish.DnaMapper(genome, divergence="far")
    # The same lines as the reads mapped one by one (the copied tags and MD, cs after them).
    lines = sorted(paf.read_text().splitlines())
    one = sorted(
        l
        for n, s in reads
        for l in mapper.map(s, name=n, qualities="I" * len(s)).to_paf().decode().splitlines()
    )
    assert [l.split("\tMD:Z:")[0] for l in lines] == one
    assert all("\tcs:Z:=" in l and "\tzz:i:" in l for l in lines)
    text = sam.read_text()
    assert "@RG\tID:g\tSM:s" in text.splitlines()
    recs = [l.split("\t") for l in text.splitlines() if not l.startswith("@")]
    assert len(recs) == 5 and all("RG:Z:g" in r and any(t.startswith("zz:i:") for t in r) for r in recs)
    assert all("MM:Z:C+m?,0;" in r for r in recs if r[0] != "junk")
    data = bam.read_bytes()
    assert data[:4] == b"\x1f\x8b\x08\x04" and gzip.decompress(data)[:4] == b"BAM\x01"
    # The BAM as input: the same records.
    sam2 = tmp_path / "o2.sam"
    mapper.map_file(bam, sam=sam2, md=True, cs="long", read_group="@RG\tID:g\tSM:s", copy_tags=["zz", "MM", "ML"])
    recs2 = [l.split("\t") for l in sam2.read_text().splitlines() if not l.startswith("@")]
    assert sorted(recs2) == sorted(recs)
    with pytest.raises(ValueError, match="at least one"):
        mapper.map_file(fq)
    with pytest.raises(ValueError, match="ID"):
        mapper.map_file(fq, sam=sam, read_group="@RG\tSM:x")
    with pytest.raises(ValueError, match="not a tag name"):
        mapper.map_file(fq, sam=sam, copy_tags=["zzz"])
