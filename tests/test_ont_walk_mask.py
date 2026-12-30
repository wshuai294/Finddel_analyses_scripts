"""The confident-base mask on every sequence the extend stage compares read-against-read (step 3 of
ladder/reports/ont_pool_confidence_plan_2026-12-12.md, section 3 "The walk"): the signals column `clip_conf`, the site's
tails read from signals.tsv, the walk (`res.seed_r`, `res.seed_l`, the bridged allele, the re-entry sequence), the
polish rule, and the ProcessPoolExecutor round trip. No bar reads the mask yet; this step only makes the masks right."""
import array
import os
import random
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
import pysam
import pytest

from finddel import platform
from finddel.confseq import (ConfSeq, conf_clip, decode_unconfident, encode_unconfident, is_masked, mask_of, mask_ok)
from finddel.extend import _majority, _vote, extend_insertion, polish_assembled, revcomp
from finddel.pool import ReadPool
from finddel.signals import CIGAR_INS, CLIP_L, CLIP_R, signals_from_read, write_signals_tsv, Signal

Q = 20     # ont confident_q


@pytest.fixture(autouse=True)
def _restore():
    before, env = platform.active().name, os.environ.get("FINDDEL_PLATFORM")
    try:
        yield
    finally:
        platform.set_active(before)
        if env is None:
            os.environ.pop("FINDDEL_PLATFORM", None)
        else:
            os.environ["FINDDEL_PLATFORM"] = env


def _rand(n, rng):
    return "".join(rng.choice("ACGT") for _ in range(n))


# ------------------------------------------------------------------------------------------------ helpers of the module
def test_encode_decode_roundtrip_and_invariant_helper():
    rng = np.random.default_rng(3)
    for n in (0, 1, 7, 300):
        m = rng.random(n) > 0.2
        text = encode_unconfident(m)
        assert (decode_unconfident(text, n) == m).all()
        assert (text == "") == bool(m.all())
    assert encode_unconfident(np.array([True, False, False, True, False])) == "1-3,4-5"
    assert decode_unconfident(None, 4).all() and decode_unconfident(float("nan"), 4).all()
    cs = conf_clip("ACGTACGT", "0-2,6-8")
    assert isinstance(cs, ConfSeq) and list(cs.mask) == [False, False] + [True] * 4 + [False, False]
    assert not is_masked(conf_clip("ACGT", None)) and not is_masked(conf_clip("ACGT", ""))
    assert mask_ok("ACGT") and mask_ok(cs) and mask_ok(cs[2:5]) and mask_ok(cs + "AC") and mask_ok(cs.rc())


# ------------------------------------------------------------------------------------------------ (1) signals: clip_conf
HEADER = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6"}, "SQ": [{"SN": "c1", "LN": 1000000}, {"SN": "c2", "LN": 100000}]})


def _aln(cigar, seq, quals, pos=5000, name="r", reverse=False, supplementary=False):
    a = pysam.AlignedSegment(HEADER)
    a.query_name = name
    a.reference_id = 0
    a.reference_start = pos
    a.mapping_quality = 60
    a.cigarstring = cigar
    a.query_sequence = seq
    a.query_qualities = array.array("B", [int(x) for x in quals])
    a.flag = (16 if reverse else 0) | (2048 if supplementary else 0)
    a.set_tag("NM", 0)
    if supplementary:                                   # its primary lies on another contig: this record is the contig's only one
        a.set_tag("SA", "c2,100,+,500M1000S,60,0;")
    return a


def _quals(n, rng):
    """Phred values 4..38 with the boundary values 19 and 20 present."""
    return [rng.choice([4, 19]) if rng.random() < 0.15 else rng.choice([20, 21, 30, 38]) for _ in range(n)]


def _case_reads(rng):
    out = []
    for name, rev, supp in (("fwd", False, False), ("rev", True, False), ("supp", False, True), ("suppr", True, True)):
        lead, mid, trail, ins = rng.randint(250, 600), 1200, rng.randint(250, 600), 120
        cigar = f"{lead}S{mid}M{ins}I{mid}M{trail}S"
        n = lead + mid + ins + mid + trail
        out.append((name, cigar, lead, mid, ins, trail, _rand(n, rng), _quals(n, rng), rev, supp))
    return out


def test_clip_conf_equals_the_mask_of_the_records_qualities_both_strands_and_supplementary():
    rng = random.Random(41)
    platform.set_active("ont")
    seen = set()
    for name, cigar, lead, mid, ins, trail, seq, quals, rev, supp in _case_reads(rng):
        aln = _aln(cigar, seq, quals, name=name, reverse=rev, supplementary=supp)
        qa = np.asarray(quals)
        sigs = {s.kind: s for s in signals_from_read(aln, min_size=50, min_clip=200, min_aligned=500)}
        n = len(seq)
        want = {CLIP_L: (0, lead), CLIP_R: (n - trail, n), CIGAR_INS: (lead + mid, lead + mid + ins)}
        for kind, (a, b) in want.items():
            s = sigs[kind]
            assert s.clip_seq == seq[a:b], (name, kind)                       # the slice the mask belongs to
            assert s.clip_conf is not None
            got = decode_unconfident(s.clip_conf, len(s.clip_seq))
            assert (got == (qa[a:b] >= Q)).all(), (name, kind)
            assert not got.all()                                              # the fixture has unconfident bases
            seen.add((name, kind))
    assert len(seen) == 12


def test_clip_conf_is_none_without_qualities_and_on_hifi():
    rng = random.Random(42)
    name, cigar, lead, mid, ins, trail, seq, quals, rev, supp = _case_reads(rng)[0]
    aln = _aln(cigar, seq, quals)
    platform.set_active("hifi")
    for s in signals_from_read(aln, min_size=50, min_clip=200, min_aligned=500):
        assert s.clip_conf is None
    platform.set_active("ont")
    aln.query_qualities = None
    for s in signals_from_read(aln, min_size=50, min_clip=200, min_aligned=500):
        assert s.clip_conf is None


def _signals_for(platform_name, rng_seed=43):
    platform.set_active(platform_name)
    rng = random.Random(rng_seed)
    out = []
    for name, cigar, lead, mid, ins, trail, seq, quals, rev, supp in _case_reads(rng):
        out += list(signals_from_read(_aln(cigar, seq, quals, name=name, reverse=rev, supplementary=supp),
                                      min_size=50, min_clip=200, min_aligned=500))
    return out


def test_signals_tsv_has_clip_conf_only_on_ont_and_hifi_columns_are_unchanged(tmp_path):
    base = ["contig", "pos", "end", "kind", "size", "ins_size", "read_id", "strand", "mapq", "identity", "partner",
            "clip_seq", "junction_seq"]
    for plat, extra in (("hifi", []), ("ont", ["clip_conf"])):
        sigs = _signals_for(plat)
        p = str(tmp_path / f"{plat}.tsv")
        write_signals_tsv(sigs, p, with_seq=True, min_identity=0.995)
        header = open(p).readline().rstrip("\n").split("\t")
        assert header == base + extra + ["analysis_identity"], (plat, header)
        # without --seq no sequence column and no mask column, on either platform
        q = str(tmp_path / f"{plat}_noseq.tsv")
        write_signals_tsv(sigs, q, with_seq=False)
        assert open(q).readline().rstrip("\n").split("\t") == base[:11]
    # the ont file's other columns equal the hifi file's (the new column is the only difference)
    h = pd.read_csv(tmp_path / "hifi.tsv", sep="\t", dtype=str, keep_default_na=False)
    o = pd.read_csv(tmp_path / "ont.tsv", sep="\t", dtype=str, keep_default_na=False)
    assert list(o.columns) == list(h.columns[:13]) + ["clip_conf", "analysis_identity"]
    assert h.drop(columns=[]).equals(o.drop(columns=["clip_conf"]))


def test_readers_by_column_name_take_the_file_with_and_without_the_column(tmp_path):
    from finddel.candidates import load_seqs
    for plat in ("hifi", "ont"):
        p = str(tmp_path / f"{plat}.tsv")
        write_signals_tsv(_signals_for(plat), p, with_seq=True, min_identity=0.995)
        got = load_seqs(p)
        assert got["c1"] and all(isinstance(v, str) and len(v) > 0 for v in got["c1"].values())


def test_the_tail_a_reader_wraps_carries_the_mask_of_its_signal(tmp_path):
    """What cmd_extend does with a signals.tsv row: `conf_clip(row.clip_seq, row.clip_conf)`."""
    platform.set_active("ont")
    sigs = _signals_for("ont")
    p = str(tmp_path / "s.tsv")
    write_signals_tsv(sigs, p, with_seq=True, min_identity=0.995)
    df = pd.read_csv(p, sep="\t", usecols=["kind", "read_id", "clip_seq", "clip_conf"], dtype=str)
    n_masked = 0
    for row, sig in zip(df.itertuples(index=False), sigs):
        if not isinstance(row.clip_seq, str):
            continue
        cs = conf_clip(row.clip_seq, row.clip_conf)
        assert cs == sig.clip_seq and mask_ok(cs)
        assert (cs.mask == decode_unconfident(sig.clip_conf, len(sig.clip_seq))).all()
        n_masked += is_masked(cs)
        t = cs[100:300]                                    # trim_tail / tail_reentry cut slices: the mask follows
        assert (t.mask == cs.mask[100:300]).all()
    assert n_masked == 12


# ------------------------------------------------------------------------------------------------ (2) the walk
LEN = 20000
SEEDLEN = 4000
RANGES = [(6000, 6040), (9000, 9100), (12500, 12510), (15000, 15200)]       # unconfident stretches of the insertion


def _expected_ins_mask(n):
    m = np.ones(n, dtype=bool)
    for a, b in RANGES:
        m[a:b] = False
    return m


def _case(seed, strand_mix=True):
    """An insertion of 20 kb (exact, so a walk position is an insertion position); reads of 6 to 10 kb, half of them
    reverse complemented, every read carries the same unconfident stretches (RANGES) at the same insertion positions
    (its mask reversed with the read when it is stored reverse complemented); the seeds are the first and the last
    4 kb, all confident (a reference-like consensus)."""
    rng = random.Random(seed)
    ins = _rand(LEN, rng)
    m = _expected_ins_mask(LEN)
    reads = {}
    for i in range(80):
        L = rng.randint(6000, 10000)
        s = rng.randrange(0, LEN - L)
        r = ConfSeq(ins[s:s + L], m[s:s + L])
        reads[f"r{i}"] = r.rc() if (strand_mix and rng.random() < 0.5) else r
    return ins, reads


CARRIER = {"R": 30, "L": 30}


def _walk_mask_ok(seq, ins, offset):
    """The walk `seq` is ins[offset:offset + len(seq)]; its mask is the expected one over the bases beyond the seeds
    (confident inside a seed; a seed is a confident plain str here)."""
    assert str(seq) == ins[offset:offset + len(seq)]
    assert mask_ok(seq)
    exp = _expected_ins_mask(LEN)[offset:offset + len(seq)].copy()
    pos = np.arange(offset, offset + len(seq))
    exp[(pos < SEEDLEN) | (pos >= LEN - SEEDLEN)] = True
    assert (mask_of(seq) == exp).all(), np.flatnonzero(mask_of(seq) != exp)[:20]


def test_the_walk_and_the_bridged_allele_carry_the_masks_of_their_reads():
    platform.set_active("ont")
    ins, reads = _case(61)
    res = extend_insertion(ins[:SEEDLEN], ins[-SEEDLEN:], reads, carrier=CARRIER)
    assert res.bridged is not None, (res.status, res.log)
    # R and L walks: the first bridge's walks were cut at the meeting; the final allele is the bridge
    br = res.bridged
    assert str(br.seq) == ins
    _walk_mask_ok(br.seq, ins, 0)
    assert is_masked(br.seq)                                     # the unconfident stretches did get into the allele
    assert mask_ok(br.overlap_seq) and (br.overlap_seq.mask == br.seq.mask[br.r_start:br.r_start + br.overlap]).all()
    for s in (res.seed_r, res.seed_l):
        assert mask_ok(s)
    # R walk: starts at insertion position 0; L walk ends at LEN
    _walk_mask_ok(res.seed_r, ins, 0)
    _walk_mask_ok(res.seed_l, ins, LEN - len(res.seed_l))
    assert any(is_masked(s) for s in (res.seed_r, res.seed_l))


@pytest.mark.parametrize("side", ["R", "L"])
def test_a_one_sided_walk_keeps_the_mask_in_both_orientations(side):
    platform.set_active("ont")
    ins, reads = _case(62)
    if side == "R":
        res = extend_insertion(ins[:SEEDLEN], "", reads, one_sided="R", carrier=CARRIER, max_rounds=30, depth_ratio=0)
        _walk_mask_ok(res.seed_r, ins, 0)
        walk = res.seed_r
    else:
        res = extend_insertion("", ins[-SEEDLEN:], reads, one_sided="L", carrier=CARRIER, max_rounds=30, depth_ratio=0)
        _walk_mask_ok(res.seed_l, ins, LEN - len(res.seed_l))
        walk = res.seed_l
    assert len(walk) > SEEDLEN + 4000 and is_masked(walk)


def test_a_site_tail_with_its_own_mask_enters_the_walk_with_it():
    """A site read (the tails of signals.tsv) is a candidate like a pool read: its overhang keeps its mask."""
    platform.set_active("ont")
    ins, reads = _case(63)
    tail_mask = np.ones(9000, dtype=bool)
    tail_mask[7000:7030] = False                                  # insertion positions 7000-7029
    site = {"tailR:t1": ConfSeq(ins[:9000], tail_mask)}
    res = extend_insertion(ins[:SEEDLEN], "", {}, site_reads=site, one_sided="R", max_rounds=1, depth_ratio=0, min_ext=100)
    assert str(res.seed_r) == ins[:9000]
    assert (mask_of(res.seed_r) == np.concatenate((np.ones(SEEDLEN, dtype=bool), tail_mask[SEEDLEN:]))).all()


def test_reentry_sequences_and_every_walk_field_satisfy_the_invariant(tmp_path):
    from test_extend import _reentry_case
    platform.set_active("ont")
    _, V1, _, pool, site, ref, A = _reentry_case(tmp_path, 142, other_version=False)
    rng = np.random.default_rng(7)

    def masked(s):
        m = rng.random(len(s)) > 0.1
        return ConfSeq(s, m)
    pool = {k: masked(v) for k, v in pool.items()}
    site = {k: masked(v) for k, v in site.items()}
    res = extend_insertion(V1[:4000], V1[-4500:], pool, site_reads=site, max_rounds=12, min_ext=100,
                           bridge_min_overlap=10**6, ref=ref, contig="c1", a_pos=A, b_pos=A + 1, depth_ratio=0)
    assert res.status == "reentry_both", (res.status, res.refused)
    for s in (res.seed_r, res.seed_l, res.reentry_seq, *res.landed.values()):
        assert mask_ok(s) and len(mask_of(s)) == len(s)
    assert is_masked(res.reentry_seq)
    # the re-entry sequence's masked bases are unconfident bases of the reads (the first 4 kb of V1 is the seed: confident)
    assert mask_of(res.reentry_seq)[:4000].all()


def test_hifi_walk_is_plain_str_and_unchanged():
    platform.set_active("hifi")
    rng = random.Random(64)
    ins = _rand(20000, rng)
    reads = {}
    for i in range(60):
        L = rng.randint(6000, 10000)
        s = rng.randrange(0, 20000 - L)
        reads[f"r{i}"] = ins[s:s + L] if rng.random() < 0.5 else revcomp(ins[s:s + L])
    res = extend_insertion(ins[:4000], ins[-4000:], reads, carrier=CARRIER)
    assert res.bridged is not None and res.bridged.seq == ins
    for s in (res.seed_r, res.seed_l, res.bridged.seq):
        assert type(s) is str


# ------------------------------------------------------------------------------------------------ (3) the polish rule
def _ont_pool(tmp_path, reads: dict, name="pool"):
    """An ont ReadPool of {id: ConfSeq}: a FASTQ whose Phred is 35 at confident and 10 at unconfident bases (the pool
    writes the mask in the case of pool.fa and `get` hands it out)."""
    fq = str(tmp_path / f"{name}.fq")
    with open(fq, "w") as fh:
        for k, v in reads.items():
            q = "".join("D" if x else "+" for x in mask_of(v))
            fh.write(f"@{k}\n{str(v)}\n+\n{q}\n")
    return ReadPool.from_fastq(fq, str(tmp_path / name))


def test_polish_rule_on_a_constructed_pileup(tmp_path):
    """Six reads over a 1500 bp allele whose assembled bases are wrong (or right) at known columns; the polished
    allele's mask follows the rule: a decided column is confident when its winning letter has >= 2 confident votes, an
    undecided column keeps the assembled base and its own mask bit."""
    platform.set_active("ont")
    rng = random.Random(72)
    fl, fr, truth = _rand(600, rng), _rand(600, rng), _rand(1500, rng)

    def other(b):
        return "ACGT"[("ACGT".index(b) + 1) % 4]
    c = dict(conf6=100, conf2=200, conf1=300, conf0=400, undec=500, undec_u=600, keep=700)
    asm = list(truth)
    for k in ("conf6", "conf2", "conf1", "conf0"):
        asm[c[k]] = other(truth[c[k]])               # the assembled base is wrong: the votes correct it
    asm = "".join(asm)
    n = 6
    reads = [list(truth) for _ in range(n)]
    masks = [np.ones(len(truth), dtype=bool) for _ in range(n)]
    for k in range(2, n):
        masks[k][c["conf2"]] = False                 # 2 confident votes (reads 0, 1)
    for k in range(1, n):
        masks[k][c["conf1"]] = False                 # 1 confident vote (read 0)
    for k in range(n):
        masks[k][c["conf0"]] = False                 # no confident vote
    for k in range(n):
        masks[k][c["keep"]] = False                  # no confident vote, but the votes confirm a confident assembled base
    for col in (c["undec"], c["undec_u"]):
        for k in (0, 1, 2):
            reads[k][col] = other(truth[col])        # 3 vs 3: no strict majority, undecided
    pool = _ont_pool(tmp_path, {f"r{k}": ConfSeq("".join(reads[k]), masks[k]) for k in range(n)})
    amask = np.ones(len(asm), dtype=bool)
    amask[c["undec_u"]] = False                      # the assembled base's own bit at an undecided column
    polished, note, _ = polish_assembled(ConfSeq(asm, amask), pool, fl, fr, min_identity=0.97, min_anchor=300)
    assert isinstance(polished, ConfSeq) and mask_ok(polished), note
    assert str(polished) == truth, note              # undecided columns keep the assembled base = the truth here
    pm = mask_of(polished)
    want = np.ones(len(truth), dtype=bool)
    want[[c["conf1"], c["conf0"], c["undec_u"]]] = False
    assert (pm == want).all(), np.flatnonzero(pm != want)
    # the rule is a function of the confident votes: conf2 (exactly 2) is confident, conf1 (exactly 1) is not
    assert pm[c["conf2"]] and not pm[c["conf1"]] and pm[c["undec"]] and not pm[c["undec_u"]]
    # a vote that confirms the assembled base cannot take away the confidence the base already had
    assert pm[c["keep"]]


def test_polish_voted_insertion_and_deleted_column(tmp_path):
    platform.set_active("ont")
    rng = random.Random(73)
    fl, fr, truth = _rand(600, rng), _rand(600, rng), _rand(1200, rng)
    asm = truth[:400] + "G" + truth[400:700] + truth[701:]       # one extra base at 400, truth[700] missing
    pool = _ont_pool(tmp_path, {f"r{k}": ConfSeq(truth) for k in range(4)}, "p1")
    polished, note, _ = polish_assembled(ConfSeq(asm), pool, fl, fr, min_identity=0.97, min_anchor=300)
    assert str(polished) == truth, note                          # the extra column vanished, the voted base is in
    assert isinstance(polished, ConfSeq) and mask_ok(polished) and not is_masked(polished)
    # every read is unconfident at the voted base: the piece is confident anyway (seen at least twice)
    m = np.ones(len(truth), dtype=bool)
    m[700] = False
    pool2 = _ont_pool(tmp_path, {f"r{k}": ConfSeq(truth, m) for k in range(4)}, "p2")
    polished2, _, _ = polish_assembled(ConfSeq(asm), pool2, fl, fr, min_identity=0.97, min_anchor=300)
    assert str(polished2) == truth and mask_ok(polished2)
    assert not is_masked(polished2)


def test_majority_returns_the_mask_only_when_asked():
    platform.set_active("ont")
    hap = "ACGT" * 10
    counts = np.zeros((5, 40), dtype=np.int32)
    conf = np.zeros((5, 40), dtype=np.int32)
    for i, ch in enumerate(hap):
        counts["ACGT".index(ch), i] = 3
        conf["ACGT".index(ch), i] = 3 if i % 5 else 1
    plain, _ = _majority(hap, counts, np.full(40, 3), {}, 0, 40)
    assert type(plain) is str and plain == hap
    # assembled bases that were unconfident: the confident votes decide the mask
    cs, _ = _majority(ConfSeq(hap, np.zeros(40, dtype=bool)), counts, np.full(40, 3), {}, 0, 40, conf=conf)
    assert isinstance(cs, ConfSeq) and str(cs) == hap
    assert list(cs.mask) == [i % 5 != 0 for i in range(40)]
    # assembled bases that were confident and are confirmed by the vote stay confident
    cs, _ = _majority(hap, counts, np.full(40, 3), {}, 0, 40, conf=conf)
    assert isinstance(cs, ConfSeq) and str(cs) == hap and cs.mask.all()


def test_polish_on_hifi_does_no_mask_work_and_returns_str(tmp_path):
    platform.set_active("hifi")
    rng = random.Random(74)
    fl, fr, truth = _rand(600, rng), _rand(600, rng), _rand(1200, rng)
    asm = truth[:400] + "G" + truth[400:]
    pool = ReadPool.from_dict({f"r{k}": truth for k in range(4)}, str(tmp_path / "h"))
    polished, note, _ = polish_assembled(asm, pool, fl, fr, min_identity=0.97, min_anchor=300)
    assert type(polished) is str and polished == truth
    # `_vote` without `conf` returns the same 4 values it always did
    import mappy
    al = mappy.Aligner(seq=fl + asm + fr, preset="map-hifi")
    out = _vote({f"r{k}": truth for k in range(4)}, al, len(fl + asm + fr), len(fl), len(asm), 0.97, 300)
    assert len(out) == 4


def test_vote_conf_counts_confident_votes_by_read_orientation():
    platform.set_active("ont")
    import mappy
    rng = random.Random(75)
    hap = _rand(2000, rng)
    m = np.ones(2000, dtype=bool)
    m[1000:1010] = False
    fwd = ConfSeq(hap, m)
    rev = fwd.rc()
    al = mappy.Aligner(seq=hap, preset="map-ont")
    conf = np.zeros((5, 2000), dtype=np.int32)
    counts, _, _, placed = _vote({"f": fwd, "r": rev, "p": hap}, al, 2000, 0, 2000, 0.97, 300, conf=conf, hap=hap)
    assert set(placed) == {"f", "r", "p"}
    assert counts.sum(axis=0).min() >= 1
    tot = conf.sum(axis=0)
    assert (tot[1000:1010] == 1).all()                    # only the plain read (all confident) votes confidently there
    assert (tot[:900] == 3).all() and (tot[1100:1900] == 3).all()


# ------------------------------------------------------------------------------------------------ (4) the process pool
def _worker(args):
    seed, = args
    platform.set_active("ont")
    ins, reads = _case(seed)
    return extend_insertion(ins[:SEEDLEN], ins[-SEEDLEN:], reads, carrier=CARRIER)


def test_extend_result_crosses_the_process_pool_with_its_masks():
    ins, reads = _case(65)
    platform.set_active("ont")
    direct = extend_insertion(ins[:SEEDLEN], ins[-SEEDLEN:], reads, carrier=CARRIER)
    with ProcessPoolExecutor(max_workers=2) as ex:
        got = list(ex.map(_worker, [(65,), (66,)]))
    r = got[0]
    assert str(r.seed_r) == str(direct.seed_r) and str(r.seed_l) == str(direct.seed_l)
    for a, b in ((r.seed_r, direct.seed_r), (r.seed_l, direct.seed_l), (r.bridged.seq, direct.bridged.seq)):
        assert isinstance(a, ConfSeq) and (mask_of(a) == mask_of(b)).all() and is_masked(a)
    assert is_masked(got[1].seed_r) or is_masked(got[1].seed_l)


def test_outputs_are_plain_text():
    """A ConfSeq written to a FASTA / TSV is its upper-case bases, never a repr, never lower case."""
    cs = ConfSeq("ACGTACGT", np.array([True, False] * 4))
    assert f">x\n{cs}\n" == ">x\nACGTACGT\n"
    assert "%s" % cs == "ACGTACGT" and "\t".join([cs, "a"]) == "ACGTACGT\ta"
    assert "".join([cs]) == "ACGTACGT" and not is_masked("".join([cs]))
