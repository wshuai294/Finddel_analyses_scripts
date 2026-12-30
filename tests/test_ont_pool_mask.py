"""The confident-base mask in the read pool (finddel/pool.py `pool_seq`, `ReadPool.get`; platform profile `confident_q`;
ladder/reports/ont_pool_confidence_plan_2026-12-12.md section 1 and step 2): on ont pool.fa writes the bases of Phred <
confident_q in lower case, with the same trimming as the sequence, and `get` hands out upper-case ConfSeq objects; a
hifi pool is byte-identical to what it was before the mask existed."""
import gzip
import os
import random
import shutil

import mappy
import numpy as np
import pysam
import pytest

from finddel import platform
from finddel.confseq import ConfSeq
from finddel import pool as poolmod
from finddel.pool import ReadPool, _fetch_reads, pool_seq


@pytest.fixture(autouse=True)
def _restore():
    before, env = platform.active().name, os.environ.get("FINDDEL_PLATFORM")
    poolmod.reset_mask_counters()
    try:
        yield
    finally:
        platform.set_active(before)
        if env is None:
            os.environ.pop("FINDDEL_PLATFORM", None)
        else:
            os.environ["FINDDEL_PLATFORM"] = env


Q = 20          # ont confident_q


def _rand(n, rng):
    return "".join(rng.choice("ACGT") for _ in range(n))


def _quals(n, rng, frac_low=0.11):
    """A FASTQ quality string: Phred 10 ('+') at `frac_low` of the bases, Phred 35 ('D') elsewhere, one run of exactly
    Phred 19 / 20 next to each other at the start (the boundary of the rule: 19 is unconfident, 20 confident)."""
    q = ["+" if rng.random() < frac_low else "D" for _ in range(n)]
    q[0:2] = [chr(33 + 19), chr(33 + 20)]
    return "".join(q)


def _fastq(path, reads):
    with open(path, "w") as fh:
        for name, (seq, quals) in reads.items():
            fh.write(f"@{name}\n{seq}\n+\n{quals}\n")


def _expect_mask(quals: str, a: int = 0, b: int = None) -> np.ndarray:
    ph = np.frombuffer(quals.encode(), dtype=np.uint8).astype(int) - 33
    return (ph >= Q)[a:b]


def _small_fastq(tmp_path, n=6, rng=None, lo=700, hi=1500):
    rng = rng or random.Random(5)
    reads = {}
    for i in range(n):
        L = rng.randint(lo, hi)
        reads[f"r{i}"] = (_rand(L, rng), _quals(L, rng))
    fq = str(tmp_path / "r.fq")
    _fastq(fq, reads)
    return fq, reads


# ------------------------------------------------------------------------------------------------ (1) get returns the mask
def test_ont_pool_returns_the_mask_through_get(tmp_path):
    fq, reads = _small_fastq(tmp_path)
    platform.set_active("ont")
    pool = ReadPool.from_fastq(fq, str(tmp_path / "ont"))
    got = pool.get(list(reads))
    for name, (seq, quals) in reads.items():
        s = got[name]
        assert isinstance(s, ConfSeq) and str(s) == seq                  # upper case, the read as it was
        assert (s.mask == _expect_mask(quals)).all()
        assert not s.mask[0] and s.mask[1]                               # Phred 19 unconfident, Phred 20 confident
    # the FASTA holds the case, nothing else: lower case at exactly the Phred < 20 bases
    with pysam.FastaFile(pool.fasta) as fa:
        for name, (seq, quals) in reads.items():
            raw = fa.fetch(name)
            assert raw.upper() == seq
            assert [c.islower() for c in raw] == list(~_expect_mask(quals))
    # about the Phred 10 share of the bases (11 %)
    total = sum(len(s) for s, _ in reads.values())
    low = sum(int((~_expect_mask(q)).sum()) for _, q in reads.values())
    assert 0.07 < low / total < 0.15


def test_get_cache_keeps_the_packed_mask_only(tmp_path):
    fq, reads = _small_fastq(tmp_path)
    platform.set_active("ont")
    pool = ReadPool.from_fastq(fq, str(tmp_path / "ont"))
    a = pool.get(["r0"])["r0"]
    _ = a.mask                                                           # the caller unpacks its copy
    assert a._arr is not None
    assert pool._seq_cache["r0"]._arr is None and pool._seq_cache["r0"].packed is not None
    b = pool.get(["r0"])["r0"]                                           # served from the cache
    assert b == a and (b.mask == a.mask).all() and b is not a


def test_end_trim_and_min_len_cut_the_mask_with_the_bases(tmp_path):
    rng = random.Random(6)
    reads = {"keep": (_rand(900, rng), _quals(900, rng)), "short": (_rand(560, rng), _quals(560, rng)),
             "edge": (_rand(600, rng), _quals(600, rng))}
    fq = str(tmp_path / "r.fq")
    _fastq(fq, reads)
    platform.set_active("ont")
    trim, min_len = 30, 500
    pool = ReadPool.from_fastq(fq, str(tmp_path / "ont"), end_trim=trim, min_len=min_len)
    got = pool.get(["keep", "edge"])
    assert pool.n == 3                                                    # "short": 560 - 60 = 500 >= min_len, kept
    for name in ("keep", "edge"):
        seq, quals = reads[name]
        s = got[name]
        assert str(s) == seq[trim:len(seq) - trim]
        assert (s.mask == _expect_mask(quals, trim, len(quals) - trim)).all()
    short = pool.get(["short"])["short"]
    assert (short.mask == _expect_mask(reads["short"][1], trim, len(reads["short"][1]) - trim)).all()


def test_min_len_applies_after_the_trim(tmp_path):
    rng = random.Random(7)
    reads = {"a": (_rand(540, rng), _quals(540, rng)), "b": (_rand(580, rng), _quals(580, rng))}
    fq = str(tmp_path / "r.fq")
    _fastq(fq, reads)
    platform.set_active("ont")
    pool = ReadPool.from_fastq(fq, str(tmp_path / "ont"), end_trim=30, min_len=500)
    assert set(pool.fa.references) == {"b"}                              # 540 - 60 = 480 < 500, 580 - 60 = 520
    assert (pool.get(["b"])["b"].mask == _expect_mask(reads["b"][1], 30, 550)).all()


def test_reopen_in_a_forked_child_reads_the_same_mask(tmp_path):
    fq, reads = _small_fastq(tmp_path)
    platform.set_active("ont")
    pool = ReadPool.from_fastq(fq, str(tmp_path / "ont"))
    pool.get(["r0"])                                                     # parent has one read cached, the others not
    rfd, wfd = os.pipe()
    pid = os.fork()
    if pid == 0:                                                         # child
        try:
            os.close(rfd)
            pool.reopen()
            got = pool.get(list(reads))
            ok = all(isinstance(got[k], ConfSeq) and (got[k].mask == _expect_mask(reads[k][1])).all() and
                     str(got[k]) == reads[k][0] for k in reads)
            os.write(wfd, b"1" if ok else b"0")
        finally:
            os._exit(0)
    os.close(wfd)
    out = os.read(rfd, 1)
    os.close(rfd)
    os.waitpid(pid, 0)
    assert out == b"1"


# ------------------------------------------------------------------------------------------------ (2) other write paths
def test_low_mem_candidates_copy_keeps_the_mask(tmp_path):
    rng = random.Random(8)
    ins = _rand(30000, rng)
    reads = {}
    for i in range(12):
        s = i * 1500
        seq = ins[s:s + 8000]
        reads[f"rel{i}"] = (seq, _quals(len(seq), rng))
    for i in range(20):
        seq = _rand(8000, rng)
        reads[f"decoy{i}"] = (seq, _quals(8000, rng))
    fq = str(tmp_path / "r.fq")
    _fastq(fq, reads)
    platform.set_active("ont")
    pool = ReadPool.from_fastq(fq, str(tmp_path / "ont"), low_mem=True)
    assert pool.prime([ins[:5000]]) > 0
    with pysam.FastaFile(pool._cand_fa) as cf:                           # the copy of pool.fa is raw: case survives
        names = list(cf.references)
        assert names and any(any(c.islower() for c in cf.fetch(n)) for n in names)
        for n in names:
            assert [c.islower() for c in cf.fetch(n)] == list(~_expect_mask(reads[n][1]))
    got = [rid for rid, _ in pool.recruit(ins[:5000])]
    assert got
    for rid, s in pool.get(got).items():
        assert isinstance(s, ConfSeq) and (s.mask == _expect_mask(reads[rid][1])).all()


def test_from_bam_unmapped_reads_and_extra_fastq(tmp_path):
    rng = random.Random(9)
    ub = str(tmp_path / "u.bam")
    hdr = {"HD": {"VN": "1.6"}, "SQ": [{"SN": "c", "LN": 1000}]}
    truth = {}
    with pysam.AlignmentFile(ub, "wb", header=hdr) as bam:
        for i, rev in enumerate((False, True, False)):
            L = 700 + 50 * i
            seq, quals = _rand(L, rng), _quals(L, rng)
            r = pysam.AlignedSegment()
            r.query_name = f"u{i}"
            r.query_sequence = seq
            r.query_qualities = pysam.qualitystring_to_array(quals)
            r.flag = 4 | (16 if rev else 0)                              # unmapped, reverse flag only changes nothing stored
            bam.write(r)
            truth[f"u{i}"] = (seq, quals)
    fq, reads = _small_fastq(tmp_path, n=3, rng=random.Random(10))
    platform.set_active("ont")
    pool = ReadPool.from_bam(ub, str(tmp_path / "bp"), extra_fastq=fq)
    truth.update(reads)
    got = pool.get(list(truth))
    for k, (seq, quals) in truth.items():
        assert str(got[k]) == seq and (got[k].mask == _expect_mask(quals)).all(), k
    assert poolmod.conf_token() in open(str(tmp_path / "bp" / "pool.source")).read()
    ReadPool(str(tmp_path / "bp" / "pool.fa"))      # the stamp is accepted
    platform.set_active("hifi")
    h = ReadPool.from_bam(ub, str(tmp_path / "bph"), extra_fastq=fq)
    assert not os.path.exists(str(tmp_path / "bph" / "pool.source"))     # hifi: no new file
    assert all(type(v) is str and v == truth[k][0] for k, v in h.get(list(truth)).items())


def test_foreign_reads_fetched_from_a_fastq_carry_the_mask(tmp_path):
    rng = random.Random(11)
    src = {f"f{i}": (_rand(900, rng), _quals(900, rng)) for i in range(5)}
    fq = str(tmp_path / "src.fq")
    _fastq(fq, src)
    gz = str(tmp_path / "src.fq.gz")
    with open(fq, "rb") as a, gzip.open(gz, "wb") as b:
        shutil.copyfileobj(a, b)
    platform.set_active("ont")
    methods = [("pysam", fq)]
    if shutil.which("pigz"):
        methods.append(("pigz", gz))
    if shutil.which("seqkit"):
        methods.append(("seqkit", fq))
    names = {"f0", "f2", "f3"}
    for method, path in methods:
        out = str(tmp_path / f"fetched_{method}.fa")
        n = _fetch_reads(path, names, out, {k: "groups=g" for k in names}, 500, 1, method)
        assert n == 3, method
        with pysam.FastxFile(out) as fh:
            for rec in fh:
                assert [c.islower() for c in rec.sequence] == list(~_expect_mask(src[rec.name][1])), (method, rec.name)
                assert rec.sequence.upper() == src[rec.name][0]
    # into a pool: verbatim copy, a renamed read (same name as an own read) keeps its mask
    own_fq, own = _small_fastq(tmp_path, n=2, rng=random.Random(12))
    own = dict(own)
    pool = ReadPool.from_fastq(own_fq, str(tmp_path / "ont"))
    foreign_fa = str(tmp_path / "fetched_pysam.fa")
    with open(foreign_fa, "a") as fh:                                    # a read whose name collides with an own read
        seq, quals = src["f1"]
        fh.write(f">r0 groups=g\n{pool_seq(seq, quals)}\n")
    assert pool.add_foreign_fasta("other", foreign_fa, workdir=str(tmp_path / "fdir")) == 4
    got = pool.get(["f0", "f2", "f3", "other|r0", "r0"])
    for k in ("f0", "f2", "f3"):
        assert isinstance(got[k], ConfSeq) and (got[k].mask == _expect_mask(src[k][1])).all() and str(got[k]) == src[k][0]
    assert (got["other|r0"].mask == _expect_mask(src["f1"][1])).all()
    assert (got["r0"].mask == _expect_mask(own["r0"][1])).all()          # the own read is untouched
    # foreign store refused when it lacks the token (a store written by an older version)
    import json
    sj = str(tmp_path / "fdir" / "screened.json")
    st = json.load(open(sj))
    assert st["conf_q"] == Q
    del st["conf_q"]
    json.dump(st, open(sj, "w"))
    p2 = ReadPool(str(tmp_path / "ont" / "pool.fa"))
    with pytest.raises(RuntimeError, match="[Rr]ebuild"):
        p2.add_foreign_fasta("other", foreign_fa, workdir=str(tmp_path / "fdir"))


def test_reads_without_qualities_are_all_confident_and_counted(tmp_path):
    platform.set_active("ont")
    assert pool_seq("acgtACGT", None) == "ACGTACGT" and poolmod.no_mask_reads == 1
    assert pool_seq("ACGTA", "!!5DD") == "acGTA"                          # '!' = Phred 0 -> lower; '5' = 20 -> upper
    with pytest.raises(ValueError):
        pool_seq("ACGT", "!!")
    assert pool_seq("ACGTA", [3, 30, 19, 20, 40]) == "aCgTA"             # BAM / SAM style integer qualities
    reads = {"a": _rand(800, random.Random(13))}
    pool = ReadPool.from_dict(reads, str(tmp_path / "d"))                # a dict pool: mask unknown = all confident
    s = pool.get(["a"])["a"]
    assert isinstance(s, ConfSeq) and s == reads["a"] and s.mask.all()
    platform.set_active("hifi")
    assert pool_seq("acgt", "!!!!") == "acgt"                            # hifi: the sequence itself, nothing looked at


def test_candidate_pool_mask_follows_the_mapped_orientation(tmp_path):
    """circle.candidate_pool writes SAM SEQ: a reverse-strand read is stored reverse-complemented with its qualities
    reversed, and the mask must follow the bases as written."""
    from finddel.circle import candidate_pool
    rng = random.Random(17)
    hl, hr, core, body = _rand(20000, rng), _rand(20000, rng), _rand(30, rng), _rand(8000, rng)
    ref = hl + core + body + core + hr
    s, e = len(hl) + 1, len(hl) + len(core) + len(body)
    rf = tmp_path / "host.fa"
    rf.write_text(f">host\n{ref}\n")
    pysam.faidx(str(rf))
    rc = lambda x: x.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    circ = core + body
    reads = {}
    for i in range(6):                                    # circle reads across END -> START, both strands
        L = 3000 + 100 * i
        st = rng.randint(len(circ) - L + 600, len(circ) - 600) if L < len(circ) else 0
        seq = (circ * 3)[st:st + L]
        reads[f"circ{i}"] = (rc(seq) if i % 2 else seq, _quals(L, rng))
    for i in range(10):
        L = 3000
        st = rng.randrange(0, len(ref) - L)
        seq = ref[st:st + L]
        reads[f"host{i}"] = (rc(seq) if i % 2 else seq, _quals(L, rng))
    fq = str(tmp_path / "reads.fq")
    _fastq(fq, reads)
    v = tmp_path / "in.vcf"
    v.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
                 f"host\t{s - 1}\tdel1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END={e};SVLEN=-{e - s + 1}\tGT\t./.\n")
    platform.set_active("ont")
    fa = pysam.FastaFile(str(rf))
    pool, n_cores, n_cand = candidate_pool([str(v)], fa, fq, str(tmp_path / "cand"), threads=2)
    assert n_cores == 1 and n_cand >= 4
    n_rev = 0
    with pysam.FastaFile(str(tmp_path / "cand" / "candidates.fa")) as cf:
        for name in cf.references:
            raw = cf.fetch(name)
            seq, quals = reads[name]
            fwd = raw.upper() == seq
            assert fwd or raw.upper() == rc(seq), name
            want = _expect_mask(quals) if fwd else _expect_mask(quals)[::-1]
            n_rev += not fwd
            assert [c.islower() for c in raw] == list(~want), name
            got = pool.get([name])[name]
            assert isinstance(got, ConfSeq) and (got.mask == want).all()
    assert n_rev > 0                                       # the reverse-strand case was exercised
    # and the hifi platform writes the candidates exactly as before: upper case
    platform.set_active("hifi")
    hp, _, _ = candidate_pool([str(v)], fa, fq, str(tmp_path / "cand_h"), threads=2)
    assert not any(c.islower() for l in open(str(tmp_path / "cand_h" / "candidates.fa")) if not l.startswith(">") for c in l)
    assert type(hp.get([hp.fa.references[0]])[hp.fa.references[0]]) is str


# ------------------------------------------------------------------------------------------------ (3) hifi byte identity
def test_hifi_pool_is_byte_identical_to_the_pool_before_the_mask(tmp_path):
    rng = random.Random(14)
    reads = {f"h{i}": (_rand(rng.randint(600, 1200), rng), None) for i in range(8)}
    reads = {k: (s, _quals(len(s), rng)) for k, (s, _) in reads.items()}
    fq = str(tmp_path / "r.fq")
    _fastq(fq, reads)
    for end_trim in (0, 25):
        wd = str(tmp_path / f"hifi{end_trim}")
        pool = ReadPool.from_fastq(fq, wd, end_trim=end_trim, min_len=500)
        # the expectation, written out independently of the code under test: sequences exactly as in the FASTQ (cut
        # by end_trim), one line each; the stamp in the format before the mask
        want = "".join(f">{k}\n{s[end_trim:len(s) - end_trim] if end_trim else s}\n" for k, (s, _) in reads.items()
                       if len(s) - 2 * end_trim >= 500)
        assert open(os.path.join(wd, "pool.fa")).read() == want
        st = os.stat(fq)
        old_stamp = (f"{os.path.abspath(fq)}\t{st.st_size}\t{int(st.st_mtime)}\t500"
                     + (f"\tend_trim={end_trim}" if end_trim else "") + "\n")
        assert open(os.path.join(wd, "pool.source")).read() == old_stamp
        got = pool.get(list(reads)[:2])
        assert all(type(v) is str for v in got.values())                 # plain str, no ConfSeq made
        assert sorted(os.listdir(wd)) == ["pool.fa", "pool.fa.fai", "pool.fa.mmi", "pool.samples.tsv", "pool.source"]
    # and the ont directory differs from it only by the case and the token
    platform.set_active("ont")
    opool = ReadPool.from_fastq(fq, str(tmp_path / "ont"), min_len=500)
    seqs = lambda f: [l.upper() for l in open(f).read().split("\n") if l and not l.startswith(">")]
    assert seqs(opool.fasta) == seqs(str(tmp_path / "hifi0" / "pool.fa"))
    assert open(str(tmp_path / "ont" / "pool.source")).read().endswith(f"\t500\tconf_q={Q}\n")


# ------------------------------------------------------------------------------------------------ (4) the stamp
def test_ont_pool_without_the_stamp_token_is_refused(tmp_path):
    fq, reads = _small_fastq(tmp_path)
    platform.set_active("ont")
    pool = ReadPool.from_fastq(fq, str(tmp_path / "ont"))
    src = str(tmp_path / "ont" / "pool.source")
    good = open(src).read()
    assert good.rstrip("\n").endswith(f"\tconf_q={Q}")
    ReadPool(pool.fasta)                                                  # opens
    for bad in (good.replace(f"\tconf_q={Q}", ""), good.replace(f"conf_q={Q}", "conf_q=10")):
        open(src, "w").write(bad)                                         # a pool of an older version / another threshold
        with pytest.raises(RuntimeError, match="rebuild the pool|rebuild it"):
            ReadPool(pool.fasta)
        # from_fastq on the same directory rewrites it (the stamp differs) and the pool opens again
        again = ReadPool.from_fastq(fq, str(tmp_path / "ont"))
        assert open(src).read() == good
        assert (again.get(["r1"])["r1"].mask == _expect_mask(reads["r1"][1])).all()
    # a hifi pool (no lower case, no token) is refused on ont as well
    platform.set_active("hifi")
    ReadPool.from_fastq(fq, str(tmp_path / "hifi"))
    platform.set_active("ont")
    with pytest.raises(RuntimeError, match="rebuild"):
        ReadPool(str(tmp_path / "hifi" / "pool.fa"))


# ------------------------------------------------------------------------------------------------ (5) recruitment
def test_recruitment_over_a_lower_case_pool_equals_the_upper_case_pool(tmp_path):
    rng = random.Random(15)
    ins = _rand(40000, rng)
    reads = {}
    for i in range(30):
        L = rng.randint(6000, 12000)
        s = rng.randrange(0, 40000 - L)
        seq = ins[s:s + L]
        if i % 2:
            seq = seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]
        reads[f"rel{i}"] = (seq, _quals(L, rng, 0.11))
    for i in range(60):
        L = rng.randint(6000, 12000)
        reads[f"decoy{i}"] = (_rand(L, rng), _quals(L, rng, 0.11))
    fq = str(tmp_path / "r.fq")
    _fastq(fq, reads)
    platform.set_active("ont")
    low = ReadPool.from_fastq(fq, str(tmp_path / "low"))
    assert any(c.islower() for c in open(low.fasta).read().split("\n")[1])
    up = ReadPool.from_dict({k: s for k, (s, _) in reads.items()}, str(tmp_path / "up"))
    assert not any(c.islower() for l in open(up.fasta) if not l.startswith(">") for c in l)
    for a, b in ((0, 5000), (12000, 17000), (30000, 35000)):
        tip = ins[a:b]
        assert low.recruit(tip) == up.recruit(tip) and low.recruit(tip)       # ids, matching bases, order
        h_low = [(h.ctg, h.r_st, h.r_en, h.q_st, h.q_en, h.strand, h.mlen, h.blen, str(h.cigar_str)) for h in low.idx.map(tip)]
        h_up = [(h.ctg, h.r_st, h.r_en, h.q_st, h.q_en, h.strand, h.mlen, h.blen, str(h.cigar_str)) for h in up.idx.map(tip)]
        assert h_low == h_up and h_low
    # a lower-case QUERY maps like the upper-case one too
    aln = mappy.Aligner(seq=ins[:20000], preset=platform.active().map_preset)
    q = reads["rel2"][0]
    qs = [h.cigar_str for h in aln.map(q)]
    qsl = [h.cigar_str for h in aln.map(q.lower())]
    assert qs == qsl


def test_low_mem_recruitment_over_lower_case_equals_upper_case(tmp_path):
    rng = random.Random(16)
    ins = _rand(30000, rng)
    reads = {f"rel{i}": (ins[i * 1500:i * 1500 + 8000], None) for i in range(12)}
    reads.update({f"decoy{i}": (_rand(8000, rng), None) for i in range(20)})
    reads = {k: (s, _quals(len(s), rng, 0.11)) for k, (s, _) in reads.items()}
    fq = str(tmp_path / "r.fq")
    _fastq(fq, reads)
    platform.set_active("ont")
    low = ReadPool.from_fastq(fq, str(tmp_path / "low"), low_mem=True)
    up = ReadPool.from_dict({k: s for k, (s, _) in reads.items()}, str(tmp_path / "up"), low_mem=True)
    tip = ins[:5000]
    low.prime([tip])
    up.prime([tip])
    assert low.recruit(tip) == up.recruit(tip) and low.recruit(tip)


def test_seed_walk_grep_is_case_blind_on_a_masked_pool(tmp_path):
    """A pool FASTA with lower-case (unconfident) bases: the exact seed search of seed-walk finds a seed whose bases
    are partly lower case on the platform that writes such pools, and stays case-sensitive (the old command) on hifi."""
    from finddel import platform, seedwalk
    fa = tmp_path / "pool.fa"
    fa.write_text(">r1\nACGTACGTTTgaCCAGGTA\n>r2\nTTTTTTTTTTTTTTTTTTT\n")
    pat = tmp_path / "p.txt"
    pat.write_text("TTGACCAG\n")
    old = platform.active().name
    try:
        platform.set_active("ont")
        assert [n for n, _ in seedwalk._grep_one_line_fasta(str(fa), str(pat))] == ["r1"]
        platform.set_active("hifi")
        assert seedwalk._grep_one_line_fasta(str(fa), str(pat)) == []
    finally:
        platform.set_active(old)


def test_ont_pool_from_fasta_reads_is_an_error(tmp_path):
    """A platform with `confident_q` reads each base's confidence from the read's qualities: FASTA reads have none, the
    pool refuses them (moved here from the removed tests/test_ont_readnoise.py, unchanged in what it asserts)."""
    rng = random.Random(3)
    fa = str(tmp_path / "r.fa")
    with open(fa, "w") as fh:
        fh.write(">a\n" + "".join(rng.choice("ACGT") for _ in range(800)) + "\n")
    platform.set_active("ont")
    with pytest.raises(ValueError, match="no base qualities"):
        ReadPool.from_fastq(fa, str(tmp_path / "pool"))
