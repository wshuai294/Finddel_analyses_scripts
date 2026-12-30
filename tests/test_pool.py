import os
import random
from finddel.pool import ReadPool
from finddel.extend import extend_insertion, revcomp


def _rand(n, rng):
    return "".join(rng.choice("ACGT") for _ in range(n))


def test_recruit_only_related_reads(tmp_path):
    rng = random.Random(21)
    ins = _rand(40000, rng)
    reads = {}
    for i in range(30):
        L = rng.randint(6000, 12000); s = rng.randrange(0, 40000 - L); r = ins[s:s + L]
        reads[f"rel{i}"] = r if i % 2 else revcomp(r)
    for i in range(200):
        reads[f"decoy{i}"] = _rand(rng.randint(6000, 12000), rng)
    pool = ReadPool.from_dict(reads, str(tmp_path / "pool"))
    got = [rid for rid, _ in pool.recruit(ins[:5000])]
    assert got and all(g.startswith("rel") for g in got)
    # every related read overlapping the tip by >= 1 kb is recruited
    expected = {k for k, v in reads.items() if k.startswith("rel") and _overlap(ins, v, 5000) >= 1000}
    assert expected <= set(got)
    seqs = pool.get(got[:3])
    assert all(seqs[g] == reads[g] for g in got[:3])


def _overlap(ins, read, tip):
    r = read if ins.find(read[:200]) >= 0 else revcomp(read)
    s = ins.find(r[:200])
    return max(0, min(s + len(r), tip) - max(s, 0)) if s >= 0 else 0


def test_extend_with_indexed_pool_matches_legacy(tmp_path):
    rng = random.Random(22)
    ins = _rand(40000, rng)
    reads = {}
    for i in range(120):
        L = rng.randint(6000, 12000); s = rng.randrange(0, 40000 - L); r = ins[s:s + L]
        reads[f"rel{i}"] = r if rng.random() < 0.5 else revcomp(r)
    decoys = {f"decoy{i}": _rand(rng.randint(6000, 12000), rng) for i in range(500)}
    legacy = extend_insertion(ins[:5000], ins[-5000:], reads, min_support=2)
    both = dict(reads); both.update(decoys)
    pool = ReadPool.from_dict(both, str(tmp_path / "pool"))
    indexed = extend_insertion(ins[:5000], ins[-5000:], pool, min_support=2)
    assert legacy.bridged and indexed.bridged
    assert indexed.bridged.seq == ins and legacy.bridged.seq == ins
    assert not any(r.startswith("decoy") for r in indexed.used)
    assert all(len(e) == 7 for e in indexed.log)  # round stats recorded: (round, side, ext_bp, support, candidates, overhangs, identity)


# ---------------------------------------------------------------- low-memory mode (candidate subpool + streaming refill)

def _related_pool(seed_seed, n_rel, n_decoy):
    """Insertion + reads tiling it + decoys, as in the tests above but reusable."""
    rng = random.Random(seed_seed)
    ins = _rand(40000, rng)
    reads = {}
    for i in range(n_rel):
        L = rng.randint(6000, 12000); s = rng.randrange(0, 40000 - L); r = ins[s:s + L]
        reads[f"rel{i}"] = r if i % 2 else revcomp(r)
    for i in range(n_decoy):
        reads[f"decoy{i}"] = _rand(rng.randint(6000, 12000), rng)
    return ins, reads


def test_low_mem_recruit_matches_whole_pool_index(tmp_path):
    ins, reads = _related_pool(23, 30, 200)
    big = ReadPool.from_dict(reads, str(tmp_path / "big"))
    low = ReadPool.from_dict(reads, str(tmp_path / "low"), low_mem=True)
    tip = ins[:5000]
    low.prime([tip])
    b, l = dict(big.recruit(tip)), dict(low.recruit(tip))
    # recruit EXISTENCE is equivalent; mlen may differ by an occurrence-filter margin between the two indexes
    assert set(b) == set(l) and b
    assert all(abs(b[k] - l[k]) <= 0.02 * b[k] + 10 for k in b)
    # no whole-pool index on disk in low-mem mode; stats say which mode ran
    assert os.path.exists(str(tmp_path / "big" / "pool.fa.mmi"))
    assert not os.path.exists(str(tmp_path / "low" / "pool.fa.mmi"))
    assert low.stats()["mode"] == "low_mem" and "mode" not in big.stats()
    # sequences still come from the full pool.fa
    got = [rid for rid, _ in low.recruit(tip)][:3]
    assert all(low.get([g])[g] == reads[g] for g in got)


def test_low_mem_stall_refill_finds_tail_overlap_reads(tmp_path):
    """The mechanism the manual per-contig subpools lack: a read overlapping ONLY the novel tail (no overlap
    with any seed) is invisible after prime, and the stall-triggered streaming refill recovers it."""
    rng = random.Random(24)
    ins = _rand(30000, rng)
    reads = {f"near{i}": ins[i * 500:i * 500 + 8000] for i in range(4)}          # overlap the seed ins[:5000]
    reads.update({f"far{i}": ins[12000 + i * 500:20000 + i * 500] for i in range(3)})  # no seed overlap
    reads.update({f"decoy{i}": _rand(8000, rng) for i in range(50)})
    pool = ReadPool.from_dict(reads, str(tmp_path / "pool"), low_mem=True)
    assert pool.prime([ins[:5000]]) > 0 and pool.refills == 1
    novel_tip = ins[13000:18000]
    got = {rid for rid, _ in pool.recruit(novel_tip)}
    assert pool.refills == 2 and any(g.startswith("far") for g in got)           # one refill, far reads found
    assert not any(g.startswith("decoy") for g in got)
    junk = _rand(5000, rng)
    assert pool.recruit(junk) == [] and pool.refills == 3                        # a dead end streams once...
    assert pool.recruit(junk) == [] and pool.refills == 3                        # ...and never again


def test_low_mem_candidates_persist_across_runs(tmp_path):
    ins, reads = _related_pool(25, 30, 30)
    pool = ReadPool.from_dict(reads, str(tmp_path / "pool"), low_mem=True)
    pool.prime([ins[:5000]])
    first = pool.recruit(ins[:5000])
    assert first
    reopened = ReadPool(str(tmp_path / "pool" / "pool.fa"), low_mem=True)
    assert reopened.recruit(ins[:5000]) == first and reopened.refills == 0       # reused candidates.fa, no stream
    empty = ReadPool.from_dict(reads, str(tmp_path / "empty"), low_mem=True)
    assert empty.recruit("") == []                                               # unprimed + trivial tip: no crash
    assert empty._cand_idx is None


def test_extend_with_low_mem_pool_bridges_like_indexed(tmp_path):
    rng = random.Random(22)
    ins = _rand(40000, rng)
    reads = {}
    for i in range(120):
        L = rng.randint(6000, 12000); s = rng.randrange(0, 40000 - L); r = ins[s:s + L]
        reads[f"rel{i}"] = r if rng.random() < 0.5 else revcomp(r)
    reads.update({f"decoy{i}": _rand(rng.randint(6000, 12000), rng) for i in range(500)})
    pool = ReadPool.from_dict(reads, str(tmp_path / "pool"), low_mem=True)
    pool.prime([ins[:5000], ins[-5000:]])
    res = extend_insertion(ins[:5000], ins[-5000:], pool, min_support=2)
    assert res.bridged and res.bridged.seq == ins                                # the walk crossed refill boundaries
    assert not any(r.startswith("decoy") for r in res.used)
    assert pool.refills >= 1


# ---------------------------------------------------------------- provenance and cross-sample sources (part C1)
# Foreign reads (other samples' raw reads screened against this run's targets) may EXTEND a walk but never VOTE;
# the pool therefore records which sample every read came from. The default path (no sources) must not change.

import gzip
import json
import shutil

import pytest

from finddel.pool import screen_source, target_groups


def _write_fastq_gz(path, reads):
    with gzip.open(path, "wt") as fh:
        for name, seq in reads.items():
            fh.write(f"@{name}\n{seq}\n+\n{'I' * len(seq)}\n")


def test_default_pool_fa_byte_identical_and_provenance_sidecar(tmp_path):
    """No sources: pool.fa is exactly what it always was, the sidecar only names the sample, every read is own,
    recruit and stats are the same with or without the sidecar."""
    ins, reads = _related_pool(31, 20, 40)
    pool = ReadPool.from_dict(reads, str(tmp_path / "pool"))
    expected = "".join(f">{k}\n{v}\n" for k, v in reads.items())
    assert open(str(tmp_path / "pool" / "pool.fa")).read() == expected
    side = str(tmp_path / "pool" / "pool.samples.tsv")
    assert os.path.exists(side)
    assert pool.sample == "own" and pool.own("rel0") and pool.sample_of("rel0") == "own"
    assert pool.own("never_seen_read")                                           # absent from the table = own
    first = pool.recruit(ins[:5000])
    st = pool.stats()
    assert set(st) == {"reads", "index_seconds", "recruit_calls", "recruit_seconds"}
    os.remove(side)                                                              # an old pool directory
    old = ReadPool(str(tmp_path / "pool" / "pool.fa"))
    assert old.recruit(ins[:5000]) == first and old.own("rel0") and old.sample == "own"
    named = ReadPool.from_dict(reads, str(tmp_path / "named"), sample="S1")
    assert named.sample_of("rel3") == "S1" and named.own("rel3")
    assert ReadPool(str(tmp_path / "named" / "pool.fa")).sample == "S1"         # the sidecar carries the name


def test_from_fastq_writes_sidecar_with_sample(tmp_path):
    reads = {f"r{i}": "ACGT" * 200 for i in range(3)}
    fq = str(tmp_path / "in.fq.gz")
    _write_fastq_gz(fq, reads)
    pool = ReadPool.from_fastq(fq, str(tmp_path / "pool"), sample="S2")
    assert open(str(tmp_path / "pool" / "pool.fa")).read() == "".join(f">{k}\n{v}\n" for k, v in reads.items())
    assert pool.sample == "S2" and pool.sample_of("r1") == "S2"


def test_target_novel_interval():
    from finddel.pool import target_novel
    assert target_novel("flank=5000 tipside=R", 9000) == (5000, 9000)
    assert target_novel("flank=5000 tail=3000 tipside=L", 8000) == (0, 3000)
    assert target_novel("novel=10-20", 100) == (10, 20)
    assert target_novel("", 100) == (0, 100)


def test_target_groups_naming():
    assert target_groups("host:ctgA") == ("host", "ctgA")
    assert target_groups("host:ctgA:2") == ("host", "ctgA")
    assert target_groups("tip:ctgA:site123_R") == ("tip", "ctgA")
    assert target_groups("site123_R") == ("tip", "")


def _xsample_world(seed):
    """Host contig H with a 20 kb insertion X behind 15000 (only in some cells). Own reads cover the junction and
    X[:6000]; source A carries the strain (60 host reads) AND reads deep into X; source B has X reads but only 5
    host reads (fails the strain test); source A also holds a read named like an own read."""
    rng = random.Random(seed)
    H = _rand(30000, rng); X = _rand(20000, rng)
    hap = H[:15000] + X + H[15000:]
    own = {f"own{i}": hap[13000 + i * 400:13000 + i * 400 + 6000] for i in range(6)}   # junction to X[~6000]
    own.update({f"ownhost{i}": H[i * 1000:i * 1000 + 4000] for i in range(10)})
    own["shared_name"] = H[20000:24000]
    A = {f"A_host{i}": H[(i * 450) % 26000:(i * 450) % 26000 + 3000] for i in range(60)}
    A["A_far"] = X[4000:10000]            # overlaps the tip target X[:5000] by 1 kb, reaches X[10000]
    A["A_far2"] = X[9000:15000]           # reaches nothing of the first targets
    A["shared_name"] = X[3500:9500]       # collides with an own read name
    B = {f"B_host{i}": H[i * 3000:i * 3000 + 3000] for i in range(5)}
    B["B_far"] = X[4200:10200]
    return H, X, own, A, B


def _targets(path, H, X, extra=()):
    with open(path, "w") as fh:
        fh.write(f">host:g1\n{H}\n")
        fh.write(f">tip:g1:site15000_R flank=5000 tipside=R\n{H[10000:15000] + X[:5000]}\n")
        for name, s in extra:
            fh.write(f">{name}\n{s}\n")
    return path


def test_add_sources_recruits_foreign_reads_with_provenance(tmp_path):
    H, X, own, A, B = _xsample_world(41)
    fa, fb = str(tmp_path / "A.fq.gz"), str(tmp_path / "B.fq.gz")
    _write_fastq_gz(fa, A); _write_fastq_gz(fb, B)
    pool = ReadPool.from_dict(own, str(tmp_path / "pool"), sample="S0")
    tfa = _targets(str(tmp_path / "targets.fa"), H, X)
    res = pool.add_sources([("A", fa), ("B", fb)], tfa, workdir=str(tmp_path / "fw"), n_threads=2)
    assert res["A"]["groups"]["g1"]["passed"] and res["A"]["kept"] >= 2
    assert not res["B"]["groups"]["g1"]["passed"] and res["B"]["kept"] == 0
    assert "strain" in res["B"]["groups"]["g1"]["reason"]
    # a read present only in source A is recruited from the novel part, and get() returns it
    got = dict(pool.recruit(X[5000:10000]))
    assert "A_far" in got and not any(r.startswith("B") for r in got)
    assert pool.get(["A_far"])["A_far"] == A["A_far"]
    assert pool.sample_of("A_far") == "A" and not pool.own("A_far")
    # the colliding name is renamed, the own read keeps its name and its sequence
    assert pool.get(["shared_name"])["shared_name"] == own["shared_name"] and pool.own("shared_name")
    assert pool.get(["A|shared_name"])["A|shared_name"] == A["shared_name"]
    assert pool.sample_of("A|shared_name") == "A"
    # reads that touch only host sequence (host target, or a tip target's flank) are not kept: they could only
    # ever vote, never extend
    assert not any(pool.sample_of(f"A_host{i}") == "A" for i in range(60))
    # the brake window is a property of the sample's own reads
    assert pool.length_quantile(1.0) == max(len(v) for v in own.values())
    st = pool.stats()
    assert st["foreign_reads"] == res["A"]["kept"] and st["sources"] == 2
    assert st["source_hits"]["A"] >= st["foreign_reads"] and st["source_kept"]["B"] == 0
    assert st["screen_seconds"] >= 0
    # own reads are still recruited first at equal footing: merge is best first over both indexes
    mixed = pool.recruit(X[:5000])
    assert [m for _, m in mixed] == sorted([m for _, m in mixed], reverse=True)
    assert any(pool.own(r) for r, _ in mixed) and any(not pool.own(r) for r, _ in mixed)


def test_add_sources_is_incremental(tmp_path):
    H, X, own, A, B = _xsample_world(42)
    fa = str(tmp_path / "A.fq.gz"); _write_fastq_gz(fa, A)
    pool = ReadPool.from_dict(own, str(tmp_path / "pool"))
    wd = str(tmp_path / "fw")
    tfa = _targets(str(tmp_path / "t1.fa"), H, X)
    pool.add_sources([("A", fa)], tfa, workdir=wd, n_threads=2)
    n1 = pool.stats()["foreign_reads"]
    again = pool.add_sources([("A", fa)], tfa, workdir=wd, n_threads=2)             # same targets: no stream
    assert again["A"]["passes"] == 1 and pool.stats()["foreign_reads"] == n1
    t2 = _targets(str(tmp_path / "t2.fa"), H, X, extra=[("tip:g1:grown", X[8000:13000])])
    more = pool.add_sources([("A", fa)], t2, workdir=wd, n_threads=2)              # only the new tip streams
    assert more["A"]["passes"] == 2 and more["A"]["new_targets"] == 1
    assert pool.sample_of("A_far2") == "A"
    names = [l[1:].split()[0] for l in open(os.path.join(wd, "foreign.fa")) if l.startswith(">")]
    assert len(names) == len(set(names)) and "A_far" in names                       # nothing appended twice
    # a fresh pool on the same workdir picks the state up: the same targets do not stream again
    pool2 = ReadPool.from_dict(own, str(tmp_path / "pool2"))
    r = pool2.add_sources([("A", fa)], t2, workdir=wd, n_threads=2)
    assert r["A"]["passes"] == 2 and pool2.sample_of("A_far2") == "A"
    with pytest.raises(ValueError):
        pool.add_sources([("own", fa)], t2, workdir=wd)                             # the own sample is no source


def test_add_sources_low_mem(tmp_path):
    H, X, own, A, B = _xsample_world(43)
    fa = str(tmp_path / "A.fq.gz"); _write_fastq_gz(fa, A)
    pool = ReadPool.from_dict(own, str(tmp_path / "pool"), low_mem=True)
    pool.prime([X[:5000]])
    pool.add_sources([("A", fa)], _targets(str(tmp_path / "t.fa"), H, X), workdir=str(tmp_path / "fw"), n_threads=2)
    got = dict(pool.recruit(X[5000:10000]))
    assert "A_far" in got and pool.get(["A_far"])["A_far"] == A["A_far"]


def test_screen_source_and_add_foreign_fasta(tmp_path):
    """The batch path: screen_source writes <sample>.fa (+ summary) once for a whole batch of targets; a per-contig
    run loads the pre-screened FASTA, optionally only the reads of its own target group."""
    H, X, own, A, B = _xsample_world(44)
    fa = str(tmp_path / "A.fq.gz"); _write_fastq_gz(fa, A)
    H2 = _rand(30000, random.Random(5)); X2 = _rand(8000, random.Random(6))
    A2 = {f"A2_host{i}": H2[i * 400:i * 400 + 3000] for i in range(60)}
    A2["A2_far"] = X2[2000:7000]
    allA = dict(A); allA.update(A2)
    _write_fastq_gz(fa, allA)
    tfa = _targets(str(tmp_path / "t.fa"), H, X,
                   extra=[("host:g2", H2), ("tip:g2:s1_R novel=5000-8000", H2[5000:10000] + X2[:3000])])
    out = str(tmp_path / "hits")
    summ = screen_source("A", fa, tfa, out, n_threads=2)
    assert summ["groups"]["g1"]["passed"] and summ["groups"]["g2"]["passed"]
    assert os.path.exists(os.path.join(out, "A.fa")) and os.path.exists(os.path.join(out, "A.paf.summary"))
    heads = {l[1:].split()[0]: l.split("groups=")[1].strip() for l in open(os.path.join(out, "A.fa")) if l.startswith(">")}
    assert heads["A_far"] == "g1" and heads["A2_far"] == "g2"
    pool = ReadPool.from_dict(own, str(tmp_path / "pool"))
    n = pool.add_foreign_fasta("A", os.path.join(out, "A.fa"), groups=["g2"], workdir=str(tmp_path / "fw"))
    assert n == 1 and pool.sample_of("A2_far") == "A" and pool.sample_of("A_far") == pool.sample
    assert "A2_far" in dict(pool.recruit(X2[3000:7000]))
    assert pool.add_foreign_fasta("A", os.path.join(out, "A.fa"), groups=["g2"], workdir=str(tmp_path / "fw")) == 0


@pytest.mark.parametrize("method", ["pysam", "seqkit", "pigz", None])
def test_screen_source_fetch_methods_agree(tmp_path, method):
    if method in ("seqkit", "pigz") and not shutil.which(method):
        pytest.skip(f"{method} not on PATH")
    H, X, own, A, B = _xsample_world(45)
    fa = str(tmp_path / "A.fq.gz"); _write_fastq_gz(fa, A)
    tfa = _targets(str(tmp_path / "t.fa"), H, X)
    summ = screen_source("A", fa, tfa, str(tmp_path / str(method)), n_threads=2, fetch=method)
    recs = {l.split()[0][1:] for l in open(str(tmp_path / str(method) / "A.fa")) if l.startswith(">")}
    assert summ["fetch"] == (method or ("pigz" if shutil.which("pigz") else "pysam")) and summ["kept"] == len(recs)
    assert recs == {"A_far", "shared_name"}             # exactly the reads reaching into X[:5000] by >= 200 bp


def test_screen_keeps_a_read_whose_host_part_outscores_its_tip(tmp_path):
    """The host targets and the tip flanks sit in ONE minimap2 index. A read with 15 kb of host and 2 kb of novel
    sequence behind a short (800 bp) tail scores higher on the host target, and with --secondary=no its tip
    alignment is a dropped secondary: exactly the read that reaches past the tip end is lost. All chains (-P, the
    pool index's own rule) keep it."""
    rng = random.Random(7)
    H = _rand(30000, rng); X = _rand(20000, rng)
    tfa = str(tmp_path / "t.fa")
    with open(tfa, "w") as fh:
        fh.write(f">host:g\n{H}\n>tip:g:s flank=5000 tipside=R\n{H[10000:15000] + X[:800]}\n")
    reads = {f"h{i}": H[i * 450:i * 450 + 3000] for i in range(60)}
    reads["cross"] = H[0:15000] + X[:2000]
    fq = str(tmp_path / "s.fq.gz"); _write_fastq_gz(fq, reads)
    summ = screen_source("S", fq, tfa, str(tmp_path / "out"), n_threads=2)
    recs = {l.split()[0][1:] for l in open(str(tmp_path / "out" / "S.fa")) if l.startswith(">")}
    assert summ["groups"]["g"]["passed"] and recs == {"cross"}


@pytest.mark.parametrize("method", ["pysam", "seqkit"])
def test_screen_source_reads_a_wrapped_fasta_source(tmp_path, method):
    """A source may be another sample's pool.fa or any wrapped FASTA, not only a 4-line fastq."""
    if method == "seqkit" and not shutil.which("seqkit"):
        pytest.skip("seqkit not on PATH")
    H, X, own, A, B = _xsample_world(46)
    src = str(tmp_path / "A.fa")
    with open(src, "w") as fh:
        for k, v in A.items():
            fh.write(f">{k}\n" + "".join(v[i:i + 60] + "\n" for i in range(0, len(v), 60)))
    summ = screen_source("A", src, _targets(str(tmp_path / "t.fa"), H, X), str(tmp_path / "o"), n_threads=2,
                         fetch=method)
    got = {r.name: r.sequence for r in pysam_fastx(str(tmp_path / "o" / "A.fa"))}
    assert summ["kept"] == 2 and got["A_far"] == A["A_far"]


def pysam_fastx(path):
    import pysam
    with pysam.FastxFile(path) as fh:
        return list(fh)


def test_a_failed_strain_test_stays_failed_on_later_passes(tmp_path):
    H, X, own, A, B = _xsample_world(47)
    fb = str(tmp_path / "B.fq.gz"); _write_fastq_gz(fb, B)
    pool = ReadPool.from_dict(own, str(tmp_path / "pool"))
    wd = str(tmp_path / "fw")
    pool.add_sources([("B", fb)], _targets(str(tmp_path / "t1.fa"), H, X), workdir=wd, n_threads=2)
    t2 = _targets(str(tmp_path / "t2.fa"), H, X, extra=[("tip:g1:grown", X[4000:9000])])
    r = pool.add_sources([("B", fb)], t2, workdir=wd, n_threads=2)
    g = r["B"]["groups"]["g1"]
    assert r["B"]["new_targets"] == 1 and not g["passed"] and g["strain_reads"] == 5
    assert g["reason"].startswith("strain not carried") and r["B"]["kept"] == 0
    assert pool.sample_of("B_far") == pool.sample                                  # never loaded


def test_a_tip_without_host_evidence_streams_again_when_the_host_arrives(tmp_path):
    H, X, own, A, B = _xsample_world(48)
    fa = str(tmp_path / "A.fq.gz"); _write_fastq_gz(fa, A)
    pool = ReadPool.from_dict(own, str(tmp_path / "pool"))
    wd = str(tmp_path / "fw")
    tips = str(tmp_path / "tips.fa")
    with open(tips, "w") as fh:
        fh.write(f">tip:g1:site15000_R flank=5000 tipside=R\n{H[10000:15000] + X[:5000]}\n")
    r = pool.add_sources([("A", fa)], tips, workdir=wd, n_threads=2)
    assert r["A"]["kept"] == 0 and r["A"]["groups"]["g1"]["reason"].startswith("no host target")
    r = pool.add_sources([("A", fa)], _targets(str(tmp_path / "t.fa"), H, X), workdir=wd, n_threads=2)
    assert r["A"]["new_targets"] == 2 and r["A"]["groups"]["g1"]["passed"] and pool.sample_of("A_far") == "A"


def test_a_crash_while_loading_screened_reads_leaves_the_targets_unscreened(tmp_path, monkeypatch):
    """Review M5: add_sources saved the targets as screened (screened.json) BEFORE add_foreign_fasta appended their
    reads to foreign.fa; a kill in between (cgroup OOM) left targets marked screened with no reads, and a rerun in
    the same workdir streamed nothing: the sites stayed open, silently. The state is saved after the reads are in
    the store, so after such a crash the rerun streams the targets again and gets the reads."""
    H, X, own, A, B = _xsample_world(43)
    fa = str(tmp_path / "A.fq.gz"); _write_fastq_gz(fa, A)
    wd = str(tmp_path / "fw")
    tfa = _targets(str(tmp_path / "t1.fa"), H, X)
    pool = ReadPool.from_dict(own, str(tmp_path / "pool"), sample="S0")

    def killed(*a, **k):
        raise KeyboardInterrupt("killed while loading")
    monkeypatch.setattr(ReadPool, "add_foreign_fasta", killed)
    with pytest.raises(KeyboardInterrupt):
        pool.add_sources([("A", fa)], tfa, workdir=wd, n_threads=2)
    monkeypatch.undo()
    pool2 = ReadPool.from_dict(own, str(tmp_path / "pool2"), sample="S0")
    r = pool2.add_sources([("A", fa)], tfa, workdir=wd, n_threads=2)
    assert r["A"]["new_targets"] > 0 and r["A"]["kept"] >= 2 and pool2.sample_of("A_far") == "A", r["A"]


def test_a_hit_cap_never_lets_foreign_reads_displace_own_reads(tmp_path):
    """Review L7: recruit() merged own and foreign hits by matching bases and applied `max_hits` after the merge, so a
    non-zero cap let longer foreign matches push own candidates out. The cap now holds the own hits first; foreign
    hits fill what room is left (max_hits 0 / None, the default: every hit, unchanged)."""
    H, X, own, A, B = _xsample_world(44)
    pool = ReadPool.from_dict(own, str(tmp_path / "pool"), sample="S0")
    fa = tmp_path / "A.fa"
    fa.write_text("".join(f">F{k}\n{X[:6000] if k % 2 else X[:7000]}\n" for k in range(6)))   # long X[:6-7 kb] reads
    pool.add_foreign_fasta("A", str(fa))
    tip = X[:5000]
    every = pool.recruit(tip)
    n_own = sum(1 for r, _ in every if pool.own(r))
    assert n_own >= 2 and any(not pool.own(r) for r, _ in every)
    capped = pool.recruit(tip, max_hits=n_own)
    assert [r for r, _ in capped] == [r for r, _ in every if pool.own(r)][:n_own], capped


def test_a_truncated_source_fastq_fails_loudly(tmp_path):
    """Review L3: the pigz fetch parsed the FASTQ four lines at a time with bare next(); a truncated record raised a
    StopIteration (which a generator caller swallows) instead of an error naming the file."""
    from finddel.pool import _fetch_reads
    import shutil
    if not shutil.which("pigz"):
        pytest.skip("pigz not installed")
    import gzip
    p = tmp_path / "t.fq.gz"
    with gzip.open(p, "wt") as fh:
        fh.write("@r1\nACGT\n+\nIIII\n@r2\nACGTACGT\n")       # r2 truncated after its sequence
    with pytest.raises(RuntimeError, match="truncated"):
        _fetch_reads(str(p), {"r2"}, str(tmp_path / "o.fa"), {"r2": "groups=g"}, 1, 2, "pigz")


# ------------------------------------------------------------------ M145 in read form (2026-11-04)
def _ctx_case(seed=1451, n_mol=3, other_sites=0, reads_per_site=2, circle_reads=0):
    """A host with an element E inserted (the joined molecule hostA + E + hostB) and its reads; `other_sites` other
    places of E in the metagenome (each between its own flanks C + E + D, `reads_per_site` reads); `circle_reads`
    reads of E's circular form (end -> start). The two walks meet inside E: R tail = E[:1100], L tail = E[600:],
    overlap E[600:1100]."""
    import random
    rng = random.Random(seed)
    r = lambda n: "".join(rng.choice("ACGT") for _ in range(n))
    hostA, hostB, E = r(6000), r(6000), r(1600)
    mol = hostA + E + hostB
    reads = {f"mol{i}": mol[st:st + 5000] for i, st in enumerate(range(2000, 7000, 1500))}
    reads = {k: v for k, v in list(reads.items())[:n_mol]}
    for k in range(other_sites):
        C, D = r(2000), r(2000)
        for j in range(reads_per_site):
            reads[f"site{k}_{j}"] = C[j * 100:] + E + D[:2000 - j * 100]
    ring = E + E
    for j in range(circle_reads):
        reads[f"circ{j}"] = ring[700 + j * 150:700 + j * 150 + 1600]      # E's end, then E's start
    return hostA, hostB, E, reads


def test_an_overlap_carried_by_reads_of_two_other_contexts_is_shared():
    """M145 (susan 2256_C 451295, 2678_C 983293, 543_C 1484906: two one-read walks met inside an element with copies
    elsewhere). Reads of the joined molecule alone: the overlap names one molecule. ONE other place of the element
    (two reads of it): still one context, not shared (as one assembled copy did not refuse: a relative's site, a
    foreign dimer). TWO other places (one read each): the element's end is followed by two other sequences, shared
    (the read form of ">= 2 copies"). A reverse-complemented foreign read counts the same."""
    from finddel.pool import overlap_is_shared
    from finddel.bridge import bridge_tails
    hostA, hostB, E, own = _ctx_case()
    br = bridge_tails({"r": E[:1100]}, {"l": E[600:]}, min_overlap=300, min_identity=0.98)
    assert br is not None and br.overlap == 500 and br.r_start == 600 and br.seq == E
    args = (br.seq, br.r_start, br.r_start + br.overlap, hostA, hostB)
    assert overlap_is_shared(own, *args) is False
    assert overlap_is_shared(_ctx_case(other_sites=1, reads_per_site=3)[3], *args) is False
    two = _ctx_case(other_sites=2, reads_per_site=1)[3]
    assert overlap_is_shared(two, *args) is True
    rc = lambda x: x.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    two_rc = {k: (rc(v) if k.startswith("site1") else v) for k, v in two.items()}
    assert overlap_is_shared(two_rc, *args) is True


def _strain_copy(read, E, rng, rate=0.05, deletion=20):
    """The same read of another place as a related strain reads it: both flanks mutated at `rate` substitutions per
    base plus one `deletion`-bp deletion 300 bp from the element (the element itself untouched)."""
    i = read.find(E)
    assert i >= 0
    def mut(flank, from_end):
        out = list(flank)
        for k in range(len(out)):
            if rng.random() < rate:
                out[k] = rng.choice([b for b in "ACGT" if b != out[k]])
        cut = len(out) - 300 - deletion if from_end else 300
        if 0 <= cut and cut + deletion <= len(out):
            del out[cut:cut + deletion]
        return "".join(out)
    return mut(read[:i], True) + E + mut(read[i + len(E):], False)


def test_the_same_place_in_two_strains_is_one_context():
    """sau_mix_r1_F1_bg0_s2 808646 (full_8638d2e, 2026-11-04): the inserted 20 kb came from a relative in the
    mixture, and the pool held that locus in two strains whose flanks differ by 6-7 % (a 98 % ANI pair); at an
    identity bound of 0.95 the two strains were two contexts and the true closure was refused as a repeat copy. A
    context is a place: continuations within 20 % edits per base are one context (`_same_context`), so one other
    place read by two strains refuses nothing, while two unrelated places (random flanks, ~50 % edits) still do."""
    from finddel.pool import overlap_is_shared
    hostA, hostB, E, reads = _ctx_case(other_sites=1, reads_per_site=2)
    rng = random.Random(7)
    reads.update({"strain2_" + k: _strain_copy(v, E, rng) for k, v in list(reads.items()) if k.startswith("site0")})
    args = (E, 600, 1100, hostA, hostB)
    assert overlap_is_shared(reads, *args) is False
    assert overlap_is_shared(reads, *args, context_identity=0.95) is True      # the bound that lost 808646
    _, _, _, two = _ctx_case(other_sites=2, reads_per_site=1)
    assert overlap_is_shared(two, *args) is True


def test_the_elements_circular_form_is_not_another_context():
    """stress_prophage / stress_circle (2026-11-04): a read of the excised, replicating circle reads the element's end
    followed by its start; it clips at the element's edges like a read of another place, but its continuation is the
    element itself. Judged by the element's own circular junction (last 1.5 kb + first 1.5 kb): a read crossing the
    join is the circle, not another context, however many such reads there are."""
    from finddel.pool import overlap_is_shared
    hostA, hostB, E, reads = _ctx_case(circle_reads=6)
    assert overlap_is_shared(reads, E, 600, 1100, hostA, hostB) is False
    _, _, _, mixed = _ctx_case(circle_reads=6, other_sites=2, reads_per_site=1)
    assert overlap_is_shared(mixed, E, 600, 1100, hostA, hostB) is True


def test_without_a_host_flank_a_side_cannot_be_judged():
    """A read stopping at the window's end says nothing: without a host flank of >= 200 bp on a side, alignments
    ending at that side's material boundary are not another context (no flanks at all: never shared)."""
    from finddel.pool import overlap_is_shared
    hostA, hostB, E, reads = _ctx_case(other_sites=3, reads_per_site=1)
    assert overlap_is_shared(reads, E, 600, 1100, "", "") is False
    assert overlap_is_shared(reads, E, 600, 1100, hostA, "") is True       # the left boundary alone decides
    assert overlap_is_shared(reads, E, 600, 1100, hostA[-100:], "") is False


def test_the_context_test_recruits_from_a_read_pool_and_caches(tmp_path):
    """The same answers through a ReadPool (recruit + get) as through a dict, and the second ask is cached."""
    from finddel.pool import ReadPool, overlap_is_shared
    hostA, hostB, E, reads = _ctx_case(other_sites=2, reads_per_site=2)
    pool = ReadPool.from_dict(reads, str(tmp_path / "p"), n_threads=1)
    assert overlap_is_shared(pool, E, 600, 1100, hostA, hostB) is True
    assert overlap_is_shared(pool, E, 600, 1100, hostA, hostB) is True and len(pool._context_cache) == 1
    _, _, _, own = _ctx_case()
    pool2 = ReadPool.from_dict(own, str(tmp_path / "q"), n_threads=1)
    assert overlap_is_shared(pool2, E, 600, 1100, hostA, hostB) is False


def test_from_fastq_reuses_the_pool_directory_built_from_the_same_fastq(tmp_path):
    """The pool directory is a cache of the fastq (2026-11-04: big-events, extend, refine and vcf all pass the same
    `--pool-fastq --workdir`): the second build from the same file keeps pool.fa and its index; another fastq (or a
    changed one) rebuilds them."""
    import os, time
    from finddel.pool import ReadPool
    rng = random.Random(3)
    fq = tmp_path / "reads.fq"
    fq.write_text("".join(f"@r{i}\n{''.join(rng.choice('ACGT') for _ in range(1500))}\n+\n{'~' * 1500}\n" for i in range(5)))
    wd = str(tmp_path / "pool")
    p1 = ReadPool.from_fastq(str(fq), wd, n_threads=1)
    m_fa, m_mmi = os.path.getmtime(wd + "/pool.fa"), os.path.getmtime(wd + "/pool.fa.mmi")
    time.sleep(1.1)
    p2 = ReadPool.from_fastq(str(fq), wd, n_threads=1)
    assert p2.n == p1.n == 5
    assert os.path.getmtime(wd + "/pool.fa") == m_fa and os.path.getmtime(wd + "/pool.fa.mmi") == m_mmi
    fq2 = tmp_path / "reads2.fq"
    fq2.write_text(fq.read_text() + f"@r9\n{'ACGT' * 400}\n+\n{'~' * 1600}\n")
    p3 = ReadPool.from_fastq(str(fq2), wd, n_threads=1)
    assert p3.n == 6 and os.path.getmtime(wd + "/pool.fa") > m_fa


def test_end_primer_is_detected_and_trimmed_only_when_asked(tmp_path):
    """2026-11-15 (hotspring_1, a SMART-amplified library): every read carries the primer at both ends, and a read
    whose end is primer overlaps no other read end to end. The primer is found from the read ends; the pool built
    with `end_trim` holds the reads without it; a pool built without it is byte-identical to before."""
    from finddel.pool import detect_end_primer
    rng = random.Random(77)
    primer = "AAGCAGTGGTATCAACGCAGAGTACT"
    genome = _rand(60000, rng)
    plain, amplified = {}, {}
    for i in range(120):
        L = rng.randint(3000, 6000); s = rng.randrange(0, 60000 - L)
        r = genome[s:s + L] if i % 2 else revcomp(genome[s:s + L])
        plain[f"r{i}"] = r
        amplified[f"r{i}"] = primer + r + revcomp(primer)
    fq_plain, fq_amp = str(tmp_path / "plain.fq.gz"), str(tmp_path / "amp.fq.gz")
    _write_fastq_gz(fq_plain, plain); _write_fastq_gz(fq_amp, amplified)
    assert detect_end_primer(fq_plain)[:2] == (0, "")
    trim, found, share = detect_end_primer(fq_amp)
    assert found.startswith(primer) and len(primer) + 4 <= trim <= len(primer) + 8 and share > 0.9
    ReadPool.from_fastq(fq_amp, str(tmp_path / "untrimmed"))
    assert open(str(tmp_path / "untrimmed" / "pool.fa")).read() == "".join(f">{k}\n{v}\n" for k, v in amplified.items())
    assert "end_trim" not in open(str(tmp_path / "untrimmed" / "pool.source")).read()
    pool = ReadPool.from_fastq(fq_amp, str(tmp_path / "trimmed"), end_trim=trim)
    cut = trim - len(primer)
    assert all(pool.fa.fetch(k) == plain[k][cut:len(plain[k]) - cut] for k in plain)
    assert f"end_trim={trim}" in open(str(tmp_path / "trimmed" / "pool.source")).read()
    # the stamp names the cut: the same directory asked for another cut is rebuilt, the same cut is reused
    again = ReadPool.from_fastq(fq_amp, str(tmp_path / "trimmed"), end_trim=trim)
    assert again.n == pool.n
    other = ReadPool.from_fastq(fq_amp, str(tmp_path / "trimmed"), end_trim=0)
    assert other.fa.fetch("r0") == amplified["r0"]


def _small_pool_reads(seed=5):
    rng = random.Random(seed)
    ins = _rand(20000, rng)
    reads = {f"rel{i}": ins[s:s + 8000] for i, s in enumerate(range(0, 12000, 1500))}
    reads.update({f"decoy{i}": _rand(8000, rng) for i in range(20)})
    return ins, reads


def test_an_empty_index_left_by_a_killed_build_is_rebuilt_not_used(tmp_path):
    """humangut_1 2026-11-16: the OOM-killed pool build left a 0-byte pool.fa.mmi newer than pool.fa; mappy loads it
    as an index of no sequence, on which every recruit finds nothing. It must be rebuilt."""
    import mappy
    ins, reads = _small_pool_reads()
    pool = ReadPool.from_dict(reads, str(tmp_path / "pool"))
    fasta = pool.fasta
    mmi = fasta + ".mmi"
    open(mmi, "w").close()                                    # the killed build's leftover, newer than the fasta
    os.utime(mmi, (os.path.getmtime(fasta) + 10,) * 2)
    assert mappy.Aligner(fn_idx_in=mmi, preset="map-hifi").n_seq == 0   # the mechanism: a truthy empty index
    again = ReadPool(fasta)
    assert again.idx.n_seq == len(reads)
    assert os.path.getsize(mmi) > 0
    got = {rid for rid, _ in again.recruit(ins[:5000])}
    assert got and all(g.startswith("rel") for g in got)


def test_the_index_reaches_its_cache_name_only_when_complete(tmp_path, monkeypatch):
    """The build writes to a temporary name: while it runs, and when it dies, pool.fa.mmi does not exist."""
    import finddel.pool as fp
    _, reads = _small_pool_reads()
    pool = ReadPool.from_dict(reads, str(tmp_path / "pool"))
    fasta = str(tmp_path / "pool" / "pool.fa")
    mmi = fasta + ".mmi"
    os.remove(mmi)
    real = fp.mappy.Aligner
    seen = {}

    def dying(*a, **kw):
        if kw.get("fn_idx_out"):
            seen["out"] = kw["fn_idx_out"]
            open(kw["fn_idx_out"], "w").close()               # minimap2 opens its output when the build starts
            seen["final_name_during_build"] = os.path.exists(mmi)
            raise MemoryError("killed mid-build")
        return real(*a, **kw)
    monkeypatch.setattr(fp.mappy, "Aligner", dying)
    with pytest.raises(MemoryError):
        fp.load_or_build_index(fasta)
    assert seen["out"] != mmi and not seen["final_name_during_build"]
    assert not os.path.exists(mmi) and not os.path.exists(seen["out"])
    monkeypatch.setattr(fp.mappy, "Aligner", real)
    idx = fp.load_or_build_index(fasta)
    assert idx.n_seq == len(reads) and os.path.getsize(mmi) > 0
    assert [f for f in os.listdir(tmp_path / "pool") if ".tmp." in f] == []
