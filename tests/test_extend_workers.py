"""The speed round of 2026-12-06 (branch dev_speed): the same answers, asked fewer times or side by side.

- `finddel extend` makes its walks in forked workers (cli._walks_in_workers), the closure's pool questions with them
  (`_pre_closure`), and the parent writes every row in the order of its own loop: one process and three write the
  same table and the same FASTA.
- `extend._choose_agreeing` asks the reads best first and stops at the first one the others corroborate.
- `ReadPool.get` keeps the pool's own reads once fetched; `pool.preload_index` holds the whole-pool index for the
  stages `finddel run` forks.
- A forked worker reads the pool through a file offset of its own and keeps the handle's index
  (`pool.own_file_offset`): loading the index again cost 4.9 GB and 53 s per worker on a pool of 17.3 million reads.
"""
import multiprocessing
import random

import pandas as pd

from finddel import cli, extend, pool as pool_mod
from finddel.candidates import big_events
from finddel.cli import main
from finddel.extend import Overhang, _choose, _choose_agreeing, _overhang_agrees
from finddel.signals import CLIP_L, CLIP_R, Signal, write_signals_tsv


def _seq(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def test_walks_in_workers_write_what_one_process_writes(tmp_path, monkeypatch):
    # three 13 kb insertions, each longer than its clipped tails together (4 kb per side): big-events writes three
    # pair rows and extend walks each through the pool's carrier reads until the two sides meet
    import pysam
    rng = random.Random(7)
    genome = _seq(rng, 200000)
    ref = tmp_path / "ref.fa"
    ref.write_text(">c1\n" + "\n".join(genome[i:i + 80] for i in range(0, len(genome), 80)) + "\n")
    pysam.faidx(str(ref))
    sig, reads, sizes = [], {"decoy": _seq(rng, 1200)}, []
    for k, A in enumerate((40000, 100000, 160000)):
        V = _seq(rng, 13000 + 300 * k)
        sizes.append(len(V))
        carrier = genome[:A] + V + genome[A:]
        reads.update({f"s{k}_{i}": carrier[st:st + 8000] for i, st in enumerate(range(A - 6000, A + len(V) + 500, 2500))})
        for i in range(2):
            sig.append(Signal("c1", A, CLIP_R, 4000 - 200 * i, f"s{k}r{i}", "+", 60, end=None, clip_seq=V[:4000 - 200 * i], identity=0.999))
            sig.append(Signal("c1", A + 1, CLIP_L, 4000 - 200 * i, f"s{k}l{i}", "+", 60, end=None, clip_seq=V[-(4000 - 200 * i):], identity=0.999))
    tsv = tmp_path / "sig.tsv"
    write_signals_tsv(sig, str(tsv), with_seq=True)
    cand = big_events(pd.read_csv(tsv, sep="\t"), {"c1": 200000}, min_size=1000, min_support=1, min_clip=1000,
                      min_clip_support=1, signals_tsv=str(tsv), ref_fasta=str(ref), fasta_out=str(tmp_path / "ins.fa"))
    cand.to_csv(tmp_path / "cand.tsv", sep="\t", index=False)
    fq = tmp_path / "pool.fa"
    fq.write_text("".join(f">{k}\n{v}\n" for k, v in reads.items()))
    calls = []
    real = cli._walks_in_workers
    monkeypatch.setattr(cli, "_walks_in_workers", lambda *a_, **k_: calls.append(len(a_[5]) + len(a_[6])) or real(*a_, **k_))
    text = {}
    for t in (1, 3):
        d = tmp_path / f"t{t}"
        d.mkdir()
        assert main(["extend", str(tmp_path / "cand.tsv"), str(tsv), "--seeds-fasta", str(tmp_path / "ins.fa"),
                     "--bam", str(tmp_path / "unused.bam"), "--ref", str(ref), "--pool-fastq", str(fq),
                     "--workdir", str(d / "pool"), "--min-support", "1", "--depth-ratio", "0", "--max-rounds", "12",
                     "--threads", str(t), "--fasta", str(d / "ext.fa"), "-o", str(d / "ext.tsv")]) == 0
        text[t] = ((d / "ext.tsv").read_text(), (d / "ext.fa").read_text(),
                   sorted((d / "ext.recruited.tsv").read_text().splitlines()))
    assert calls == [3]                                    # one thread: no worker; three threads: the three walks
    assert text[1] == text[3]
    out = pd.read_csv(tmp_path / "t3" / "ext.tsv", sep="\t")
    assert sorted(int(x) for x in out[out.type == "INS"]["size"]) == sizes     # every walk closed, in a worker


def _eager(overhangs, min_identity):
    """`_choose_agreeing` as it was written before 2026-12-06: every read asked, then the choice."""
    ok = [o for o in overhangs if _overhang_agrees(o, overhangs, min_identity)]
    return _choose(ok) if ok else _choose(overhangs)


def _mutated(rng, s, rate):
    return "".join(rng.choice("ACGT") if rng.random() < rate else b for b in s)


def test_the_first_agreeing_read_in_choice_order_is_the_choice():
    rng = random.Random(3)
    truth = _seq(rng, 3000)
    for trial in range(30):
        ov = []
        for k in range(rng.randint(1, 7)):
            bad = rng.random() < 0.4                          # a read whose overhang the others contradict
            seq = _mutated(rng, truth[:rng.randint(400, 3000)], 0.05 if bad else 0.0)
            ov.append(Overhang(f"r{k}", seq, rng.choice([0.995, 0.999, 1.0]), rng.choice([1000, 2000]),
                               rng.random() < 0.5, True))
        assert _choose_agreeing(ov, 0.99) is _eager(ov, 0.99), trial
    worst = [Overhang(f"w{k}", _seq(rng, 800), 1.0, 1000, True, True) for k in range(3)]   # nobody agrees: plain choice
    assert _choose_agreeing(worst, 0.99) is _choose(worst)


def test_the_pool_keeps_its_own_reads_and_holds_a_preloaded_index(tmp_path, monkeypatch):
    rng = random.Random(5)
    reads = {f"r{k}": _seq(rng, 1500) for k in range(6)}
    fa = tmp_path / "pool.fa"
    fa.write_text("".join(f">{k}\n{v}\n" for k, v in reads.items()))
    p = pool_mod.ReadPool(str(fa), n_threads=1)
    assert p.get(["r1", "r4"]) == {"r1": reads["r1"], "r4": reads["r4"]}
    assert p.get(["r4", "r0", "r4"]) == {"r4": reads["r4"], "r0": reads["r0"]}       # kept and fetched, one answer
    assert set(p._seq_cache) == {"r0", "r1", "r4"}
    monkeypatch.setattr(pool_mod, "SEQ_CACHE_BASES", 3200)                            # room for two reads
    assert p.get(reads) == reads and len(p._seq_cache) <= 2
    p.reopen()
    assert p.get(["r5"]) == {"r5": reads["r5"]}
    try:
        held = pool_mod.preload_index(str(fa), n_threads=1)
        assert pool_mod.load_or_build_index(str(fa)) is held                          # no second load
        assert pool_mod.ReadPool(str(fa), n_threads=1).idx is held
    finally:
        pool_mod._PRELOADED.clear()
    assert pool_mod.load_or_build_index(str(fa)) is not held


def _fetch_all(p, reads, seed, rounds, own_offset, out):
    """A forked reader: every read of the pool, `rounds` times in an order of its own; (handle kept, wrong reads)."""
    handle = p.fa
    if own_offset:
        p.reopen()
    rng, wrong = random.Random(seed), 0
    for _ in range(rounds):
        for rid in rng.sample(sorted(reads), len(reads)):
            try:
                wrong += p.fa.fetch(rid) != reads[rid]
            except Exception:                                 # a read cut short by another process's seek
                wrong += 1
    out.put((p.fa is handle, wrong))


def test_a_forked_reader_keeps_the_index_and_reads_through_an_offset_of_its_own(tmp_path):
    rng = random.Random(7)
    reads = {f"r{k}": _seq(rng, rng.randint(3000, 90000)) for k in range(60)}        # longer than the library's buffer
    fa = tmp_path / "pool.fa"
    fa.write_text("".join(f">{k}\n{v}\n" for k, v in reads.items()))
    p = pool_mod.ReadPool(str(fa), n_threads=1)
    assert p.fa.fetch("r30") == reads["r30"]                  # the handle's buffer holds a piece of the file at the fork
    ctx = multiprocessing.get_context("fork")
    out = ctx.Queue()
    kids = [ctx.Process(target=_fetch_all, args=(p, reads, seed, 20, True, out)) for seed in range(6)]
    for k in kids:
        k.start()
    got = [out.get(timeout=300) for _ in kids]
    for k in kids:
        k.join()
    assert got == [(True, 0)] * 6                             # the parent's handle and index, every read right
    assert all(p.fa.fetch(rid) == seq for rid, seq in reads.items())                  # the parent's offset was not moved
    assert pool_mod.own_file_offset(str(tmp_path / "absent.fa")) == 0
