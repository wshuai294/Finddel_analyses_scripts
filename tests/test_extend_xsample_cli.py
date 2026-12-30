"""Cross-sample recruitment through `finddel extend` (part C3 / C5, 2026-10-09): --foreign-hits (pre-screened
<sample>.fa), --pool-sources (live screening, batched over every unclosed walk's tip, --cross-sample-iterations), the
`cross_sample` column of extended.tsv and the `sample` column of recruited.tsv. Unit tests of the censuses (C4) are in
test_extend_xsample.py."""
import random

import pandas as pd

from finddel.cli import main
from finddel.signals import CLIP_L, CLIP_R, Signal, write_signals_tsv


def _seq(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def _xs_case(tmp_path, rng_seed=901):
    """An INS_PAIR at A with a 20 kb insert X. The sample's own reads carry only the two junctions (each reaching 500 bp
    into X beyond the 1.5 kb seeds); X's interior is covered only by another sample's reads, tiled every 1500 bp."""
    import pysam
    rng = random.Random(rng_seed)
    genome = _seq(rng, 120000)
    ref = tmp_path / "ref.fa"
    ref.write_text(">c1\n" + "\n".join(genome[i:i + 80] for i in range(0, len(genome), 80)) + "\n")
    pysam.faidx(str(ref))
    A = 50000
    X = _seq(rng, 20000)
    carrier = genome[:A] + X + genome[A:]
    own = {f"jr{i}": carrier[A - 6000 - 300 * i:A + 2000] for i in range(3)}
    own.update({f"jl{i}": carrier[A + len(X) - 2000:A + len(X) + 6000 + 300 * i] for i in range(3)})
    own["decoy"] = _seq(rng, 1200)
    foreign = {f"x{k}": X[st:st + 8000] for k, st in enumerate(range(1000, 13001, 1500))}
    names = ["rr0", "rr1", "ll0", "ll1"]
    rows = [dict(contig="c1", start=A, end=A, type="INS_PAIR", size=10000, ins_size=10000, support=4, support_l=2,
                 support_r=2, edge=0, id_median=0.999, id_min=0.998, id_max=1.0, reads=",".join(names),
                 status="breakpoints paired by tail overlap", paired_by="overlap", junction_r=A, junction_l=A + 1,
                 shared_free="", site_id="", allele="")]
    seeds = (f">c1:{A}-{A} INS_PAIR PARTIAL side=R allele=1/1 reads=2 len=1500 read=rr0 by=consensus\n{X[:1500]}\n"
             f">c1:{A}-{A} INS_PAIR PARTIAL side=L allele=1/1 reads=2 len=1500 read=ll0 by=consensus\n{X[-1500:]}\n")
    sig = []
    for k in range(2):
        n = 1500 - 100 * k
        sig.append(Signal("c1", A, CLIP_R, n, f"rr{k}", "+", 60, end=None, clip_seq=X[:n], identity=0.999))
        sig.append(Signal("c1", A + 1, CLIP_L, n, f"ll{k}", "+", 60, end=None, clip_seq=X[-n:], identity=0.999))
    pd.DataFrame(rows).to_csv(tmp_path / "cand.tsv", sep="\t", index=False)
    (tmp_path / "ins.fa").write_text(seeds)
    write_signals_tsv(sig, str(tmp_path / "sig.tsv"), with_seq=True)
    (tmp_path / "pool.fa").write_text("".join(f">{k}\n{v}\n" for k, v in own.items()))
    host = {f"h{i}": genome[st:st + 8000] for i, st in enumerate(range(0, 112000, 1800))}    # 63 host reads
    return genome, A, X, own, foreign, host


def _extend(tmp_path, *extra, tag="out"):
    out = tmp_path / f"{tag}.tsv"
    assert main(["extend", str(tmp_path / "cand.tsv"), str(tmp_path / "sig.tsv"), "--seeds-fasta", str(tmp_path / "ins.fa"),
                 "--bam", str(tmp_path / "unused.bam"), "--pool-fastq", str(tmp_path / "pool.fa"), "--min-support", "1",
                 "--ref", str(tmp_path / "ref.fa"), "--depth-ratio", "5", "--max-rounds", "30",
                 "--workdir", str(tmp_path / f"{tag}.pool"), "--fasta", str(tmp_path / f"{tag}.fa"), "-o", str(out),
                 *extra]) == 0
    return pd.read_csv(out, sep="\t"), tmp_path / f"{tag}.recruited.tsv"


def _write_fastq(path, reads):
    with open(path, "w") as fh:
        for k, v in reads.items():
            fh.write(f"@{k}\n{v}\n+\n{'I' * len(v)}\n")


def test_without_sources_the_site_stays_a_lower_bound_and_nothing_new_is_written(tmp_path):
    _xs_case(tmp_path)
    out, rec = _extend(tmp_path)
    assert len(out) == 1 and out.iloc[0]["type"] == "INS_PAIR", out[["type", "size", "status"]]
    assert "cross_sample" not in out.columns
    assert open(rec).readline().rstrip("\n").split("\t")[-1] == "source"      # recruited.tsv header unchanged
    vcf = tmp_path / "out.vcf"
    assert main(["vcf", str(tmp_path / "out.tsv"), "--ref", str(tmp_path / "ref.fa"), "--ins-fasta", str(tmp_path / "out.fa"),
                 "--min-support", "1", "-o", str(vcf)]) == 0
    assert "CROSS_SAMPLE" not in vcf.read_text()


def test_a_site_closes_with_pre_screened_foreign_reads_and_records_them(tmp_path):
    """--foreign-hits: the other sample's reads (bench/screen_sources.sh's <sample>.fa) join the pool; the walks
    cross X through them and close. The row says how many foreign reads of how many samples the walk used and how
    many own and how many other-sample reads cross the meeting window (here no own read: X's interior holds no read of
    this sample). Decision 3 (shuai, 2026-10-09): the foreign reads crossing the window count as closure reads, so
    the meeting is no WEAK_CLOSURE; recruited.tsv names each read's sample."""
    genome, A, X, own, foreign, _ = _xs_case(tmp_path)
    d = tmp_path / "hits"; d.mkdir()
    (d / "S2.fa").write_text("".join(f">{k}\n{v}\n" for k, v in foreign.items()))
    out, rec = _extend(tmp_path, "--foreign-hits", str(d), "--sample", "S1")
    ins = out[out["type"] == "INS"]
    assert len(ins) == 1 and abs(int(ins.iloc[0]["size"]) - len(X)) <= 2, out[["type", "size", "status"]]
    n, k, own_x, f_x = str(ins.iloc[0]["cross_sample"]).split(",")
    assert int(n) >= 2 and int(k) == 1 and int(own_x) == 0 and int(f_x) >= 2, ins.iloc[0]["cross_sample"]
    assert int(ins.iloc[0]["closure_reads"]) == int(own_x) + int(f_x), (ins.iloc[0]["closure_reads"], ins.iloc[0]["cross_sample"])
    vcf = tmp_path / "out.vcf"
    assert main(["vcf", str(tmp_path / "out.tsv"), "--ref", str(tmp_path / "ref.fa"), "--ins-fasta", str(tmp_path / "out.fa"),
                 "--min-support", "1", "-o", str(vcf)]) == 0
    text = vcf.read_text()
    assert "##INFO=<ID=CROSS_SAMPLE" in text
    rec_ = [l for l in text.splitlines() if not l.startswith("#") and "\tINS\t" not in l and "SVTYPE=INS" in l]
    assert len(rec_) == 1 and f"CROSS_SAMPLE={ins.iloc[0]['cross_sample']}" in rec_[0], rec_
    assert "WEAK_CLOSURE" not in rec_[0].split("\t")[6], rec_[0]
    r = pd.read_csv(rec, sep="\t")
    assert "sample" in r.columns
    assert set(r.loc[r["read"].isin(foreign), "sample"]) == {"S2"}
    assert set(r.loc[r["read"].isin(own), "sample"]) <= {"S1"}


def test_live_screening_iterates_over_the_grown_tips(tmp_path):
    """--pool-sources: the source fastq is streamed once per iteration past every unclosed walk's tip (plus the host
    contig for the strain test). Pass 1 sees only reads touching the seeds' tips: each walk grows into X but they do
    not meet (a lower bound with one iteration). Pass 2 streams the grown tips and the walks meet."""
    genome, A, X, own, foreign, host = _xs_case(tmp_path)
    _write_fastq(tmp_path / "S2.fq", {**host, **foreign})
    (tmp_path / "src.tsv").write_text(f"S2\t{tmp_path / 'S2.fq'}\n")
    out1, _ = _extend(tmp_path, "--pool-sources", str(tmp_path / "src.tsv"), "--cross-sample-iterations", "1", tag="it1")
    assert not (out1["type"] == "INS").any(), out1[["type", "size", "status"]]
    lb = out1[out1["type"] == "INS_PAIR"].iloc[0]
    assert int(lb["size"]) > 3000 and str(lb["cross_sample"]).split(",")[1] == "1", lb[["size", "cross_sample"]]
    out2, _ = _extend(tmp_path, "--pool-sources", str(tmp_path / "src.tsv"), "--cross-sample-iterations", "2", tag="it2")
    ins = out2[out2["type"] == "INS"]
    assert len(ins) == 1 and abs(int(ins.iloc[0]["size"]) - len(X)) <= 2, out2[["type", "size", "status"]]


def test_a_source_without_the_hosts_strain_adds_nothing_and_the_iteration_stops(tmp_path, capsys):
    """The strain test: a source with X's reads but no reads of the host contig is another strain's sample; its tip
    reads are discarded, no read is added, and the iteration stops after its first pass whatever N is."""
    genome, A, X, own, foreign, host = _xs_case(tmp_path)
    _write_fastq(tmp_path / "S3.fq", foreign)
    (tmp_path / "src.tsv").write_text(f"S3\t{tmp_path / 'S3.fq'}\n")
    out, _ = _extend(tmp_path, "--pool-sources", str(tmp_path / "src.tsv"), "--cross-sample-iterations", "3")
    assert len(out) == 1 and out.iloc[0]["type"] == "INS_PAIR" and int(out.iloc[0]["size"]) <= 4500, out[["type", "size"]]
    err = capsys.readouterr().err
    assert "cross-sample pass 1" in err and "cross-sample pass 2" not in err, err[-2000:]
    assert "no source added a read" in err


def test_the_batch_recipe_targets_then_screen_then_foreign_hits(tmp_path):
    """bench/screen_sources.sh's recipe: `finddel extend --cross-sample-targets` writes a run's pass-1 targets (host
    contig + the seeds' tips) and stops; `python -m finddel.pool screen` streams a source past them once (its reads
    carry groups=<contig>); `--foreign-hits` loads them for this contig only."""
    import subprocess
    import sys
    genome, A, X, own, foreign, host = _xs_case(tmp_path)
    tg = tmp_path / "targets.fa"
    assert main(["extend", str(tmp_path / "cand.tsv"), str(tmp_path / "sig.tsv"), "--seeds-fasta", str(tmp_path / "ins.fa"),
                 "--bam", str(tmp_path / "unused.bam"), "--ref", str(tmp_path / "ref.fa"), "--min-support", "1",
                 "--cross-sample-targets", str(tg), "-o", str(tmp_path / "unused.tsv")]) == 0
    heads = [l for l in tg.read_text().splitlines() if l.startswith(">")]
    assert heads[0] == ">host:c1" and len(heads) == 3 and all("novel=" in h for h in heads[1:]), heads
    _write_fastq(tmp_path / "S2.fq", {**host, **foreign})
    d = tmp_path / "screen" / "foreign_hits"
    subprocess.run([sys.executable, "-m", "finddel.pool", "screen", "--sample", "S2", "--fastq", str(tmp_path / "S2.fq"),
                    "--targets", str(tg), "--out-dir", str(d), "--threads", "2"], check=True, capture_output=True)
    for f in d.glob("S2.*"):
        if f.name != "S2.fa":
            f.unlink()
    out, _ = _extend(tmp_path, "--foreign-hits", str(d))
    lb = out[out["type"] == "INS_PAIR"]
    assert len(lb) == 1 and str(lb.iloc[0]["cross_sample"]).split(",")[1] == "1", out[["type", "size", "cross_sample"]]
