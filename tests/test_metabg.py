import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "bench"))
import build_metabg_case as bm  # noqa: E402
import build_pair_case as bpc  # noqa: E402
import summarize_pairs as sp  # noqa: E402


def test_select_quota_and_ties(tmp_path):
    rows = [  # code host rel bin ani n_core n10 n50 coll hc rc
        ("eco", "H2", "R", "B1", "99", "10", "3", "1", "0.9", "True", "True"),
        ("eco", "H1", "R", "B1", "99", "10", "3", "1", "0.9", "True", "True"),   # tie with H2: host asc
        ("eco", "H3", "R", "B1", "99", "10", "5", "1", "0.9", "True", "True"),   # more >=10k: first
        ("eco", "H4", "R", "B1", "99", "20", "0", "0", "0.9", "True", "True"),   # n_core 20: very first (numeric)
        ("kpn", "K1", "R", "B1", "99", "5", "1", "0", "0.9", "True", "True"),
        ("sau", "S1", "R", "B1", "99", "5", "1", "0", "0.9", "True", "True")]
    t = pd.DataFrame(rows, columns=bm.CLEAN_COLS)
    p = tmp_path / "clean.tsv"; t.to_csv(p, sep="\t", index=False)
    out = tmp_path / "o.tsv"
    bm.main(["select", "--clean", str(p), "--quota", "eco=3,kpn=4", "--out", str(out)])
    o = pd.read_csv(out, sep="\t", dtype=str)
    assert list(o.columns) == bm.CLEAN_COLS
    assert list(o[o.code == "eco"].host) == ["H4", "H3", "H1"]
    assert list(o[o.code == "kpn"].host) == ["K1"]
    assert "sau" not in set(o.code)


def write_fq(p, n, L=50):
    with open(p, "w") as f:
        for i in range(n):
            f.write(f"@r{i} x\n{'A' * L}\n+\n{'I' * L}\n")


def test_bg(tmp_path):
    src = tmp_path / "m.fq"; write_fq(src, 400)
    out = tmp_path / "bg" / "S.fq"
    bm.main(["bg", "--sample", "S", "--reads", str(src), "--out", str(out), "--fraction", "1"])
    names = [ln[1:].strip() for ln in open(out) if ln.startswith("@")]
    assert len(names) == 400 and names[0] == "bg_S_r0"
    st = dict(ln.rstrip().split("\t") for ln in open(str(out) + ".stats.tsv"))
    assert st["reads"] == "400" and st["bases"] == "20000" and st["source_reads"] == "400" and st["sample"] == "S"
    assert not Path(str(out) + ".tmp").exists()
    o1, o2 = tmp_path / "a.fq", tmp_path / "b.fq"
    for o in (o1, o2):
        bm.main(["bg", "--sample", "S", "--reads", str(src), "--out", str(o), "--fraction", "0.3"])
    assert o1.read_text() == o2.read_text()
    n = sum(1 for ln in open(o1) if ln.startswith("@bg_S_"))
    assert 60 < n < 180
    try:
        bm.main(["bg", "--sample", "S", "--reads", str(src), "--out", str(out)])
        assert False
    except SystemExit:
        pass
    bm.main(["bg", "--sample", "S", "--reads", str(src), "--out", str(out), "--force", "--fraction", "0.3"])
    assert out.read_text() == o1.read_text()


def test_id_class_and_paf():
    assert [bm.id_class(x) for x in (0.99, 0.98, 0.97, 0.95, 0.92, 0.9, 0.5)] == \
        ["ge98", "ge98", "95-98", "95-98", "90-95", "90-95", "lt90"]
    line = "r1\t10000\t100\t9100\t+\tC_1_C\t500000\t2000\t11000\t8800\t9000\t60\ttp:A:P\tde:f:0.0123"
    h = bm.parse_paf_line(line)
    assert h["qstart"] == 101 and h["qend"] == 9100 and h["tstart"] == 2001 and h["tend"] == 11000
    assert h["id_class"] == "ge98" and h["full"] == 1 and abs(h["identity"] - 0.9877) < 1e-9
    part = line.replace("\t9100\t", "\t5000\t", 1)
    assert bm.parse_paf_line(part)["full"] == 0
    assert bm.parse_paf_line(line.replace("tp:A:P", "tp:A:S")) is None
    assert bm.parse_paf_line(line.replace("\t9100\t", "\t900\t", 1)) is None   # aligned query < 1000


def test_breadth_and_gate():
    assert bm.interval_union_bp([(1, 10), (5, 20), (30, 40)]) == 20 + 11
    assert bm.interval_union_bp([(1, 10), (11, 12)]) == 12
    assert bm.interval_union_bp([]) == 0
    mk = lambda c, s, e, ident, full: {"id_class": bm.id_class(ident), "full": full, "qstart": 1, "qend": 1000,
                                       "contig": c, "tstart": s, "tend": e, "identity": ident}
    contigs = [("x_1_C", 1000), ("x_2_L", 100)]
    hits = [mk("x_1_C", 1, 100, 0.99, 1), mk("x_1_C", 51, 150, 0.96, 1), mk("x_1_C", 500, 600, 0.99, 0),
            mk("x_2_L", 1, 100, 0.99, 1)]
    rr, br, gate = bm.tables_for_genome("S", "x", hits, contigs)
    b = {r[2]: r for r in br}
    assert b["x_1_C"][5] == 150 and b["x_1_C"][4] == 1 and b["x_2_L"][4] == 0
    assert b["x_1_C"][7] == 201   # ge98: 1-100 and 500-600
    assert gate[2] == "x_1_C" and abs(gate[4] - 0.15) < 1e-9 and gate[5] == 0
    assert bm.label_of("SRR32375311_1_C") == "SRR32375311"
    assert bm.gate_species_absent(0.0199) == 1 and bm.gate_species_absent(0.02) == 0
    assert bm.GATE_BREADTH == 0.02


def mk_src(tmp_path):
    cases = tmp_path / "src" / "cases"
    c = cases / bpc.case_rel("eco", "H", "R", 0.5, 30, 0, 1)
    c.mkdir(parents=True)
    tdir = tmp_path / "truthdir"; tdir.mkdir()
    for f in ("ref.fa", "ref.fa.fai", "contigs.txt", "sources.tsv", "reads.fq"):
        (c / f).write_text(f + "\n")
    (tdir / "truth.tsv").write_text("t\n"); (tdir / "zones.tsv").write_text("z\n")
    (c / "truth.tsv").symlink_to(tdir / "truth.tsv"); (c / "zones.tsv").symlink_to(tdir / "zones.tsv")
    (c / "README.tsv").write_text(f"code\teco\nhost\tH\nrel\tR\naf\t0.5\ndepth\t30\nbg\t0\nseed\t1\ntruth_dir\t{tdir}\n")
    pairs = tmp_path / "pairs.tsv"
    pd.DataFrame([["eco", "H", "R", "B1", "99", "1", "1", "0", "1", "True", "True"]], columns=bm.CLEAN_COLS) \
        .to_csv(pairs, sep="\t", index=False)
    return cases, pairs, c


def test_cases_ctrl_and_bg(tmp_path):
    cases, pairs, src = mk_src(tmp_path)
    root = tmp_path / "ROOT"
    bm.main(["cases", "--pairs", str(pairs), "--src-root", str(cases), "--root", str(root), "--arm", "ctrl"])
    cd = root / "cases_ctrl" / "pair_eco_H_R" / "af0.5_d30_bg0_s1"
    assert (cd / "reads.fq").is_symlink() and (cd / "reads.fq").resolve() == (src / "reads.fq").resolve()
    for f in ("ref.fa", "truth.tsv", "zones.tsv", "sources.tsv"):
        assert (cd / f).is_symlink() and Path(__import__("os").readlink(cd / f)).is_absolute()
    assert not (cd / "truth_events.fa").exists()
    assert (cd / "truth.tsv").read_text() == "t\n"
    rd = dict(ln.rstrip().split("\t") for ln in open(cd / "README.tsv"))
    assert rd["bg"] == "0" and rd["metabg_arm"] == "ctrl" and rd["src_case"] == str(src) and "bg_fq" not in rd
    m = pd.read_csv(root / "cases_ctrl" / "manifest.tsv", sep="\t", dtype=str)
    assert list(m.columns) == bpc.MANIFEST_COLS and m.status[0] == "built" and m.case_dir[0] == str(cd)
    assert m.truth_dir[0] == rd["truth_dir"] and m.bg[0] == "0"
    bm.main(["cases", "--pairs", str(pairs), "--src-root", str(cases), "--root", str(root), "--arm", "ctrl"])
    assert pd.read_csv(root / "cases_ctrl" / "manifest.tsv", sep="\t", dtype=str).status[0] == "exists"

    bgfq = root / "bg" / "S.fq"; bgfq.parent.mkdir(parents=True)
    write_fq(bgfq, 5)
    Path(str(bgfq) + ".stats.tsv").write_text("reads\t5\nbases\t250\n")
    bm.main(["cases", "--pairs", str(pairs), "--src-root", str(cases), "--root", str(root), "--arm", "S",
             "--bg-fq", str(bgfq)])
    cd = root / "cases_S" / "pair_eco_H_R" / "af0.5_d30_bg1_s1"
    assert not (cd / "reads.fq").exists()
    assert (cd / "reads.parts").read_text().split() == [str((src / "reads.fq").resolve()), str(bgfq)]
    rd = dict(ln.rstrip().split("\t") for ln in open(cd / "README.tsv"))
    assert rd["bg"] == "1" and rd["bg_sample"] == "S" and rd["bg_reads"] == "5" and rd["bg_bases"] == "250"
    assert rd["bg_fq"] == str(bgfq) and rd["metabg_arm"] == "S"
    m = pd.read_csv(root / "cases_S" / "manifest.tsv", sep="\t", dtype=str)
    assert m.bg[0] == "1" and m.status[0] == "built"


def test_cases_missing_source(tmp_path):
    cases, pairs, src = mk_src(tmp_path)
    (src / "reads.fq").unlink()
    try:
        bm.main(["cases", "--pairs", str(pairs), "--src-root", str(cases), "--root", str(tmp_path / "R"), "--arm", "ctrl"])
        assert False
    except SystemExit:
        pass


def test_read_class_bg_fallback():
    roles = {"host_1": "host", "rel_1": "rel", "bg_old": "bg"}
    assert sp.read_class(["bg_S_x", "bg_S_y"], roles) == "bg_only"
    assert sp.read_class(["bg_S_x", "host_1"], roles) == "mixed"
    assert sp.read_class(["bg_old", "bg_S_x"], roles) == "bg_only"
    assert sp.read_class(["weird_1"], roles) == "unknown"
    assert sp.read_class(["bg_S_x", "weird_1"], roles) == "unknown"
