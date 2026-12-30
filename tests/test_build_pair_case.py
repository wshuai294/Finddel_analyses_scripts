import gzip
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "bench"))
import build_pair_case as bp  # noqa: E402


def mk_iso(root, iso, n, seed_len=60):
    d = Path(root) / iso
    d.mkdir(parents=True)
    with gzip.open(d / f"{iso}.hifi.qc.fq.gz", "wt") as f:
        for i in range(n):
            f.write(f"@{iso}_r{i} extra\n{'ACGT' * (seed_len // 4)}\n+\n{'I' * seed_len}\n")
    (d / f"{iso}.hifiasm.p_ctg.rename.fa").write_text(f">{iso}_1_C\n" + "ACGT" * 30000 + f"\n>{iso}_2_L\n" + "ACGT" * 5 + "\n")


def build(tmp_path, af, depth=30, seed=1, n=20000):
    iso_root = tmp_path / "iso"
    if not iso_root.exists():
        mk_iso(iso_root, "H", n); mk_iso(iso_root, "R", n)
    # chromosome depth 100 for both: via the cache so no pair table is needed
    cache = tmp_path / "out" / "_cache"; cache.mkdir(parents=True, exist_ok=True)
    for i in "HR":
        (cache / f"depth_{i}.txt").write_text("100\t0\n")
    return bp.build_case("sau", "H", "R", af, depth, 0, seed, str(tmp_path / "out"), None, str(iso_root), str(tmp_path / "nopair"))


def names(case):
    return [l[1:].split()[0] for l in open(Path(case) / "reads.fq").read().splitlines()[::4]]


def test_fraction_and_prefixes(tmp_path):
    r = build(tmp_path, 0.3)
    assert r["status"] == "built_no_truth"
    case = Path(r["case_dir"])
    nm = names(case)
    host = [x for x in nm if x.startswith("host_")]; rel = [x for x in nm if x.startswith("rel_")]
    assert abs(len(host) / 20000 - 0.7 * 30 / 100) < 0.02      # (1 - a) x D / depth
    assert abs(len(rel) / 20000 - 0.3 * 30 / 100) < 0.02
    src = [l.split("\t") for l in (case / "sources.tsv").read_text().splitlines()[1:]]
    assert {s[1] for s in src} == {"host", "rel"} and len(src) == len(nm)
    assert all(s[0].startswith(s[1] + "_") for s in src)
    assert (case / "TRUTH_PLACEHOLDER").exists() and (case / "contigs.txt").read_text() == "H_1_C\n"
    assert (case / "ref.fa.fai").exists()


def test_nested_draws_across_af(tmp_path):
    lo = set(names(build(tmp_path, 0.1)["case_dir"])); hi = set(names(build(tmp_path, 0.5)["case_dir"]))
    rl = {x for x in lo if x.startswith("rel_")}; rh = {x for x in hi if x.startswith("rel_")}
    hl = {x for x in lo if x.startswith("host_")}; hh = {x for x in hi if x.startswith("host_")}
    assert rl < rh          # more relative reads at the higher a, the lower draw is a subset
    assert hh < hl          # fewer host reads at the higher a, subset the other way


def test_af_one_has_no_host(tmp_path):
    case = build(tmp_path, 1.0)["case_dir"]
    nm = names(case)
    assert nm and all(x.startswith("rel_") for x in nm)


def test_skip_existing(tmp_path):
    assert build(tmp_path, 0.3)["status"] == "built_no_truth"
    assert build(tmp_path, 0.3)["status"] == "exists"


def test_self_case(tmp_path):
    iso_root = tmp_path / "iso"
    mk_iso(iso_root, "H", 20000)
    out = tmp_path / "out"
    cache = out / "_cache"; cache.mkdir(parents=True)
    (cache / "depth_H.txt").write_text("100\t0\n")
    r = bp.build_self_case("sau", "H", str(out), cap_depth=300, iso_root=str(iso_root))   # under the cap: all reads
    case = Path(r["case_dir"])
    assert case == out / "self_sau_H" / "all_s1" and r["status"] == "built_self"
    nm = names(case)
    assert len(nm) == 20000 and all(x.startswith("host_") for x in nm)
    src = [l.split("\t") for l in (case / "sources.tsv").read_text().splitlines()[1:]]
    assert {s[1] for s in src} == {"host"} and len(src) == 20000
    assert (case / "TRUTH_PLACEHOLDER").exists() and (case / "contigs.txt").read_text() == "H_1_C\n"
    assert (case / "truth.tsv").read_text() == bp.TRUTH_HEADER and (case / "ref.fa.fai").exists()
    bp.append_manifest(str(out), [r])
    mf = (out / "manifest.tsv").read_text().splitlines()
    f = mf[1].split("\t")
    assert f[:4] == ["sau", "H", "-", "self"] and f[5] == "0" and f[9] == str(case) and f[10] == "-" and f[11] == "built_self"
    assert bp.build_self_case("sau", "H", str(out), iso_root=str(iso_root))["status"] == "exists"


def test_self_case_cap(tmp_path):
    iso_root = tmp_path / "iso"
    mk_iso(iso_root, "H", 20000)
    out = tmp_path / "out"
    cache = out / "_cache"; cache.mkdir(parents=True)
    (cache / "depth_H.txt").write_text("400\t0\n")        # 400x -> cap 300 keeps 3/4 of the reads
    r = bp.build_self_case("sau", "H", str(out), cap_depth=300, iso_root=str(iso_root))
    n = len(names(r["case_dir"]))
    assert abs(n / 20000 - 0.75) < 0.02 and r["depth"] == "300.00"
