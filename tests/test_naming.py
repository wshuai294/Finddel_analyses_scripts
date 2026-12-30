"""finddel/naming.py: the one module that knows the name the software had before 2026-12-04. Readers of data written
before the rename (record ids, VCF suffixes, annotation folders, evaluation tables) go through it."""
import os
import subprocess
import sys
from pathlib import Path

import pandas as pd

from finddel import naming

ROOT = Path(__file__).resolve().parents[1]
OLD_ID, NEW_ID = naming.LEGACY_ID_PREFIX + "INS_12", naming.ID_PREFIX + "INS_12"


def test_ids_of_both_prefixes():
    for rid in (OLD_ID, NEW_ID, naming.LEGACY_ID_PREFIX + "REP_3_a2", naming.ID_PREFIX + "BND_7_a1"):
        assert naming.ID_RE.fullmatch(rid) and naming.is_record_id(rid)
    assert not naming.is_record_id("T1_1") and not naming.is_record_id("cuteSV.DEL.0")
    assert naming.strip_id_prefix(OLD_ID) == naming.strip_id_prefix(NEW_ID) == "INS_12"
    assert naming.normalize_id(OLD_ID) == NEW_ID and naming.normalize_id(NEW_ID) == NEW_ID
    assert naming.normalize_id("T1_1") == "T1_1" and naming.strip_id_prefix("T1_1") == "T1_1"
    # an id quoted inside a longer INFO value is found under either prefix
    assert naming.ID_RE.sub("<ID>", f"LINKED={OLD_ID},{NEW_ID}") == "LINKED=<ID>,<ID>"


def test_vcf_suffixes_and_lookup(tmp_path):
    stem = str(tmp_path / "113_C")
    assert naming.find_vcf(stem) == stem + naming.VCF_SUFFIX                       # nothing there: the name a writer creates
    Path(stem + naming.LEGACY_VCF_SUFFIX).write_text("old")
    assert naming.find_vcf(stem) == stem + naming.LEGACY_VCF_SUFFIX               # only the old one exists
    Path(stem + naming.VCF_SUFFIX).write_text("new")
    assert naming.find_vcf(stem) == stem + naming.VCF_SUFFIX                      # both: the new one wins
    for s in naming.VCF_SUFFIXES:
        assert naming.strip_vcf_suffix(stem + s) == stem
    assert naming.strip_vcf_suffix(stem + ".vcf") == stem + ".vcf"
    assert naming.resolve_vcf(stem + naming.LEGACY_VCF_SUFFIX) == stem + naming.VCF_SUFFIX
    assert naming.resolve_vcf(str(tmp_path / "tools.vcf")) == str(tmp_path / "tools.vcf")
    only_old = str(tmp_path / "7_C")
    Path(only_old + naming.LEGACY_VCF_SUFFIX).write_text("old")
    assert naming.resolve_vcf(only_old + naming.VCF_SUFFIX) == only_old + naming.LEGACY_VCF_SUFFIX
    import glob
    found = [p for pat in naming.vcf_globs(str(tmp_path / "*")) for p in glob.glob(pat)]
    assert sorted(os.path.basename(p) for p in found) == sorted(["113_C" + naming.VCF_SUFFIX, "113_C" + naming.LEGACY_VCF_SUFFIX,
                                                                  "7_C" + naming.LEGACY_VCF_SUFFIX])


def test_annotation_prefix(tmp_path):
    legacy_fna, legacy_tsv, empty = tmp_path / "a", tmp_path / "b", tmp_path / "c"
    (legacy_fna).mkdir(); (legacy_tsv / "bakta").mkdir(parents=True); empty.mkdir()
    (legacy_fna / (naming.LEGACY_ANNOTATION_PREFIX + ".fna")).write_text(">x\nA\n")
    (legacy_tsv / "bakta" / (naming.LEGACY_ANNOTATION_PREFIX + ".tsv")).write_text("#\n")
    assert naming.annotation_prefix(str(legacy_fna)) == naming.LEGACY_ANNOTATION_PREFIX
    assert naming.annotation_prefix(str(legacy_tsv)) == naming.LEGACY_ANNOTATION_PREFIX
    assert naming.annotation_prefix(str(empty)) == naming.ANNOTATION_PREFIX
    assert naming.annotation_prefix(str(tmp_path / "does_not_exist")) == naming.ANNOTATION_PREFIX
    (empty / (naming.ANNOTATION_PREFIX + ".fna")).write_text(">x\nA\n")           # a folder started under the new stem
    assert naming.annotation_prefix(str(empty)) == naming.ANNOTATION_PREFIX


def test_normalize_tool():
    n = naming.normalize_tool
    assert n(naming.LEGACY_TOOL) == naming.TOOL == "Finddel"
    assert n(naming.LEGACY_TOOL + "_anyfilter") == "Finddel_anyfilter"
    assert n("n_" + naming.LEGACY_TOOL + "_records") == "n_Finddel_records"
    assert n(naming.LEGACY_TOOL.lower() + "_refined") == "finddel_refined"        # the FP tables' lowercase labels
    assert n("Finddel") == "Finddel" and n(n(naming.LEGACY_TOOL)) == "Finddel"    # idempotent
    for other in ("sniffles2", "cuteSV", "SVIM", "sniffles2_besteffort"):
        assert n(other) == other
    assert n(3) == 3 and n(None) is None


def test_normalize_frame_and_rows():
    df = pd.DataFrame({"caller": [naming.LEGACY_TOOL, "SVIM", "Finddel"], "n_" + naming.LEGACY_TOOL + "_records": [1, 2, 3], "x": ["Findel_x"] * 3})
    out = naming.normalize_frame(df)
    assert out["caller"].tolist() == ["Finddel", "SVIM", "Finddel"]
    assert "n_Finddel_records" in out.columns and out["x"].tolist() == ["Findel_x"] * 3      # only the caller columns' values
    rows = naming.normalize_rows([{"caller": naming.LEGACY_TOOL, "id": OLD_ID}, {"arm": naming.LEGACY_TOOL + "_strict"}])
    assert rows == [{"caller": "Finddel", "id": OLD_ID}, {"arm": "Finddel_strict"}]


def test_cli(tmp_path):
    stem = str(tmp_path / "s")
    Path(stem + naming.LEGACY_VCF_SUFFIX).write_text("x")
    run = lambda *a: subprocess.run([sys.executable, str(ROOT / "finddel" / "naming.py"), *a], capture_output=True, text=True)
    r = run("vcf", stem)
    assert r.returncode == 0 and r.stdout.strip() == stem + naming.LEGACY_VCF_SUFFIX
    r = run("annot", str(tmp_path))
    assert r.returncode == 0 and r.stdout.strip() == naming.ANNOTATION_PREFIX
    r = subprocess.run([sys.executable, "-m", "finddel.naming", "vcf", str(tmp_path / "none")], capture_output=True, text=True, cwd=ROOT)
    assert r.returncode == 0 and r.stdout.strip().endswith(naming.VCF_SUFFIX)
    assert run("nonsense").returncode != 0


def test_alias_of_a_package_from_before_the_rename(tmp_path):
    """A scorer that imports finddel.<module> while only a snapshot of the old package is on the path: the alias loads the
    old folder under the new name (run in a subprocess: it changes sys.modules)."""
    pkg = tmp_path / naming.LEGACY_PACKAGE
    pkg.mkdir()
    (pkg / "__init__.py").write_text("")
    (pkg / "bridge.py").write_text("def error_budget():\n    return 'old'\n")
    # only the old package is importable here (the tmp dir; the repo is not on the path): the alias must fire
    probe = ("import sys, importlib.util; sys.path.insert(0, %r)\n"
             "spec = importlib.util.spec_from_file_location('nm', %r); nm = importlib.util.module_from_spec(spec); spec.loader.exec_module(nm)\n"
             "assert nm.alias_legacy_package() is True\n"
             "assert nm.alias_legacy_package() is False\n"   # a second scorer module of the same process calls it again
             "from finddel.bridge import error_budget\n"
             "print(error_budget())\n") % (str(tmp_path), str(ROOT / "finddel" / "naming.py"))
    r = subprocess.run([sys.executable, "-I", "-c", probe], capture_output=True, text=True)
    assert r.returncode == 0 and r.stdout.strip() == "old", r.stderr
    # with the new package importable the alias does nothing
    r = subprocess.run([sys.executable, "-c", "from finddel import naming; print(naming.alias_legacy_package())"],
                       capture_output=True, text=True, cwd=ROOT)
    assert r.stdout.strip() == "False"
