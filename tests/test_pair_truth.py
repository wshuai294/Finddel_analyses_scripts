"""bench/pair_truth.py: the merge rule (core / tolerated / REP), the zone builder on a toy PAF and the coordinate convention."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bench"))
import build_strain_case as bsc  # noqa: E402
import pair_truth as pt  # noqa: E402


def ev(contig, start, typ, size, kind="indel_asm5", seq=""):
    end = start if typ == "INS" else start + size - 1
    return dict(contig=contig, start=start, end=end, type=typ, size=size, kind=kind, seq=seq)


def test_core_and_tolerated():
    m1 = [ev("c", 1000, "DEL", 2000), ev("c", 5000, "INS", 800, seq="A" * 800), ev("c", 9000, "DEL", 3000)]
    m2 = [ev("c", 1030, "DEL", 1900, "svim_asm"),            # within 50 bp and 10 %: same as the first
          ev("c", 5000, "INS", 1500, "svim_asm"),            # size 1500 vs 800: a different event
          ev("c", 20000, "DEL", 600, "svim_asm")]
    out = pt.merge_methods(m1, m2)
    by = {(e["start"], e["type"]): e for e in out}
    assert by[(1000, "DEL")]["core"] and by[(1000, "DEL")]["method"] == "asm;svim"
    assert not by[(5000, "INS")]["core"] and len(out) == 5
    assert sum(e["core"] for e in out) == 1
    assert {e["method"] for e in out if not e["core"]} == {"asm", "svim"}
    assert by[(1000, "DEL")]["start"] == 1000                  # method 1's coordinates stand


def test_rep_pairing():
    m1 = [ev("c", 1000, "DEL", 2000), ev("c", 999, "INS", 700, seq="C" * 700), ev("c", 8000, "INS", 600)]
    m2 = [ev("c", 1000, "DEL", 2000, "svim_asm"), ev("c", 999, "INS", 700, "svim_asm")]
    rows = pt.pair_rep(pt.merge_methods(m1, m2))
    rep = [r for r in rows if r["type"] == "REP"]
    assert len(rep) == 1 and rep[0]["size"] == 2000 and rep[0]["ins_size"] == 700 and rep[0]["core"]
    assert rep[0]["seq"] == "C" * 700
    assert [r["type"] for r in rows if r["type"] != "REP"] == ["INS"]      # the far INS stays an INS
    # DEL from one method, INS from the other: still one REP, tolerated
    rows = pt.pair_rep(pt.merge_methods([ev("c", 1000, "DEL", 2000)], [ev("c", 1010, "INS", 700, "svim_asm")]))
    assert len(rows) == 1 and rows[0]["type"] == "REP" and not rows[0]["core"] and rows[0]["method"] == "asm;svim"


def paf(q, ql, qs, qe, strand, t, tl, ts, te):
    return bsc.PafRec([q, str(ql), str(qs), str(qe), strand, t, str(tl), str(ts), str(te), str(te - ts), str(te - ts), "60", "tp:A:P"])


def test_zones_toy_paf():
    host_len = {"h_C": 100_000, "h_L": 50_000}
    recs = [paf("q", 90_000, 0, 30_000, "+", "h_C", 100_000, 10_000, 40_000),      # h_C 10001..40000
            paf("q", 90_000, 30_000, 60_000, "-", "h_C", 100_000, 40_100, 70_000),  # strand switch after 40000
            paf("q", 90_000, 60_000, 90_000, "-", "h_C", 100_000, 80_000, 100_000)]
    events = [dict(contig="h_C", start=70_001, end=79_999, type="DEL", size=9_999)]
    Z = pt.build_zones(recs, host_len, events, [dict(contig="h_C", start=500, end=700, type="INV", size=200, id="i")], {"h_L"})
    kinds = set(Z["kind"])
    assert {"aln_end", "strand_switch", "unaligned", "linear_end", "svim_INV"} <= kinds
    assert not ((Z["kind"] == "unaligned") & (Z["start"] == 70_001)).any()          # the deleted block is explained by its event
    assert ((Z["kind"] == "unaligned") & (Z["start"] == 1) & (Z["end"] == 10_000) & (Z["contig"] == "h_C")).any()
    assert ((Z["kind"] == "strand_switch") & (Z["contig"] == "h_C")).any()
    assert pt.zone_bp(Z) > 0


def test_coordinates(tmp_path):
    vcf = tmp_path / "v.vcf"
    vcf.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
                   "c\t100\ti1\tA\tA" + "G" * 600 + "\t.\tPASS\tSVTYPE=INS;SVLEN=600\tGT\t1/1\n"
                   "c\t200\td1\tT" + "C" * 700 + "\tT\t.\tPASS\tSVTYPE=DEL;END=900;SVLEN=-700\tGT\t1/1\n"
                   "c\t300\tb1\tN\t]c:900]N\t.\tPASS\tSVTYPE=BND\tGT\t1/1\n")
    e, other = pt.svim_rows(str(vcf))
    ins, dl = e
    assert (ins["start"], ins["end"], ins["size"]) == (100, 100, 600)            # INS: the base before = VCF POS
    assert (dl["start"], dl["end"], dl["size"]) == (201, 900, 700)               # DEL: first deleted base = POS + 1
    assert [(o["contig"], o["start"]) for o in other] == [("c", 300), ("c", 900)]
    # paftools call: 0-based half-open -> 1-based once (INS at the base before, DEL start = s0 + 1)
    rows = bsc.parse_paftools_call(["V\tc\t99\t99\t1\t60\t-\t" + "G" * 600, "V\tc\t200\t900\t1\t60\t" + "C" * 700 + "\t-"])
    assert rows == [("c", 99, 99, "INS", 600), ("c", 201, 900, "DEL", 700)]
