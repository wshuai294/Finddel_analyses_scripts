"""Round 28: a multi-allelic site's allele reads are summed per observation point (M120); a one-sided row counts at
its one point only. Real case: susan 2678_C site 1007784, finddel_INS_156 printed AF 0.479 (58 / (47 + 74)) where the
two-point computation gives 0.363 (58 / (86 + 74)): the site total was summed with zip, which truncated every
allele's total to ONE point as soon as a one-sided BND row shared the site, against TWO reference points."""
import pandas as pd
import pysam
from finddel.vcf_out import write_vcf, _site_totals

COLS = ["contig", "start", "end", "type", "size", "ins_size", "support", "support_l", "support_r", "edge",
        "id_median", "id_min", "id_max", "status", "site_id", "allele", "spanning_reads"]


def _af(tmp_path, rows):
    ref = tmp_path / "ref.fa"; ref.write_text(">c1\n" + "ACGT" * 2500 + "\n"); pysam.faidx(str(ref))
    tab = tmp_path / "t.tsv"; pd.DataFrame(rows, columns=COLS).to_csv(tab, sep="\t", index=False)
    out = tmp_path / "o.vcf"
    write_vcf(str(tab), str(ref), str(out), min_support=1)
    res = {}
    for l in out.read_text().splitlines():
        if l.startswith("#"):
            continue
        f = l.split("\t")
        info = dict(kv.split("=", 1) for kv in f[7].split(";") if "=" in kv)
        res[(info["SVTYPE"], info.get("ALLELE"))] = float(info["AF"])
    return res


def _site(bnd_type, b_l=15, b_r=13):
    bnd_l, bnd_r = (3, 0) if bnd_type == "CLIP_R_ONLY" else (0, 3)
    return [["c1", 5000, 5000, "INS", 3000, 3000, 58, 29, 29, 0, 0.999, 0.999, 1.0, "", "c1:5000", "1/3", 74],
            ["c1", 5000, 5000, "INS", 2000, 2000, 28, b_l, b_r, 0, 0.999, 0.999, 1.0, "", "c1:5000", "2/3", 74],
            ["c1", 5000, 5000, bnd_type, 400, 0, 3, bnd_l, bnd_r, 0, 0.999, 0.999, 1.0, "", "c1:5000", "3/3", 74]]


def test_a_one_sided_row_does_not_truncate_the_site_total_to_one_point(tmp_path):
    """INS_A is read at two points (29 + 29), INS_B at two (15 + 13), the CLIP_R_ONLY BND at the first only (3). The
    site's allele reads: 29 + 15 + 3 at the first point, 29 + 13 at the second; the reference 74 at each. Before the
    fix zip kept the first point only: INS_A AF 58 / (47 + 148) = 0.297 instead of 58 / (89 + 148) = 0.245."""
    af = _af(tmp_path, _site("CLIP_R_ONLY"))
    assert af[("INS", "1")] == round(58 / ((29 + 15 + 3) + (29 + 13) + 74 + 74), 3)      # 0.245
    assert af[("INS", "1")] != round(58 / (47 + 148), 3)                                 # pre-fix 0.297
    assert af[("INS", "2")] == round(28 / 237, 3)
    # the BND is read at its one point, against the site's reads and the reference at that point (unchanged)
    assert af[("BND", "3")] == round(3 / ((29 + 15 + 3) + 74), 3)


def test_a_clip_l_row_counts_at_the_sites_second_point(tmp_path):
    """A CLIP_L_ONLY row's reads are clipped left of POS: the insert | host junction, the site's second point
    (support_r of the two-point rows). Its AF is read against the site's reads at that point: 3 / ((29 + 5 + 3) + 74),
    not against the first point's 29 + 15 + 3."""
    af = _af(tmp_path, _site("CLIP_L_ONLY", b_l=15, b_r=5))
    assert af[("BND", "3")] == round(3 / ((29 + 5 + 3) + 74), 3)                         # 0.027
    assert af[("BND", "3")] != round(3 / ((29 + 15 + 3) + 74), 3)                        # first point: 0.025
    assert af[("INS", "1")] == round(58 / ((29 + 15) + (29 + 5 + 3) + 148), 3)


def test_a_site_without_a_one_point_row_keeps_the_old_total(tmp_path):
    """Every row read at both points: the position-wise sum is what zip gave, AF unchanged."""
    rows = _site("CLIP_R_ONLY")[:2]
    rows[0][15], rows[1][15] = "1/2", "2/2"
    af = _af(tmp_path, rows)
    old = [sum(x) for x in zip([29, 29], [15, 13])]
    assert af[("INS", "1")] == round(58 / (sum(old) + 148), 3)
    assert af[("INS", "2")] == round(28 / (sum(old) + 148), 3)


def test_site_totals_sums_per_point():
    assert _site_totals([([0, 1], [29, 29]), ([0, 1], [15, 13]), ([0], [3])]) == [47, 42]
    assert _site_totals([([0, 1], [29, 29]), ([1], [3])]) == [29, 32]
    assert _site_totals([([0], [3]), ([0], [4])]) == [7]
