"""finddel/tandem.py: Tandem Repeats Finder at the breakpoints and its INFO TANDEM_REPEAT integration.

Pins what finddel adds to TRF's raw table (harmonics dropped, the unit is the fundamental, a HOR attached to its
array, a 2-copy duplication with no array inside not reported) and that random sequence / homopolymers yield
nothing (the repeats.py lesson: Red called 15-30 % of a random contig repeat). Needs `trf` on PATH."""
import random

import pandas as pd
import pysam

from finddel.tandem import annotate, scan, tandem_at

def _rand(n, rng):
    return "".join(rng.choice("ACGT") for _ in range(n))


def _mutate(seq, d, rng):
    out = []
    for b in seq:
        r = rng.random()
        if r < d * 0.8:
            out.append(rng.choice("ACGT".replace(b, "")))
        elif r < d * 0.9:
            out.append(b + rng.choice("ACGT"))
        elif r < d:
            continue
        else:
            out.append(b)
    return "".join(out)


def _host_with(arrays, host_len=30000, gap=6000, rng=None):
    """(sequence, [(start, end)] 1-based) with the given array strings inserted every `gap` bases."""
    rng = rng or random.Random(7)
    host = _rand(host_len, rng)
    parts, cur, off, bounds = [], 0, 0, []
    for i, arr in enumerate(arrays):
        p = 4000 + i * gap
        parts.append(host[cur:p])
        bounds.append((p + off + 1, p + off + len(arr)))
        parts.append(arr); off += len(arr); cur = p
    parts.append(host[cur:])
    return "".join(parts), bounds


def test_exact_arrays_units_10_100_1000():
    rng = random.Random(5)
    units = {10: 30, 100: 30, 1000: 4}       # unit -> copies
    arrays = [_rand(u, rng) * n for u, n in units.items()]
    seq, bounds = _host_with(arrays, gap=8000)
    for (u, n), (s, e) in zip(units.items(), bounds):
        for probe in (s + (e - s) // 2, s - 1, e + 1):        # middle, and one base outside each edge
            reg = tandem_at(seq, probe)
            assert reg is not None, (u, probe)
            assert reg.unit == u and reg.identity == 1.0
            assert abs(reg.start - s) <= 3 and abs(reg.end - e) <= 3      # chance micro-homology only
            assert reg.copies == n
            assert reg.hor is None                                        # an exact array has no higher order


def test_diverged_array_found_at_the_band_and_unit_is_not_a_harmonic():
    rng = random.Random(11)
    unit = _rand(150, rng)
    arr = "".join(_mutate(unit, 0.02, rng) for _ in range(20))            # ~3 kb at 2 %
    seq, [(s, e)] = _host_with([arr])
    reg = tandem_at(seq, s + len(arr) // 2)
    assert reg is not None
    assert 140 <= reg.unit <= 160, f"unit {reg.unit}: a harmonic (the mummer/min-shift failure mode)"
    assert reg.identity >= 0.8
    assert reg.start <= s + 160 and reg.end >= e - 160                    # covers the array to within one unit


def test_random_sequence_and_homopolymers_yield_nothing():
    seq = _rand(20000, random.Random(3)) + "A" * 400 + _rand(5000, random.Random(4))
    assert scan(seq) == []
    for pos in (5000, 15000, 20200):
        assert tandem_at(seq, pos) is None


def test_scan_finds_and_bounds_every_array():
    rng = random.Random(9)
    u200 = _rand(200, rng)
    arrays = [_rand(10, rng) * 40, _rand(100, rng) * 25,
              "".join(_mutate(u200, 0.02, rng) for _ in range(12))]
    seq, bounds = _host_with(arrays, gap=7000)
    regs = scan(seq)
    assert len(regs) == 3
    for reg, (s, e) in zip(regs, bounds):
        assert abs(reg.start - s) <= reg.unit and abs(reg.end - e) <= reg.unit


def test_vcf_records_carry_tandem_info(tmp_path):
    """A DEL at an array start gets INFO TANDEM_REPEAT; a DEL in unique sequence does not (information only,
    FILTER untouched)."""
    rng = random.Random(21)
    arr = _rand(20, rng) * 30                                             # 600 bp exact array
    seq, [(s, e)] = _host_with([arr], host_len=12000, gap=6000)
    ref = tmp_path / "ref.fa"
    ref.write_text(">c1\n" + "\n".join(seq[i:i + 80] for i in range(0, len(seq), 80)) + "\n")
    pysam.faidx(str(ref))
    cols = ["contig", "start", "end", "type", "size", "ins_size", "support", "support_l", "support_r",
            "edge", "id_median", "id_min", "id_max", "status"]
    rows = [["c1", s, s + 59, "BIG_CIGAR_DEL", 60, 0, 4, 4, 0, 0, 0.999, 0.999, 1.0, ""],
            ["c1", 1001, 1100, "BIG_CIGAR_DEL", 100, 0, 4, 4, 0, 0, 0.999, 0.999, 1.0, ""]]
    tab = tmp_path / "t.tsv"
    pd.DataFrame(rows, columns=cols).to_csv(tab, sep="\t", index=False)
    out = tmp_path / "o.vcf"
    from finddel.vcf_out import write_vcf
    assert write_vcf(str(tab), str(ref), str(out)) == 2
    text = out.read_text()
    assert "##INFO=<ID=TANDEM_REPEAT" in text
    recs = [l.split("\t") for l in text.splitlines() if not l.startswith("#")]
    in_arr = next(r for r in recs if r[1] == str(s - 1))
    m = [f for f in in_arr[7].split(";") if f.startswith("TANDEM_REPEAT=")]
    assert m, in_arr[7]
    span, unit, copies, ident = m[0].split("=")[1].split(",")[0].split(":")
    a, b = (int(x) for x in span.split("-"))
    assert abs(a - s) <= 3 and abs(b - e) <= 3 and int(unit) == 20 and float(ident) == 1.0
    assert in_arr[6] == "PASS"                                            # information only, never a filter
    ctrl = next(r for r in recs if r[1] == "1000")
    assert "TANDEM_REPEAT=" not in ctrl[7]


def _hor_host(rng):
    """Three copies of a higher-order block [141 bp unit x 6 at 2 %][600 bp spacer] (the susan 1331_C shape).
    Three, not two: TRF reports a 2-copy higher-order period of this shape in only 3 of 12 random draws (it did
    report 1331_C's own 2-copy 1,587 bp period); with 3 copies it reports it - the limit is TRF's, stated in
    finddel/tandem.py, not worked around."""
    unit = _rand(141, rng)
    block = "".join(_mutate(unit, 0.02, rng) for _ in range(6)) + _rand(600, rng)
    hor = block + _mutate(block, 0.02, rng) + _mutate(block, 0.02, rng)
    return _host_with([hor], host_len=20000), len(block)


def test_higher_order_repeat_is_attached_to_the_array():
    rng = random.Random(41)
    (seq, [(s, e)]), period = _hor_host(rng)
    for probe in (s + 300, s + period + 300):                            # inside the first and the second array
        reg = tandem_at(seq, probe)
        assert reg is not None and 135 <= reg.unit <= 147, reg
        assert reg.hor is not None, "the 1.4 kb higher-order period is not reported"
        assert abs(reg.hor.unit - period) <= 30 and reg.hor.copies == 3
        assert reg.hor.start <= reg.start and reg.hor.end >= reg.end
    spacer = tandem_at(seq, s + 6 * 141 + 300)                           # between the two arrays: the HOR itself
    assert spacer is not None and abs(spacer.unit - period) <= 30 and spacer.copies == 3


def test_unit_above_1kb_and_plain_duplication_is_not_an_array():
    rng = random.Random(43)
    unit = _rand(1236, rng)
    arr = "".join(_mutate(unit, 0.02, rng) for _ in range(5))
    dup = _rand(1500, rng)
    seq, [(s, e), (s2, e2)] = _host_with([arr, dup + dup], host_len=40000, gap=15000)
    reg = tandem_at(seq, s + 2000)
    assert reg is not None and 1210 <= reg.unit <= 1260, reg            # 3301_C's shape: a unit above 1 kb
    assert tandem_at(seq, s2 + 700) is None                              # 2 copies, no array inside: not a VNTR


def test_refine_writes_tandem_repeat_and_vcf_reports_it(tmp_path):
    rng = random.Random(47)
    (seq, [(s, e)]), period = _hor_host(rng)
    s2 = len(seq) + 2000
    seq = seq + _rand(2000, rng) + "ACGT" * 15 + _rand(3000, rng)      # an STR (unit 4): a tandem repeat too
    ref = tmp_path / "ref.fa"
    ref.write_text(">c1\n" + "\n".join(seq[i:i + 80] for i in range(0, len(seq), 80)) + "\n")
    pysam.faidx(str(ref))
    df = pd.DataFrame({"contig": ["c1"] * 3, "start": [s + 141, s2 + 1, 1001], "end": [s + 281, s2 + 1, 1001],
                       "type": ["BIG_CIGAR_DEL", "INS_PAIR", "INS_PAIR"]})
    from finddel.refine import annotate_tandem
    out = annotate_tandem(df.copy(), str(ref))
    arr = out.tandem_repeat[0].split(",")
    assert len(arr) == 2                                                 # the 141 bp array, then its HOR
    units = [int(x.split(":")[1]) for x in arr]
    assert 135 <= units[0] <= 147 and abs(units[1] - period) <= 30
    assert int(out.tandem_repeat[1].split(":")[1]) == 4 and not out.tandem_repeat[2]
    assert annotate(seq, [s + 141, s + 281]) == arr                      # one definition for refine and vcf
    cols = ["contig", "start", "end", "type", "size", "ins_size", "support", "support_l", "support_r",
            "edge", "id_median", "id_min", "id_max", "status"]
    rows = pd.DataFrame([["c1", s + 141, s + 281, "BIG_CIGAR_DEL", 141, 0, 4, 4, 0, 0, 0.999, 0.999, 1.0, ""]],
                        columns=cols)
    rows["tandem_repeat"] = out.tandem_repeat[:1].tolist()
    tab = tmp_path / "t.tsv"
    rows.to_csv(tab, sep="\t", index=False)
    vcf = tmp_path / "o.vcf"
    from finddel.vcf_out import write_vcf
    assert write_vcf(str(tab), str(ref), str(vcf)) == 1
    rec = [l.split("\t") for l in vcf.read_text().splitlines() if not l.startswith("#")][0]
    assert "TANDEM_REPEAT=" + out.tandem_repeat[0] in rec[7].split(";")   # the VCF writes what refine decided
    assert rec[6] == "PASS"
    # and the GFF3 beside it (Geneious): every tandem repeat of the contig, the record named on its array and HOR
    gff = tmp_path / "o.tandem.gff3"
    assert gff.exists()
    feats = [l.split("\t") for l in gff.read_text().splitlines() if not l.startswith("#")]
    assert all(f[0] == "c1" and f[2] == "tandem_repeat" and int(f[3]) <= int(f[4]) for f in feats)
    attrs = [dict(x.split("=", 1) for x in f[8].split(";")) for f in feats]
    named = [a for a in attrs if "finddel_DEL_1" in a.get("indels", "").split(",")]
    assert sorted(a["Name"].split("_")[0] for a in named) == ["HOR", "TR"]
    hor = next(a for a in named if a["Name"].startswith("HOR"))
    arr = next(a for a in named if a["Name"].startswith("TR"))
    assert arr["ID"] in hor["higher_order_of"].split(",")
    assert len(hor["higher_order_of"].split(",")) == 3                   # the HOR holds all three 141 bp arrays
    assert any(a["unit"] == "4" for a in attrs)                          # the STR is in the file, no record on it
    for e in out.tandem_repeat[0].split(","):                            # every VCF entry has its feature
        s_, e_ = (int(x) for x in e.split(":")[0].split("-"))
        assert any(abs(int(f[3]) - s_) <= int(e.split(":")[1]) and abs(int(f[4]) - e_) <= int(e.split(":")[1])
                   for f in feats)


def test_harmonic_entries_are_dropped_and_units_above_trf_ceiling_refused():
    """TRF reports a diverged array at its unit AND at multiples (1,000 for 500 on the sweep, 423 for 141 on
    1331_C); only the fundamental is an array. MaxPeriod above 2000 makes TRF report nothing, so it is refused."""
    import pytest
    from finddel.tandem import TandemRegion, _layers
    # the rule itself on TRF-shaped entries: the 1,000 bp entry scores HIGHER (TRF's choice on the sweep's
    # tandem_sp20000_d0.02 s2) and is still dropped, the 500 bp array covering it stays
    ents = [TandemRegion(1001, 5000, 500, 8, 0.97, "", score=6000, copies_f=8.0),
            TandemRegion(1001, 5000, 1000, 4, 0.97, "", score=6500, copies_f=4.0)]
    arrays = _layers(ents, 2, 3).arrays
    assert [a.unit for a in arrays] == [500]
    # a sub-period whose copies align clearly worse is the larger unit's internal motif (397_C: 32 @ 0.75 inside
    # 96 @ 0.96, the 50 @ 0.73 too): the better-aligned period stays
    ents = [TandemRegion(1970074, 1970553, 32, 15, 0.75, "", score=348, copies_f=14.8),
            TandemRegion(1970098, 1970552, 96, 5, 0.96, "", score=716, copies_f=4.7),
            TandemRegion(1970155, 1970552, 50, 8, 0.73, "", score=348, copies_f=8.2)]
    assert [a.unit for a in _layers(ents, 2, 3).arrays] == [96]
    # ... but a 2-point difference on a short alignment is noise: 1331_C's 141 bp array stays against 423 @ 0.94
    ents = [TandemRegion(198156, 199129, 141, 7, 0.92, "", score=1535, copies_f=6.9),
            TandemRegion(198156, 199131, 423, 2, 0.94, "", score=1690, copies_f=2.3)]
    assert [a.unit for a in _layers(ents, 2, 3).arrays] == [141]
    rng = random.Random(53)
    unit = _rand(500, rng)
    arr = "".join(_mutate(unit, 0.02, rng) for _ in range(8))
    seq, [(s, e)] = _host_with([arr], host_len=15000)
    regs = scan(seq)
    assert len(regs) == 1 and 495 <= regs[0].unit <= 505, regs
    with pytest.raises(ValueError):
        scan(seq, max_unit=5000)


def _classes_host(rng):
    """[300 bp x 10 at 2 %] ... [13 bp x 12 exact] ... [60 bp x 2] in random host; the 1-based starts."""
    u300, u13, u60 = _rand(300, rng), _rand(13, rng), _rand(60, rng)
    a1 = _mutate(u300 * 10, 0.02, rng)
    seq, bounds = _host_with([a1, u13 * 12, u60 * 2], host_len=24000, gap=6000, rng=rng)
    return seq, bounds, u300, u60


def test_tandem_class_decides_by_sequence_not_position():
    """TR_CLASS: an event at an array is a copy-number change only when its SEQUENCE is the array's units
    (shuai 2026-09-30). The susan audit's shapes: whole units deleted / inserted -> copy_number; an element
    inserted into a microsatellite -> in_array; a deletion running past the array end -> partial; a change inside
    one 300 bp copy (60 bp, above the 50 bp event floor) -> sub_unit; 2 -> 5 copies, an array on the ALT side only -> copy_number; the whole
    microsatellite deleted -> whole_array; no array -> None."""
    from finddel.tandem import tandem_classes
    rng = random.Random(53)
    seq, [(s1, e1), (s2, e2), (s3, e3)], u300, u60 = _classes_host(rng)
    ev = [(s1 - 1, 900, "", 1.0),                              # 3 units deleted at the array start
          (s1 - 1, 0, (u300 * 2)[:450], 0.999),                # 1.5 units inserted
          (s2 + 25, 0, _rand(1300, rng), 0.999),               # IS-like element into the microsatellite
          (s3 - 1, 0, u60 * 3, 1.0),                           # 2 -> 5 copies: no reference array (2 copies)
          (s1 + 100, 60, "", 1.0),                             # 60 bp inside one unit
          (e1 - 600, 2600, "", 1.0),                           # 2 units + 2 kb of unique flank
          (s2 - 1, e2 - s2 + 1, "", 1.0),                      # the whole microsatellite
          (1000, 500, "", 1.0)]                                # unique sequence
    got = tandem_classes(seq, ev)
    assert [g.cls if g else None for g in got] == [
        "copy_number", "copy_number", "in_array", "copy_number", "sub_unit", "partial", "whole_array", None], \
        [g.fmt() if g else None for g in got]
    assert got[0].delta == -3.0 and 295 <= got[0].unit <= 305 and got[0].kind == "VNTR"
    assert got[1].delta == 1.5 and got[3].delta == 3.0 and got[3].unit == 60
    assert got[2].identity < 0.7 and got[0].identity > 0.95       # far apart: unit sequence vs a foreign element
    assert 0.1 < got[5].frac < 0.5


def test_tandem_class_rep_and_hor_unit():
    """A replacement is a copy-number change only when both parts are units of one array (net change); one HOR
    block deleted is a copy-number change of the HOR unit, not of the 141 bp array (the spacer is not its units)."""
    from finddel.tandem import tandem_classes
    rng = random.Random(59)
    seq, [(s1, e1), _, _], u300, _ = _classes_host(rng)
    rep = tandem_classes(seq, [(s1 - 1, 600, u300 * 4, 1.0), (s1 - 1, 600, _rand(400, rng), 1.0)])
    assert rep[0].cls == "copy_number" and rep[0].delta == 2.0, rep[0].fmt()
    assert rep[1].cls == "partial", rep[1].fmt()
    (hs, [(s, e)]), period = _hor_host(random.Random(41))
    got = tandem_classes(hs, [(s + period - 1, period, "", 1.0)])[0]
    assert got.cls == "copy_number" and abs(got.unit - period) <= 30 and got.delta == -1.0, got.fmt()


def test_vcf_writes_tr_class(tmp_path):
    """finddel vcf writes INFO TR_CLASS beside TANDEM_REPEAT (information only: FILTER untouched); a record with
    no array on either haplotype gets none."""
    rng = random.Random(61)
    unit = _rand(20, rng)
    seq, [(s, e)] = _host_with([unit * 30], host_len=12000, gap=6000, rng=rng)
    ref = tmp_path / "ref.fa"
    ref.write_text(">c1\n" + "\n".join(seq[i:i + 80] for i in range(0, len(seq), 80)) + "\n")
    pysam.faidx(str(ref))
    cols = ["contig", "start", "end", "type", "size", "ins_size", "support", "support_l", "support_r",
            "edge", "id_median", "id_min", "id_max", "status"]
    rows = [["c1", s, s + 59, "BIG_CIGAR_DEL", 60, 0, 4, 4, 0, 0, 0.999, 0.999, 1.0, ""],
            ["c1", 1001, 1100, "BIG_CIGAR_DEL", 100, 0, 4, 4, 0, 0, 0.999, 0.999, 1.0, ""]]
    tab = tmp_path / "t.tsv"
    pd.DataFrame(rows, columns=cols).to_csv(tab, sep="\t", index=False)
    out = tmp_path / "o.vcf"
    from finddel.vcf_out import write_vcf
    assert write_vcf(str(tab), str(ref), str(out)) == 2
    text = out.read_text()
    assert "##INFO=<ID=TR_CLASS" in text
    recs = {l.split("\t")[1]: l.split("\t") for l in text.splitlines() if not l.startswith("#")}
    f = [x for x in recs[str(s - 1)][7].split(";") if x.startswith("TR_CLASS=")]
    assert f and f[0].startswith("TR_CLASS=copy_number:VNTR:") and ":20:-3.00:" in f[0], recs[str(s - 1)][7]
    assert recs[str(s - 1)][6] == "PASS"
    assert "TR_CLASS=" not in recs["1000"][7]


def _dup_host(rng, unit_len=600):
    """A random host holding ONE copy of a random unit (no TRF array anywhere): (seq, unit, anchor) with anchor =
    the 1-based last base of the copy (a VCF POS for an insertion right after it)."""
    u = _rand(unit_len, rng)
    seq, [(s, e)] = _host_with([u], host_len=40000, gap=6000, rng=rng)
    return seq, u, e


def test_tr_class_plain_duplication_is_copy_number():
    """A plain duplication of the reference segment adjacent to the breakpoint, or its reversal, is a copy-number
    change for TR_CLASS although no haplotype holds an array of >= 3 copies (susan CPR 1492_C: ONE 630 bp copy in
    the reference, 1-6 copies in the reads; 1 -> 2 and 2 -> 1 were None, 1 -> 3 copy_number, 2026-10-02)."""
    from finddel.tandem import tandem_classes
    rng = random.Random(67)
    seq, u, e = _dup_host(rng)
    s = e - len(u) + 1
    got = tandem_classes(seq, [(e, 0, u, 1.0),                            # 1 -> 2: the copy duplicated after itself
                               (s - 1, 0, u, 1.0),                        # 1 -> 2: inserted before the copy (right-side copy)
                               (e, 0, _mutate(u, 0.02, rng), 0.999),      # a diverged inserted copy
                               (e, 0, u * 2, 1.0)])                       # 1 -> 3: the TRF path, unchanged
    assert [g.cls if g else None for g in got] == ["copy_number"] * 4, [g.fmt() if g else None for g in got]
    assert got[0].delta == 1.0 and got[0].unit == len(u) and got[0].kind == "VNTR"
    assert got[0].start == s and got[0].end == e, got[0].fmt()           # the array = the reference copy + the insert
    assert got[1].delta == 1.0 and got[1].unit == len(u)
    assert got[2].delta == 1.0 and 0.95 <= got[2].identity < 1.0
    assert got[3].delta == 2.0 and got[3].unit == len(u)
    two = seq[:e] + u + seq[e:]                                           # 2 copies in the reference
    got = tandem_classes(two, [(e, len(u), "", 1.0),                      # 2 -> 1
                               (e, len(u), u * 2, 1.0)])                  # REP: one copy out, two in = net +1
    assert got[0].cls == "copy_number" and got[0].delta == -1.0 and got[0].unit == len(u), got[0].fmt()
    assert got[0].start == s and got[0].end == e + len(u)
    assert got[1].cls == "copy_number" and got[1].delta == 1.0, got[1].fmt()


def test_tr_class_random_insert_beside_random_flank_is_none():
    """The duplication test is the whole-S unit test (error budget + shuffle): a random insert is not a copy of its
    flank, and a copy of a segment that is NOT adjacent to the breakpoint is not a duplication of its neighbour."""
    from finddel.tandem import tandem_classes
    rng = random.Random(71)
    seq, u, e = _dup_host(rng)
    got = tandem_classes(seq, [(e, 0, _rand(600, rng), 1.0),              # random insert after the copy
                               (e, 300, _rand(300, rng), 1.0),            # random replacement
                               (e + 300, 0, u, 1.0),                      # the copy inserted 300 bp away from itself
                               (e + 300, 600, "", 1.0)])                  # 600 bp of unique flank deleted
    assert [g.cls if g else None for g in got] == [None] * 4, [g.fmt() if g else None for g in got]


def test_tandem_at_still_ignores_plain_duplication():
    """The annotation layer (TANDEM_REPEAT / GFF3) keeps TRF's rule: 2 copies with no array inside are not an array."""
    rng = random.Random(73)
    seq, u, e = _dup_host(rng)
    two = seq[:e] + u + seq[e:]
    assert tandem_at(two, e) is None and tandem_at(two, e + 10) is None
    assert annotate(two, [e, e + 1]) == [""] or all(not a for a in annotate(two, [e, e + 1]))


def test_tr_class_partial_copy_is_not_a_duplication():
    """Two thirds of the adjacent copy followed by unrelated sequence aligns at ~0.8 overall and is NOT a plain
    duplication (susan 435_C DEL_41, 2826_C INS_40_a1: quarters 1.0 / 1.0 / 0.6 / 0.7); a copy diverged uniformly
    at 5 % is."""
    from finddel.tandem import tandem_classes
    rng = random.Random(79)
    seq, u, e = _dup_host(rng)
    got = tandem_classes(seq, [(e, 0, u[:400] + _rand(200, rng), 1.0),       # 2/3 copy + 1/3 random
                               (e, 0, _mutate(u, 0.05, rng), 1.0)])          # a 5 %-diverged whole copy
    assert [g.cls if g else None for g in got] == [None, "copy_number"], [g.fmt() if g else None for g in got]
