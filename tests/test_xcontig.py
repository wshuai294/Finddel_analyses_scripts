import random
import pandas as pd
import pysam
from finddel.xcontig import PartnerResolver, Link, resolve
from finddel.signals import signals_from_read, SPLIT_XCTG

RC = str.maketrans("ACGT", "TGCA")


def _ref(tmp_path, seqs):
    fa = tmp_path / "ref.fa"
    fa.write_text("".join(f">{k}\n{v}\n" for k, v in seqs.items()))
    pysam.faidx(str(fa))
    return str(fa)


def test_cross_contig_sa_signal():
    h = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6"}, "SQ": [{"SN": "c1", "LN": 100000}, {"SN": "c2", "LN": 100000}]})
    a = pysam.AlignedSegment(h); a.query_name = "r"; a.reference_id = 0; a.reference_start = 40000; a.mapping_quality = 60
    a.cigarstring = "6000M4000S"; a.query_sequence = "A" * 10000; a.set_tag("NM", 0)
    a.set_tag("SA", "c2,20001,+,6000S4000M,60,0;")
    sig = {s.kind: s for s in signals_from_read(a, min_clip=200)}
    assert SPLIT_XCTG in sig and sig[SPLIT_XCTG].pos == 46000 and sig[SPLIT_XCTG].partner.startswith("c2:20001:+:END")


def test_alt_contig_inversion_deletion_insertion(tmp_path):
    rng = random.Random(61)
    main = "".join(rng.choice("ACGT") for _ in range(120000))
    A, B = 50000, 53000
    inv_alt = main[30000:A] + main[A:B].translate(RC)[::-1] + main[B:80000]           # inverted block, +-20 kb flanks
    del_alt = main[30000:A] + main[B + 9000:80000]                                     # 12 kb deleted (A .. B+9000)
    ins = "".join(rng.choice("ACGT") for _ in range(20000))
    ins_alt = main[30000:A] + ins + main[A:80000]                                      # 20 kb inserted at A
    foreign = "".join(rng.choice("ACGT") for _ in range(30000)) + main[A - 3000:A]     # shares only one flank
    ref = _ref(tmp_path, {"main": main, "alt_inv": inv_alt, "alt_del": del_alt, "alt_ins": ins_alt, "foreign": foreign})
    res = PartnerResolver(ref, None)
    b, q = res.align("main", A, "alt_inv"); ev = res.events(b, q, "main", A)
    assert [e["type"] for e in ev] == ["INV"] and abs(ev[0]["start"] - A) <= 5 and abs(ev[0]["end"] - B) <= 5
    b, q = res.align("main", A, "alt_del"); ev = res.events(b, q, "main", A)
    assert [e["type"] for e in ev] == ["DEL"] and abs(ev[0]["size"] - 12000) <= 5
    b, q = res.align("main", A, "alt_ins"); ev = res.events(b, q, "main", A)
    assert [e["type"] for e in ev] == ["INS"] and abs(ev[0]["size"] - 20000) <= 5 and ev[0]["seq"][100:200] == ins[100:200]
    b, q = res.align("main", A, "foreign")
    assert not res.anchored(b, A)   # one flank only: not an allelic contig
    # reverse-complemented partner is normalised
    (tmp_path / "rc").mkdir()
    ref2 = _ref(tmp_path / "rc", {"main": main, "alt_inv_rc": inv_alt.translate(RC)[::-1]})
    res2 = PartnerResolver(ref2, None)
    b, q = res2.align("main", A, "alt_inv_rc"); ev = res2.events(b, q, "main", A)
    assert [e["type"] for e in ev] == ["INV"] and abs(ev[0]["start"] - A) <= 5


def test_resolve_dedups_across_links(tmp_path):
    rng = random.Random(62)
    main = "".join(rng.choice("ACGT") for _ in range(120000)); A, B = 50000, 53000
    alt = main[30000:A] + main[A:B].translate(RC)[::-1] + main[B:80000]
    ref = _ref(tmp_path, {"main": main, "alt": alt, "alt2": alt.translate(RC)[::-1]})
    cand = pd.DataFrame([dict(contig="main", start=A, end=A, type="XCTG_LINK", size=0, ins_size=0, support=2, support_l=2, support_r=0, edge=0,
                              id_median=1.0, id_min=1.0, id_max=1.0, partners="alt:20000:2", reads="r1,r2"),
                         dict(contig="main", start=B, end=B, type="XCTG_LINK", size=0, ins_size=0, support=2, support_l=2, support_r=0, edge=0,
                              id_median=1.0, id_min=1.0, id_max=1.0, partners="alt2:23000:2", reads="r3,r4")])
    # the read-based row the two links corroborate: without it the event is evidence only and is not called
    cand = pd.concat([cand, pd.DataFrame([dict(contig="main", start=A + 1, end=B, type="INV", size=B - A, ins_size=0, support=6, support_l=3,
                                               support_r=3, edge=0, id_median=1.0, id_min=1.0, id_max=1.0, partners=None, reads="m1,m2")])],
                     ignore_index=True)
    links = [Link("main", A, "alt", None, {"r1", "r2"}), Link("main", B, "alt2", None, {"r3", "r4"})]
    out = resolve(cand, links, ref, None, log=lambda m: None)
    inv = out[out["type"] == "INV"]
    # both links resolve to ONE event (the de-duplication key), so the row is annotated once and lists both partners
    assert len(inv) == 1 and "alt" in inv.iloc[0].partners and "alt2" in inv.iloc[0].partners
    assert inv.iloc[0].support == 6 + 4            # an INV row adds the link reads to its own carriers
    assert str(inv.iloc[0].status).count("via alternative contig") == 1


def test_resolve_reports_on_the_linking_contig(tmp_path):
    """The call stays in the coordinates of the contig whose reads produced the link, even when the partner contig
    is longer or better covered (shuai, 2026-09-17)."""
    rng = random.Random(63)
    main = "".join(rng.choice("ACGT") for _ in range(120000)); A = 50000
    ins = "".join(rng.choice("ACGT") for _ in range(8000))
    alt = "".join(rng.choice("ACGT") for _ in range(100000)) + main[20000:A] + ins + main[A:90000] + "".join(rng.choice("ACGT") for _ in range(100000))
    ref = _ref(tmp_path, {"main": main, "alt_long": alt})       # partner is 2.6x longer than the linking contig
    cand = pd.DataFrame([dict(contig="main", start=A, end=A, type="XCTG_LINK", size=0, ins_size=0, support=3, support_l=3, support_r=0, edge=0,
                              id_median=1.0, id_min=1.0, id_max=1.0, partners="alt_long:130000:3", reads="r1,r2,r3")])
    cand = pd.concat([cand, pd.DataFrame([dict(contig="main", start=A, end=A, type="INS_PAIR", size=0, ins_size=0, support=4, support_l=2,
                                               support_r=2, edge=0, id_median=1.0, id_min=1.0, id_max=1.0, partners=None, reads="m1,m2")])],
                     ignore_index=True)
    out = resolve(cand, [Link("main", A, "alt_long", 130000, {"r1", "r2", "r3"})], ref, None, log=lambda m: None)
    assert list(out.contig.unique()) == ["main"]           # never a row in the partner's coordinates
    rows = out[out["type"] == "INS_PAIR"]
    assert len(rows) == 1 and rows.iloc[0].contig == "main" and rows.iloc[0].partners == "alt_long"
    assert rows.iloc[0].partner_event == "INS:8000" or abs(int(rows.iloc[0].partner_event.split(":")[1]) - 8000) <= 5
    assert not (out["type"] == "INS").any()                # the partner alone calls nothing


def test_partner_identity_separates_alleles_from_homologs(tmp_path):
    """shuai, 2026-09-17: a true alternative-allele contig matches this contig at ~100 % around the event and its
    insert is taken as the ALT; a partner at ~70 % with two exact 1.5 kb anchors is another organism's homologous
    region and is reported with a low PARTNER_IDENTITY (FILTER PARTNER_HOMOLOG in the VCF)."""
    rng = random.Random(64)
    main = "".join(rng.choice("ACGT") for _ in range(160000)); A, B = 50000, 110000
    ins, ins2 = ("".join(rng.choice("ACGT") for _ in range(n)) for n in (8000, 6000))

    def diverge(seq, rate):
        out = list(seq)
        for i in range(len(out)):
            if rng.random() < rate:
                out[i] = rng.choice("ACGT".replace(out[i], ""))
        return "".join(out)

    allele = main[30000:A] + ins + main[A:80000]
    homolog = diverge(main[90000:B - 1500], 0.30) + main[B - 1500:B] + ins2 + main[B:B + 1500] + diverge(main[B + 1500:140000], 0.30)
    ref = _ref(tmp_path, {"main": main, "alt_allele": allele, "alt_homolog": homolog})
    fa_out = tmp_path / "xctg.fa"
    cand = pd.DataFrame([dict(contig="main", start=A, end=A, type="XCTG_LINK", size=0, ins_size=0, support=3, support_l=3, support_r=0, edge=0,
                              id_median=1.0, id_min=1.0, id_max=1.0, partners="alt_allele:20000:3", reads="r1,r2,r3")])
    out = resolve(cand, [Link("main", A, "alt_allele", 20000, {"r1", "r2", "r3"}), Link("main", B, "alt_homolog", 20000, {"h1", "h2"})],
                  ref, None, log=lambda m: None, fasta_out=str(fa_out))
    # NEITHER partner has a read-based row at its site, so neither is called: the partner corroborates, it does not
    # call (shuai, 2026-09-21; before that both became rows whose support was borrowed from the link's clip reads)
    assert len(out) == len(cand) and not (out["type"] == "INS").any()
    # the measurement itself still happens and still separates the two: the numbers reach the log and the FASTA
    assert not fa_out.exists()
    recs = list(pysam.FastxFile(str(fa_out) + ".partner.fa"))
    by = {r.name: r for r in recs}
    allele = next(r for r in recs if "partner=alt_allele" in (r.comment or ""))
    homolog = next(r for r in recs if "partner=alt_homolog" in (r.comment or ""))
    assert abs(len(allele.sequence) - 8000) <= 5 and ins[1000:1200] in allele.sequence
    assert "by=alt_contig" in (allele.comment or "")
    assert float(allele.comment.split("partner_identity=")[1].split()[0]) >= 0.999
    assert float(allele.comment.split("partner_coverage=")[1].split()[0]) >= 0.9
    # the homolog aligns only through its two exact anchors: high identity of what aligns, tiny coverage
    assert float(homolog.comment.split("partner_coverage=")[1].split()[0]) < 0.3
    assert len(by) == 2


def test_partner_event_annotates_the_pair_row_instead_of_replacing_it(tmp_path):
    """shuai, 2026-09-17: a high-identity partner never short-circuits extension. The INS_PAIR row at the site keeps
    its type and support (finddel extend will walk it) and carries the partner event as evidence."""
    rng = random.Random(65)
    main = "".join(rng.choice("ACGT") for _ in range(120000)); A = 50000
    ins = "".join(rng.choice("ACGT") for _ in range(8000))
    ref = _ref(tmp_path, {"main": main, "alt": main[30000:A] + ins + main[A:80000]})
    cand = pd.DataFrame([dict(contig="main", start=A, end=A, type="INS_PAIR", size=6000, ins_size=6000, support=7, support_l=4, support_r=3, edge=0,
                              id_median=1.0, id_min=1.0, id_max=1.0, partners="", reads="p1,p2,p3,p4,p5,p6,p7", status="")])
    out = resolve(cand, [Link("main", A, "alt", 20000, {"r1", "r2"})], ref, None, log=lambda m: None, fasta_out=str(tmp_path / "x.fa"))
    assert list(out["type"]) == ["INS_PAIR"] and int(out.iloc[0].support) == 7
    assert out.iloc[0].partners == "alt" and out.iloc[0].partner_event.startswith("INS:") and out.iloc[0].partner_identity >= 0.999


def test_partner_class():
    from finddel.xcontig import partner_class
    assert partner_class(0.9998, 0.9998, 1.0) == "allele"
    assert partner_class(0.9998, 0.9998, 0.3) == "homolog"        # anchors only, the rest of the flanks unaligned
    assert partner_class(0.97, 0.91, 0.9) == "homolog"            # a divergent flank
    assert partner_class(None, None, None) is None
    assert partner_class(0.9998, None, 0.7) == "allele"


def test_resolve_writes_the_partner_class(tmp_path):
    rng = random.Random(66)
    main = "".join(rng.choice("ACGT") for _ in range(160000)); A, B = 50000, 110000
    ins, ins2 = ("".join(rng.choice("ACGT") for _ in range(n)) for n in (8000, 6000))

    def diverge(seq, rate):
        out = list(seq)
        for i in range(len(out)):
            if rng.random() < rate:
                out[i] = rng.choice("ACGT".replace(out[i], ""))
        return "".join(out)

    allele = main[30000:A] + ins + main[A:80000]
    homolog = diverge(main[90000:B - 1500], 0.30) + main[B - 1500:B] + ins2 + main[B:B + 1500] + diverge(main[B + 1500:140000], 0.30)
    ref = _ref(tmp_path, {"main": main, "alt_allele": allele, "alt_homolog": homolog})
    cand = pd.DataFrame([dict(contig="main", start=A, end=A, type="INS_PAIR", size=3000, ins_size=3000, support=5, support_l=3, support_r=2, edge=0,
                              id_median=1.0, id_min=1.0, id_max=1.0, partners="", reads="a1,a2,a3,a4,a5", status=""),
                         dict(contig="main", start=B, end=B, type="INS_PAIR", size=2000, ins_size=2000, support=4, support_l=2, support_r=2, edge=0,
                              id_median=1.0, id_min=1.0, id_max=1.0, partners="", reads="h1,h2,h3,h4", status="")])
    out = resolve(cand, [Link("main", A, "alt_allele", 20000, {"a1"}), Link("main", B, "alt_homolog", 20000, {"h1"})],
                  ref, None, log=lambda m: None, fasta_out=str(tmp_path / "x.fa"))
    by = {int(r.start): r for _, r in out.iterrows()}
    assert by[A].type == "INS_PAIR" and by[A].partner_class == "allele" and "partner=allele" in by[A].status
    assert by[B].type == "INS_PAIR" and by[B].partner_class == "homolog" and "partner=homolog" in by[B].status


def test_uncalled_partner_events_are_reported_in_the_log(tmp_path):
    """Finddel reports everything it drops (vcf_out prints its skipped rows); a partner event that no read-based row
    shows is not called, so the count has to reach the log instead of vanishing silently."""
    rng = random.Random(65)
    main = "".join(rng.choice("ACGT") for _ in range(120000)); A = 50000
    ins = "".join(rng.choice("ACGT") for _ in range(8000))
    alt = main[30000:A] + ins + main[A:80000]
    ref = _ref(tmp_path, {"main": main, "alt": alt})
    cand = pd.DataFrame([dict(contig="main", start=A, end=A, type="XCTG_LINK", size=0, ins_size=0, support=3, support_l=3, support_r=0, edge=0,
                              id_median=1.0, id_min=1.0, id_max=1.0, partners="alt:20000:3", reads="r1,r2,r3")])
    msgs = []
    out = resolve(cand, [Link("main", A, "alt", 20000, {"r1", "r2", "r3"})], ref, None, log=msgs.append)
    assert len(out) == len(cand)
    line = next(m for m in msgs if "no read-based row" in m)
    assert "1 with no read-based row (evidence only, not called)" in line
    assert "0 attached to read-based rows" in line


def test_a_repeat_copy_is_not_an_anchor(tmp_path):
    """An anchor must be long, accurate AND uniquely placed. A single copy of a multi-copy mobile element is long
    and exact but says nothing about where the partner belongs: susan 2678_C carries six 100 %-identical copies of
    a 1,298 bp integrative element, and a partner contig sharing nothing with it but two of those copies anchored
    on them and yielded a 17,850 bp "deletion" that is only the spacing of two copies (shuai, 2026-09-21)."""
    rng = random.Random(66)
    el = "".join(rng.choice("ACGT") for _ in range(1300))          # the mobile element
    seg = lambda n: "".join(rng.choice("ACGT") for _ in range(n))
    # the host carries the element three times inside one 50 kb window, so a copy of it identifies no position
    main = seg(40000) + el + seg(6000) + el + seg(9000) + el + seg(40000)
    A = 40000 + 1300                                                # just after the first copy
    partner = seg(9000) + el + seg(9000)                            # shares ONLY the element with the host
    ref = _ref(tmp_path, {"main": main, "rep_partner": partner})
    res = PartnerResolver(ref, None)
    blocks, q = res.align("main", A, "rep_partner")
    assert blocks, "the element does align; it is the anchoring that must be refused"
    assert all(b.get("mapq") is not None for b in blocks), "_split_hit must carry minimap2's MAPQ onto every block"
    assert max(b["r_en"] - b["r_st"] for b in blocks) >= 1000       # long enough to pass the old length bar
    assert max(b["ident"] for b in blocks) >= 0.99                  # and accurate enough to pass the old identity bar
    assert not res.anchored(blocks, A)                              # but not uniquely placed
    assert res.events(blocks, q, "main", A) == []                   # so no event is read off the chain
    # the same test with the uniqueness condition switched off is what HEAD did
    assert res.anchored(blocks, A, min_mapq=0), "without the MAPQ condition the repeat copies DO anchor"
