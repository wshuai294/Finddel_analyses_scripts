import io

import pandas as pd
import pytest
from finddel.candidates import big_events
from finddel.molecules import PROFILE_COLUMNS
from finddel.signals import SPLIT_REP, CLIP_L, CLIP_R, CIGAR_DEL


def _S(contig, pos, kind, size, read, end=None, ins=None, ident=0.999, jseq=None, clip_seq=None, mapq=60, partner=None):
    """Signal object (for _ref_and_df) with the read's junction segment `jseq`."""
    from finddel.signals import Signal
    return Signal(contig, pos, kind, size, read, "+", mapq, end=end, clip_seq=clip_seq, identity=ident, ins_size=ins,
                  partner=partner, junction_seq=jseq)


def _mol(ref, start, end, insert=""):
    """Carrier molecule of the placement [start, end] (1-based closed deleted interval, `insert` between the flanks)
    and the 0-based index of its first base after the left flank."""
    return ref[:start - 1] + insert + ref[end:], start - 1


def _jseq(mol, j, shift=0, F=500, span=0, subs=0, seed=0):
    """The read's junction segment: F bases before index j + shift and F after j + shift + span (span = insert
    length for REP), with `subs` substitutions (sequencing errors)."""
    seg = list(mol[j + shift - F:j + shift + span + F])
    if subs:
        import random
        rng = random.Random(seed)
        for _ in range(subs):
            k = rng.randrange(len(seg)); seg[k] = "ACGT".replace(seg[k], "")[rng.randrange(3)]
    return "".join(seg)


def _del_reads(ref, start, end, kind, names, shift=0, insert="", subs=0):
    """Signals of `names` reads carrying the deletion / replacement [start, end]: the same molecule, the junction
    segment windowed `shift` bases later (a placement inside a junction homology)."""
    mol, j = _mol(ref, start, end, insert)
    return [_S("c1", start + shift, kind, end - start + 1, n, end=end + shift, ins=len(insert) if insert else 0,
               jseq=_jseq(mol, j, shift, span=len(insert), subs=subs, seed=i), clip_seq=insert or None) for i, n in enumerate(names)]


def test_read_linked_replacement_absorbs_clip_clusters(tmp_path):
    """3 reads through both junctions of a replacement (10 kb deleted at 50000-59999, 8 kb inserted) and 2 reads
    clipped at one junction each whose tails are the insert's ends: ONE REP row of 5 reads (the clipped reads'
    consensus lies inside the spanned allele's haplotype, finddel/molecules.py). Without a BAM a read's window is
    rebuilt from its signal's coordinates, so aligner jitter is tested where a junction homology makes it real
    (test_jittered_placements_of_one_deletion_merge_and_nearby_different_deletions_do_not)."""
    ins = _rand(8000, 3)
    mol, j = _mol(_rand(200000, 7), 50000, 59999, ins)
    sig = []
    for i in range(3):
        sig.append(_S("c1", 50000, SPLIT_REP, 10000, f"r{i}", end=59999, ins=8000, jseq=_jseq(mol, j, 0, span=8000), clip_seq=ins))
    sig.append(_S("c1", 49999, CLIP_R, 5000, "cr1", clip_seq=ins[:5000]))
    sig.append(_S("c1", 60000, CLIP_L, 4000, "cl1", clip_seq=ins[-4000:]))
    ref, fa, tsv, df = _ref_and_df(tmp_path, sig, length=200000)
    out = big_events(df, {"c1": 200000}, min_size=1000, min_support=2, min_clip=1000, min_clip_support=1, ref_fasta=fa)
    rep = out[out["type"] == "REP"]
    assert len(rep) == 1, out[["type", "start", "end", "support"]]
    r = rep.iloc[0]
    assert (r.start, r.end, int(r["size"]), int(r.ins_size)) == (50000, 59999, 10000, 8000)
    assert r.support == 5 and {"cr1", "cl1"} <= set(r.reads.split(","))
    assert not out["type"].isin(["CLIP_R_ONLY", "CLIP_L_ONLY", "REP_PAIR"]).any()


def test_unlinked_distant_clips_stay_one_sided(tmp_path):
    """Two clip clusters 40 kb apart with unrelated novel tails: no read links them, no tail bridges them, beyond
    every pairing window: two one-sided rows."""
    sig = [_S("c1", 50000, CLIP_R, 6000, f"a{i}", clip_seq=_rand(6000, 31)) for i in range(3)]
    sig += [_S("c1", 90000, CLIP_L, 6000, f"b{i}", clip_seq=_rand(6000, 32)) for i in range(3)]
    ref, fa, tsv, df = _ref_and_df(tmp_path, sig, length=200000)
    out = big_events(df, {"c1": 200000}, min_size=1000, min_support=2, min_clip=1000, min_clip_support=2, ref_fasta=fa)
    assert sorted(out["type"]) == ["CLIP_L_ONLY", "CLIP_R_ONLY"], out[["type", "start", "support", "status"]]


def test_pure_deletion_unchanged(tmp_path):
    ref = _rand(200000, 7)
    ref, fa, tsv, df = _ref_and_df(tmp_path, _del_reads(ref, 70000, 81999, CIGAR_DEL, [f"d{i}" for i in range(4)]), length=200000)
    out = big_events(df, {"c1": 200000}, min_size=10000, min_support=2, ref_fasta=fa)
    assert list(out["type"]) == ["DEL"] and int(out.iloc[0]["size"]) == 12000 and int(out.iloc[0].ins_size) == 0


def _ref_and_df(tmp_path, signals, length=1400000, seed=7, ref=None):
    """Synthetic reference FASTA (random, or the given `ref`) + signals TSV with sequences -> (ref_seq, ref_fasta, tsv, df)."""
    import random
    from finddel.signals import write_signals_tsv
    rng = random.Random(seed)
    ref = ref or "".join(rng.choice("ACGT") for _ in range(length))
    fa = tmp_path / "ref.fa"
    fa.write_text(">c1\n" + "\n".join(ref[i:i + 80] for i in range(0, len(ref), 80)) + "\n")
    import pysam
    pysam.faidx(str(fa))
    tsv = tmp_path / "sig.tsv"
    write_signals_tsv(signals, str(tsv), with_seq=True)
    return ref, str(fa), str(tsv), pd.read_csv(tsv, sep="\t")


def _alts(fasta) -> dict:
    """{alt_seq pointer: sequence} of a big-events FASTA (finddel/haplotype.rows_from_path writes every ALT there)."""
    import hashlib
    out, name = {}, None
    for line in open(fasta):
        if line.startswith(">"):
            name = line
        elif name:
            seq = line.strip()
            out[hashlib.sha1(seq.upper().encode()).hexdigest()[:16]] = seq
            name = None
    return out


def _haplotype_of(ref: str, row, alts: dict) -> str:
    """The molecule a DEL / INS / REP row describes (1-based closed coordinates; INS after `start`): rows that spell
    one haplotype differently (a junction homology left-aligned) rebuild the same string."""
    t, s, e = row["type"], int(row["start"]), int(row["end"])
    if t == "DEL":
        return ref[:s - 1] + ref[e:]
    alt = alts[row["alt_seq"]]
    return ref[:s] + alt + ref[s:] if t == "INS" else ref[:s - 1] + alt + ref[e:]


def _ref_fa(tmp_path, length=200000, seed=7) -> str:
    """A random reference c1 (the sequence of `_rand(length, seed)`) as an indexed FASTA in tmp_path/ref.fa."""
    import pysam
    ref = _rand(length, seed)
    fa = tmp_path / "ref.fa"
    fa.write_text(">c1\n" + "\n".join(ref[i:i + 80] for i in range(0, len(ref), 80)) + "\n")
    pysam.faidx(str(fa))
    return str(fa)


def _rand(n, seed):
    import random
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def test_deletion_with_repeat_side_breakpoint_keeps_its_placed_reads(tmp_path):
    """25 kb deletion whose left breakpoint lies in a tandem array (sim fp_repeats_v2 d30_events): 18 reads place it
    at 999074 with MAPQ 60. The three reads whose array-side segment got MAPQ 0 no longer reach the table at all
    (signals.py: a low-MAPQ supplementary defines no junction), so the row has 18 reads. Two CLIP_L reads at the unique
    right breakpoint: one tail continues just before the deletion (a carrier, absorbed), one tail is unrelated
    sequence (stays a one-sided row). shuai, 2026-09-18."""
    from finddel.signals import SPLIT_DEL, Signal
    sig = [Signal("c1", 999074, SPLIT_DEL, 25000, f"r{i}", "+", 60, end=1024073, identity=0.999, ins_size=0) for i in range(18)]
    ref, fa, tsv, df = _ref_and_df(tmp_path, sig)
    sig.append(Signal("c1", 1024074, CLIP_L, 936, "carrier", "+", 60, clip_seq=ref[999073 - 936:999073], identity=0.999))
    sig.append(Signal("c1", 1024074, CLIP_L, 900, "stranger", "+", 60, clip_seq=_rand(900, 3), identity=0.999))
    ref, fa, tsv, df = _ref_and_df(tmp_path, sig)
    out = big_events(df, {"c1": 1400000}, min_size=1000, min_support=1, min_clip=300, min_clip_support=1,
                     ref_fasta=fa, signals_tsv=tsv)
    dels = out[out["type"] == "DEL"]
    assert len(dels) == 1, out[["type", "start", "end", "support"]]
    d = dels.iloc[0]
    assert d.start == 999074 and d.end == 1024073 and int(d["size"]) == 25000
    assert d.support == 19 and "carrier" in d.reads and "stranger" not in d.reads
    left = out[out["type"] == "CLIP_L_ONLY"]
    assert len(left) == 1 and int(left.iloc[0].support) == 1 and left.iloc[0].reads == "stranger"


def test_two_distinct_deletions_sharing_an_end_stay_apart(tmp_path):
    """Two deletions ending at 60000 whose starts differ by 5 kb: a read of either does not fit the other's junction
    haplotype (5 kb of reference in between), two rows."""
    from finddel.signals import SPLIT_DEL
    ref = _rand(200000, 7)
    sig = _del_reads(ref, 50000, 60000, SPLIT_DEL, [f"a{i}" for i in range(5)]) + _del_reads(ref, 55000, 60000, SPLIT_DEL, [f"b{i}" for i in range(3)])
    ref, fa, tsv, df = _ref_and_df(tmp_path, sig, length=200000)
    out = big_events(df, {"c1": 200000}, min_size=1000, min_support=1, ref_fasta=fa)
    assert len(out[out["type"] == "DEL"]) == 2


def test_two_spanned_alleles_at_one_site_are_separate_rows(tmp_path):
    """Two inserted elements of different length at one position (multi-allelic site): two allele rows, each sized
    by its own sequence, never one row of the median size."""
    from finddel.signals import CIGAR_INS
    e5, e8 = _rand(5000, 41), _rand(8000, 42)
    sig = [_S("c1", 50000, CIGAR_INS, 5000, f"a{i}", ins=5000, clip_seq=e5) for i in range(4)]
    sig += [_S("c1", 50000, CIGAR_INS, 8000, f"b{i}", ins=8000, clip_seq=e8) for i in range(3)]
    ref, fa, tsv, df = _ref_and_df(tmp_path, sig, length=200000)
    out = big_events(df, {"c1": 200000}, min_size=1000, min_support=2, ref_fasta=fa)
    ins = out[out["type"] == "INS"].sort_values("size")
    assert list(ins["size"]) == [5000, 8000] and list(ins.support) == [4, 3], out[["type", "start", "size", "support"]]
    assert ins.site_id.nunique() == 1 and set(ins.allele) == {"1/2", "2/2"}


def _mutate(seq, frac, seed):
    """`seq` with `frac` of its positions substituted (a strain variant, or a read's errors)."""
    import random
    rng = random.Random(seed)
    s = list(seq)
    for i in rng.sample(range(len(s)), int(frac * len(s))):
        s[i] = rng.choice([b for b in "ACGT" if b != s[i]])
    return "".join(s)


def test_two_alleles_of_one_element_two_percent_apart_stay_two_rows(tmp_path):
    """mins h_8k_8k_div2pct (2026-10-07): one 8 kb element at one site in two variants 2 % apart, each read with its
    own errors. alleles_at separates the two by the READS (every read pair across them differs by the variants plus
    two reads' errors, over the allele bar); merge_same_event_rows then compared the two rows' error-free voted
    ALTs at the same allele bar, where 2 % passes, and wrote one record whose ALT was a vote across both molecules.
    Alleles separated by their far material are compared within the reads' own error budget: two rows, each ALT its
    own variant."""
    from finddel.signals import CIGAR_INS
    ref = _rand(200000, 7)
    e = _rand(8000, 51)
    v = _mutate(e, 0.02, 52)
    sig, reads = [], []
    for tag, el, seed in (("a", e, 100), ("b", v, 200)):
        for i in range(4):
            read_el = _mutate(el, 0.005, seed + i)                 # each read's own errors
            sig.append(_S("c1", 50000, CIGAR_INS, 8000, f"{tag}{i}", ins=8000, clip_seq=read_el))
            reads.append((f"{tag}{i}", ref[49000:50000] + read_el + ref[50000:51000], "c1", 49000, "1000M8000I1000M", 60))
    ref, fa, tsv, df = _ref_and_df(tmp_path, sig, ref=ref)
    out = big_events(df, {"c1": 200000}, min_size=1000, min_support=2, ref_fasta=fa, signals_tsv=tsv,
                     fasta_out=str(tmp_path / "ins.fa"), bam_path=_bam(tmp_path, {"c1": ref}, reads))
    ins = out[out["type"] == "INS"]
    assert len(ins) == 2 and sorted(ins.support) == [4, 4], out[["type", "start", "size", "support", "reads"]]
    import edlib
    alts = _alts(tmp_path / "ins.fa")
    for _, r in ins.iterrows():
        own = e if str(r.reads).startswith("a") else v
        d = edlib.align(alts[r.alt_seq].upper(), own.upper(), task="distance")["editDistance"]
        assert d <= 10, (r.reads, d)


def test_alleles_split_by_far_material_are_two_pairing_units():
    """repeat arena A7 af1.0 s1 / s3 (2026-10-07): two 24 kb alleles 2 % apart, separated by alleles_at at each
    breakend by their reads' far sides. Step (2a) of the pairing joined them again into ONE L unit because their
    consensus tails agreed at the allele bar, so both R alleles were paired with it and the walks closed one allele or
    none. Alleles split by far material are two materials when their consensus tails differ beyond two reads' noise;
    a split within that noise (a short single-read tail one error past the short-tail bar, arena s2 452310) is one."""
    from finddel.molecules import Allele, _two_materials
    t = _rand(3000, 61)
    be = (50000, "L")

    def al(tail, far, pos=50000):
        return Allele("c1", pos, "L", ["r"], {}, cons=tail, jc=len(tail), ident=(0.998, 0.995, 1.0), far=far)
    two_pct = _mutate(t, 0.02, 62)
    one_err = _mutate(t, 0.0004, 63)
    assert _two_materials(al(t, (be, 0)), al(two_pct, (be, 1)), 0.98)          # the variants: two units
    assert not _two_materials(al(t, (be, 0)), al(one_err, (be, 1)), 0.98)      # read noise: one unit
    assert not _two_materials(al(t, (be, 0)), al(two_pct, (be, 0)), 0.98)      # one far cluster (split by near side)
    assert not _two_materials(al(t, (be, 0)), al(two_pct, ((50003, "L"), 1)), 0.98)   # another breakend: not judged here


def test_far_material_noise_is_never_laxer_than_the_allele_bar():
    """D7 review (2026-10-08): the far-material comparison of M131 (alleles alleles_at split by their reads' far sides)
    uses two reads' error budget instead of the allele bar so that variants a consensus can tell apart stay apart. At
    read identity <= ~0.99 that budget is WIDER than the bar (two reads at 0.985 differ by ~3 %), and the rule meant
    to keep two materials apart joined variants the bar itself separates. The budget is min(two reads' noise, the
    bar): at read identity 0.985 two 3 kb alleles 2.5 % apart (beyond the 0.98 bar) stay two materials, as pairing
    units and as described events."""
    from finddel.molecules import Allele, _two_materials, _same_events
    from finddel.haplotype import Event
    t = _rand(3000, 71)
    v = _mutate(t, 0.025, 72)
    be = (50000, "L")

    def al(tail, far):
        return Allele("c1", 50000, "L", ["r"], {}, cons=tail, jc=len(tail), ident=(0.985, 0.98, 0.99), far=far)
    assert _two_materials(al(t, (be, 0)), al(v, (be, 1)), 0.98)
    ea = [Event("INS", 50000, 50000, alt=t, ins_size=len(t))]
    eb = [Event("INS", 50000, 50000, alt=v, ins_size=len(v))]
    assert not _same_events(ea, eb, None, 0.985, by_reads=True)
    # within the bar AND within the reads' noise: still one material
    w = _mutate(t, 0.004, 73)
    assert not _two_materials(al(t, (be, 0)), al(w, (be, 1)), 0.98)
    assert _same_events(ea, [Event("INS", 50000, 50000, alt=w, ins_size=len(w))], None, 0.985, by_reads=True)


def test_clip_rows_stay_separate_when_an_exact_allele_exists(tmp_path):
    """Clipped reads at a site with a spanned 5 kb allele whose tails are a DIFFERENT, longer element (a second
    allele seen only as clips) are not merged into the spanned allele: the spanned INS row plus the clips' own pair
    row at the same site."""
    from finddel.signals import CIGAR_INS
    e5, e8 = _rand(5000, 43), _rand(8000, 44)
    sig = [_S("c1", 50000, CIGAR_INS, 5000, f"a{i}", ins=5000, clip_seq=e5) for i in range(3)]
    sig += [_S("c1", 50000, CLIP_R, 3000, f"r{i}", clip_seq=e8[:3000]) for i in range(3)]
    sig += [_S("c1", 50001, CLIP_L, 2500, f"l{i}", clip_seq=e8[-2500:]) for i in range(3)]
    ref, fa, tsv, df = _ref_and_df(tmp_path, sig, length=200000)
    out = big_events(df, {"c1": 200000}, min_size=1000, min_support=2, min_clip=1000, min_clip_support=1, ref_fasta=fa)
    assert sorted(out["type"]) == ["INS", "INS_PAIR"], out[["type", "start", "size", "support", "status"]]
    assert int(out[out["type"] == "INS"].iloc[0].support) == 3 and int(out[out["type"] == "INS_PAIR"].iloc[0].support) == 6


def test_pairing_prefers_tail_overlap_over_distance(tmp_path):
    """susan 94_C 837308: a single-read clip cluster 2.2 kb upstream used to take the L cluster that belongs to the
    well-supported breakpoint 4 bp away (first-come pairing). The breakpoints pair by their tails' overlap; the
    single-read cluster with unrelated sequence stays one-sided."""
    import random
    from finddel.signals import Signal
    rng = random.Random(4)
    ins = "".join(rng.choice("ACGT") for _ in range(9000))
    sig = []
    # true site: R cluster at 50000 (6 reads, prefix of the insertion), L cluster at 49996 (5 reads, suffix)
    for i in range(6):
        sig.append(Signal("c1", 50000, CLIP_R, 4000, f"r{i}", "+", 60, end=None, clip_seq=ins[:4000 - 50 * i], identity=0.999))
    for i in range(5):
        sig.append(Signal("c1", 49996, CLIP_L, 4500, f"l{i}", "+", 60, end=None, clip_seq=ins[-(4500 - 50 * i):], identity=0.999))
    # noise: a single-read R cluster 2.2 kb upstream, unrelated sequence
    sig.append(Signal("c1", 47760, CLIP_R, 900, "noise", "+", 60, end=None,
                      clip_seq="".join(rng.choice("ACGT") for _ in range(900)), identity=0.999))
    ref, fa, tsv, df = _ref_and_df(tmp_path, sig, length=200000)
    out = big_events(df, {"c1": 200000}, min_size=1000, min_support=1, min_clip=300, min_clip_support=1, ref_fasta=fa)
    pair = out[out["type"].isin(["INS_PAIR", "REP_PAIR"])]
    assert len(pair) == 1 and int(pair.iloc[0].start) == 50000, out[["type", "start", "end", "support", "status"]]
    assert pair.iloc[0].support == 11
    assert out[out["type"] == "CLIP_R_ONLY"].iloc[0].support == 1      # the single-read cluster stays one-sided


def _shared_junction_signals(rng, x, mirror=False):
    """Two alleles of one site sharing ONE junction (2678_C 27406): the reference keeps segment S = 50001-50869;
    allele 1 inserts X after S, allele 2 replaces S by X, so both leave X at 50870 (mirror: both enter X after
    50000, allele 1 before S). Returns signals of 4 + 5 reads at the two private junctions and 8 at the shared one."""
    from finddel.signals import Signal
    sig = []
    if not mirror:
        for i in range(4):   # allele 2 (REP): leaves the reference after 50000 into X
            sig.append(Signal("c1", 50000, CLIP_R, 2500, f"rep{i}", "+", 60, clip_seq=x[:2500 - 60 * i], identity=0.999))
        for i in range(5):   # allele 1 (INS): leaves after S into X
            sig.append(Signal("c1", 50869, CLIP_R, 2600, f"ins{i}", "+", 60, clip_seq=x[:2600 - 70 * i], identity=0.999))
        for i in range(8):   # both alleles: X ends, the reference resumes at 50870
            sig.append(Signal("c1", 50870, CLIP_L, 2700, f"sh{i}", "+", 60, clip_seq=x[-(2700 - 50 * i):], identity=0.999))
    else:
        for i in range(8):   # both alleles: leave after 50000 into X
            sig.append(Signal("c1", 50000, CLIP_R, 2700, f"sh{i}", "+", 60, clip_seq=x[:2700 - 50 * i], identity=0.999))
        for i in range(5):   # allele 1 (INS before S): X ends, S resumes at 50001
            sig.append(Signal("c1", 50001, CLIP_L, 2600, f"ins{i}", "+", 60, clip_seq=x[-(2600 - 70 * i):], identity=0.999))
        for i in range(4):   # allele 2 (REP): X ends, the reference resumes after S
            sig.append(Signal("c1", 50870, CLIP_L, 2500, f"rep{i}", "+", 60, clip_seq=x[-(2500 - 60 * i):], identity=0.999))
    return sig


def test_a_junction_shared_by_two_alleles_pairs_with_both(tmp_path):
    """susan 2678_C 27406 (2026-09-23): an IS copy with an element inserted near its end in some cells and the element
    in place of the IS in others. Both alleles leave the element at the same flank, and the one-to-one pairing gave
    that junction to one allele: the other stayed a one-sided row although its tails bridge the shared junction's
    tails. Both alleles close, in both orientations, each counting the shared junction's reads, and each row spells
    its allele's molecule (a 1 bp junction homology may left-align it)."""
    import random
    rng = random.Random(23)
    x = "".join(rng.choice("ACGT") for _ in range(4000))
    for mirror in (False, True):
        d = tmp_path / str(int(mirror)); d.mkdir()
        ref, fa, tsv, df = _ref_and_df(d, _shared_junction_signals(rng, x, mirror), length=200000)
        out = big_events(df, {"c1": 200000}, min_size=50, min_support=2, min_clip=300, min_clip_support=1, ref_fasta=fa,
                         fasta_out=str(d / "ins.fa"))
        rows = out[out["type"].isin(["INS", "REP"])].sort_values("type")
        assert list(rows["type"]) == ["INS", "REP"], out[["type", "start", "end", "support", "status"]]
        assert not out["type"].isin(["CLIP_R_ONLY", "CLIP_L_ONLY", "INS_PAIR", "REP_PAIR"]).any()
        alts = _alts(d / "ins.fa")
        ins, rep = rows.iloc[0], rows.iloc[1]
        ins_hap = ref[:50000] + x + ref[50000:] if mirror else ref[:50869] + x + ref[50869:]
        assert _haplotype_of(ref, ins, alts) == ins_hap
        assert _haplotype_of(ref, rep, alts) == ref[:50000] + x + ref[50869:]
        assert (int(ins.support), int(rep.support)) == (13, 12)          # 5 + 8 shared, 4 + 8 shared
        assert rows.status.str.contains("shared with another allele").sum() == 1


def test_a_free_cluster_whose_tail_lies_at_the_start_of_the_shared_allele_is_paired(tmp_path):
    """The overlap grid's SJR:2000:9000 sites: the INS allele's R tails (<= 3.3 kb, a prefix of the 9 kb element X)
    cannot overlap the shared L tails (<= 5.2 kb, a suffix of X), so once the REP allele (R tails 6.9 kb) bridges the
    shared junction, the INS cluster would stay one-sided. Its tail is a prefix of the sequence the REP allele
    assembled, which is the second kind of sharing evidence: it becomes a pair row for the extension."""
    import random
    from finddel.signals import Signal
    rng = random.Random(25)
    x = "".join(rng.choice("ACGT") for _ in range(9000))
    sig = []
    for i in range(4):   # REP allele: leaves after 50000 into X, long tails
        sig.append(Signal("c1", 50000, CLIP_R, 6900, f"rep{i}", "+", 60, clip_seq=x[:6900 - 60 * i], identity=0.999))
    for i in range(3):   # INS allele: leaves after S (50001-52000) into X, short tails
        sig.append(Signal("c1", 52000, CLIP_R, 3300, f"ins{i}", "+", 60, clip_seq=x[:3300 - 70 * i], identity=0.999))
    for i in range(5):   # both: X ends, the reference resumes at 52001
        sig.append(Signal("c1", 52001, CLIP_L, 5200, f"sh{i}", "+", 60, clip_seq=x[-(5200 - 50 * i):], identity=0.999))
    ref, fa, tsv, df = _ref_and_df(tmp_path, sig, length=200000)
    out = big_events(df, {"c1": 200000}, min_size=50, min_support=2, min_clip=300, min_clip_support=1, ref_fasta=fa,
                     fasta_out=str(tmp_path / "ins.fa"))
    assert sorted(out["type"]) == ["INS_PAIR", "REP"], out[["type", "start", "end", "support", "status"]]
    rep = out[out["type"] == "REP"].iloc[0]
    assert _haplotype_of(ref, rep, _alts(tmp_path / "ins.fa")) == ref[:50000] + x + ref[52000:]
    ins = out[out["type"] == "INS_PAIR"].iloc[0]
    assert int(ins.start) == 52000 and "tail lies at the start of the allele" in ins.status


def _two_insertions_of_one_element(tmp_path):
    """The stress test (3190_C seed 3, 2026-09-23): a 1,448 bp element with two copies on the contig is inserted at
    TWO sites 10 kb apart. Every tail is element sequence, so the R tails of the first site overlap the L tails of
    the second exactly as they overlap their own partner's. As on 3190_C, the far site's L tails are longer than
    the first site's and the far site's own R tails are too short to overlap them, so by overlap length alone the
    first R cluster takes the far L cluster (a 10 kb REP_PAIR), the far R cluster is then given that junction by
    the sharing rule, and the first site's L cluster is left one-sided."""
    from finddel.signals import Signal
    ref = _rand(120000, 46)
    elem = ref[70000:71448]                                   # copy 1 at 70001-71448
    ref = ref[:90000] + elem + ref[91448:]                    # copy 2 at 90001-91448
    a, b = 40000, 50000
    sig = []
    for k, n in enumerate((1448, 1289, 807, 686)):
        sig.append(Signal("c1", a, CLIP_R, n, f"ra{k}", "+", 60, clip_seq=elem[:n], identity=0.999))
    for k, n in enumerate((400, 380, 350, 320)):              # site b: short R tails (no overlap with its L tails)
        sig.append(Signal("c1", b, CLIP_R, n, f"rb{k}", "+", 60, clip_seq=elem[:n], identity=0.999))
    for k, n in enumerate((500, 450, 420, 400)):              # site a: short L tails
        sig.append(Signal("c1", a + 1, CLIP_L, n, f"la{k}", "+", 60, clip_seq=elem[-n:], identity=0.999))
    for k, n in enumerate((1000, 900, 850, 800)):             # site b: long L tails
        sig.append(Signal("c1", b + 1, CLIP_L, n, f"lb{k}", "+", 60, clip_seq=elem[-n:], identity=0.999))
    ref, fa, tsv, df = _ref_and_df(tmp_path, sig, length=120000, ref=ref)
    out = big_events(df, {"c1": 120000}, min_size=50, min_support=2, min_clip=300, min_clip_support=2,
                     signals_tsv=tsv, ref_fasta=fa)
    return out, a, b


def test_two_insertions_of_one_element_within_the_window_are_paired_by_distance_not_by_their_shared_element(tmp_path):
    """Round 14 (b) at the pairing (2026-09-23, the stress test): an overlap lying inside a repeat copy joins two
    tails at a copy of the element, not at a junction, so it is no evidence that two clusters bound one event. Both
    sites are INS_PAIRs paired by distance with their own reads; nothing is one-sided and no REP_PAIR spans the
    10 kb between them."""
    out, a, b = _two_insertions_of_one_element(tmp_path)
    pairs = out[out["type"].isin(["INS_PAIR", "REP_PAIR"])].sort_values("start")
    assert list(pairs["type"]) == ["INS_PAIR", "INS_PAIR"], out[["type", "start", "end", "support", "status"]]
    assert [int(x) for x in pairs["start"]] == [a, b]
    assert [set(r.split(",")) for r in pairs["reads"]] == [{f"{s}a{k}" for s in "rl" for k in range(4)},
                                                          {f"{s}b{k}" for s in "rl" for k in range(4)}]
    assert all("paired by distance" in st for st in pairs["status"])
    assert not out["type"].isin(["CLIP_R_ONLY", "CLIP_L_ONLY"]).any()


def test_an_unpaired_cluster_whose_tails_do_not_bridge_is_not_given_a_shared_junction(tmp_path):
    """Sharing needs the same sequence evidence as the first pass: a free R cluster with unrelated tails beside a
    closed site stays one-sided (distance never shares a junction)."""
    import random
    from finddel.signals import Signal
    rng = random.Random(24)
    x = "".join(rng.choice("ACGT") for _ in range(4000))
    sig = [s for s in _shared_junction_signals(rng, x) if not s.read_id.startswith("rep")]
    other = "".join(rng.choice("ACGT") for _ in range(2500))
    sig += [Signal("c1", 50000, CLIP_R, 2500, f"u{i}", "+", 60, clip_seq=other[:2500 - 60 * i], identity=0.999) for i in range(4)]
    ref, fa, tsv, df = _ref_and_df(tmp_path, sig, length=200000)
    out = big_events(df, {"c1": 200000}, min_size=50, min_support=2, min_clip=300, min_clip_support=1, ref_fasta=fa)
    assert sorted(out["type"]) == ["CLIP_R_ONLY", "INS"], out[["type", "start", "end", "status"]]
    one = out[out["type"] == "CLIP_R_ONLY"].iloc[0]
    assert set(one.reads.split(",")) == {f"u{i}" for i in range(4)}
    assert not any(r.startswith("u") for r in out[out["type"] == "INS"].iloc[0].reads.split(","))


def test_deletions_sharing_a_start_with_different_ends_are_separate_consistent_rows(tmp_path):
    """susan 2678_C: reads at one start jumping to different ends (244,976 / 325,034 bp) were one row whose size
    was the median of unrelated events (285,005) and whose END came from the mode. Different junction sequences =
    different rows, each spelling its own molecule, and the size of each row is its interval."""
    from finddel.signals import SPLIT_DEL
    ref = _rand(700000, 7)
    sig = _del_reads(ref, 292493, 537468, SPLIT_DEL, [f"a{i}" for i in range(3)]) + _del_reads(ref, 292493, 617519, SPLIT_DEL, [f"b{i}" for i in range(2)])
    ref, fa, tsv, df = _ref_and_df(tmp_path, sig, length=700000)
    out = big_events(df, {"c1": 700000}, min_size=1000, min_support=2, ref_fasta=fa)
    dels = out[out["type"] == "DEL"].sort_values("end")
    assert list(dels.support) == [3, 2], out[["type", "start", "end", "support"]]
    assert [_haplotype_of(ref, d, {}) for _, d in dels.iterrows()] == [ref[:292492] + ref[537468:], ref[:292492] + ref[617519:]]
    for _, d in dels.iterrows():
        assert int(d["size"]) == int(d.end) - int(d.start) + 1


def test_jittered_placements_of_one_deletion_merge_and_nearby_different_deletions_do_not(tmp_path):
    """Placements are merged by their molecules, not by distance. Three placements of ONE deletion 1-2 bp apart
    (sequencing errors at the junction) spell haplotypes within the reads' identity bar: one row of 5 reads at the
    best-supported placement, size = interval. Two DIFFERENT deletions 39 / 34 bp apart on a random reference (formerly
    "one consistent row" under the 1 kb tolerance) do not fit each other: no row at min_support 2, two at 1."""
    ref = _rand(1200000, 7)
    P, E = 1022068, 1023696
    sig = _del_reads(ref, P, E, CIGAR_DEL, ["a0", "a1"]) + _del_reads(ref, P + 2, E + 2, CIGAR_DEL, ["b0", "b1"], subs=2) \
        + _del_reads(ref, P - 1, E - 1, CIGAR_DEL, ["c0"], subs=1)
    ref, fa, tsv, df = _ref_and_df(tmp_path, sig, length=1200000)
    out = big_events(df, {"c1": 1200000}, min_size=1000, min_support=2, ref_fasta=fa)
    d = out[out["type"] == "DEL"]
    assert len(d) == 1 and int(d.iloc[0].support) == 5 and int(d.iloc[0]["size"]) == int(d.iloc[0].end) - int(d.iloc[0].start) + 1 == 1629
    assert _haplotype_of(ref, d.iloc[0], {}) == ref[:P - 1] + ref[E:]
    sig = _del_reads(ref, 1022068, 1023696, CIGAR_DEL, ["r1"]) + _del_reads(ref, 1022107, 1023730, CIGAR_DEL, ["r2"])
    ref, fa, tsv, df = _ref_and_df(tmp_path, sig, length=1200000)
    assert big_events(df, {"c1": 1200000}, min_size=1000, min_support=2, ref_fasta=fa)["type"].isin(["DEL"]).sum() == 0
    assert big_events(df, {"c1": 1200000}, min_size=1000, min_support=1, ref_fasta=fa)["type"].isin(["DEL"]).sum() == 2


def test_tandem_duplication_is_one_dup_row_per_copy_number(tmp_path):
    """susan 94_C 48608-50171: a 1,564 bp unit seen as SPLIT_DUP reads (leave after 50171, re-enter at 48608),
    CLIP_R at 50171 whose tails continue with the unit from 48608, CLIP_L at 48608 whose tails end with the unit's
    end: one DUP row of every face of the two-copy molecule. Two CIGAR insertions of 2 x the unit are the three-copy
    molecule: their own row (one allele = one molecule; the copy number was an annotation of the DUP row before
    2026-10-05). Two CLIP_R reads at 50171 whose tails are one unrelated sequence are another allele of that
    breakend and stay a one-sided row."""
    from finddel.signals import SPLIT_DUP, CIGAR_INS, Signal
    sig = [Signal("c1", 48608, SPLIT_DUP, 1564, f"d{i}", "+", 60, end=50171, identity=0.999, ins_size=0, partner=f"seg:{40000 + 1500 * i}") for i in range(5)]
    ref, fa, tsv, df = _ref_and_df(tmp_path, sig, length=200000)
    sig += [Signal("c1", 50171, CLIP_R, 3000, f"r{i}", "+", 60, clip_seq=ref[48607:48607 + 3000], identity=0.999) for i in range(3)]
    sig += [Signal("c1", 48608, CLIP_L, 2500, f"l{i}", "+", 60, clip_seq=ref[50171 - 2500:50171], identity=0.999) for i in range(2)]
    sig += [Signal("c1", 50171, CLIP_R, 2000, f"x{i}", "+", 60, clip_seq=_rand(2000, 10)[:2000 - 100 * i], identity=0.999) for i in range(2)]
    unit_at = ref[48625:50171] + ref[48607:48625]             # the unit as it reads from 48626 on
    sig += [Signal("c1", 48625, CIGAR_INS, 3128, f"i{i}", "+", 60, end=48625, ins_size=3128, clip_seq=2 * unit_at, identity=0.999) for i in range(2)]
    ref, fa, tsv, df = _ref_and_df(tmp_path, sig, length=200000)
    out = big_events(df, {"c1": 200000}, min_size=1000, min_support=2, min_clip=300, ref_fasta=fa,
                     fasta_out=str(tmp_path / "ins.fa"))
    dup = out[out["type"] == "DUP"]
    assert len(dup) == 1, out[["type", "start", "end", "size", "support"]]
    d = dup.iloc[0]
    assert (int(d.start), int(d.end), int(d["size"]), int(d.support)) == (48608, 50171, 1564, 10)
    three = out[out["type"] == "INS"]
    assert len(three) == 1 and set(three.iloc[0].reads.split(",")) == {"i0", "i1"} and int(three.iloc[0].host_derived) == 1
    unit = ref[48607:50171]
    assert _haplotype_of(ref, three.iloc[0], _alts(tmp_path / "ins.fa")) == ref[:50171] + 2 * unit + ref[50171:]
    assert not out["type"].isin(["CLIP_L_ONLY", "DEL"]).any()
    r_only = out[out["type"] == "CLIP_R_ONLY"]
    assert len(r_only) == 1 and int(r_only.iloc[0].support) == 2 and set(r_only.iloc[0].reads.split(",")) == {"x0", "x1"}


def test_reads_across_the_origin_of_a_circular_contig_are_not_a_duplication(tmp_path):
    """Reads of a circular contig run from its last base into its first: a 'duplication' of the whole contig
    that no molecule carries."""
    from finddel.signals import SPLIT_DUP
    sig = [_S("c1", 1, SPLIT_DUP, 968014, f"o{i}", end=968014, ins=0, partner="seg:1") for i in range(6)]
    ref, fa, tsv, df = _ref_and_df(tmp_path, sig, length=968014)
    out = big_events(df, {"c1": 968014}, min_size=1000, min_support=2, ref_fasta=fa)
    assert not (out["type"] == "DUP").any(), out[["type", "start", "end", "support", "status"]]


def test_two_deletions_sharing_a_start_with_far_ends_stay_apart(tmp_path):
    """susan 2678_C finddel_DEL_44 (2026-09-17): two reads disagreed about the deletion length by 80 kb and were once
    reported as ONE 245 kb deletion of size 285,005 = the mean. Their junction sequences differ, they stay apart, and
    one-read deletion clusters never become rows at min_support 2. (Their SA segments had MAPQ 0-1 and since
    2026-09-18 do not even reach the table, see tests/test_signals.py.)"""
    from finddel.signals import SPLIT_DEL
    ref = _rand(700000, 7)
    sig = _del_reads(ref, 292493, 537468, SPLIT_DEL, ["a"]) + _del_reads(ref, 292493, 617526, SPLIT_DEL, ["b"])
    ref, fa, tsv, df = _ref_and_df(tmp_path, sig, length=700000)
    out = big_events(df, {"c1": 700000}, min_size=1000, min_support=2, ref_fasta=fa)
    assert out[out["type"].isin(["DEL", "DEL"])].empty
    assert 285005 not in set(out["size"]) if len(out) else True


def test_inversion_absorbs_only_clips_whose_tail_is_the_inverted_far_side(tmp_path):
    """INV [50001, 60000] from split reads at both junctions: a CLIP_R read at 50000 whose tail is the reverse
    complement of the segment's end and a CLIP_L read at 60001 whose tail is that of its start are reads of the
    inversion; a CLIP_R read at 50000 with unrelated sequence is another molecule and stays one-sided."""
    from finddel.signals import SPLIT_INV_A, SPLIT_INV_B, Signal
    from finddel.haplotype import revcomp as _revcomp
    sig = [Signal("c1", 50001, SPLIT_INV_A, 10000, f"a{i}", "+", 60, end=60000, identity=0.999, ins_size=0) for i in range(3)]
    sig += [Signal("c1", 50001, SPLIT_INV_B, 10000, f"b{i}", "+", 60, end=60000, identity=0.999, ins_size=0) for i in range(3)]
    ref, fa, tsv, df = _ref_and_df(tmp_path, sig, length=200000)
    sig.append(Signal("c1", 50000, CLIP_R, 3000, "carrier", "+", 60, clip_seq=_revcomp(ref[57000:60000]), identity=0.999))
    sig.append(Signal("c1", 50000, CLIP_R, 3000, "stranger", "+", 60, clip_seq=_rand(3000, 5), identity=0.999))
    sig.append(Signal("c1", 60001, CLIP_L, 2000, "carrier_l", "+", 60, clip_seq=_revcomp(ref[50000:52000]), identity=0.999))
    ref, fa, tsv, df = _ref_and_df(tmp_path, sig, length=200000)
    # longer than a read window: big-events writes the two junctions as one-sided walks whose far anchors name the
    # other end on the minus strand; refine's linker (translocation.link_walks) joins them
    from finddel.translocation import link_walks
    out = link_walks(big_events(df, {"c1": 200000}, min_size=1000, min_support=1, min_clip=300, min_clip_support=1, ref_fasta=fa), fa)
    inv = out[out["type"] == "INV"]
    assert len(inv) == 1 and (int(inv.iloc[0].start), int(inv.iloc[0].end)) == (50001, 60000), out[["type", "start", "end", "support", "reads"]]
    reads = set(inv.iloc[0].reads.split(","))
    assert {"carrier", "carrier_l"} <= reads and "stranger" not in reads and int(inv.iloc[0].support) == 8
    r_only = out[out["type"] == "CLIP_R_ONLY"]
    assert len(r_only) == 1 and r_only.iloc[0].reads == "stranger"


def test_hub_counts_the_other_partners_of_a_breakpoint(tmp_path):
    """susan 108_C 138525: the start of a 2.3 Mb "deletion" is joined at MAPQ 60 to five further loci. `hub` reports
    how many other partner groups (>= min_support reads) the breakpoints of a two-coordinate event have; a plain
    deletion has 0. Information only, the row type does not change."""
    from finddel.signals import SPLIT_DEL, SPLIT_DUP, SPLIT_XCTG
    ref = _rand(1200000, 7)
    sig = _del_reads(ref, 100000, 200000, SPLIT_DEL, [f"m{i}" for i in range(3)]) + _del_reads(ref, 100000, 300000, SPLIT_DEL, [f"p{i}" for i in range(2)])
    sig += [_S("c1", 100000, SPLIT_DUP, 60000, f"q{i}", end=160000, ins=0, partner="seg:99000") for i in range(2)]
    sig += [_S("c1", 100100, SPLIT_XCTG, 0, f"x{i}", ins=0, partner="c9:5000:+:END") for i in range(2)]
    sig += _del_reads(ref, 100000, 500000, SPLIT_DEL, ["single"])          # one read: below min_support
    sig += _del_reads(ref, 800000, 805000, SPLIT_DEL, [f"d{i}" for i in range(3)])
    ref, fa, tsv, df = _ref_and_df(tmp_path, sig, length=1200000)
    out = big_events(df, {"c1": 1200000}, min_size=1000, min_support=2, ref_fasta=fa)
    main = out[(out["type"] == "DEL") & (out.end == 200000)].iloc[0]
    assert int(main.hub) == 3 and set(main.hub_partners.split(";")) == {"300000:2", "160000:2", "c9:2"}, main.hub_partners
    plain = out[(out["type"] == "DEL") & (abs(out.start - 800000) <= 5)].iloc[0]
    assert int(plain.hub) == 0 and plain.hub_partners == ""


def test_junction_reads_confined_to_the_end_of_the_interval_are_not_a_duplication(tmp_path):
    """94_C 894280: 21 split reads join 913073 to 894281 but every end-side segment begins inside the last 994 bp
    (the tRNA unit) - the reads prove that the unit sits before 894281, not that 18.8 kb were duplicated (depth over
    the element is flat, the unit itself is at 15 %). Conservative rule (shuai): no DUP unless a junction read comes
    through the whole unit; the junction stays as its two one-sided breakends."""
    from finddel.signals import SPLIT_DUP
    ref = _rand(968014, 7)
    sig = [_S("c1", 894281, SPLIT_DUP, 18793, f"j{i}", end=913073, ins=0, partner=f"seg:{912116 + 30 * i}") for i in range(6)]
    sig += [_S("c1", 894281, CLIP_L, 1479, f"l{i}", clip_seq=ref[913073 - 1479:913073]) for i in range(4)]
    ref, fa, tsv, df = _ref_and_df(tmp_path, sig, length=968014)
    out = big_events(df, {"c1": 968014}, min_size=1000, min_support=2, min_clip=300, ref_fasta=fa)
    assert not (out["type"] == "DUP").any(), out[["type", "start", "support", "status"]]
    # the junction stays, as its two breakends naming each other (until 2026-10-05 the molecules dropped it)
    assert sorted(out["type"]) == ["CLIP_L_ONLY", "CLIP_R_ONLY"], out[["type", "start", "support", "status"]]
    r, l = out[out["type"] == "CLIP_R_ONLY"].iloc[0], out[out["type"] == "CLIP_L_ONLY"].iloc[0]
    assert (int(r.start), int(l.start)) == (913073, 894281) and int(r.support) == int(l.support) == 10
    assert r.far_anchor.startswith("c1:894281-") and l.far_anchor.endswith("-913073:+")


def _homology_ref(length, start, end, k, seed=7):
    """Random reference where the k bases after the deletion start equal the k bases after its end: the deletion
    [start, end] has the equivalent placement [start + k, end + k]."""
    r = list(_rand(length, seed))
    r[end:end + k] = r[start - 1:start - 1 + k]
    return "".join(r)


def test_cigar_and_split_reads_of_one_deletion_make_one_row(tmp_path):
    """susan 543_C: 5 reads carry the 9,616 bp deletion as a CIGAR D (left-aligned inside a 46 bp homology, 1802370-
    1811985), 18 as primary + supplementary (1802416-1812031). Both representations spell ONE molecule: one row
    with support 23 (each read's window rebuilt from its own signal, 2026-10-05), at one placement of the homology."""
    from finddel.signals import SPLIT_DEL
    ref = _homology_ref(1900000, 1802370, 1811985, 46)
    sig = _del_reads(ref, 1802370, 1811985, CIGAR_DEL, [f"c{i}" for i in range(5)]) + _del_reads(ref, 1802370, 1811985, SPLIT_DEL, [f"s{i}" for i in range(18)], shift=46)
    ref, fa, tsv, df = _ref_and_df(tmp_path, sig, ref=ref)
    out = big_events(df, {"c1": 1900000}, min_size=1000, min_support=2, ref_fasta=fa)
    assert list(out["type"]) == ["DEL"], out[["type", "start", "end", "support"]]
    r = out.iloc[0]
    assert int(r["size"]) == 9616 and int(r.support) == 23 and _haplotype_of(ref, r, {}) == ref[:1802369] + ref[1811985:]
    # an even split of the two representations is one row too
    ref = _homology_ref(300000, 100000, 109999, 10)
    sig = _del_reads(ref, 100000, 109999, CIGAR_DEL, [f"c{i}" for i in range(3)]) + _del_reads(ref, 100000, 109999, SPLIT_DEL, [f"s{i}" for i in range(3)], shift=10)
    ref, fa, tsv, df = _ref_and_df(tmp_path, sig, ref=ref)
    out = big_events(df, {"c1": 300000}, min_size=1000, min_support=2, ref_fasta=fa)
    assert list(out["type"]) == ["DEL"] and int(out.iloc[0].support) == 6 and _haplotype_of(ref, out.iloc[0], {}) == ref[:99999] + ref[109999:]


def test_deletion_coordinates_are_one_reads_junction_pair(tmp_path):
    """Modes of pos and of end taken independently can combine two different reads' breakpoints (start of one
    placement, end of another) into a span no read shows; the (pos, end) pair is chosen together."""
    from finddel.signals import SPLIT_DEL
    ref = _rand(300000, 7)
    sig = _del_reads(ref, 100000, 109999, SPLIT_DEL, ["a0", "a1"]) + _del_reads(ref, 100001, 110000, SPLIT_DEL, ["b0", "b1"], subs=1)
    sig += [_S("c1", 100000, SPLIT_DEL, 10001, "x", end=110000, ins=0, jseq=_jseq(_mol(ref, 100000, 110000)[0], 99999, subs=1))]
    ref, fa, tsv, df = _ref_and_df(tmp_path, sig, length=300000)
    out = big_events(df, {"c1": 300000}, min_size=1000, min_support=2, ref_fasta=fa)
    assert len(out) == 1, out[["type", "start", "end", "support"]]
    r = out.iloc[0]
    assert int(r["size"]) == 10000 and int(r.support) == 5 and int(r["end"]) - int(r["start"]) + 1 == 10000


def test_two_overlapping_deletions_are_two_rows(tmp_path):
    """susan 4_C: 8 CIGAR + 3 split reads at 517845-520712 (2,868 bp) and 18 CIGAR reads at 518764-521584 (2,821 bp),
    900 bp apart, once one 29-read row under the 1 kb tolerance. A read of either placement fits its own junction
    haplotype at 1-3 edits and the other at ~500: two deletions, two rows of 11 and 18."""
    from finddel.signals import SPLIT_DEL
    ref = _rand(600000, 7)
    sig = _del_reads(ref, 517845, 520712, CIGAR_DEL, [f"c{i}" for i in range(8)]) + _del_reads(ref, 517845, 520712, SPLIT_DEL, [f"s{i}" for i in range(3)])
    sig += _del_reads(ref, 518764, 521584, CIGAR_DEL, [f"d{i}" for i in range(18)])
    ref, fa, tsv, df = _ref_and_df(tmp_path, sig, length=600000)
    out = big_events(df, {"c1": 600000}, min_size=1000, min_support=2, ref_fasta=fa)
    dels = out[out["type"].str.endswith("DEL")].sort_values("start")
    assert [int(r.support) for r in dels.itertuples()] == [11, 18], out[["type", "start", "end", "support"]]
    assert [_haplotype_of(ref, r, {}) for _, r in dels.iterrows()] == [ref[:517844] + ref[520712:], ref[:518763] + ref[521584:]]


def test_variable_region_single_read_placements_are_not_one_row(tmp_path):
    """susan 3301_C 162996: five CIGAR reads with five different (pos, end) pairs inside a variable region, once one
    "4-read" row spanning 162996-163252 (no read has that junction). Their junction segments differ (the closest
    pair, 163057-163547 / 163070-163564, by a 13 bp shift and 4 bp of size = 10 edits in the 700 bp query, above the
    1 % budget): no row at min_support 2, five single-read rows at min_support 1."""
    ref = _rand(300000, 7)
    P = [(162996, 164420), (163028, 163252), (163057, 163547), (163070, 163564), (163273, 163549)]
    sig = [x for i, (a, b) in enumerate(P) for x in _del_reads(ref, a, b, CIGAR_DEL, [f"v{i}"])]
    ref, fa, tsv, df = _ref_and_df(tmp_path, sig, length=300000)
    assert big_events(df, {"c1": 300000}, min_size=100, min_support=2, ref_fasta=fa)["type"].str.endswith("DEL").sum() == 0
    out = big_events(df, {"c1": 300000}, min_size=100, min_support=1, ref_fasta=fa)
    dels = out[out["type"] == "DEL"]
    assert sorted(_haplotype_of(ref, r, {}) for _, r in dels.iterrows()) == sorted(ref[:a - 1] + ref[b:] for a, b in P)


def test_replacement_placements_merge_only_with_the_same_insert(tmp_path):
    """Two SPLIT_REP placements 2 bp apart with the same 3 kb insert are one REP row; a third with a 2.5 kb insert at
    the same breakpoints is another replacement (another molecule)."""
    ref = _rand(300000, 7)
    ins_a, ins_b = _rand(3000, 11), _rand(2500, 12)
    sig = _del_reads(ref, 80000, 84999, SPLIT_REP, ["a0", "a1"], insert=ins_a) + _del_reads(ref, 80002, 85001, SPLIT_REP, ["a2", "a3"], insert=ins_a, subs=1)
    sig += _del_reads(ref, 80000, 84999, SPLIT_REP, ["b0", "b1"], insert=ins_b)
    ref, fa, tsv, df = _ref_and_df(tmp_path, sig, length=300000)
    out = big_events(df, {"c1": 300000}, min_size=1000, min_support=2, ref_fasta=fa, fasta_out=str(tmp_path / "ins.fa"))
    reps = out[out["type"] == "REP"].sort_values("support")
    assert [int(r.support) for r in reps.itertuples()] == [2, 4], out[["type", "start", "end", "support", "ins_size"]]
    b, a = reps.iloc[0], reps.iloc[1]
    assert _haplotype_of(ref, b, _alts(tmp_path / "ins.fa")) == ref[:79999] + ins_b + ref[84999:]
    # the four reads of ins_a are one molecule written 2 bp apart (2 : 2, no homology): one row, sized within the
    # jitter of the two placements (2 bases on each side)
    assert abs(int(a.ins_size) - 3000) <= 4 and abs(int(a["size"]) - 5000) <= 4 and set(a.reads.split(",")) == {"a0", "a1", "a2", "a3"}


def test_untestable_placement_is_not_merged_and_missing_inputs_fail(tmp_path):
    """A placement 2 bp beside another, its read without a junction segment: the molecules rebuild its window from
    its coordinates (with a BAM a hard-clipped read is no window at all), and a 2-base shift is within the reads' own
    error budget: one molecule of three reads. A signals TSV without the junction_seq column is an error, not a
    fallback to a distance rule (shuai, 2026-09-18)."""
    import pytest
    ref = _rand(300000, 7)
    sig = _del_reads(ref, 100000, 109999, CIGAR_DEL, ["a0", "a1"]) + [_S("c1", 100002, CIGAR_DEL, 10000, "h", end=110001, ins=0)]
    ref, fa, tsv, df = _ref_and_df(tmp_path, sig, length=300000)
    out = big_events(df, {"c1": 300000}, min_size=1000, min_support=1, ref_fasta=fa)
    assert sorted(int(r.support) for r in out[out["type"].str.endswith("DEL")].itertuples()) == [3]
    with pytest.raises(SystemExit):
        big_events(df.drop(columns=["junction_seq"]), {"c1": 300000}, min_size=1000, min_support=1, ref_fasta=fa)


def test_placements_sharing_a_nearby_variant_merge_by_read_against_read(tmp_path):
    """susan 4_C 391048: all 22 reads of a placement carry another variant within 500 bp of the junction, so they
    differ from a reference-built junction haplotype by 223 edits while agreeing with each other. Placements are
    compared read against read: two jittered placements of that deletion merge, an overlapping different deletion
    with the same nearby variant does not."""
    ref = _rand(300000, 7)
    extra = _rand(40, 9)
    def reads(start, end, names, shift=0, subs=0):
        mol, j = _mol(ref, start, end)
        mol = mol[:j - 200] + extra + mol[j - 200:]; j += 40                  # a 40 bp insertion 200 bp before the junction
        return [_S("c1", start + shift, CIGAR_DEL, end - start + 1, n, end=end + shift, ins=0, jseq=_jseq(mol, j, shift, subs=subs, seed=i)) for i, n in enumerate(names)]
    sig = reads(120000, 121367, [f"a{i}" for i in range(4)]) + reads(120001, 121368, ["b0", "b1"], subs=1) + reads(120300, 121600, ["c0", "c1"])
    ref, fa, tsv, df = _ref_and_df(tmp_path, sig, length=300000)
    out = big_events(df, {"c1": 300000}, min_size=1000, min_support=2, ref_fasta=fa)
    d = out[out["type"].str.endswith("DEL")].sort_values("start")
    assert [(int(r.start), int(r.end), int(r.support)) for r in d.itertuples()] == [(120000, 121367, 6), (120300, 121600, 2)], out[["type", "start", "end", "support"]]


def test_one_split_deletion_read_plus_verified_clips_reach_min_support():
    """Grid long seed 1, 100 kb deletion 297294-397293: one read keeps MAPQ 60 on both segments (SPLIT_DEL, exact),
    the other junction reads have their left segment inside a multi-copy element and survive as CLIP_L at 397294
    whose tails are the reference before 297294. A deletion cluster below min_support used to be dropped before
    _del_absorb_clips could attach those reads; now, like insertion clusters, it is filtered on the merged support."""
    import random, tempfile, pathlib, pysam
    from finddel.candidates import load_signals
    from finddel.signals import SPLIT_DEL
    rng = random.Random(5)
    ref = "".join(rng.choice("ACGT") for _ in range(80000))
    d = pathlib.Path(tempfile.mkdtemp())
    (d / "ref.fa").write_text(">c1\n" + "\n".join(ref[i:i + 80] for i in range(0, len(ref), 80)) + "\n")
    pysam.faidx(str(d / "ref.fa"))
    s, e = 20001, 60000                                        # deleted bases (1-based)
    rows = [dict(contig="c1", pos=s, end=e, kind=SPLIT_DEL, size=e - s + 1, ins_size=0, read_id="d0", strand="+", mapq=60,
                 identity=0.999, partner="", clip_seq="", junction_seq=ref[s - 1 - 500:s - 1] + ref[e:e + 500])]
    for i in range(3):                                         # CLIP_L at e+1 whose tail is the reference ending at s-1
        rows.append(dict(contig="c1", pos=e + 1, end="", kind="CLIP_L", size=1500, ins_size=0, read_id=f"c{i}", strand="+", mapq=60,
                         identity=0.999, partner="", clip_seq=ref[s - 1 - 1500:s - 1], junction_seq=""))
    rows.append(dict(contig="c1", pos=e + 1, end="", kind="CLIP_L", size=1500, ins_size=0, read_id="x0", strand="+", mapq=60,
                     identity=0.999, partner="", clip_seq="".join(rng.choice("ACGT") for _ in range(1500)), junction_seq=""))
    tsv = d / "sig.tsv"; pd.DataFrame(rows).to_csv(tsv, sep="\t", index=False)
    out = big_events(load_signals(str(tsv)), {"c1": 80000}, min_size=1000, min_support=2, min_clip=300,
                     ref_fasta=str(d / "ref.fa"), signals_tsv=str(tsv))
    dele = out[out["type"].str.endswith("DEL")]
    # the deletion is the same haplotype, written left-aligned in its 2 bp homology (haplotype._place_deletion)
    st_, en_ = int(dele.iloc[0].start), int(dele.iloc[0].end)
    assert len(dele) == 1 and ref[:st_ - 1] + ref[en_:] == ref[:s - 1] + ref[e:] and int(dele.iloc[0].support) == 4, out
    assert set(dele.iloc[0].reads.split(",")) == {"d0", "c0", "c1", "c2"}
    # without the verified clips the single read stays below min_support and leaves no deletion row
    tsv2 = d / "sig2.tsv"; pd.DataFrame(rows[:1] + rows[-1:]).to_csv(tsv2, sep="\t", index=False)
    out2 = big_events(load_signals(str(tsv2)), {"c1": 80000}, min_size=1000, min_support=2, min_clip=300,
                      ref_fasta=str(d / "ref.fa"), signals_tsv=str(tsv2))
    assert not out2["type"].str.endswith("DEL").any(), out2


def test_clip_only_inversion_paired_as_rep_pair_is_recognised_by_its_tails(tmp_path):
    """Grid seed 2 INV 1300755-1308754 inside a 25 kb 2-copy repeat: no read has a placed split junction, three
    CLIP_R at the start and three CLIP_L at the end. Each junction's tail is the reverse complement of the segment's
    other end, so each junction's far anchor names the other: one INV of six reads, no REP_PAIR."""
    from finddel.signals import Signal
    from finddel.haplotype import revcomp as _revcomp
    ref, fa, tsv, df = _ref_and_df(tmp_path, [], length=200000)
    s, e = 50001, 60000
    sig = [Signal("c1", s - 1, CLIP_R, 3000, f"r{i}", "+", 60, clip_seq=_revcomp(ref[e - 3000:e]), identity=0.999) for i in range(3)]
    sig += [Signal("c1", e + 1, CLIP_L, 2000, f"l{i}", "+", 60, clip_seq=_revcomp(ref[s - 1:s - 1 + 2000]), identity=0.999) for i in range(3)]
    ref, fa, tsv, df = _ref_and_df(tmp_path, sig, length=200000)
    from finddel.translocation import link_walks
    cand = big_events(df, {"c1": 200000}, min_size=1000, min_support=2, min_clip=300, pair_window=20000, ref_fasta=fa)
    assert not (cand["type"] == "REP_PAIR").any(), cand[["type", "start", "end", "far_anchor"]]   # junctions to known host: no distance pair
    out = link_walks(cand, fa)
    inv = out[out["type"] == "INV"]
    assert len(inv) == 1 and int(inv.iloc[0].start) == s and int(inv.iloc[0].end) == e and int(inv.iloc[0]["size"]) == e - s + 1, out
    assert int(inv.iloc[0].support) == 6 and not (out["type"] == "REP_PAIR").any()


def test_clip_clusters_with_unrelated_tails_facing_each_other_are_a_distance_pair(tmp_path):
    """The control of the clip-only inversion: the same two clusters with tails that are no part of the segment are
    nominated by distance (a REP_PAIR the walks must prove), never an inversion."""
    from finddel.signals import Signal
    s, e = 50001, 60000
    sig = [Signal("c1", s - 1, CLIP_R, 3000, f"r{i}", "+", 60, clip_seq=_rand(3000, 11)[:3000 - 50 * i], identity=0.999) for i in range(3)]
    sig += [Signal("c1", e + 1, CLIP_L, 2000, f"l{i}", "+", 60, clip_seq=_rand(2000, 12)[50 * i:], identity=0.999) for i in range(3)]
    ref, fa, tsv, df = _ref_and_df(tmp_path, sig, length=200000)
    out = big_events(df, {"c1": 200000}, min_size=1000, min_support=2, min_clip=300, pair_window=20000, ref_fasta=fa)
    assert list(out["type"]) == ["REP_PAIR"] and out.iloc[0].paired_by == "distance", out[["type", "start", "end", "status"]]


def test_short_allele_clip_reads_join_it_and_leave_no_size_zero_record(tmp_path):
    """Grid seed 3 site 611310: an exact 101 bp insertion (CIGAR_INS reads) and clipped reads whose clip is the same
    101 bp plus reference flank. The clips must join the allele (compared before trimming, 50 bp floor), and no
    INS_PAIR of SVLEN 0 may be left behind; two clips whose tails are nothing but reference flank leave no row."""
    from finddel.signals import Signal, CIGAR_INS
    ref, fa, tsv, df = _ref_and_df(tmp_path, [], length=100000)
    p = 40000
    ins = _rand(101, 21)
    sig = [Signal("c1", p, CIGAR_INS, 101, f"e{i}", "+", 60, end=p, clip_seq=ins, identity=0.999, ins_size=101) for i in range(3)]
    sig += [Signal("c1", p, CLIP_R, 101 + 800, f"r{i}", "+", 60, clip_seq=ins + ref[p:p + 800], identity=0.999) for i in range(2)]
    sig += [Signal("c1", p + 1, CLIP_L, 101 + 700, f"l{i}", "+", 60, clip_seq=ref[p - 700:p] + ins, identity=0.999) for i in range(2)]
    # an unrelated pair of clips 30 kb away whose tails are plain reference flank on both sides
    sig += [Signal("c1", 70000, CLIP_R, 600, f"fr{i}", "+", 60, clip_seq=ref[70000:70600], identity=0.999) for i in range(2)]
    sig += [Signal("c1", 70001, CLIP_L, 600, f"fl{i}", "+", 60, clip_seq=ref[69400:70000], identity=0.999) for i in range(2)]
    ref, fa, tsv, df = _ref_and_df(tmp_path, sig, length=100000)
    out = big_events(df, {"c1": 100000}, min_size=50, min_support=2, min_clip=300, ref_fasta=fa, signals_tsv=tsv)
    ins_rows = out[out["type"] == "INS"]
    assert len(ins_rows) == 1 and int(ins_rows.iloc[0].support) == 7 and int(ins_rows.iloc[0]["size"]) == 101, out
    assert set(ins_rows.iloc[0].reads.split(",")) == {"e0", "e1", "e2", "r0", "r1", "l0", "l1"}
    assert not out["type"].isin(["INS_PAIR", "CLIP_R_ONLY", "CLIP_L_ONLY"]).any(), out


def test_rep_pair_at_an_inversions_breakpoints_is_absorbed_not_promoted(tmp_path):
    """Grid seed 3 INV 539540-547538: the split reads at both junctions and the clip reads at the two breakpoints
    describe one event: one INV of all twelve reads, no pair and no one-sided row."""
    from finddel.signals import SPLIT_INV_A, SPLIT_INV_B, Signal
    from finddel.haplotype import revcomp as _revcomp
    ref, fa, tsv, df = _ref_and_df(tmp_path, [], length=200000)
    s, e = 50001, 60000
    sig = [Signal("c1", s, SPLIT_INV_A, e - s + 1, f"a{i}", "+", 60, end=e, identity=0.999, ins_size=0) for i in range(3)]
    sig += [Signal("c1", s, SPLIT_INV_B, e - s + 1, f"b{i}", "+", 60, end=e, identity=0.999, ins_size=0) for i in range(3)]
    sig += [Signal("c1", s - 1, CLIP_R, 3000, f"r{i}", "+", 60, clip_seq=_revcomp(ref[e - 3000:e]), identity=0.999) for i in range(3)]
    sig += [Signal("c1", e + 1, CLIP_L, 2000, f"l{i}", "+", 60, clip_seq=_revcomp(ref[s - 1:s - 1 + 2000]), identity=0.999) for i in range(3)]
    ref, fa, tsv, df = _ref_and_df(tmp_path, sig, length=200000)
    from finddel.translocation import link_walks
    out = link_walks(big_events(df, {"c1": 200000}, min_size=1000, min_support=2, min_clip=300, pair_window=20000, ref_fasta=fa), fa)
    inv = out[out["type"] == "INV"]
    assert len(inv) == 1 and int(inv.iloc[0].support) == 12, out[["type", "start", "end", "support", "status"]]
    assert not out["type"].isin(["REP_PAIR", "INS_PAIR", "CLIP_R_ONLY", "CLIP_L_ONLY"]).any(), out


def test_one_sided_tail_that_reenters_at_its_own_breakpoint_closes_the_insertion(tmp_path):
    """Grid seed 2 INS 722631: only the R side is placed (the left flank is inside a 25 kb repeat), so the site is a
    CLIP_R_ONLY row. One read's soft clip carries the whole 10 kb insertion AND re-anchors on the reference right
    after the breakpoint: that read has crossed the event, no extension needed. `trim_tail` computed the re-entry
    and returned only the trimmed string, so the row stayed a BND.

    The same table holds a clip cluster that must NOT close (tails that are nothing but reference flank, no novel
    sequence at all) and one whose tails re-enter 5 kb further on, which is a REPLACEMENT seen from one side:
    5,000 reference bases are missing and 600 novel ones precede them (2026-09-19)."""
    from finddel.signals import Signal
    ref, fa, tsv, df = _ref_and_df(tmp_path, [], length=100000)
    ins, del_ins = _rand(2000, 31), _rand(600, 32)
    p, q, d = 40000, 70000, 20000
    sig = [Signal("c1", p, CLIP_R, 2000 + 1500, "cross", "+", 60, clip_seq=ins + ref[p:p + 1500], identity=0.999)]
    sig += [Signal("c1", p, CLIP_R, 2000 + 100, f"r{i}", "+", 60, clip_seq=ins + ref[p:p + 100], identity=0.999) for i in range(4)]
    sig += [Signal("c1", q, CLIP_R, 600, f"f{i}", "+", 60, clip_seq=ref[q:q + 600], identity=0.999) for i in range(3)]
    sig += [Signal("c1", d, CLIP_R, 600 + 1500, f"g{i}", "+", 60, clip_seq=del_ins + ref[d + 5000:d + 6500], identity=0.999) for i in range(3)]
    ref, fa, tsv, df = _ref_and_df(tmp_path, sig, length=100000)
    fasta = tmp_path / "ins.fa"
    out = big_events(df, {"c1": 100000}, min_size=50, min_support=2, min_clip=300, min_clip_support=2,
                     ref_fasta=fa, signals_tsv=tsv, fasta_out=str(fasta))

    closed = out[(out["type"] == "INS") & (abs(out["start"] - p) <= 5)]
    assert len(closed) == 1, out[["type", "start", "end", "size", "status"]]
    r = closed.iloc[0]
    assert _haplotype_of(ref, r, _alts(fasta)) == ref[:p] + ins + ref[p:]
    assert set(r.reads.split(",")) == {"cross", "r0", "r1", "r2", "r3"} and "closed by a crossing read" in r.status
    recs = [l for l in fasta.read_text().splitlines() if l.startswith(">")]
    assert any("by=crossing_read" in l and "PARTIAL" not in l for l in recs), recs

    # tails that continue the reference across the clip are no junction at all: no row
    assert out[abs(out["start"] - q) <= 5].empty, out[["type", "start", "status"]]
    # re-entry 5 kb away: the read skipped 5,000 reference bases after 600 novel ones = a replacement, and the
    # row carries the size the tail already proved instead of staying a sizeless BND
    far = out[(out["type"] == "REP") & (abs(out["start"] - (d + 1)) <= 5)]
    assert len(far) == 1, out[["type", "start", "end", "size", "ins_size", "status"]]
    fr = far.iloc[0]
    assert _haplotype_of(ref, fr, _alts(fasta)) == ref[:d] + del_ins + ref[d + 5000:]


def test_self_reentry_closure_needs_every_reference_base_and_places_the_left_side_anchor(tmp_path):
    """Two things the distance-based first version got wrong.

    (a) A tail that re-enters 150 bp downstream is a REPLACEMENT (the read also skipped 150 reference bases), not a
    pure insertion; closing it as INS would report those bases as present. The test is whether a reference base is
    missing, not how far away the re-entry is.
    (b) A CLIP_L_ONLY row's coordinates are the FIRST ALIGNED BASE after the clip, while a VCF insertion hangs off
    the base BEFORE it, so the closed row must be anchored one base earlier."""
    from finddel.signals import Signal
    ref, fa, tsv, df = _ref_and_df(tmp_path, [], length=100000)
    ins_l, ins_rep = _rand(1500, 41), _rand(1200, 42)
    pl, pr = 30000, 60000
    # L side: reads come back into the reference at pl, their clip is flank-then-insertion in reference orientation
    sig = [Signal("c1", pl, CLIP_L, 1500 + 900, f"l{i}", "+", 60, clip_seq=ref[pl - 1 - 900:pl - 1] + ins_l, identity=0.999)
           for i in range(3)]
    # R side 150 bp replacement: 1,200 novel bases and the reference resumes 150 bp past the breakpoint
    sig += [Signal("c1", pr, CLIP_R, 1200 + 900, f"p{i}", "+", 60, clip_seq=ins_rep + ref[pr + 150:pr + 1050], identity=0.999)
            for i in range(3)]
    ref, fa, tsv, df = _ref_and_df(tmp_path, sig, length=100000)
    out = big_events(df, {"c1": 100000}, min_size=50, min_support=2, min_clip=300, min_clip_support=2,
                     ref_fasta=fa, signals_tsv=tsv)

    left = out[abs(out["start"] - (pl - 1)) <= 1]
    assert list(left["type"]) == ["INS"], out[["type", "start", "end", "size", "status"]]
    assert int(left.iloc[0]["start"]) == int(left.iloc[0]["end"]) == pl - 1     # base BEFORE the insertion
    assert abs(int(left.iloc[0]["size"]) - len(ins_l)) <= 5

    # 150 reference bases are missing, so this is not an insertion: since 2026-09-19 the same re-entry that
    # refuses the INS closure also gives the replacement its coordinates instead of leaving a sizeless BND
    rep = out[abs(out["start"] - pr) <= 5]
    assert list(rep["type"]) == ["REP"], rep[["type", "start", "size", "status"]]
    assert abs(int(rep.iloc[0]["size"]) - 150) <= 2 and abs(int(rep.iloc[0].ins_size) - len(ins_rep)) <= 5
    assert int(rep.iloc[0]["start"]) == pr + 1


def test_one_sided_clips_whose_tails_land_away_give_the_deletion_its_size(tmp_path):
    """Grid v2 seed 1 DEL 979217-1009216 (30 kb, partial in 20/20 cases): both breakpoints carry a clip cluster and
    every tail lands on the OTHER breakpoint, so each cluster alone already proves the whole deletion. The position
    was computed by `tail_reentry` and dropped, leaving two sizeless BNDs. The two rows are one event and must be
    reported once, with the reads of both."""
    from finddel.signals import Signal
    ref, fa, tsv, df = _ref_and_df(tmp_path, [], length=100000)
    a, b = 30000, 60000          # deleted: a+1 .. b (1-based), read leaves the reference after a
    # R side: the read's clip continues at b+1 (its bases after the junction are reference from b+1 on)
    sig = [Signal("c1", a, CLIP_R, 1200, f"r{i}", "+", 60, clip_seq=ref[b:b + 1200], identity=0.999) for i in range(4)]
    # L side: reads enter the reference at b+1, their clip is the reference BEFORE a (reference orientation)
    sig += [Signal("c1", b + 1, CLIP_L, 1400, f"l{i}", "+", 60, clip_seq=ref[a - 1400:a], identity=0.999) for i in range(3)]
    ref, fa, tsv, df = _ref_and_df(tmp_path, sig, length=100000)
    out = big_events(df, {"c1": 100000}, min_size=50, min_support=2, min_clip=300, min_clip_support=2,
                     ref_fasta=fa, signals_tsv=tsv)
    dels = out[out["type"] == "DEL"]
    assert len(dels) == 1, out[["type", "start", "end", "size", "support", "status"]]
    r = dels.iloc[0]
    assert abs(int(r["start"]) - (a + 1)) <= 2 and abs(int(r["end"]) - b) <= 2
    assert abs(int(r["size"]) - (b - a)) <= 3 and int(r.ins_size) == 0
    assert int(r["support"]) == 7
    assert not out["type"].isin(["CLIP_R_ONLY", "CLIP_L_ONLY"]).any(), out[["type", "start", "status"]]


def test_tails_that_land_at_two_unique_loci_are_two_deletions_each_of_its_own_reads(tmp_path):
    """Half the clips at one breakpoint continue at 40 kb, half at 90 kb, both unique loci: two molecules sharing a
    start (test_deletions_sharing_a_start_with_different_ends_are_separate_consistent_rows), each counting only its
    own three reads. Until 2026-10-05 a majority vote over the landings refused both and kept a one-sided BND; tails
    landing in COPIES of a repeat name no locus at all (test_tails_that_all_land_in_one_copy_of_a_repeat_close_nothing)."""
    from finddel.signals import Signal
    ref, fa, tsv, df = _ref_and_df(tmp_path, [], length=120000)
    p = 20000
    sig = [Signal("c1", p, CLIP_R, 1500, f"a{i}", "+", 60, clip_seq=ref[40000:41500], identity=0.999) for i in range(3)]
    sig += [Signal("c1", p, CLIP_R, 1500, f"b{i}", "+", 60, clip_seq=ref[90000:91500], identity=0.999) for i in range(3)]
    ref, fa, tsv, df = _ref_and_df(tmp_path, sig, length=120000)
    out = big_events(df, {"c1": 120000}, min_size=50, min_support=2, min_clip=300, min_clip_support=2,
                     ref_fasta=fa, signals_tsv=tsv)
    dels = out[out["type"] == "DEL"].sort_values("end")
    assert [set(r.split(",")) for r in dels.reads] == [{"a0", "a1", "a2"}, {"b0", "b1", "b2"}], out[["type", "start", "end", "reads"]]
    assert [_haplotype_of(ref, d, {}) for _, d in dels.iterrows()] == [ref[:p] + ref[40000:], ref[:p] + ref[90000:]]


def test_the_closed_deletion_is_supported_only_by_the_reads_that_confirmed_it(tmp_path):
    """Four clips whose tails land on the far breakpoint and two whose tails are novel sequence that never comes
    back. The deletion is proven by four reads, and only those may count: the other two say "something happens
    here", not "these 30 kb are missing", and their AF would otherwise be reported as the deletion's."""
    from finddel.signals import Signal
    ref, fa, tsv, df = _ref_and_df(tmp_path, [], length=100000)
    a, b = 30000, 60000
    sig = [Signal("c1", a, CLIP_R, 1200, f"good{i}", "+", 60, clip_seq=ref[b:b + 1200], identity=0.999) for i in range(4)]
    sig += [Signal("c1", a, CLIP_R, 1200, f"junk{i}", "+", 60, clip_seq=_rand(1200, 90 + i), identity=0.999) for i in range(2)]
    ref, fa, tsv, df = _ref_and_df(tmp_path, sig, length=100000)
    out = big_events(df, {"c1": 100000}, min_size=50, min_support=2, min_clip=300, min_clip_support=2,
                     ref_fasta=fa, signals_tsv=tsv)
    dels = out[out["type"] == "DEL"]
    assert len(dels) == 1, out[["type", "start", "end", "support", "status"]]
    r = dels.iloc[0]
    assert int(r["support"]) == 4 and sorted(str(r["reads"]).split(",")) == ["good0", "good1", "good2", "good3"]


def _array_reference(unit_len=60, copies=60, flank=40000, seed=11):
    """Reference with one perfect tandem array, and the array's 1-based [start, end]."""
    unit = _rand(unit_len, seed)
    ref = _rand(flank, seed + 1) + unit * copies + _rand(flank, seed + 2)
    return ref, flank + 1, flank + unit_len * copies


def test_one_deletion_inside_a_tandem_array_is_one_row(tmp_path):
    """The reads of ONE deletion inside a tandem array are written by the aligner all over the array, with sizes
    that differ by a base or two: the array is periodic, so an indel error anywhere in it is traded against the gap
    (grid v3 seed 1, 60 bp x 60 array: 17 reads of one 300 bp deletion at 17 offsets over 3.3 kb, 11 of them 299 bp,
    4 of them 301 and 2 of them 302, not one of them 300). Clustered by position that was four records of one
    event. Read by read (the BAM: each read spans the array) they are one molecule within the reads' own error."""
    ref, a, b = _array_reference()
    carriers = [(f"r{i}", a - 5000, a + off, a + off + size - 1, b + 5000)
                for i, (off, size) in enumerate(((223, 299), (654, 299), (2129, 299), (3275, 299),
                                                 (814, 301), (1285, 301), (2368, 302)))]
    out = _del_carriers(tmp_path, ref, carriers, min_size=50, min_support=2)
    dels = out[out.type == "DEL"]
    assert len(dels) == 1, f"one deletion reported as {len(dels)} records: {list(zip(dels.start, dels['size']))}"
    assert int(dels.iloc[0].support) == 7 and 299 <= int(dels.iloc[0]["size"]) <= 302
    # the row keeps a placement its reads carry; refine writes it at the array (tests/test_refine.py)
    assert a <= int(dels.iloc[0].start) <= b


def test_two_alleles_of_one_array_stay_two_rows(tmp_path):
    """What the array does decide is its own resolution: five units missing and ten units missing are two alleles,
    however the aligner placed them. Without this the junction test would merge them, because every junction window
    inside an array is array sequence."""
    ref, a, b = _array_reference()
    carriers = [(f"r{i}", a - 5000, a + off, a + off + size - 1, b + 5000)
                for i, (off, size) in enumerate(((223, 300), (654, 299), (2129, 301), (814, 600), (1285, 599), (2368, 600)))]
    out = _del_carriers(tmp_path, ref, carriers, min_size=50, min_support=2)
    dels = out[out.type == "DEL"].sort_values("size")
    assert len(dels) == 2, f"{len(dels)} records: {list(zip(dels.start, dels['size']))}"
    assert [int(s) for s in dels.support] == [3, 3] and 299 <= int(dels.iloc[0]["size"]) <= 301
    assert 599 <= int(dels.iloc[1]["size"]) <= 600


def test_replacement_read_that_ends_near_its_junction_joins_its_own_event(tmp_path):
    """Three of the six wrong records of grid v4: the reads of ONE 5 kb replacement are written with insert lengths
    1-5 bases apart, so each is a placement of its own, and the reads whose alignment ends near the junction have a
    junction window 250 bases shorter than the rest. edlib HW cannot contain a longer query in a shorter target, so
    the mutual test charged the missing flank to the molecule (main_af0.3_d50_s8: the same pair of reads scores 14
    edits with the short window as query and 116 the other way) and the site was reported twice. The shorter window
    is asked alone. Since the molecules (2026-10-05) the reads are compared by their windows (with a BAM the read
    itself, without one rebuilt from the signal's coordinates), so all six reads of the one molecule count."""
    ref = _rand(300000, 7)
    ins = _rand(3000, 11)
    mol, j = _mol(ref, 80000, 84999, ins)
    sig = []
    for i, (name, left) in enumerate([("full0", 500), ("full1", 500), ("full2", 500), ("short0", 250), ("short1", 250),
                                      ("stub", 60)]):
        sig.append(_S("c1", 80000, SPLIT_REP, 5000, name, end=84999, ins=3000 + i, clip_seq=ins,
                      jseq=mol[j - left:j + 3000 + 500]))
    ref, fa, tsv, df = _ref_and_df(tmp_path, sig, length=300000)
    out = big_events(df, {"c1": 300000}, min_size=1000, min_support=2, ref_fasta=fa)
    reps = out[out["type"] == "REP"]
    assert len(reps) == 1, out[["type", "start", "end", "support", "ins_size"]]
    r = reps.iloc[0]
    assert int(r.support) == 6 and abs(int(r["size"]) - 5000) <= 1 and abs(int(r.ins_size) - 3000) <= 1


def test_deletion_in_a_tandem_array_is_sized_by_the_reads_the_array_could_not_move(tmp_path):
    """The other two wrong records of grid v4 (seed 3, both cases): a deletion whose right breakpoint is unique and
    whose left breakpoint lies in a 300 bp x 12 array. The three reads whose alignment begins before the array write
    1,300 bp; the four that begin inside it carry the same molecule and are placed two copies further right by
    minimap2 (whose gap cost prefers the shorter gap), writing 700. One molecule: the reads that begin inside the
    array lie inside the anchored reads' haplotype, and the record is sized by the reads the array could not move."""
    unit = _rand(300, 21)
    arr = _rand(100000, 22) + unit * 12 + _rand(100000, 23)          # array at 100001-103600
    carriers = [(f"a{i}", 95000, 102700, 103999, 110000) for i in range(3)]
    carriers += [(f"b{i}", 101800 + 600, 103300, 103999, 110000) for i in range(4)]   # begins inside the array
    out = _del_carriers(tmp_path, arr, carriers, min_size=100, min_support=2)
    d = out[out["type"] == "DEL"]
    assert len(d) == 1 and int(d.iloc[0].support) == 7, out[["type", "start", "end", "size", "support"]]
    assert int(d.iloc[0]["size"]) == 1300 and _haplotype_of(arr, d.iloc[0], {}) == arr[:102699] + arr[103999:]
    # the same two placements on a reference with no array are two different deletions
    rnd = _rand(203600, 24)
    (tmp_path / "rnd").mkdir()
    out = _del_carriers(tmp_path / "rnd", rnd, carriers, min_size=100, min_support=2)
    d = out[out["type"] == "DEL"].sort_values("size")
    assert d[["size", "support"]].astype(int).values.tolist() == [[700, 4], [1300, 3]], out[["type", "start", "size", "support"]]


def _ins_signals(pos, seqs_by_read):
    from finddel.signals import CIGAR_INS, Signal
    return [Signal("c1", pos, CIGAR_INS, len(s), rid, "+", 60, end=None, clip_seq=s, identity=0.999, ins_size=len(s))
            for rid, s in seqs_by_read.items()]


def test_the_row_size_is_the_length_of_the_sequence_it_exports(tmp_path):
    """Bridging, the per-allele split, extension and refine all set a row's size to the length of the sequence it
    exports; the spanning-read export left it at `_finish`'s median of the reads, which is how susan 2678_C
    published `SVLEN=1000` beside an ALT of 995 inserted bases (shuai, 2026-09-21). Whichever read ends up being
    the representative, the row's size is that read's length."""
    import random
    import pandas as pd
    import pysam
    from finddel.candidates import big_events
    from finddel.signals import write_signals_tsv
    # the shape of susan 2678_C:998511 - two reads at each of two readings, so the median (1000.5 -> 1000) is a
    # length no read carries and the exported sequence cannot have it
    rng = random.Random(81)
    long_el = "".join(rng.choice("ACGT") for _ in range(1006))
    short_el = long_el[:714] + long_el[725:]
    sig = _ins_signals(40000, {"a1": long_el, "a2": long_el, "b1": short_el, "b2": short_el})
    tsv = tmp_path / "sig.tsv"; write_signals_tsv(sig, str(tsv), with_seq=True)
    fa = tmp_path / "ins.fa"
    out = big_events(pd.read_csv(tsv, sep="\t"), {"c1": 200000}, min_size=100, min_support=2, signals_tsv=str(tsv), fasta_out=str(fa),
                     ref_fasta=_ref_fa(tmp_path))
    ins = out[out["type"] == "INS"]
    assert len(ins) == 1
    exported = [len(r.sequence) for r in pysam.FastxFile(str(fa))]
    assert len(exported) == 1
    assert int(ins.iloc[0]["size"]) == int(ins.iloc[0].ins_size) == exported[0]


def test_the_representative_insert_is_the_sequence_most_reads_carry(tmp_path):
    """susan 2678_C:998511. Two reads carry a 1,006 bp element and two carry the same element with 11 bases missing;
    the two readings are 98.9 % identical, so they are ONE allele and one record (shuai, 2026-09-21: "两个 alt
    identity 既然很高,选取支持 read 数最多的那个就好了"). Which of the two is the ALT used to be decided by distance
    to the row's median size, 1,000.5 rounded to 1,000: the 995 bp sequence won by one base although both readings
    had two reads behind them. The reads vote instead, and a tie goes to the longer sequence."""
    import random
    import pandas as pd
    import pysam
    from finddel.candidates import big_events
    from finddel.signals import write_signals_tsv
    rng = random.Random(77)
    long_el = "".join(rng.choice("ACGT") for _ in range(1006))
    short_el = long_el[:714] + long_el[725:]                      # one contiguous 11 bp difference, as measured
    assert len(short_el) == 995
    sig = _ins_signals(40000, {"a1": long_el, "a2": long_el, "b1": short_el, "b2": short_el})
    tsv = tmp_path / "sig.tsv"; write_signals_tsv(sig, str(tsv), with_seq=True)
    fa = tmp_path / "ins.fa"
    out = big_events(pd.read_csv(tsv, sep="\t"), {"c1": 200000}, min_size=100, min_support=2, signals_tsv=str(tsv), fasta_out=str(fa),
                     ref_fasta=_ref_fa(tmp_path))
    ins = out[out["type"] == "INS"]
    assert len(ins) == 1 and int(ins.iloc[0].support) == 4        # one record, not two alleles
    assert int(ins.iloc[0]["size"]) == 1006 and int(ins.iloc[0].ins_size) == 1006
    recs = [r for r in pysam.FastxFile(str(fa))]
    assert len(recs) == 1 and recs[0].sequence == long_el


def test_the_representative_follows_the_reads_not_the_length(tmp_path):
    """The vote, not the tie-break: three reads of the SHORTER reading outvote two of the longer one."""
    import random
    import pandas as pd
    import pysam
    from finddel.candidates import big_events
    from finddel.signals import write_signals_tsv
    rng = random.Random(78)
    long_el = "".join(rng.choice("ACGT") for _ in range(1006))
    short_el = long_el[:714] + long_el[725:]
    sig = _ins_signals(40000, {"a1": long_el, "a2": long_el, "b1": short_el, "b2": short_el, "b3": short_el})
    tsv = tmp_path / "sig.tsv"; write_signals_tsv(sig, str(tsv), with_seq=True)
    fa = tmp_path / "ins.fa"
    out = big_events(pd.read_csv(tsv, sep="\t"), {"c1": 200000}, min_size=100, min_support=2, signals_tsv=str(tsv), fasta_out=str(fa),
                     ref_fasta=_ref_fa(tmp_path))
    ins = out[out["type"] == "INS"]
    assert len(ins) == 1 and int(ins.iloc[0]["size"]) == 995
    ref = _rand(200000, 7)                          # the ALT may be spelled rotated over a junction homology
    assert _haplotype_of(ref, ins.iloc[0], _alts(fa)) == ref[:40000] + short_el + ref[40000:]


def test_an_allele_row_is_sized_by_the_sequence_it_exports(tmp_path):
    """Two genuinely different elements at one site are two rows, and each row's size is its own representative's
    length (the multi-allele branch votes too, it no longer takes the longest read of the cluster)."""
    import random
    import pandas as pd
    import pysam
    from finddel.candidates import big_events
    from finddel.signals import write_signals_tsv
    rng = random.Random(79)
    a = "".join(rng.choice("ACGT") for _ in range(2000))
    b = "".join(rng.choice("ACGT") for _ in range(2000))          # unrelated element of the same length
    a_long = a[:1000] + "".join(rng.choice("ACGT") for _ in range(40)) + a[1000:]     # one read has 40 extra bases
    sig = _ins_signals(40000, {"a1": a, "a2": a, "a3": a_long, "b1": b, "b2": b})
    tsv = tmp_path / "sig.tsv"; write_signals_tsv(sig, str(tsv), with_seq=True)
    fa = tmp_path / "ins.fa"
    out = big_events(pd.read_csv(tsv, sep="\t"), {"c1": 200000}, min_size=100, min_support=2, signals_tsv=str(tsv), fasta_out=str(fa),
                     ref_fasta=_ref_fa(tmp_path))
    ins = out[out["type"] == "INS"]
    assert len(ins) == 2 and sorted(int(r["size"]) for _, r in ins.iterrows()) == [2000, 2000]
    lens = sorted(len(r.sequence) for r in pysam.FastxFile(str(fa)))
    assert lens == [2000, 2000]                                   # the 2,040 bp read does not decide its allele
    for _, r in ins.iterrows():
        rec = next(x for x in pysam.FastxFile(str(fa)) if len(x.sequence) == int(r["size"]))
        assert len(rec.sequence) == int(r.ins_size)


def test_the_vote_is_on_the_length_not_the_exact_sequence(tmp_path):
    """Two reads of one element differ by their own errors, so exact sequences almost never repeat: a vote over
    them gives every read one ballot and degenerates into the tie-break. At the single-strain simulation's 3 kb
    insertion the reads carry 3000 x2, 3003, 3002, 3001, 2999 and 2996 bases; an exact-sequence vote returned
    3003 while two reads agree on 3000 (measured 2026-09-21). The length is what the reads agree on."""
    import random
    import pandas as pd
    import pysam
    from finddel.candidates import big_events
    from finddel.signals import write_signals_tsv
    rng = random.Random(80)
    el = "".join(rng.choice("ACGT") for _ in range(3000))

    def noisy(seq, n_err):
        s = list(seq)
        for _ in range(n_err):
            j = rng.randrange(len(s)); s[j] = rng.choice("ACGT".replace(s[j], ""))
        return "".join(s)

    reads = {"e1": noisy(el, 3), "e2": noisy(el, 4),                       # two reads at the true length
             "l1": noisy(el, 2) + "ACG", "l2": noisy(el, 2) + "AC",        # one read each, longer
             "l3": noisy(el, 2) + "A", "s1": noisy(el, 2)[:-1], "s2": noisy(el, 2)[:-4]}
    sig = _ins_signals(40000, reads)
    tsv = tmp_path / "sig.tsv"; write_signals_tsv(sig, str(tsv), with_seq=True)
    fa = tmp_path / "ins.fa"
    out = big_events(pd.read_csv(tsv, sep="\t"), {"c1": 200000}, min_size=100, min_support=2, signals_tsv=str(tsv), fasta_out=str(fa),
                     ref_fasta=_ref_fa(tmp_path))
    ins = out[out["type"] == "INS"]
    assert len(ins) == 1 and int(ins.iloc[0]["size"]) == 3000      # not 3003, the longest single read
    rec = next(iter(pysam.FastxFile(str(fa))))
    # round 21 (M14): the representative is a consensus over the carriers, so it is at least as close to the
    # element as the best single read (it used to BE one read, errors and all); the length rule stands
    import edlib
    d_cons = edlib.align(rec.sequence, el, mode="NW", task="distance")["editDistance"]
    d_best = min(edlib.align(r, el, mode="NW", task="distance")["editDistance"] for r in reads.values())
    assert len(rec.sequence) == 3000 and d_cons <= d_best, (len(rec.sequence), d_cons, d_best)


def test_tails_that_all_land_in_one_copy_of_a_repeat_close_nothing(tmp_path):
    """The UNANIMOUS case (the test above is the split vote): every tail is element sequence and `tail_reentry`
    hands them all the SAME arbitrary copy, so the majority gate passes and the interval to that copy became a
    deletion (susan2 3366_C, 85,004 bp between copies of a 1,448 bp IS, full depth inside). A landing the aligner
    places with MAPQ < 20 is no landing: the row stays one-sided and says why. At HEAD this row was a 20,000 bp
    DEL 20001-40000 with support 3."""
    import random
    from finddel.signals import Signal
    rng = random.Random(56)
    ref = "".join(rng.choice("ACGT") for _ in range(160000))
    elem = "".join(rng.choice("ACGT") for _ in range(1400))
    mut = lambda q: "".join(rng.choice("ACGT".replace(b, "")) if rng.random() < 0.01 else b for b in q)
    rc = lambda q: q.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    cps = {at: mut(elem) for at in (130000, 100000, 70000, 40000)}    # copies ~2 % apart: MAPQ alone is blind
    for at in sorted(cps, reverse=True):
        ref = ref[:at] + (cps[at] if at in (100000, 40000) else rc(cps[at])) + ref[at + 1400:]
    p = 20000
    sig = [Signal("c1", p, CLIP_R, 500, f"a{i}", "+", 60, clip_seq=cps[100000][:500], identity=0.999) for i in range(3)]
    ref, fa, tsv, df = _ref_and_df(tmp_path, sig, ref=ref)
    out = big_events(df, {"c1": len(ref)}, min_size=50, min_support=2, min_clip=300, min_clip_support=2,
                     ref_fasta=fa, signals_tsv=tsv)
    row = out[abs(out["start"] - p) <= 5]
    assert list(row["type"]) == ["CLIP_R_ONLY"], row[["type", "start", "end", "size", "status"]]
    assert "|rep:c1:" in str(row["status"].iloc[0])           # the tail is a copy of the repeat: it names no locus
    assert not ((out["type"].isin(["DEL", "REP"])) & (abs(out["start"] - (p + 1)) <= 5)).any()


def test_a_landing_confirmed_by_fewer_tails_than_min_support_keeps_the_breakpoint(tmp_path):
    """Round 13. `_reentry_deletion` took a strict majority OF THE TAILS THAT LANDED, so one landing among silent
    tails was a 1/1 majority; the row was rewritten as the deletion with support 1 and `finddel vcf` removed it,
    erasing the 20-clip breakpoint (susan2 3366_C 172256 / 16062, susan 2678_C 28263). In the molecules the landing
    read and the silent tails (one element) are two alleles of the breakend: the element's three reads stay a
    one-sided row whatever the landing does, and the one-read deletion is a row only at min_support 1."""
    from finddel.signals import Signal
    ref, fa, tsv, df = _ref_and_df(tmp_path, [], length=100000)
    a, b = 30000, 60000
    sig = [Signal("c1", a, CLIP_R, 1200, "lands", "+", 60, clip_seq=ref[b:b + 1200], identity=0.999)]
    sig += [Signal("c1", a, CLIP_R, 1200, f"novel{i}", "+", 60, clip_seq=_rand(1200, 100)[:1200 - 50 * i], identity=0.999) for i in range(3)]
    ref, fa, tsv, df = _ref_and_df(tmp_path, sig, length=100000)
    kept = big_events(df, {"c1": 100000}, min_size=50, min_support=2, min_clip=300, min_clip_support=2,
                      ref_fasta=fa, signals_tsv=tsv)
    row = kept[abs(kept["start"] - a) <= 2]
    assert list(row["type"]) == ["CLIP_R_ONLY"], kept[["type", "start", "end", "size", "support", "status"]]
    assert set(row["reads"].iloc[0].split(",")) == {"novel0", "novel1", "novel2"}
    assert not (kept["type"] == "DEL").any()
    # the gate is the caller's min_support, not a new threshold: at 1 the landing closes the deletion as before
    closed = big_events(df, {"c1": 100000}, min_size=50, min_support=1, min_clip=300, min_clip_support=1,
                        ref_fasta=fa, signals_tsv=tsv)
    d = closed[closed["type"] == "DEL"]
    assert len(d) == 1 and d["reads"].iloc[0] == "lands" and _haplotype_of(ref, d.iloc[0], {}) == ref[:a] + ref[b:]
    assert set(closed[closed["type"] == "CLIP_R_ONLY"].iloc[0].reads.split(",")) == {"novel0", "novel1", "novel2"}


def _bam(tmp_path, contigs: dict, reads: list) -> str:
    """A sorted, indexed BAM of `reads` = [(name, sequence, contig, 0-based ref start, cigar string, mapq)], all
    primary, forward: the production path's read windows (molecules.windows_from_bam) see each read's whole
    sequence, which the signals-only rebuild cannot (it rebuilds one window per signal)."""
    import pysam
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": c, "LN": len(s)} for c, s in contigs.items()]}
    tid = {c: i for i, c in enumerate(contigs)}
    raw = str(tmp_path / "reads.unsorted.bam")
    with pysam.AlignmentFile(raw, "wb", header=header) as out:
        for name, seq, ctg, start, cigar, mapq in reads:
            a = pysam.AlignedSegment()
            a.query_name, a.query_sequence, a.flag = name, seq, 0
            a.reference_id, a.reference_start, a.mapping_quality = tid[ctg], start, mapq
            a.cigarstring = cigar
            a.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
            out.write(a)
    bam = str(tmp_path / "reads.bam")
    pysam.sort("-o", bam, raw)
    pysam.index(bam)
    return bam


def _del_carriers(tmp_path, ref: str, carriers: list, ident: float = 0.999, **kw):
    """big_events on the production path for deletion carriers: `carriers` = [(read, aligned start (1-based), deleted
    start, deleted end, aligned end)] - each read is the reference from its aligned start to its aligned end without
    the deleted interval, a CIGAR_DEL signal and a BAM record `xM yD zM` (molecules.windows_from_bam reads the whole
    read; the signals-only rebuild sees 2 kb each side of a junction, less than an array the deletion lies in).
    `ident`: the alignment identity the signals report for every read."""
    import pysam
    from finddel.signals import write_signals_tsv
    sig, reads = [], []
    for name, a0, s, e, a1 in carriers:
        seq = ref[a0 - 1:s - 1] + ref[e:a1]
        reads.append((name, seq, "c1", a0 - 1, f"{s - a0}M{e - s + 1}D{a1 - e}M", 60))
        sig.append(_S("c1", s, CIGAR_DEL, e - s + 1, name, end=e, ins=0, ident=ident))
    fa = tmp_path / "ref.fa"
    fa.write_text(">c1\n" + "\n".join(ref[i:i + 80] for i in range(0, len(ref), 80)) + "\n")
    pysam.faidx(str(fa))
    tsv = tmp_path / "sig.tsv"
    write_signals_tsv(sig, str(tsv), with_seq=True)
    df = pd.read_csv(tsv, sep="\t")
    return big_events(df, {"c1": len(ref)}, ref_fasta=str(fa), signals_tsv=str(tsv),
                      bam_path=_bam(tmp_path, {"c1": ref}, reads), **kw)


def _two_event_molecule(tmp_path, n_both=4, n_ins_only=3, n_del_only=3):
    """One molecule carrying two events 2.9 kb apart (near_s3 277193 / cpr_s1 14445's shape, 2026-10-06): a 1,200 bp
    insertion after base P and a 1,500 bp deletion of D..D+1499. `both` reads cross both junctions; `ins_only` reads
    cross the insertion and end 1.5 kb before the deletion; `del_only` reads begin after the insertion and cross the
    deletion. All of them are one allele at each breakend (their far and near sides agree over what they share), so
    the molecule's haplotype - the consensus of the `both` reads - carries both events. Identities: `both` 0.999,
    `ins_only` 0.991, `del_only` 0.993 (the reads' own, as signals.py writes them). Returns (out, P, D, names)."""
    import pysam
    from finddel.signals import CIGAR_INS, write_signals_tsv
    ref = _rand(200000, 71)
    X = _rand(1200, 72)
    P, D = 100000, 103001                  # INS after base P; DEL of D..D+1499 (1-based)
    E = D + 1499
    reads, sig, names = [], [], {"both": [], "ins_only": [], "del_only": []}
    for i in range(n_both):
        a0, a1 = P - 3000 + 37 * i, E + 3000 - 41 * i         # 1-based first / last aligned base
        seq = ref[a0 - 1:P] + X + ref[P:D - 1] + ref[E:a1]
        reads.append((f"both{i}", seq, "c1", a0 - 1, f"{P - a0 + 1}M1200I{D - 1 - P}M1500D{a1 - E}M", 60))
        sig.append(_S("c1", P, CIGAR_INS, 1200, f"both{i}", ins=1200, clip_seq=X, ident=0.999))
        sig.append(_S("c1", D, CIGAR_DEL, 1500, f"both{i}", end=E, ins=0, ident=0.999))
        names["both"].append(f"both{i}")
    for i in range(n_ins_only):
        a0, a1 = P - 3000 + 53 * i, P + 1500 - 29 * i
        seq = ref[a0 - 1:P] + X + ref[P:a1]
        reads.append((f"ins{i}", seq, "c1", a0 - 1, f"{P - a0 + 1}M1200I{a1 - P}M", 60))
        sig.append(_S("c1", P, CIGAR_INS, 1200, f"ins{i}", ins=1200, clip_seq=X, ident=0.991))
        names["ins_only"].append(f"ins{i}")
    for i in range(n_del_only):
        a0, a1 = P + 1500 + 31 * i, E + 3000 - 47 * i
        seq = ref[a0 - 1:D - 1] + ref[E:a1]
        reads.append((f"del{i}", seq, "c1", a0 - 1, f"{D - a0}M1500D{a1 - E}M", 60))
        sig.append(_S("c1", D, CIGAR_DEL, 1500, f"del{i}", end=E, ins=0, ident=0.993))
        names["del_only"].append(f"del{i}")
    fa = tmp_path / "ref.fa"
    fa.write_text(">c1\n" + "\n".join(ref[i:i + 80] for i in range(0, len(ref), 80)) + "\n")
    pysam.faidx(str(fa))
    tsv = tmp_path / "sig.tsv"
    write_signals_tsv(sig, str(tsv), with_seq=True)
    df = pd.read_csv(tsv, sep="\t")
    out = big_events(df, {"c1": len(ref)}, min_size=50, min_support=2, min_clip=300, ref_fasta=str(fa),
                     signals_tsv=str(tsv), fasta_out=str(tmp_path / "ins.fa"),
                     bam_path=_bam(tmp_path, {"c1": ref}, reads))
    return out, P, D, names


def test_a_read_supports_only_the_events_of_its_molecule_whose_junctions_it_crosses(tmp_path):
    """Per-event read attribution (2026-10-06): a molecule's haplotype carrying two events gave EVERY read of the
    molecule to EVERY event on its path - near_s3 277193 / 277251 (cell-6 reads ending inside the inserted IS or
    the 58 bp spacer counted for the cell-5 deletion beyond it, ID_MEDIAN 0.9948 -> LOW_IDENTITY) and cpr_s1 14445
    (support 36 -> 45 from reads of the 17715 insertion that never reach 14445). A read supports an event only where
    it crosses one of that event's junctions on the haplotype (finddel/graph.py's crossing: MARGIN bases each side,
    fewer than LARGE indel bases there); support, support_l / support_r, the read list and the identity statistics
    of each row come from those reads."""
    out, P, D, names = _two_event_molecule(tmp_path)
    ins = out[(out["type"] == "INS") & ((out["start"] - P).abs() <= 5)]           # canonical placement may slide it
    dele = out[(out["type"] == "DEL") & (out["start"] == D)]
    assert len(ins) == 1 and len(dele) == 1, out[["type", "start", "end", "support", "status"]]
    i, d = ins.iloc[0], dele.iloc[0]
    assert set(i.reads.split(",")) == set(names["both"] + names["ins_only"])
    assert set(d.reads.split(",")) == set(names["both"] + names["del_only"])
    assert (int(i.support), int(i.support_l), int(i.support_r)) == (7, 7, 7)
    assert (int(d.support), int(d.support_l), int(d.support_r)) == (7, 7, 7)
    # identity statistics from the event's own reads: no 0.991 read in the deletion, no 0.993 read in the insertion
    assert float(d.id_min) == 0.993 and float(i.id_min) == 0.991
    assert float(i.id_max) == 0.999 and float(d.id_max) == 0.999


def _four_c_bam_case(tmp_path, far_return: bool, is_elsewhere: bool):
    """The 4_C geometry on the production path (a BAM): the carrier reads are placed on the IS copy at `copy` with
    the unique flank before `site` as their L clip. `far_return`: each read also carries the flank AFTER `site`
    beyond the copy ([flank][IS][flank], an insertion carrier); else it ends inside the IS. `is_elsewhere`: the IS
    has a second copy on another contig of the reference (the real 4_C: copies on 72552_L / 11765_L, the reads'
    MAPQ 0)."""
    from finddel.signals import Signal
    ref = _rand(120000, 44)
    site, copy = 40000, 70000
    IS = ref[copy - 1:copy - 1 + 1500]
    flank, after = ref[site - 1400:site], ref[site:site + 1300]
    contigs = {"c1": ref}
    if is_elsewhere:
        contigs["c2"] = _rand(20000, 45)[:8000] + IS + _rand(20000, 46)[:8000]
    sig, reads = [], []
    for i in range(3):
        seq = flank + IS + (after if far_return else "")
        cig = "1400S1500M" + ("1300S" if far_return else "")
        mq = 0 if is_elsewhere else 60
        reads.append((f"p{i}", seq, "c1", copy - 1, cig, mq))
        sig.append(Signal("c1", copy, CLIP_L, 1400, f"p{i}", "+", mq, clip_seq=flank, identity=0.999))
        if far_return:
            sig.append(Signal("c1", copy + 1499, CLIP_R, 1300, f"p{i}", "+", mq, clip_seq=after, identity=0.999))
    fa = tmp_path / "ref.fa"
    fa.write_text("".join(f">{c}\n{s}\n" for c, s in contigs.items()))
    import pysam
    pysam.faidx(str(fa))
    from finddel.signals import write_signals_tsv
    tsv = tmp_path / "sig.tsv"
    write_signals_tsv(sig, str(tsv), with_seq=True)
    df = pd.read_csv(tsv, sep="\t")
    out = big_events(df, {c: len(s) for c, s in contigs.items()}, min_size=50, min_support=2, min_clip=300,
                     min_clip_support=2, ref_fasta=str(fa), signals_tsv=str(tsv), fasta_out=str(tmp_path / "ins.fa"),
                     bam_path=_bam(tmp_path, contigs, reads))
    return out, ref, site, copy, IS


def test_a_read_whose_far_clip_returns_to_the_near_flank_is_an_insertion_carrier(tmp_path):
    """bridge_candidates' change 3 (round 14), now a property of the read's molecule: each read is
    [flank][IS][flank] - the flank continuing right after `site` - so its haplotype is the IS INSERTED at `site`
    (host-derived: its material is the copy at `copy`), not a deletion from `site` to the copy."""
    out, ref, site, copy, IS = _four_c_bam_case(tmp_path, far_return=True, is_elsewhere=False)
    assert not (out["type"] == "DEL").any(), out[["type", "start", "end", "support", "status"]]
    ins = out[out["type"] == "INS"]
    assert len(ins) == 1 and int(ins.iloc[0]["host_derived"]) == 1, out[["type", "start", "end", "support", "status"]]
    assert _haplotype_of(ref, ins.iloc[0], _alts(tmp_path / "ins.fa")) == ref[:site] + IS + ref[site:]


def test_a_carrier_ending_inside_an_is_with_copies_elsewhere_names_no_deletion(tmp_path):
    """The real 4_C reads: [flank][IS...] placed on the contig's only IS copy at MAPQ 0, because the IS has copies
    on other contigs. The IS names no locus, so the read proves a junction at `site` and nothing about `copy`:
    no deletion from `site` to the copy. M119, open (strict xfail) from commit 4 until 2026-10-09: the mechanism was
    not describe's tier-1 placement but an allele made at the copy's breakend by reads none of which the aligner
    placed there (MAPQ 0; signals.py's rule A says such a placement defines no junction, molecules._placed_here); no
    whole-reference uniqueness test at tier 1 is needed, so hifiasm alt-bubble host flanks keep their placement."""
    out, ref, site, copy, IS = _four_c_bam_case(tmp_path, far_return=False, is_elsewhere=True)
    assert not (out["type"] == "DEL").any(), out[["type", "start", "end", "support", "status"]]


def _crossing_site(tmp_path, with_crossing=True, seed=45):
    """IS-family grid isfam_f4_fd0_d30_s1 55094 (round 14): a 1,448 bp element that has another copy on the contig is
    inserted at `site`; the 2.4 kb reads reach into it from both flanks but none reads through it into the other
    flank, except one whose primary + SA pair minimap2 wrote as a SPLIT_INS. R tails are prefixes of the element, L
    tails its suffixes, and their overlap lies inside the element (a repeat copy: no closure by overlap)."""
    from finddel.signals import Signal, SPLIT_INS
    ref = _rand(120000, seed)
    elem = ref[70000:71448]                                   # copy 1 at 70001-71448
    ref = ref[:90000] + elem + ref[91448:]                    # copy 2 at 90001-91448
    site = 40000
    sig = []
    for k, n in enumerate((1448, 1289, 807, 686)):
        sig.append(Signal("c1", site, CLIP_R, n, f"r{k}", "+", 60, clip_seq=elem[:n], identity=0.999))
    for k, n in enumerate((757, 647, 473, 406)):
        sig.append(Signal("c1", site + 1, CLIP_L, n, f"l{k}", "+", 60, clip_seq=elem[-n:], identity=0.999))
    if with_crossing:
        sig.append(Signal("c1", site, SPLIT_INS, len(elem), "x0", "+", 60, end=site, ins_size=len(elem), clip_seq=elem, identity=0.999))
    ref, fa, tsv, df = _ref_and_df(tmp_path, sig, length=120000, ref=ref)
    out = big_events(df, {"c1": 120000}, min_size=50, min_support=2, min_clip=300, min_clip_support=2,
                     ref_fasta=fa, signals_tsv=tsv)
    return out, site, elem


def test_an_ins_pair_whose_overlap_is_a_repeat_stays_open_without_a_crossing_read(tmp_path):
    """Round 14 (b) at the candidates stage: the 757 bp overlap of the tails lies inside the element, so the pair is
    not bridged; the row keeps both clusters, says why, and goes on to extension as a lower bound."""
    out, site, elem = _crossing_site(tmp_path, with_crossing=False)
    assert not (out["type"] == "INS").any(), out[["type", "start", "support", "status"]]
    row = out[(out["type"] == "INS_PAIR") & (out["start"] == site)].iloc[0]
    assert int(row["support"]) == 8 and "paired by distance" in row["status"], row["status"]


def test_an_ins_pair_whose_overlap_is_a_repeat_is_closed_by_a_crossing_read(tmp_path):
    """One read anchored in both unique flanks with the whole element in between is below min support alone; the
    clipped reads at its junction join it by tail sequence (round 18: an exact allele below min_support stays when
    clip rows of its site sit at its junction, `keep_low`), the size is the read's, the tails and the read are all
    counted on both sides, and the closure is a spanning read for the VCF. Until round 18 the 1-read allele was
    dropped first and the pair was closed by the read through `_crossing_closure` instead (same record)."""
    from finddel.vcf_out import _closure
    out, site, elem = _crossing_site(tmp_path, with_crossing=True)
    ins = out[(out["type"] == "INS") & (abs(out["start"] - site) <= 1)]      # 1 bp junction homology
    assert len(ins) == 1, out[["type", "start", "support", "status"]]
    r = ins.iloc[0]
    assert int(r["size"]) == len(elem) == int(r["ins_size"]) and int(r["support"]) == 9
    assert "x0" in r["reads"] and _closure(r["status"], "INS", "INS")[0] == "spanning_read"
    assert not (out["type"] == "INS_PAIR").any()


def test_clips_cluster_by_junction_and_a_shift_only_when_the_tails_prove_it(tmp_path):
    """Round 18 (2026-09-24, 2678_C 580927 / 1020245 / 27406): clip clusters are built by JUNCTION, not by a 500 bp
    window. Six reads clipped at 50000 carry element X; one of them stopped 5 bases early (its tail begins with those
    five reference bases, then X): the same junction, proved by its tail. Three reads clipped 129 bp further carry
    element Y: another junction, its own row, whatever the distance. Before, single linkage chained all ten into one
    row placed at the FIRST clip (49995)."""
    from finddel.signals import CLIP_R
    ref = _rand(200000, 3)
    X, Y = _rand(2000, 4), _rand(1500, 5)
    sig = [_S("c1", 50000, CLIP_R, 2500, f"x{i}", clip_seq=X + ref[50000:50500]) for i in range(5)]
    sig.append(_S("c1", 49995, CLIP_R, 2505, "x_early", clip_seq=ref[49995:50000] + X + ref[50000:50500]))
    sig += [_S("c1", 50129, CLIP_R, 2000, f"y{i}", clip_seq=Y + ref[50129:50629]) for i in range(3)]
    _, fa, tsv, df = _ref_and_df(tmp_path, sig, ref=ref)
    out = big_events(df, {"c1": len(ref)}, min_size=1000, min_support=2, min_clip=1000, min_clip_support=1, signals_tsv=tsv, ref_fasta=fa)
    rows = out[out["type"] == "INS"].sort_values("start")          # each tail runs back into the reference: closed
    assert list(rows.start) == [50000, 50129] and list(rows.end) == [50000, 50129], out[["type", "start", "end", "support"]]
    assert list(rows.support) == [6, 3] and "x_early" in rows.iloc[0].reads


def test_exact_insertions_at_two_positions_are_one_row_only_when_the_rotation_proves_it(tmp_path):
    """Round 18: two CIGAR insertions written 3 bases apart are one insertion when the sequences are rotations of
    each other through those 3 reference bases (finddel/normalize.insert_at); two insertions of nearly one length
    196 bp apart with different sequences (2678_C 1094642 / 1094838, 315 and 324 bp) are two records at their own
    positions. Before, `_cluster_ins` chained exact signals within 1 kb and the site merge within 200 bp, and the
    315 bp allele was printed at the 324 bp allele's position."""
    from finddel.signals import CIGAR_INS
    ref = _rand(200000, 11)
    Z, mid = _rand(300, 12), ref[60000:60003]
    s1, s2 = mid + Z, Z + mid                       # inserted after 60000 and after 60003: the same molecule
    S, T = _rand(324, 13), _rand(315, 14)
    sig = [_S("c1", 60000, CIGAR_INS, len(s1), f"p{i}", end=60000, ins=len(s1), clip_seq=s1) for i in range(3)]
    sig += [_S("c1", 60003, CIGAR_INS, len(s2), f"q{i}", end=60003, ins=len(s2), clip_seq=s2) for i in range(2)]
    sig += [_S("c1", 70000, CIGAR_INS, 324, f"s{i}", end=70000, ins=324, clip_seq=S) for i in range(3)]
    sig += [_S("c1", 70196, CIGAR_INS, 315, f"t{i}", end=70196, ins=315, clip_seq=T) for i in range(2)]
    _, fa, tsv, df = _ref_and_df(tmp_path, sig, ref=ref)
    out = big_events(df, {"c1": len(ref)}, min_size=100, min_support=2, signals_tsv=tsv, ref_fasta=fa)
    ins = out[out["type"] == "INS"].sort_values("start")
    assert list(ins.start) == [60000, 70000, 70196], ins[["start", "size", "support"]]
    assert list(ins.support) == [5, 3, 2] and list(ins["size"]) == [303, 324, 315]
    assert ins.iloc[1].site_id == ins.iloc[2].site_id and ins.iloc[1].site_id != ins.iloc[0].site_id


def test_a_replacement_absorbs_only_clips_whose_tails_fit_its_insert(tmp_path):
    """Round 18: `_merge_replacements` moved every clip cluster within 200 bp of a replacement's breakpoints into it
    by position. Now a clipped read joins only when its tail fits the replacement's inserted sequence (an R tail
    begins with it); a clip pile at the same breakpoint carrying another sequence stays its own row."""
    from finddel.signals import CIGAR_REP
    ref = _rand(200000, 31)
    ins, other = _rand(600, 32), _rand(700, 33)
    sig = [_S("c1", 80001, CIGAR_REP, 400, f"p{i}", end=80400, ins=600, clip_seq=ins) for i in range(3)]        # replaces 80001-80400
    sig += [_S("c1", 80000, CLIP_R, 1100, f"fit{i}", clip_seq=ins + ref[80400:80900]) for i in range(2)]         # carriers clipped at the breakpoint
    sig += [_S("c1", 80000, CLIP_R, 1200, f"alien{i}", clip_seq=other + ref[80000:80500]) for i in range(3)]     # another event at the same base
    _, fa, tsv, df = _ref_and_df(tmp_path, sig, ref=ref)
    out = big_events(df, {"c1": len(ref)}, min_size=100, min_support=2, min_clip=500, min_clip_support=1, signals_tsv=tsv, ref_fasta=fa,
                     fasta_out=str(tmp_path / "ins.fa"))
    alts = _alts(tmp_path / "ins.fa")
    rep_ = out[out["type"] == "REP"].iloc[0]
    assert _haplotype_of(ref, rep_, alts) == ref[:80000] + ins + ref[80400:] and int(rep_.support) == 5, rep_
    assert set(rep_.reads.split(",")) == {"p0", "p1", "p2", "fit0", "fit1"}
    # the other sequence's reads cross their own event (their tails run back into the reference): its own record
    alien = out[out["type"] == "INS"]
    assert len(alien) == 1 and set(alien.iloc[0].reads.split(",")) == {"alien0", "alien1", "alien2"}
    assert _haplotype_of(ref, alien.iloc[0], alts) == ref[:80000] + other + ref[80000:]


def test_a_shift_is_proved_with_the_reads_own_error_in_the_shifted_bases():
    """Round 18 (stress seeds 4-6 s4 121906 / 121909, seeds 1-3 s3 965566 / 965568): a read is clipped a few bases
    beside the junction because ITS error sits there, so the shifted bases and the shared bases are judged as one
    stretch under the read's error budget. A tail of another sequence, or a 300 bp shift whose reference part is
    wrong, still proves nothing."""
    from finddel.candidates import _same_junction
    ref = _rand(20000, 41)
    X, other = _rand(1500, 42), _rand(1500, 43)
    exact = X[-600:]                                       # an L clip at 10001: the tail ends with the insert
    late = X[-900:] + "GAA"                                # clipped at 10004: its copy of ref 10001-10003 (AAG) holds a 1 bp indel error
    ref = ref[:10000] + "AAG" + ref[10003:]
    assert _same_junction("L", 10001, exact, 10004, late, ref, 0.998)
    assert not _same_junction("L", 10001, other[-600:], 10004, late, ref, 0.998)
    far = X[-900:] + _rand(300, 44)                        # 300 bp "shift" whose reference part is another sequence
    assert not _same_junction("L", 10001, exact, 10301, far, ref, 0.998)
    early = ref[9998:10000] + X[:800]                      # an R clip 2 bases early: its tail begins with those bases
    assert _same_junction("R", 9998, early, 10000, X[:700], ref, 0.998)


def test_a_compound_haplotype_gives_two_insertions_not_a_replacement(tmp_path):
    """M32 end to end: split reads through INS + 170 bp of reference + INS, clips at both junctions. Three molecules
    (X alone, Y alone, X + Y): one record per operation, each counting every molecule that carries it."""
    ref = _rand(200000, 61)
    X, Y = _rand(3000, 62), _rand(2545, 63)
    insert = X + ref[80000:80170] + Y
    sig = [_S("c1", 80001, SPLIT_REP, 170, f"span{i}", end=80170, ins=len(insert), clip_seq=insert) for i in range(2)]
    sig += [_S("c1", 80000, CLIP_R, 3500, f"r{i}", clip_seq=X + ref[80000:80500]) for i in range(3)]
    sig += [_S("c1", 80171, CLIP_L, 3000, f"l{i}", clip_seq=ref[79670:80170] + Y) for i in range(3)]
    _, fa, tsv, df = _ref_and_df(tmp_path, sig, ref=ref)
    out = big_events(df, {"c1": len(ref)}, min_size=100, min_support=2, min_clip=500, min_clip_support=1, signals_tsv=tsv, ref_fasta=fa, fasta_out=str(tmp_path / "ins.fa"))
    assert not (out["type"] == "REP").any(), out[["start", "end", "type", "support", "status"]]
    ins = out[out["type"] == "INS"].sort_values("start")
    assert list(ins.start) == [80000, 80170] and list(ins["size"]) == [3000, 2545], ins[["start", "size", "support", "status"]]
    assert list(ins.support) == [5, 5]
    assert all({"span0", "span1"} <= set(r.split(",")) for r in ins.reads)     # the compound reads count for both


def test_a_clip_below_the_cluster_bar_at_an_exact_junction_counts_for_the_allele(tmp_path):
    """Round 18 (stress seeds 4-6 s4 184345 sim5044): a read clipped at the allele's junction with a 290 bp tail
    (below min_clip 300, so in no cluster) shares the junction and fits the allele; it counts."""
    from finddel.signals import CIGAR_INS
    ref = _rand(200000, 71)
    X = _rand(1000, 72)
    sig = [_S("c1", 90000, CIGAR_INS, 1000, f"c{i}", end=90000, ins=1000, clip_seq=X) for i in range(3)]
    sig += [_S("c1", 90000, CLIP_R, 1300, f"r{i}", clip_seq=X + ref[90000:90300]) for i in range(2)]
    sig.append(_S("c1", 90000, CLIP_R, 290, "r_short", clip_seq=X[:290]))
    sig += [_S("c1", 90001, CLIP_L, 1300, f"l{i}", clip_seq=ref[89700:90000] + X) for i in range(2)]
    sig.append(_S("c1", 90001, CLIP_L, 290, "l_short", clip_seq=X[-290:]))
    _, fa, tsv, df = _ref_and_df(tmp_path, sig, ref=ref)
    out = big_events(df, {"c1": len(ref)}, min_size=100, min_support=2, min_clip=300, min_clip_support=1, signals_tsv=tsv, ref_fasta=fa)
    ins = out[out["type"] == "INS"]
    assert len(ins) == 1 and int(ins.iloc[0].support) == 9, out[["start", "end", "type", "support", "status"]]
    assert "r_short" in ins.iloc[0].reads and "l_short" in ins.iloc[0].reads


def test_an_l_cluster_is_not_paired_with_an_r_cluster_beyond_junction_noise_upstream(tmp_path):
    """Round 18 (s4 244381 / 244552, s6 567937 / 567615): L before R by more than REP_MIN bp is no pair BY
    DISTANCE. Since M55 (2026-10-04) the leftover one-sided rows in that geometry are nominated as ONE tentative
    INS_PAIR (paired_by "tsd") that the walks must prove (test_one_sided_rows_in_tsd_geometry_become_a_tentative_pair_m55).
    Here each cluster's reads cross their own insertion (the tails run back into the reference): two records."""
    ref = _rand(200000, 81)
    X, Y = _rand(2000, 82), _rand(1500, 83)
    sig = [_S("c1", 100001, CLIP_L, 2500, f"l{i}", clip_seq=ref[99500:100000] + X) for i in range(3)]
    sig += [_S("c1", 100172, CLIP_R, 2000, f"r{i}", clip_seq=Y + ref[100172:100672]) for i in range(2)]
    _, fa, tsv, df = _ref_and_df(tmp_path, sig, ref=ref)
    out = big_events(df, {"c1": len(ref)}, min_size=100, min_support=2, min_clip=1000, min_clip_support=1, signals_tsv=tsv, ref_fasta=fa,
                     fasta_out=str(tmp_path / "ins.fa"))
    # each cluster's tails run back into the reference: two insertions, each closed by its own reads, never a pair
    assert list(out["type"]) == ["INS", "INS"] and not out.paired_by.astype(bool).any(), out[["start", "end", "type", "support"]]
    alts = _alts(tmp_path / "ins.fa")
    rows = out.sort_values("start")
    assert [_haplotype_of(ref, r, alts) for _, r in rows.iterrows()] == [ref[:100000] + X + ref[100000:], ref[:100172] + Y + ref[100172:]]


def test_a_pair_one_side_of_which_is_reference_flank_is_dissolved_not_dropped(tmp_path):
    """Round 18: an R junction of three reads paired by distance with one L clip 40 bp upstream whose tail is
    reference: the R side goes on as what it is (closed by its own re-entry); the pair used to fall into the drop
    meant for both sides being flank (s6 567937). The L clip's tail continues the reference: no junction, no row."""
    ref = _rand(200000, 91)
    X = _rand(1200, 92)
    sig = [_S("c1", 110000, CLIP_R, 2000, f"r{i}", clip_seq=X + ref[110000:110800]) for i in range(3)]
    sig.append(_S("c1", 109960, CLIP_L, 1500, "flank", clip_seq=ref[108460:109959]))
    _, fa, tsv, df = _ref_and_df(tmp_path, sig, ref=ref)
    out = big_events(df, {"c1": len(ref)}, min_size=100, min_support=2, min_clip=1000, min_clip_support=1, signals_tsv=tsv, ref_fasta=fa)
    ins = out[out["type"] == "INS"]
    assert len(ins) == 1 and (int(ins.iloc[0].start), int(ins.iloc[0]["size"]), int(ins.iloc[0].support)) == (110000, 1200, 3), out[["start", "end", "type", "support", "status"]]
    # the L clip's tail continues the reference: no junction, no row, and nothing pairs with it
    assert len(out) == 1, out[["start", "end", "type", "support", "status"]]


def test_two_reference_flank_tails_do_not_pair_by_their_overlap_in_the_reference(tmp_path):
    """M31 (stress s3 789548 / 792485): two single clipped reads of different cells, each carrying its own deletion as
    a clip (the tail is the reference from where the read re-enters), "overlap" wherever their reference stretches
    do. Only novel sequence joins two junctions: the pairing tails are trimmed to their novel part first, so these
    two stay one-read clusters and make no record; a real insertion's tails still bridge."""
    ref = _rand(200000, 101)
    sig = [_S("c1", 130000, CLIP_R, 1200, "del_a", clip_seq=ref[131000:132200]),        # re-enters at 131001: a 1 kb deletion
           _S("c1", 133500, CLIP_L, 1300, "del_b", clip_seq=ref[130700:132000])]        # the reference before 132001: another deletion
    X = _rand(1500, 102)
    sig += [_S("c1", 150000, CLIP_R, 1400, f"r{i}", clip_seq=X[:1400]) for i in range(2)]
    sig += [_S("c1", 150001, CLIP_L, 1400, f"l{i}", clip_seq=X[-1400:]) for i in range(2)]
    _, fa, tsv, df = _ref_and_df(tmp_path, sig, ref=ref)
    out = big_events(df, {"c1": len(ref)}, min_size=100, min_support=2, min_clip=1000, min_clip_support=1, signals_tsv=tsv, ref_fasta=fa)
    assert not (out["type"] == "REP_PAIR").any(), out[["start", "end", "type", "support", "paired_by", "status"]]
    ins = out[out["type"] == "INS"]
    assert len(ins) == 1 and abs(int(ins.iloc[0].start) - 150000) <= 1 and "bridged overlap" in ins.iloc[0].status
    assert not out.reads.str.contains("del_").any()


def test_one_carrier_and_two_clips_at_one_junction_are_one_record_of_three_reads(tmp_path):
    """Round 18 (2678_C 669496): a 1-read exact allele below min_support is kept when clip rows of its site sit at
    its junction; the clips' consensus lies inside its haplotype and the three reads sharing the junction count."""
    from finddel.signals import CIGAR_INS
    ref = _rand(200000, 111)
    X = _rand(531, 112)
    sig = [_S("c1", 120000, CIGAR_INS, 531, "carrier", end=120000, ins=531, clip_seq=X),
           _S("c1", 120000, CLIP_R, 330, "r_clip", clip_seq=X[:330]),
           _S("c1", 120001, CLIP_L, 326, "l_clip", clip_seq=X[-326:])]
    _, fa, tsv, df = _ref_and_df(tmp_path, sig, ref=ref)
    out = big_events(df, {"c1": len(ref)}, min_size=100, min_support=2, min_clip=300, min_clip_support=1, signals_tsv=tsv, ref_fasta=fa)
    ins = out[out["type"] == "INS"]
    assert len(ins) == 1 and int(ins.iloc[0].support) == 3 and sorted(ins.iloc[0].reads.split(",")) == ["carrier", "l_clip", "r_clip"], out[["start", "end", "type", "support", "status"]]


def test_an_allele_that_gains_clipped_reads_is_measured_over_all_its_reads(tmp_path):
    """Stress seeds 1-3 s2 311242 (round 18, 2026-09-24): the one carrier of a 1,447 bp IS insertion reads at
    0.9946, the nine clipped reads that share its junction at 0.996-0.999. The allele row kept by the min_support
    rule absorbed the nine reads and kept the carrier's identity alone, so a 10-read record printed LOW_IDENTITY.
    A row's identity statistics are those of its reads: re-measured whenever bridge_candidates changes them."""
    from finddel.signals import CIGAR_INS
    ref = _rand(200000, 73)
    X = _rand(1000, 74)
    sig = [_S("c1", 90000, CIGAR_INS, 1000, "carrier", end=90000, ins=1000, clip_seq=X, ident=0.9946)]
    sig += [_S("c1", 90000, CLIP_R, 1300, f"r{i}", clip_seq=X + ref[90000:90300], ident=0.998 + 0.0005 * i) for i in range(3)]
    sig += [_S("c1", 90001, CLIP_L, 1300, f"l{i}", clip_seq=ref[89700:90000] + X, ident=0.997 + 0.0005 * i) for i in range(3)]
    _, fa, tsv, df = _ref_and_df(tmp_path, sig, ref=ref)
    out = big_events(df, {"c1": len(ref)}, min_size=100, min_support=2, min_clip=300, min_clip_support=1, signals_tsv=tsv, ref_fasta=fa)
    ins = out[out["type"] == "INS"]
    assert len(ins) == 1 and int(ins.iloc[0].support) == 7, out[["start", "end", "type", "support", "status"]]
    assert float(ins.iloc[0].id_min) == 0.9946 and float(ins.iloc[0].id_median) == 0.998, ins.iloc[0][["id_median", "id_min", "id_max"]]


def test_two_single_clips_at_one_junction_are_one_pair_and_two_clips_apart_are_not(tmp_path):
    """Round 18 (p) (grid v4, 11 insertions at 10x and AF 0.1-0.2, e.g. s6 817895 / s3 587973 / s4 1044159): one R
    clip at p and one L clip at p + 1 leave and resume the reference at the same base, the INS_PAIR geometry proves
    the pair (c). The rule that dissolves a distance pair of two single clips (94_C 321350 + 321058, L 292 bp before
    R, refused by (h) now) kept dropping them once the 200 bp site merge that had counted them was gone (M25)."""
    ref = _rand(200000, 75)
    X = _rand(3000, 76)
    sig = [_S("c1", 90000, CLIP_R, 1300, "r0", clip_seq=X[:1300]), _S("c1", 90001, CLIP_L, 1300, "l0", clip_seq=X[-1300:])]
    sig += [_S("c1", 150000, CLIP_R, 1300, "r1", clip_seq=X[:1300]), _S("c1", 150300, CLIP_L, 1300, "l1", clip_seq=X[-1300:])]
    _, fa, tsv, df = _ref_and_df(tmp_path, sig, ref=ref)
    out = big_events(df, {"c1": len(ref)}, min_size=100, min_support=2, min_clip=300, min_clip_support=1, signals_tsv=tsv, ref_fasta=fa)
    pair = out[out["type"] == "INS_PAIR"]
    assert len(pair) == 1 and int(pair.iloc[0].start) == 90000 and int(pair.iloc[0].support) == 2, out[["start", "end", "type", "support", "status"]]
    assert not ((out.start > 149000) & (out.start < 151000)).any(), out[["start", "end", "type", "support", "status"]]


def test_a_pair_row_keeps_its_l_clusters_own_junction_for_the_tails(tmp_path):
    """Round 18 (q) (grid v4 s6 INS 476629 at AF 1.0, 108 reads): a 1-base junction homology puts the 54 R clips at
    476630 and the 53 L clips at 476630 too (d = -1). The INS_PAIR row wrote its L junction as start + 1 = 476631,
    the exact-junction rule of (g) collected no L tail (the read list is capped at 50 names, all R), and the
    108-read row was dropped as "tails are reference flank". The pair records its clusters' own junctions, and the
    closed row counts all its reads, whatever the cap on the names it lists."""
    from finddel.candidates import MAX_READ_NAMES
    ref = _rand(200000, 77)
    X = _rand(2000, 78)
    n = MAX_READ_NAMES + 10
    sig = [_S("c1", 90000, CLIP_R, 1300, f"r{i}", clip_seq=X[1:1301]) for i in range(n)]       # R aligned one base into the insert
    sig += [_S("c1", 90000, CLIP_L, 1300, f"l{i}", clip_seq=X[699:1999]) for i in range(n)]    # L aligned one base early: the same base
    _, fa, tsv, df = _ref_and_df(tmp_path, sig, ref=ref)
    out = big_events(df, {"c1": len(ref)}, min_size=100, min_support=2, min_clip=300, min_clip_support=1, signals_tsv=tsv, ref_fasta=fa)
    ins = out[out["type"] == "INS"]
    assert len(ins) == 1 and int(ins.iloc[0].support) == 2 * n and int(ins.iloc[0].support_r) == n, out[["start", "end", "type", "support", "support_r", "support_l", "status"]]
    assert abs(int(ins.iloc[0]["size"]) - 2000) <= 3, ins.iloc[0][["start", "size", "status"]]


def test_two_alleles_whose_r_clips_sit_two_bases_apart_share_the_l_junction(tmp_path):
    """Round 18 (t) (mins b_12k_20k, d_15k_shared2k, f_40k_45k): the aligner puts one allele's R clips two bases
    into its insert (junction homology), the other allele's at the junction; one L cluster at the next base. Round
    17's 500 bp window made one R cluster; (a) keeps two, and the distance pass gave the L cluster to the bridged
    allele alone, leaving the other allele's R and L clips in two one-sided rows that were never extended as a pair.
    A free R cluster next to a paired L cluster shares that junction by geometry; the shared pair keeps the
    junction's reads the first pair's allele did not take, and the first pair's one-sided leftovers are dropped.
    Each pair sits at its own reads' junction (2026-10-05: the molecules wrote B at the R cluster's mode, A's 90002)."""
    ref = _rand(200000, 85)
    A, B = _rand(2000, 86), _rand(5000, 87)              # allele A bridges from its tails; allele B (5 kb) cannot
    P = 90000
    sig = [_S("c1", P + 2, CLIP_R, 1300, f"ra{i}", clip_seq=A[2:1302]) for i in range(6)]      # A's R clips, 2 bases in
    sig += [_S("c1", P, CLIP_R, 1300, f"rb{i}", clip_seq=B[:1300]) for i in range(3)]          # B's R clips at the junction
    sig += [_S("c1", P + 1, CLIP_L, 1300, f"la{i}", clip_seq=A[700:2000]) for i in range(6)]   # one L cluster: A's and B's L tails
    sig += [_S("c1", P + 1, CLIP_L, 1300, f"lb{i}", clip_seq=B[3700:5000]) for i in range(7)]
    _, fa, tsv, df = _ref_and_df(tmp_path, sig, ref=ref)
    out = big_events(df, {"c1": len(ref)}, min_size=100, min_support=2, min_clip=300, min_clip_support=1, signals_tsv=tsv, ref_fasta=fa)
    ins = out[out["type"] == "INS"]; rest = out[out["type"] != "INS"]
    assert len(ins) == 1 and abs(int(ins.iloc[0]["size"]) - 2000) <= 3 and int(ins.iloc[0].support) == 12, out[["start", "type", "size", "support", "status"]]
    assert len(rest) == 1 and rest.iloc[0]["type"] == "INS_PAIR" and int(rest.iloc[0].start) == P, out[["start", "type", "size", "support", "status"]]
    assert (int(rest.iloc[0].support), int(rest.iloc[0].support_l), int(rest.iloc[0].support_r)) == (10, 3, 7), rest.iloc[0][["support", "support_l", "support_r", "status"]]
    assert set(rest.iloc[0].reads.split(",")) == {f"rb{i}" for i in range(3)} | {f"lb{i}" for i in range(7)}


def test_a_clip_cluster_at_a_replacements_own_junction_is_absorbed_before_it_can_share_a_junction(tmp_path):
    """Round 18 (v), second part (2678_C 228006 / 228014): a replacement's right-junction carriers, clipped at
    80401 with tails ending in its insert, are that replacement's reads (`_del_absorb_clips`, TailCheck). A single
    clip 8 bp downstream (80409, an unrelated tail, paired by distance with the L cluster at 80410) lies within
    junction noise of 80401; the geometric share ((t)) once ran inside pair_clips, before absorption, and took
    the two carriers for that clip, so dissolved by (v) they were a duplicate BND at the replacement's junction.
    The share is made after absorption now: the replacement keeps its five reads, nothing is shared, and the
    80409 pair is untouched."""
    from finddel.signals import CIGAR_REP
    ref = _rand(200000, 61)
    ins, Z, W = _rand(600, 62), _rand(900, 63), _rand(1000, 64)
    sig = [_S("c1", 80001, CIGAR_REP, 400, f"p{i}", end=80400, ins=600, clip_seq=ins) for i in range(3)]        # replaces 80001-80400
    sig += [_S("c1", 80401, CLIP_L, 1100, f"lc{i}", clip_seq=ref[79500:80000] + ins) for i in range(2)]         # its right-junction carriers, clipped
    sig += [_S("c1", 80409, CLIP_R, 900, "rz", clip_seq=Z)]                                                     # another event's clip 8 bp past the junction ...
    sig += [_S("c1", 80410, CLIP_L, 1000, f"lw{i}", clip_seq=W) for i in range(2)]                              # ... paired by distance with these
    _, fa, tsv, df = _ref_and_df(tmp_path, sig, ref=ref)
    out = big_events(df, {"c1": len(ref)}, min_size=100, min_support=2, min_clip=500, min_clip_support=1, signals_tsv=tsv, ref_fasta=fa,
                     fasta_out=str(tmp_path / "ins.fa"))
    rep_ = out[out["type"] == "REP"].iloc[0]
    assert _haplotype_of(ref, rep_, _alts(tmp_path / "ins.fa")) == ref[:80000] + ins + ref[80400:] and int(rep_.support) == 5, rep_
    assert not ((out["type"] == "CLIP_L_ONLY") & (out.start == 80401)).any()
    assert not (out.paired_by == "shared").any(), out[out.paired_by == "shared"]
    pair = out[(out["type"] == "INS_PAIR") & (out.start == 80409)]
    assert len(pair) == 1 and int(pair.iloc[0].support) == 3 and pair.iloc[0].paired_by == "distance"


def test_a_distance_pair_whose_cluster_is_a_deletions_carriers_is_dissolved(tmp_path):
    """Round 19, second mechanism (near stress set s1 148918, s3 737918; FP_CATALOG M52): an IS copy deleted in two
    cells, 13-15 CIGAR carriers, and at the copy's first base the reads of another genome that shares the copy and
    its flank enter the contig (M38). The deletion's clipped carriers (R clips at s - 1 whose 200-300 bp tails are
    the reference after the deletion, too short for `tail_reentry` to place) and those foreign L clips sit at the
    insertion geometry (R at A, L at A + 1) and `pair_clips` joined them by distance into an INS_PAIR, which the
    L walk grew through the foreign genome into a 5-28 kb LOWER_BOUND. `_del_absorb_clips` offered only free clip
    rows to the deletion. A pair made by distance is no evidence that its two clusters belong together, so its
    clusters are offered like free clips: the carriers verified by TailCheck join the deletion, and the side left
    with no read dissolves the pair into the other side's one-sided row."""
    ref = _rand(200000, 71)
    s, e = 80001, 81000                                                   # deleted bases, 1-based
    sig = _del_reads(ref, s, e, CIGAR_DEL, [f"d{i}" for i in range(3)])
    sig += [_S("c1", s - 1, CLIP_R, 250, f"c{i}", clip_seq=ref[e:e + 250]) for i in range(2)]      # the deletion's clipped carriers
    sig += [_S("c1", s, CLIP_L, 1500, f"f{i}", clip_seq=_rand(1600, 72)[-(1500 - 30 * i):]) for i in range(3)]   # another genome entering at s
    ref, fa, tsv, df = _ref_and_df(tmp_path, sig, ref=ref)
    out = big_events(df, {"c1": len(ref)}, min_size=100, min_support=2, min_clip=200, signals_tsv=tsv, ref_fasta=fa)
    dele = out[out["type"].str.endswith("DEL")]
    assert len(dele) == 1 and (int(dele.iloc[0].start), int(dele.iloc[0].end)) == (s, e), out
    assert set(dele.iloc[0].reads.split(",")) == {"d0", "d1", "d2", "c0", "c1"}, dele.iloc[0]
    assert not (out["type"] == "INS_PAIR").any(), out[["type", "start", "end", "support", "status"]]
    one = out[out["type"] == "CLIP_L_ONLY"]
    # (the foreign tail's last two bases happen to equal the reference before s: a 2 bp homology)
    assert len(one) == 1 and abs(int(one.iloc[0].start) - s) <= 2 and set(one.iloc[0].reads.split(",")) == {"f0", "f1", "f2"}, out


def test_a_distance_pair_keeps_the_reads_that_are_not_the_deletions(tmp_path):
    """The same site with a real insertion at the deletion's start in another cell: its R clips carry the insert,
    not the reference after the deletion. Only the verified carriers move; the pair keeps its insertion reads."""
    ref = _rand(200000, 71)
    s, e = 80001, 81000
    ins = _rand(1200, 80)
    sig = _del_reads(ref, s, e, CIGAR_DEL, [f"d{i}" for i in range(3)])
    sig += [_S("c1", s - 1, CLIP_R, 250, f"c{i}", clip_seq=ref[e:e + 250]) for i in range(2)]
    sig += [_S("c1", s - 1, CLIP_R, 1200, f"i{i}", clip_seq=ins) for i in range(2)]                 # an insertion's own R clips
    sig += [_S("c1", s, CLIP_L, 1500, f"f{i}", clip_seq=_rand(1600, 72)[-(1500 - 30 * i):]) for i in range(3)]
    ref, fa, tsv, df = _ref_and_df(tmp_path, sig, ref=ref)
    out = big_events(df, {"c1": len(ref)}, min_size=100, min_support=2, min_clip=200, signals_tsv=tsv, ref_fasta=fa)
    dele = out[out["type"].str.endswith("DEL")]
    assert set(dele.iloc[0].reads.split(",")) == {"d0", "d1", "d2", "c0", "c1"}, dele.iloc[0]
    pair = out[out["type"] == "INS_PAIR"]
    assert len(pair) == 1 and set(pair.iloc[0].reads.split(",")) == {"i0", "i1", "f0", "f1", "f2"}, out[["type", "start", "support", "reads"]]


def test_a_read_leaves_its_pair_only_on_a_unique_landing(tmp_path):
    """2678_C 983971 (round 19, the first version of M52's fix): a 1,298 bp element with copies on the contig is
    inserted at e (its R clips carry the element's start, its L clips at e + 1 its end: a distance pair), and one
    split read joins s - 1 to e + 1 (a single read, below min_support). A copy of the element ends at s - 1, so the
    insertion's L tails fit the deletion's far side exactly, and fit the element's other copies as well: they stay
    with their pair, and the deletion stays one read."""
    from finddel.signals import SPLIT_DEL
    ref = _rand(200000, 91)
    E = _rand(1300, 92)
    s, e = 60001, 120000
    for a in (20000, s - 1 - 1300, 160000):              # three copies of the element, one ending at s - 1
        ref = ref[:a] + E + ref[a + 1300:]
    assert ref[s - 1 - 1300:s - 1] == E and len(ref) == 200000
    sig = _del_reads(ref, s, e, SPLIT_DEL, ["d0"])
    sig += [_S("c1", e, CLIP_R, 500, f"r{i}", clip_seq=E[:500]) for i in range(2)]                  # the insertion's R clips
    sig += [_S("c1", e + 1, CLIP_L, 500 - 20 * i, f"l{i}", clip_seq=E[-(500 - 20 * i):]) for i in range(3)]   # its L clips
    ref, fa, tsv, df = _ref_and_df(tmp_path, sig, ref=ref)
    out = big_events(df, {"c1": len(ref)}, min_size=100, min_support=2, min_clip=300, signals_tsv=tsv, ref_fasta=fa)
    assert not out["type"].str.endswith("DEL").any(), out[["type", "start", "end", "support", "reads"]]
    pair = out[out["type"] == "INS_PAIR"]
    assert len(pair) == 1 and set(pair.iloc[0].reads.split(",")) == {"r0", "r1", "l0", "l1", "l2"}, out[["type", "start", "support", "reads"]]


def test_tails_joined_into_a_dimer_are_not_bridged_without_a_read_through_it(tmp_path):
    """M57 at the candidates stage (2026-09-26; the repeat arena's A2 af1.0_s1 372051, two tails joined inside a 6 kb
    unit gave two units of three): an insert X X (a head-to-tail dimer) is what the R and L tails give by their
    2 kb overlap, but no read runs from the host flank through both copies into the other flank, so one copy or two
    is not proven and the pair is not bridged here; the row goes on to the extension with both clusters. A read that
    crosses the whole insertion is the allele (one molecule) and the tails join it."""
    from finddel.signals import Signal, SPLIT_INS
    X = _rand(2000, 46)
    E, site = X + X, 40000
    for with_crossing in (False, True):
        sig = [Signal("c1", site, CLIP_R, n, f"r{k}", "+", 60, clip_seq=E[:n], identity=0.999) for k, n in enumerate((3000, 2600, 2200))]
        sig += [Signal("c1", site + 1, CLIP_L, n, f"l{k}", "+", 60, clip_seq=E[-n:], identity=0.999) for k, n in enumerate((3000, 2600, 2200))]
        if with_crossing:
            sig.append(Signal("c1", site, SPLIT_INS, len(E), "x0", "+", 60, end=site, ins_size=len(E), clip_seq=E, identity=0.999))
        d = tmp_path / str(with_crossing); d.mkdir()
        _, fa, tsv, df = _ref_and_df(d, sig, length=120000, seed=47)
        out = big_events(df, {"c1": 120000}, min_size=50, min_support=2, min_clip=300, min_clip_support=2, ref_fasta=fa, signals_tsv=tsv)
        ins = out[(out["type"] == "INS") & (out["start"] == site)]
        if not with_crossing:
            assert ins.empty, out[["type", "start", "ins_size", "status"]]
            row = out[(out["type"] == "INS_PAIR") & (out["start"] == site)].iloc[0]
            assert "paired by distance" in row["status"] and int(row["support"]) == 6, row["status"]
        else:
            assert len(ins) == 1 and int(ins.iloc[0]["ins_size"]) == len(E) and int(ins.iloc[0]["support"]) == 7, ins[["ins_size", "support", "status"]]


def test_a_rows_own_reads_are_collected_whatever_the_median_says(tmp_path):
    """M47 (run2 cow_1 6258_L INS_18): an exact insertion row whose two reads carry the element in two versions
    (2,366 bp and 2,185 bp, an internal block apart) has as its size the MEDIAN (2,275), a length no read carries,
    and the spanning-read export accepted a read only within max(50, 2 %) of that median: neither read qualified,
    no sequence was written and the record printed a symbolic <INS> ALT. A read that is IN the row's read list is
    the row's own evidence; since the molecules (2026-10-05) the reads' windows are clustered into alleles by
    sequence, so the two versions are two molecules, each sized by its own sequence."""
    from finddel.signals import CIGAR_INS
    E = _rand(2366, 47)
    short = E[:1000] + E[1181:]                 # the same element with an internal 181 bp block missing: 2,185 bp
    site = 464457
    sig = [_S("c1", site, CIGAR_INS, 2366, "a0", ins=2366, clip_seq=E),
           _S("c1", site, CIGAR_INS, 2185, "b0", ins=2185, clip_seq=short)]
    _, fa, tsv, df = _ref_and_df(tmp_path, sig, length=600000, seed=48)
    fa_out = tmp_path / "ins.fa"
    out = big_events(df, {"c1": 600000}, min_size=50, min_support=1, min_clip=300, min_clip_support=1,
                     signals_tsv=tsv, ref_fasta=fa, fasta_out=str(fa_out))
    ins = out[out["type"] == "INS"].sort_values("size")
    # the reads decide: two versions beyond the identity bar are two molecules, each at its own reads' length;
    # no row keeps the median length no read carries
    assert list(ins["size"]) == [2185, 2366], out[["type", "size", "ins_size", "support", "status"]]
    assert list(ins["support"]) == [1, 1]
    text = fa_out.read_text()
    assert E in text and short in text
    # min_support is a property of the molecule: two one-read molecules are no record at 2
    out2 = big_events(df, {"c1": 600000}, min_size=50, min_support=2, min_clip=300, min_clip_support=2,
                      signals_tsv=tsv, ref_fasta=fa)
    assert out2[out2["type"] == "INS"].empty, out2[["type", "size", "support"]]


def test_a_compound_reads_other_insertion_stays_at_its_own_site(tmp_path):
    """M47 regression found on the stress set (s1 307563 / 308480): a read carrying TWO insertions is in both
    rows' read lists, and the own-name collection took `insert_at(...) is not None` as proof that its OTHER
    insertion sits at this row's junction. `insert_at` never verifies the trade (its rotation is only an
    alternative READING for cluster_sequences to compare), so it reframes any insert across any offset shorter
    than the insert, the foreign-length sequence entered the neighbour row's per_row, and the split gave it a
    fresh "allele" row at its own position: a duplicate of the record that site already has. An own read's
    junction proof is its position; a shifted own read passes only the length gate."""
    from finddel.signals import CIGAR_INS
    X = _rand(1446, 51)
    Y = _rand(1030, 52)
    pA, pB = 307563, 308480                      # 917 bp apart, closer than len(X): insert_at always "succeeds"
    Xv = X[:700] + ("A" if X[700] != "A" else "C") + X[701:]     # the compound read's copy, one edit apart
    sig = [_S("c1", pA, CIGAR_INS, 1446, "a0", ins=1446, clip_seq=X),
           _S("c1", pA, CIGAR_INS, 1446, "a1", ins=1446, clip_seq=X),
           _S("c1", pA, CIGAR_INS, 1446, "a2", ins=1446, clip_seq=X),
           _S("c1", pB, CIGAR_INS, 1030, "b0", ins=1030, clip_seq=Y),
           _S("c1", pB, CIGAR_INS, 1030, "b1", ins=1030, clip_seq=Y),
           _S("c1", pB, CIGAR_INS, 1030, "b2", ins=1030, clip_seq=Y),
           _S("c1", pA, CIGAR_INS, 1447, "ab0", ins=1447, clip_seq=Xv),
           _S("c1", pB, CIGAR_INS, 1030, "ab0", ins=1030, clip_seq=Y)]
    ref, fa, tsv, df = _ref_and_df(tmp_path, sig, length=600000, seed=53)
    out = big_events(df, {"c1": 600000}, min_size=50, min_support=2, min_clip=300, min_clip_support=2,
                     signals_tsv=tsv, ref_fasta=fa, fasta_out=str(tmp_path / "ins.fa"))
    ins = out[out["type"] == "INS"].sort_values("size")
    # one row per site, no third "allele" of X at site B
    assert list(ins["size"]) == [1030, 1446], out[["type", "start", "size", "support", "status"]]
    alts = _alts(tmp_path / "ins.fa")
    assert [_haplotype_of(ref, r, alts) for _, r in ins.iterrows()] == [ref[:pB] + Y + ref[pB:], ref[:pA] + X + ref[pA:]]


def test_the_alt_is_a_consensus_over_the_carriers_not_one_reads_errors(tmp_path):
    """M14 (543_C INS_6: the ALT missed a 10 nt att-core copy and carried an A8 where 14 reads have A7; the
    single-strain 8 kb insertion: readings 7995 x2 ... 8001 against a truth of 8000). One read's sequence as the ALT
    carries that read's own errors. The allele's haplotype is the abpoa consensus over its carriers
    (haplotype.consensus_at): each read's private errors are outvoted and the ALT is the element itself."""
    import random
    from finddel.signals import CIGAR_INS
    rng = random.Random(14)
    truth = "".join(rng.choice("ACGT") for _ in range(3000))

    def with_errors(seed, n):
        r = random.Random(seed); s = list(truth)
        for _ in range(n):
            k = r.randrange(len(s))
            op = r.random()
            if op < 0.4:
                s[k] = "ACGT".replace(s[k], "")[r.randrange(3)]
            elif op < 0.7:
                s.insert(k, r.choice("ACGT"))
            else:
                del s[k]
        return "".join(s)

    seqs = {f"r{k}": with_errors(k, 2) for k in range(6)}      # every read has its own two errors
    assert all(s != truth for s in seqs.values())
    sig = [_S("c1", 50000, CIGAR_INS, len(x), n, ins=len(x), clip_seq=x) for n, x in seqs.items()]
    ref, fa, tsv, df = _ref_and_df(tmp_path, sig, length=200000)
    out = big_events(df, {"c1": 200000}, min_size=50, min_support=2, ref_fasta=fa, fasta_out=str(tmp_path / "ins.fa"))
    ins = out[out["type"] == "INS"]
    assert len(ins) == 1 and int(ins.iloc[0].support) == 6, out[["type", "start", "size", "support"]]
    assert _haplotype_of(ref, ins.iloc[0], _alts(tmp_path / "ins.fa")) == ref[:50000] + truth + ref[50000:]


def test_clips_at_a_decomposed_alleles_junction_join_it_despite_junction_noise(tmp_path):
    """M53 (near s3 228251): a decomposed allele's junction comes from the replacement's arithmetic and its
    site id is the base replacement's, while an independent clip cluster of that same allele sits at the reads'
    own clip base, a couple of bases away, under its own site id. Site-id equality therefore never offered the
    allele to the clip row, whose reads then made a duplicate record beside it. An INS allele derived from a
    decomposition is offered to a clip row whose junction lies within junction noise (REP_MIN); the tails still
    have to fit its sequence."""
    from finddel.signals import CLIP_L, CLIP_R, SPLIT_REP
    ref = _rand(200000, 101)
    Y = _rand(2547, 103)
    X = Y[:1200] + Y[1206:]                                # X and Y are copies of one family, as at 228251
    # the contig itself carries two more copies of the family, so the R/L tails' overlap (the element) lies
    # inside a repeat copy and the pair cannot bridge - exactly why the real site's clip row was left over
    ref = ref[:50000] + Y + ref[50000 + len(Y):150000] + Y + ref[150000 + len(Y):]
    insert = X + ref[80000:80294] + Y                      # [X][294 bp of reference][Y], the near s3 shape
    sig = [_S("c1", 80001, SPLIT_REP, 294, f"span{i}", end=80294, ins=len(insert), clip_seq=insert) for i in range(2)]
    sig += [_S("c1", 80000, CLIP_R, 3000, f"r{i}", clip_seq=X + ref[80000:80459]) for i in range(3)]
    sig += [_S("c1", 80295, CLIP_L, 3000, f"l{i}", clip_seq=ref[79795:80294] + Y) for i in range(3)]
    # the second element's own carriers, clipped 2 bp past the derived junction on BOTH sides (aligner wobble:
    # the reads' junctions are 80296 / 80297 while the decomposed allele's arithmetic puts it at 80294)
    sig += [_S("c1", 80296, CLIP_R, 3000, f"y{i}", clip_seq=Y[2:] + ref[80294:80753]) for i in range(3)]
    sig += [_S("c1", 80297, CLIP_L, 3000, f"z{i}", clip_seq=ref[79797:80294] + Y + ref[80294:80296]) for i in range(3)]
    _, fa, tsv, df = _ref_and_df(tmp_path, sig, ref=ref)
    out = big_events(df, {"c1": len(ref)}, min_size=100, min_support=2, min_clip=500, min_clip_support=1,
                     signals_tsv=tsv, ref_fasta=fa, fasta_out=str(tmp_path / "ins.fa"))
    ins = out[out["type"] == "INS"].sort_values("start")
    # two alleles, no duplicate record of Y from its own clip cluster
    assert list(ins.start) == [80000, 80294] and list(ins["size"]) == [2541, 2547], \
        out[["start", "end", "type", "size", "support", "status"]]
    y_row = ins.iloc[1]
    assert all(f"y{i}" in y_row.reads and f"z{i}" in y_row.reads for i in range(3)) and int(y_row.support) == 11
    leftover = out[out["type"].isin(["CLIP_R_ONLY", "CLIP_L_ONLY", "INS_PAIR"])]
    assert leftover.empty, out[["start", "end", "type", "support", "status"]]


def test_every_op_of_a_compound_carrier_alignment_is_its_own_record(tmp_path):
    """M15 (1325_C DEL_21 `210D...1119D`, 6051_C INS_32 `1017I...993I`): a carrier whose one alignment holds TWO
    >= 50 bp operations a few hundred bases apart describes a compound haplotype, and BOTH events must be
    records. The audited records reported one op and their ALT lacked the other; that was the big1k era's
    min_size=1000 floor swallowing the smaller op, resolved when the floor fell to 50 - this test pins it so no
    floor can silently swallow a compound carrier's second event again."""
    from finddel.signals import CIGAR_DEL, CIGAR_INS
    sig = []
    X, Z = _rand(1017, 151), _rand(993, 152)
    for k in range(3):
        sig.append(_S("c1", 30001, CIGAR_DEL, 210, f"d{k}", end=30210))
        sig.append(_S("c1", 30361, CIGAR_DEL, 1119, f"d{k}", end=31479))
        sig.append(_S("c1", 90000, CIGAR_INS, 1017, f"i{k}", ins=1017, clip_seq=X))
        sig.append(_S("c1", 90180, CIGAR_INS, 993, f"i{k}", ins=993, clip_seq=Z))
    _, fa, tsv, df = _ref_and_df(tmp_path, sig, length=200000, seed=153)
    out = big_events(df, {"c1": 200000}, min_size=50, min_support=2, min_clip=300, min_clip_support=2,
                     signals_tsv=tsv, ref_fasta=fa)
    dels = out[out["type"].str.contains("DEL")].sort_values("start")
    assert list(dels["size"]) == [210, 1119] and list(dels.support) == [3, 3], out[["type", "start", "size", "support"]]
    ins = out[out["type"] == "INS"].sort_values("start")
    assert list(ins["size"]) == [1017, 993] and list(ins.support) == [3, 3], out[["type", "start", "size", "support"]]


def test_load_candidates_keeps_name_columns_str(tmp_path):
    """A numeric contig / partner / read name must round-trip as str; numeric columns keep inference."""
    import pandas as pd
    from finddel.candidates import load_candidates
    tab = tmp_path / "cand.tsv"
    cols = ["contig", "start", "end", "type", "size", "support", "edge",
            "partners", "refine_alt_contigs", "reads", "refine_read"]
    rows = [["20", 3000, 4999, "DEL", 2000, 5, 0, "21;22", "7", "123,456", "123"],
            ["c1", 100, 200, "INS", 100, 2, 0, "", "", "r1,r2", "r1"]]
    pd.DataFrame(rows, columns=cols).to_csv(tab, sep="\t", index=False)
    df = load_candidates(str(tab))
    r = df.iloc[0]
    assert r.contig == "20" and r.partners == "21;22" and r.refine_alt_contigs == "7"
    assert r.reads == "123,456" and r.refine_read == "123"
    assert df.start.dtype.kind == "i" and df.support.dtype.kind == "i"
    # a table from an older stage without the refine columns still loads
    pd.DataFrame([["20", 1, 2, "INS", 1, 2, 0]],
                 columns=["contig", "start", "end", "type", "size", "support", "edge"]).to_csv(tab, sep="\t", index=False)
    assert load_candidates(str(tab)).iloc[0].contig == "20"


def test_an_insertion_with_a_long_target_site_duplication_is_paired_by_its_tails(tmp_path):
    """M65 (HG002 chr21/22, 2026-09-28): three 9.5-12.6 kb insertions with a 156-299 bp target-site duplication
    were left as two BNDs forever. The L cluster re-enters the reference at the START of the duplicated target
    site, before the R junction at its END, and `_candidate_pairs` refused every pair with L more than REP_MIN bp
    before R - yet the tails overlapped 3-6 kb at 0.996+. In the BRIDGING pass the tails themselves are the
    evidence (novel-trimmed, overlapping at min_identity, overlap not in a repeat copy), so L before R by up to
    clip_tol pairs there; by DISTANCE the REP_MIN bound stays, so the same geometry without overlapping tails is
    still two one-sided rows. Since the molecules (2026-10-05) the overlapping tails close the insertion with its
    TSD at the candidates stage."""
    import random
    from finddel.signals import Signal
    rng = random.Random(65)
    x = "".join(rng.choice("ACGT") for _ in range(9000))
    y = "".join(rng.choice("ACGT") for _ in range(9000))

    def clusters(l_tail_of):
        sig = []
        for i in range(5):
            sig.append(Signal("c1", 50000, CLIP_R, 5000, f"r{i}", "+", 60, clip_seq=x[:5000 - 60 * i], identity=0.999))
        for i in range(5):
            sig.append(Signal("c1", 49721, CLIP_L, 5000, f"l{i}", "+", 60, clip_seq=l_tail_of[-(5000 - 70 * i):], identity=0.999))
        return sig

    (tmp_path / "a").mkdir(); (tmp_path / "b").mkdir()
    ref, fa, tsv, df = _ref_and_df(tmp_path / "a", clusters(x), length=200000)
    out = big_events(df, {"c1": 200000}, min_size=50, min_support=2, min_clip=300, min_clip_support=1, ref_fasta=fa,
                     fasta_out=str(tmp_path / "a" / "ins.fa"))
    ins = out[out["type"] == "INS"]
    assert len(ins) == 1, out[["type", "start", "end", "support", "status"]]
    assert _haplotype_of(ref, ins.iloc[0], _alts(tmp_path / "a" / "ins.fa")) == ref[:50000] + x + ref[49720:]   # x + the 280 bp TSD
    assert int(ins.iloc[0].support) == 10 and "junction homology 280 bp" in ins.iloc[0].status
    assert not out["type"].isin(["CLIP_R_ONLY", "CLIP_L_ONLY", "INS_PAIR"]).any()
    # the same geometry with tails that do NOT overlap: no proven pair - distance never crosses a TSD. Since M55
    # (2026-10-04) the two one-sided rows are nominated as ONE tentative pair (paired_by "tsd") that only the walks
    # can prove (an insert longer than two reads has no overlapping tails); cmd_extend splits it back otherwise
    _, fa2, tsv2, df2 = _ref_and_df(tmp_path / "b", clusters(y), length=200000)
    out2 = big_events(df2, {"c1": 200000}, min_size=50, min_support=2, min_clip=300, min_clip_support=1, ref_fasta=fa2)
    assert list(out2["type"]) == ["INS_PAIR"], out2[["type", "start", "end", "status"]]
    assert out2.iloc[0].paired_by == "tsd" and "tentative pair" in out2.iloc[0].status


def test_one_allele_collected_by_two_sites_is_one_row(tmp_path):
    """M66 (HG002 chr20-22, 2026-09-28: 39 byte-identical duplicate records): a read's exact insert is collected
    by every row whose read list holds it, and a neighbouring row of similar size takes it through the length gate
    as a shifted read; each row's split then writes the allele at its own reads' position (round 18 (b)), so the
    same claim - one position, one sequence, one read set - printed as allele k/n of two different sites (chr21
    47217692: allele 5/6 of site 47217168 AND allele 3/5 of site 47218278, the same two reads). One allele is one
    row; the copy whose site junction is nearest keeps it. In the molecules each allele is collected once, from its
    own reads' windows."""
    import random
    from finddel.signals import Signal, CIGAR_INS
    rng = random.Random(66)
    X = "".join(rng.choice("ACGT") for _ in range(300))
    Y = "".join(rng.choice("ACGT") for _ in range(310))
    sig = [Signal("c1", 50000, CIGAR_INS, 300, r, "+", 60, end=None, clip_seq=X, identity=0.999, ins_size=300)
           for r in ("r1", "r2")]
    sig.append(Signal("c1", 51100, CIGAR_INS, 310, "r3", "+", 60, end=None, clip_seq=Y, identity=0.999, ins_size=310))
    ref, fa, tsv, df = _ref_and_df(tmp_path, sig, length=200000)
    out = big_events(df, {"c1": 200000}, min_size=100, min_support=1, ref_fasta=fa)
    at_x = out[(out.start == 50000) & (out["type"] == "INS")]
    assert len(at_x) == 1, out[["start", "type", "size", "reads", "site_id", "allele"]]
    assert set(at_x.iloc[0].reads.split(",")) == {"r1", "r2"}
    at_y = out[(out.start == 51100) & (out["type"] == "INS")]
    assert len(at_y) == 1 and int(at_y.iloc[0]["size"]) == 310   # the other site keeps its own distinct allele


def test_one_sided_rows_in_tsd_geometry_become_a_tentative_pair_m55(tmp_path):
    """M55: an element integrated at a 60 bp att core leaves R clips at the core's last base and L clips at its first
    base, 60 bp BEFORE: beyond REP_MIN only overlapping tails paired them (M65), which a 20 kb insert never has. The
    leftover one-sided alleles are nominated as ONE INS_PAIR (paired_by "tsd") with their own junctions; the walks
    must prove it (cmd_extend splits it back otherwise). Clusters below min_support on both sides sharing no read
    are not offered; 30 bp before R is junction noise, paired by distance."""
    from finddel.signals import Signal
    head, tail = _rand(20000, 61), _rand(20000, 62)          # the two ends of a 40 kb element: no overlap
    sig = [Signal("c1", 10000, CLIP_R, 1500, f"r{k}", "+", 60, clip_seq=head[:1500 - 40 * k], identity=0.999) for k in range(6)]
    sig += [Signal("c1", 9941, CLIP_L, 1500, f"l{k}", "+", 60, clip_seq=tail[-(1500 - 40 * k):], identity=0.999) for k in range(5)]
    sig += [Signal("c1", 50000, CLIP_R, 1500, "x1", "+", 60, clip_seq=_rand(1500, 63), identity=0.999),
            Signal("c1", 49901, CLIP_L, 1500, "x2", "+", 60, clip_seq=_rand(1500, 64), identity=0.999)]
    sig += [Signal("c1", 80000, CLIP_R, 1500, f"n{k}", "+", 60, clip_seq=_rand(20000, 65)[:1500 - 40 * k], identity=0.999) for k in range(3)]
    sig += [Signal("c1", 79971, CLIP_L, 1500, f"m{k}", "+", 60, clip_seq=_rand(20000, 66)[-(1500 - 40 * k):], identity=0.999) for k in range(3)]
    ref, fa, tsv, df = _ref_and_df(tmp_path, sig, length=200000)
    out = big_events(df, {"c1": 200000}, min_size=50, min_support=2, min_clip=300, min_clip_support=1, ref_fasta=fa)
    tsd = out[out["paired_by"] == "tsd"]
    assert len(tsd) == 1, out[["type", "start", "end", "support", "paired_by", "status"]]
    p = tsd.iloc[0]
    assert (p["type"], int(p["start"]), int(p["junction_r"]), int(p["junction_l"])) == ("INS_PAIR", 10000, 10000, 9941)
    assert int(p["support"]) == 11 and "tentative pair" in p["status"]
    assert not ((out["type"].isin(["CLIP_R_ONLY", "CLIP_L_ONLY"])) & (abs(out["start"] - 9970) < 100)).any()
    near = out[abs(out["start"] - 80000) <= 50]
    assert list(near["paired_by"]) == ["distance"], near[["type", "start", "paired_by", "status"]]
    assert not (abs(out["start"] - 50000) <= 200).any()            # two single unrelated reads: below min_support




def test_deletion_carriers_whose_consensus_reaches_another_insertions_material_stay_its_carriers(tmp_path):
    """circle_s3 257589 / hostblock_s2 70303 (2026-10-06): a 3 kb deletion whose carriers include long reads of a cell
    that also carries a 5 kb insertion 3 kb before it; three of them begin inside the insertion's material, so the
    allele's consensus is [insertion material][host][J][host]. Its outermost piece is novel, the path was one-sided
    at the deletion's far block, both breakends' alleles became a REP_PAIR of the deletion with itself and the
    carriers were lost (FN at HEAD 8780709). The junction is anchored by the host blocks beside it: one DEL row
    holding every carrier; the insertion's material is the insertion's (its own L breakend).
    The insertion has its other junction too, the host leaving at P into X (circle_s3: 3 reads clipped at 250888, the
    38 kb insertion's TSD band): the host's junction at the block's outer edge, which makes the block host in place
    (M95, molecules.Walker._in_place: without it the block bounded by X is read as the insertion's material)."""
    from finddel.signals import write_signals_tsv
    import pysam
    ref = _rand(200000, 81)
    X = _rand(5000, 82)
    P, D, E = 100000, 103001, 106000           # X inserted after P; deletion of D..E (1-based)
    reads, sig, names = [], [], []
    for i in range(3):                         # the insertion's R junction: host ..P, then X
        a0, xs = P - 2000 - 37 * i, X[:900 + 41 * i]
        reads.append((f"i{i}", ref[a0 - 1:P] + xs, "c1", a0 - 1, f"{P - a0 + 1}M{len(xs)}S", 60))
        sig.append(_S("c1", P, CLIP_R, len(xs), f"i{i}", clip_seq=xs))
    for i in range(8):                         # host-only carriers
        a0, a1 = P + 400 + 61 * i, E + 2500 - 43 * i
        seq = ref[a0 - 1:D - 1] + ref[E:a1]
        reads.append((f"h{i}", seq, "c1", a0 - 1, f"{D - a0}M{E - D + 1}D{a1 - E}M", 60))
        sig.append(_S("c1", D, CIGAR_DEL, E - D + 1, f"h{i}", end=E, ins=0))
        names.append(f"h{i}")
    for i in range(3):                         # carriers beginning inside the insertion's material
        xp, a1 = X[-(700 + 53 * i):], E + 2500 - 71 * i
        seq = xp + ref[P:D - 1] + ref[E:a1]
        reads.append((f"x{i}", seq, "c1", P, f"{len(xp)}S{D - 1 - P}M{E - D + 1}D{a1 - E}M", 60))
        sig.append(_S("c1", D, CIGAR_DEL, E - D + 1, f"x{i}", end=E, ins=0))
        sig.append(_S("c1", P + 1, CLIP_L, len(xp), f"x{i}", clip_seq=xp))
        names.append(f"x{i}")
    fa = tmp_path / "ref.fa"
    fa.write_text(">c1\n" + "\n".join(ref[i:i + 80] for i in range(0, len(ref), 80)) + "\n")
    pysam.faidx(str(fa))
    tsv = tmp_path / "sig.tsv"
    write_signals_tsv(sig, str(tsv), with_seq=True)
    df = pd.read_csv(tsv, sep="\t")
    out = big_events(df, {"c1": len(ref)}, min_size=50, min_support=2, min_clip=300, ref_fasta=str(fa),
                     signals_tsv=str(tsv), fasta_out=str(tmp_path / "ins.fa"), bam_path=_bam(tmp_path, {"c1": ref}, reads))
    dele = out[(out["type"] == "DEL") & ((out["start"] - D).abs() <= 2) & ((out["end"] - E).abs() <= 2)]
    assert len(dele) == 1, out[["type", "start", "end", "support", "status"]]
    assert set(dele.iloc[0].reads.split(",")) == set(names), dele.iloc[0].reads
    assert not (out["type"] == "REP_PAIR").any(), out[["type", "start", "end", "support", "status"]]


def test_an_alleles_near_consensus_crossing_an_upstream_insertion_keeps_its_own_junction(tmp_path):
    """circle_s3 331474 (2026-10-06): the R carriers of a 15 kb insertion Y in one cell also carry an IS copy X inserted
    3 kb before it; four of eight reach back across X, so the allele's consensus is [host ..P1][X][host ..P2][Y].
    Against the group's expectation (P2) the outermost block missed the junction (FOREIGN); without one the path was
    one-sided at P1, X's breakend, and `_at_other_group` handed the allele to X's group: Y kept only its L reads (13
    of 24 at circle_s3). The junction is the block beside it: the R allele is one-sided at P2 and pairs with Y's L
    allele, every R carrier counted; X is its own group's insertion."""
    from finddel.signals import CIGAR_INS, write_signals_tsv
    import pysam
    rng_ref = _rand(200000, 91)
    E = _rand(1500, 92)
    ref = rng_ref[:20000] + E + rng_ref[21500:160000] + E + rng_ref[161500:]          # two copies of the element
    Y = _rand(15000, 93)
    P1, P2 = 100000, 103000                    # X = E inserted after P1; Y inserted after P2 (1-based)
    reads, sig, rnames = [], [], []
    for i in range(5):                         # X-only carriers
        a0, a1 = P1 - 2000 + 37 * i, P1 + 2000 - 29 * i
        seq = ref[a0 - 1:P1] + E + ref[P1:a1]
        reads.append((f"xi{i}", seq, "c1", a0 - 1, f"{P1 - a0 + 1}M1500I{a1 - P1}M", 60))
        sig.append(_S("c1", P1, CIGAR_INS, 1500, f"xi{i}", ins=1500, clip_seq=E))
    for i in range(4):                         # Y's R carriers that reach back across X
        a0, yl = P1 - 1500 + 41 * i, 1500 + 300 * i
        seq = ref[a0 - 1:P1] + E + ref[P1:P2] + Y[:yl]
        reads.append((f"rx{i}", seq, "c1", a0 - 1, f"{P1 - a0 + 1}M1500I{P2 - P1}M{yl}S", 60))
        sig.append(_S("c1", P1, CIGAR_INS, 1500, f"rx{i}", ins=1500, clip_seq=E))
        sig.append(_S("c1", P2, CLIP_R, yl, f"rx{i}", clip_seq=Y[:yl]))
        rnames.append(f"rx{i}")
    for i in range(4):                         # Y's R carriers beginning after X
        a0, yl = P1 + 600 + 53 * i, 1200 + 250 * i
        seq = ref[a0 - 1:P2] + Y[:yl]
        reads.append((f"ry{i}", seq, "c1", a0 - 1, f"{P2 - a0 + 1}M{yl}S", 60))
        sig.append(_S("c1", P2, CLIP_R, yl, f"ry{i}", clip_seq=Y[:yl]))
        rnames.append(f"ry{i}")
    for i in range(6):                         # Y's L carriers
        yl, a1 = 1100 + 230 * i, P2 + 2500 - 31 * i
        seq = Y[-yl:] + ref[P2:a1]
        reads.append((f"l{i}", seq, "c1", P2, f"{yl}S{a1 - P2}M", 60))
        sig.append(_S("c1", P2 + 1, CLIP_L, yl, f"l{i}", clip_seq=Y[-yl:]))
    fa = tmp_path / "ref.fa"
    fa.write_text(">c1\n" + "\n".join(ref[i:i + 80] for i in range(0, len(ref), 80)) + "\n")
    pysam.faidx(str(fa))
    tsv = tmp_path / "sig.tsv"
    write_signals_tsv(sig, str(tsv), with_seq=True)
    df = pd.read_csv(tsv, sep="\t")
    out = big_events(df, {"c1": len(ref)}, min_size=50, min_support=2, min_clip=300, ref_fasta=str(fa),
                     signals_tsv=str(tsv), fasta_out=str(tmp_path / "ins.fa"), bam_path=_bam(tmp_path, {"c1": ref}, reads))
    at_y = out[((out["start"] - P2).abs() <= 2) & out["type"].isin(["INS_PAIR", "INS", "CLIP_R_ONLY"])]
    assert len(at_y) == 1, out[["type", "start", "end", "support", "support_l", "support_r", "status"]]
    got = set(at_y.iloc[0].reads.split(","))
    assert set(rnames) <= got, (sorted(set(rnames) - got), at_y.iloc[0].status)
    assert int(at_y.iloc[0].support_l) == len(rnames)
    x = out[(out["type"] == "INS") & ((out["start"] - P1).abs() <= 2)]
    assert len(x) == 1, out[["type", "start", "end", "support", "status"]]


def test_a_junction_beyond_a_deletions_return_is_not_joined_to_the_deletion(tmp_path):
    """hostblock_s1 648029 / 666135 (2026-10-06): a deletion D..E whose carriers also carry, 1.5 kb past its return, an
    insertion of a host block placed elsewhere (H7). The deletion's alleles are two-sided between A and the return B
    (`bounds`); its consensus runs on into the insertion's block. The same reads, fetched at the insertion's R
    breakend, are a one-sided allele there (`ref:A|ref:B|block`, one-sided at B's end with the block as its far
    anchor). group() joined that allele to the deletion (its reads are the deletion molecule's reads), and the
    insertion's R junction lost its 34 + 5 reads. A path anchored at its own junction holds only the junctions within
    its anchors: the allele stays one-sided at its own junction."""
    import pysam
    from finddel.molecules import Group, Walker
    from finddel.pair import RefIndex
    ref = _rand(200000, 101)
    fa = tmp_path / "ref.fa"
    fa.write_text(">c1\n" + "\n".join(ref[i:i + 80] for i in range(0, len(ref), 80)) + "\n")
    pysam.faidx(str(fa))
    D, E, P2 = 103001, 106000, 107500           # deletion D..E; block 30001-33000 inserted after P2 (1-based)
    W = Walker("c1", RefIndex(str(fa)), ref, lambda *a: 0, None, 2, 500, 20000, 20000)
    windows = {(D - 1, "R"): {}, (E, "L"): {}, (P2, "R"): {}}
    ident = {}
    for i in range(10):                        # carriers of both events
        a0, k = 101000 + 37 * i, 2000 + 61 * i
        host = ref[a0 - 1:D - 1]
        seq = host + ref[E:P2] + ref[30000:30000 + k]
        n = f"b{i}"
        windows[(D - 1, "R")][n] = (seq, len(host))
        windows[(E, "L")][n] = (seq, len(host))
        windows[(P2, "R")][n] = (seq, len(host) + P2 - E)
        ident[n] = 0.999
    W.ident_of = ident
    W.breakends = {"R": [D - 1, P2], "L": [E]}
    g = Group("c1", sorted(windows), [], list(ident))
    W.group(g, windows, ident)
    dele = [r for r in W.rows if r["type"] == "DEL" and abs(int(r["start"]) - D) <= 2 and abs(int(r["end"]) - E) <= 2]
    assert len(dele) == 1, [(r["type"], r["start"], r["end"]) for r in W.rows]
    at_p2 = [a for a in W.one_sided if a.side == "R" and abs(a.pos - P2) <= 2 and not a.used]
    assert len(at_p2) == 1 and at_p2[0].path.anchoring == "one_sided_R" and abs(at_p2[0].path.jr - P2) <= 2, \
        [(a.pos, a.side, a.path.anchoring if a.path else None) for a in W.one_sided]
    assert at_p2[0].path.far_anchor is not None and abs(at_p2[0].path.far_anchor[1] - 30001) <= 2


def test_one_molecule_spelled_ins_and_rep_is_one_event_and_two_molecules_are_not():
    """near_s1 757997 (2026-10-06): one crossing read spelled an IS insertion as a 5 bp replacement (its read errors in
    the five reference bases after the IS), the 27-read consensus as an insertion; `_same_events` compared the types
    first and kept two events of one molecule (the graph then kept the 2-read REP). DEL / INS / REP are spellings: with
    the reference the molecules decide - one molecule within the reads' budget, and a 60 bp deletion beside the same
    insertion is another molecule."""
    import random
    from finddel.haplotype import Event
    from finddel.molecules import _same_events
    ref = _rand(20000, 111)
    X = _rand(1029, 112)
    p = 10000                                                      # INS after base p (1-based)
    rng = random.Random(113)
    five = list(ref[p:p + 5])
    five[2] = "ACGT".replace(five[2], "")[rng.randrange(3)]        # a read error inside the skipped bases
    ins = Event("INS", p, p, alt=X, ins_size=len(X))
    rep = Event("REP", p + 1, p + 5, alt=X + "".join(five), ins_size=len(X) + 5)
    assert _same_events([ins], [rep], ref, 0.998, reach=5000)
    rep60 = Event("REP", p + 1, p + 60, alt=X, ins_size=len(X))   # the insertion beside a 60 bp deletion
    assert not _same_events([ins], [rep60], ref, 0.998, reach=5000)
    assert not _same_events([ins], [rep], None, 0.998)             # without the reference only like types compare


def test_two_small_events_a_read_length_apart_are_two_events(tmp_path):
    """M211 (HG002 chr20, 2026-12-03): `_same_events` took the reads' error budget over the whole span between two
    placements. Both haplotypes spell those bases with the same reference, so no read error lies there, and the
    budget grew with the distance until it held the events themselves: a 165 bp insertion after 20:60137230 and a
    110 bp deletion 20:60160729-60160838, 23.5 kb apart in a VNTR-rich region, differ by 275 bases; at the rows' read
    identity 0.9926 the budget over 24.6 kb was 429, the deletion's row (11 reads) was merged into the insertion's
    and left without a log line (14 of the 34 Tier1 false negatives of chr20 had no candidate row). The budget is
    that of the flanks at the junctions. One deletion written whole units apart in an exact array stays one event."""
    import os
    from finddel.haplotype import Event
    from finddel.molecules import _same_events
    fa = os.path.join(os.path.dirname(__file__), "fixtures", "m211_hg002_chr20_60136730_60161338.fa")
    win = "".join(line.strip() for line in open(fa) if not line.startswith(">"))
    off = 60136729                                                 # the window's first base is 20:60136730
    alt = ("TGAGAGAGAGAGGGACCTCCCTGTGGAGAGGTGGACCCCAGGGCTCCCGGAGAGAGAGAGGGACCTCCCTGTGGAGAGGTGGACCCCAGGGCTCCCAGAGAGAGAGAG"
           "GGACCTTCGTGTGGAGAGGTGGACCCCAGGGCTCCCGGAGAGAGAGAGGGACCTCCG")
    ins = Event("INS", 60137230 - off, 60137230 - off, alt=alt, ins_size=len(alt))
    dele = Event("DEL", 60160729 - off, 60160838 - off)
    assert len(alt) == 165 and not _same_events([ins], [dele], win, 0.9926, reach=29927)
    assert not _same_events([dele], [ins], win, 0.98, reach=29927)
    assert _same_events([ins], [Event("INS", ins.start, ins.start, alt=alt[:80] + "A" + alt[80:], ins_size=166)], win,
                        0.9926, reach=29927)                       # a read error inside the material: one event
    # the production path: two deletions 20 kb apart on reads at identity 0.992 are two rows with their own reads
    ref = _rand(300000, 211)
    A, B = 100000, 120000
    carriers = [(f"a{i}", A - 15000 - 300 * i, A, A + 109, A + 15000 + 200 * i) for i in range(4)]
    carriers += [(f"b{i}", B - 15000 - 300 * i, B, B + 149, B + 15000 + 200 * i) for i in range(3)]
    out = _del_carriers(tmp_path, ref, carriers, ident=0.992, min_size=50, min_support=2)
    dels = out[out.type == "DEL"].sort_values("start")
    assert [(int(r.start), int(r["size"]), int(r.support)) for _, r in dels.iterrows()] == [(A, 110, 4), (B, 150, 3)], \
        out[["type", "start", "end", "size", "support"]]
    # an exact array: the placements 3 kb apart, the sizes a base or two apart (an indel error traded against the gap)
    aref, a, b = _array_reference()
    assert _same_events([Event("DEL", a + 223, a + 223 + 298)], [Event("DEL", a + 3275, a + 3275 + 300)], aref, 0.998,
                        reach=20000)
    assert not _same_events([Event("DEL", a + 223, a + 223 + 299)], [Event("DEL", a + 3275, a + 3275 + 599)], aref,
                            0.998, reach=20000)                    # five units and ten units missing: two alleles


def test_a_deletion_elsewhere_on_the_molecule_is_no_landing_of_this_junction(tmp_path):
    """hostblock_s2 77131 / cpr_s1 476501 (2026-10-06): an IS copy inserted after P2 in cells that also carry a
    deletion D..E 3 kb before it. The carriers' consensus at P2 runs back across the deletion; anchored at its own
    junction the path is [host ..D-1][host E+1..P2][IS][host P2+1..], two events. `_split_landing` asked whether the
    unique-reaching reads' path holds ANY deletion and split off the reads ending inside the IS (32 -> 6 reads at
    hostblock_s2): the landing it guards against is a deletion at THIS junction; the IS junction's own event is an
    insertion, and its reads stay one allele."""
    import pysam
    from finddel.molecules import Group, Walker
    from finddel.pair import RefIndex
    base = _rand(200000, 121)
    E = _rand(1500, 122)
    ref = base[:20000] + E + base[21500:160000] + E + base[161500:]                  # the element has two copies
    fa = tmp_path / "ref.fa"
    fa.write_text(">c1\n" + "\n".join(ref[i:i + 80] for i in range(0, len(ref), 80)) + "\n")
    pysam.faidx(str(fa))
    D, Ee, P2 = 100001, 103000, 106000          # deletion D..Ee, the element inserted after P2 (1-based)
    W = Walker("c1", RefIndex(str(fa)), ref, lambda *a: 0, None, 2, 500, 20000, 20000)
    win, ident = {}, {}
    for i in range(10):
        a0 = 98000 + 41 * i
        near = ref[a0 - 1:D - 1] + ref[Ee:P2]
        far = E[:600 + 80 * i] if i < 4 else E + ref[P2:P2 + 800 + 97 * i]     # four end inside the element
        win[f"r{i}"] = (near + far, len(near))
        ident[f"r{i}"] = 0.999
    W.ident_of = ident
    W.breakends = {"R": [D - 1, P2], "L": [Ee]}
    W.group(Group("c1", [(P2, "R")], [], list(ident)), {(P2, "R"): win}, ident)
    ins = [r for r in W.rows if r["type"] == "INS" and abs(int(r["start"]) - P2) <= 2]
    assert len(ins) == 1, [(r["type"], r["start"], r["end"], r["support"]) for r in W.rows]
    assert set(ins[0]["_reads"]) == set(ident), sorted(set(ident) - set(ins[0]["_reads"]))


def test_reads_whose_far_side_begins_with_the_unique_landing_block_prove_the_landing(tmp_path):
    """near_s1 962340 (2026-10-06): a deletion D..E whose return is an 84 bp unique spacer, an IS copy inserted after
    it in the same cell. Anchored at its own junction the unique-reaching reads land (a deletion at this breakend), and
    `_split_landing` split off the four reads ending inside the IS copy as repeat-only (`seq_is_repeat` lets a block
    cover 90 % of a query): a duplicate one-sided row and four reads fewer for the deletion. Their far sides begin with
    the whole unique spacer the deletion returns to: they land uniquely, and the allele stays whole."""
    import pysam
    from finddel.molecules import Group, Walker
    from finddel.pair import RefIndex
    base = _rand(200000, 131)
    E = _rand(1500, 132)
    ref = base[:20000] + E + base[21500:160000] + E + base[161500:]
    fa = tmp_path / "ref.fa"
    fa.write_text(">c1\n" + "\n".join(ref[i:i + 80] for i in range(0, len(ref), 80)) + "\n")
    pysam.faidx(str(fa))
    D, Ee, S = 100001, 101449, 84               # deletion D..Ee, the element inserted S bases after its return
    W = Walker("c1", RefIndex(str(fa)), ref, lambda *a: 0, None, 2, 500, 20000, 20000)
    win, ident = {}, {}
    for i in range(12):
        a0 = 97000 + 53 * i
        near = ref[a0 - 1:D - 1]
        far = ref[Ee:Ee + S] + (E[:500 + 90 * i] if i < 4 else E + ref[Ee + S:Ee + S + 900 + 71 * i])
        win[f"r{i}"] = (near + far, len(near))
        ident[f"r{i}"] = 0.999
    W.ident_of = ident
    W.breakends = {"R": [D - 1], "L": [Ee + S]}
    W.group(Group("c1", [(D - 1, "R")], [], list(ident)), {(D - 1, "R"): win}, ident)
    dele = [r for r in W.rows if r["type"] == "DEL" and abs(int(r["start"]) - D) <= 2 and abs(int(r["end"]) - Ee) <= 2]
    assert len(dele) == 1, [(r["type"], r["start"], r["end"], r["support"]) for r in W.rows]
    assert set(dele[0]["_reads"]) == set(ident), sorted(set(ident) - set(dele[0]["_reads"]))
    assert not [a for a in W.one_sided if not a.used], [(a.pos, a.side, len(a.reads)) for a in W.one_sided]


def test_an_event_past_the_return_on_the_backbone_is_written_with_the_junctions_own(tmp_path):
    """near_s1 480340 / 482938 (2026-10-06): a deletion D..E and an insertion X 300 bp past its return, both carried by
    one cell's reads ([..D-1][E+1..E+300][X][E+301..]). The group expects the deletion's L junction, which the outermost
    block misses; anchored at its own junction the path is two-sided at A | B, and the molecule returns to host on the
    backbone past X: X is the molecule's second (compound) event, written with the deletion as the outermost reading
    writes it, so the insertion keeps these reads (7 at near_s1 when only the deletion was written)."""
    import pysam
    from finddel.molecules import Group, Walker
    from finddel.pair import RefIndex
    ref = _rand(200000, 141)
    X = _rand(1200, 142)
    fa = tmp_path / "ref.fa"
    fa.write_text(">c1\n" + "\n".join(ref[i:i + 80] for i in range(0, len(ref), 80)) + "\n")
    pysam.faidx(str(fa))
    D, Ee, S = 100001, 103000, 300
    W = Walker("c1", RefIndex(str(fa)), ref, lambda *a: 0, None, 2, 500, 20000, 20000)
    wr, wl, ident = {}, {}, {}
    for i in range(8):
        a0, a1 = 97000 + 47 * i, Ee + S + 2000 + 61 * i
        near = ref[a0 - 1:D - 1]
        seq = near + ref[Ee:Ee + S] + X + ref[Ee + S:a1]
        wr[f"r{i}"] = (seq, len(near))
        wl[f"r{i}"] = (seq, len(near))
        ident[f"r{i}"] = 0.999
    W.ident_of = ident
    W.breakends = {"R": [D - 1, Ee + S], "L": [Ee, Ee + S]}
    W.group(Group("c1", [(D - 1, "R"), (Ee, "L")], [], list(ident)), {(D - 1, "R"): wr, (Ee, "L"): wl}, ident)
    dele = [r for r in W.rows if r["type"] == "DEL" and abs(int(r["start"]) - D) <= 2]
    ins = [r for r in W.rows if r["type"] == "INS" and abs(int(r["start"]) - (Ee + S)) <= 2]
    assert len(dele) == 1 and len(ins) == 1, [(r["type"], r["start"], r["end"], r["support"]) for r in W.rows]
    assert set(ins[0]["_reads"]) == set(ident)


def _molecule_alt(tmp_path, extra_r=0, extra_l=0):
    """The INS row of one insertion molecule: R clips ending inside X short of its last 200 bases, L clips beginning
    inside X past its first 200 bases, two reads through the whole insertion, the longer with one error near each end
    of X (where only the two spanning reads cover it from the far junction). Returns (ALT haplotype, truth haplotype)."""
    import pysam
    from finddel.molecules import Group, Walker
    from finddel.pair import RefIndex
    tmp_path.mkdir(exist_ok=True)
    ref = _rand(200000, 151)
    X = _rand(2500, 152)
    P = 100000                                       # X inserted after base P (1-based)
    hap = ref[:P] + X + ref[P:]
    fa = tmp_path / "ref.fa"
    fa.write_text(">c1\n" + "\n".join(ref[i:i + 80] for i in range(0, len(ref), 80)) + "\n")
    pysam.faidx(str(fa))
    sub = lambda s, i: s[:i] + ("A" if s[i] != "A" else "C") + s[i + 1:]
    wr, wl, ident = {}, {}, {}
    for i in range(6 + extra_r):                     # R clips: host + X[:k], 400 <= k < 2300
        a0, k = P - 3000 + 37 * i, 400 + 271 * i
        wr[f"r{i}"] = (hap[a0:P + k], P - a0)
    for i in range(6 + extra_l):                     # L clips: X[m:] + host, 200 < m <= 2100
        m, b0 = 2100 - 263 * i, P + 2500 + 3000 - 41 * i
        wl[f"l{i}"] = (hap[P + m:b0], 2500 - m)
    s1 = hap[P - 3500:P + 6000]
    s1 = sub(sub(s1, 3500 + 200), 3500 + 2300)       # the longest read: one error near each end of X
    s2 = hap[P - 3200:P + 5700]
    for n, s, a in (("s1", s1, 3500), ("s2", s2, 3200)):
        wr[n] = (s, a)
        wl[n] = (s, a + 2500)
    ident = {n: 0.999 for n in list(wr) + list(wl)}
    W = Walker("c1", RefIndex(str(fa)), ref, lambda *a: 0, None, 2, 500, 20000, 20000)
    W.ident_of = ident
    W.breakends = {"R": [P], "L": [P]}
    W.group(Group("c1", [(P, "R"), (P, "L")], [], sorted(ident)), {(P, "R"): wr, (P, "L"): wl}, ident)
    ins = [r for r in W.rows if r["type"] == "INS" and abs(int(r["start"]) - P) <= 2]
    assert len(ins) == 1, [(r["type"], r["start"], r["end"], r["support"]) for r in W.rows]
    ev = ins[0]["_event"]
    return ref[:ev.start] + ev.alt + ref[ev.start:], hap


def test_an_insertions_alt_is_the_vote_of_every_read_of_its_molecule(tmp_path):
    """cpr_s1 110557 / circle_s3 175005 / near_s1 57214 (2026-10-07): the ALT of a two-sided insertion was ONE breakend
    allele's consensus - the allele with more reads (then the longer haplotype) - whose far end only that allele's
    reads reaching it voted on: the R allele's last bases of X by the reads crossing all of X, never by the L clips
    that hold them. One read more at either junction flipped which half wrote the ALT, and the two halves differ
    where their own few reads tie. The event's material is voted by every read of the molecule crossing its
    junctions, placed on one frame: the ALT is the truth whichever junction holds one read more."""
    alts = [_molecule_alt(tmp_path / n, *x) for n, x in (("a", (0, 0)), ("b", (1, 0)), ("c", (0, 1)))]
    for got, want in alts:
        assert got == want


def test_rows_of_one_event_merged_from_two_groups_take_the_vote_of_all_their_reads(tmp_path):
    """cpr_s2 202624 / hostblock_s2 345395 (2026-10-07): two breakend groups describing one insertion are two rows,
    each the vote of its own reads; merge_same_event_rows kept the better supported row's ALT, so one read more in
    either row decided it. Here the larger row holds the R clips and one read through X with an error near X's far
    end, which no other read of that row covers; the smaller row's L clips hold that base. The merged row's ALT is
    the vote of the union: the truth, whichever row is larger."""
    import pysam
    from finddel.haplotype import _seq_id, describe, events_from_path
    from finddel.molecules import Walker, merge_same_event_rows
    from finddel.pair import RefIndex
    ref = _rand(200000, 161)
    X = _rand(2500, 162)
    P = 100000
    hap = ref[:P] + X + ref[P:]
    fa = tmp_path / "ref.fa"
    fa.write_text(">c1\n" + "\n".join(ref[i:i + 80] for i in range(0, len(ref), 80)) + "\n")
    pysam.faidx(str(fa))
    W = Walker("c1", RefIndex(str(fa)), ref, lambda *a: 0, None, 2, 500, 20000, 20000)
    path = describe(hap[P - 3000:P + 5500], "c1", W.ref, hint_lo=P, hint_hi=P + 1, expect_r=P, expect_l=P + 1)
    assert path.anchoring == "two_sided"
    events = events_from_path(path, W.ref_fetch)
    assert [e.type for e in events] == ["INS"]
    sub = lambda s, i: s[:i] + ("A" if s[i] != "A" else "C") + s[i + 1:]
    w1, w2 = {}, {}
    for i in range(6):                                   # R clips, X[:k] with k < 2300
        w1[f"r{i}"] = [(hap[P - 2500 + 31 * i:P + 500 + 271 * i], 2500 - 31 * i)]
    w1["s1"] = [(sub(hap[P - 2800:P + 5300], 2800 + 2300), 2800)]   # the one read of row 1 holding X[2300]: an error
    for i in range(5):                                   # L clips, X[m:] with m <= 2100
        w2[f"l{i}"] = [(hap[P + 2100 - 263 * i:P + 2500 + 2600 - 41 * i], 263 * i + 400)]
    ident = {n: 0.999 for n in list(w1) + list(w2)}
    W.ident_of = ident
    W.emit(path, sorted(w1), (0.999, 0.999, 0.999), "junction_consensus", events=events, windows=w1)
    W.emit(path, sorted(w2), (0.999, 0.999, 0.999), "junction_consensus", events=events, windows=w2)
    assert len(W.rows) == 2 and int(W.rows[0]["support"]) > int(W.rows[1]["support"])
    assert W.rows[0]["alt_seq"] != _seq_id(events[0].alt)              # row 1's own vote carries s1's error
    fo = io.StringIO()
    out = merge_same_event_rows(W.rows, ref, ident_of=ident, fa=fo)
    assert len(out) == 1 and int(out[0]["support"]) == 12
    assert out[0]["alt_seq"] == _seq_id(events[0].alt)
    rec = fo.getvalue().splitlines()                                   # the new ALT is exported, pointed at by alt_seq
    assert len(rec) == 2 and rec[0].startswith(f">c1:{events[0].start}-{events[0].end} INS ") and "reads=12 by=junction_consensus" in rec[0]
    assert _seq_id(rec[1]) == out[0]["alt_seq"]


def test_a_view_joined_from_another_group_votes_on_the_events_alt(tmp_path):
    """absorb_views: a one-sided allele that is a view of a molecule another group described joins its rows; its reads
    hold bases of the event's material (here the L clips, the only reads of X's far end besides one read with an error
    there), so the row's ALT is voted again with them."""
    import pysam
    from finddel.haplotype import _seq_id, describe, events_from_path
    from finddel.molecules import Walker, _allele
    from finddel.pair import RefIndex
    ref = _rand(200000, 161)
    X = _rand(2500, 162)
    P = 100000
    hap = ref[:P] + X + ref[P:]
    fa = tmp_path / "ref.fa"
    fa.write_text(">c1\n" + "\n".join(ref[i:i + 80] for i in range(0, len(ref), 80)) + "\n")
    pysam.faidx(str(fa))
    fo = io.StringIO()
    W = Walker("c1", RefIndex(str(fa)), ref, lambda *a: 0, fo, 2, 500, 20000, 20000)
    path = describe(hap[P - 3000:P + 5500], "c1", W.ref, hint_lo=P, hint_hi=P + 1, expect_r=P, expect_l=P + 1)
    events = events_from_path(path, W.ref_fetch)
    sub = lambda s, i: s[:i] + ("A" if s[i] != "A" else "C") + s[i + 1:]
    w1, w2 = {}, {}
    for i in range(6):
        w1[f"r{i}"] = [(hap[P - 2500 + 31 * i:P + 500 + 271 * i], 2500 - 31 * i)]
    w1["s1"] = [(sub(hap[P - 2800:P + 5300], 2800 + 2300), 2800)]
    for i in range(5):
        w2[f"l{i}"] = (hap[P + 2100 - 263 * i:P + 2500 + 2600 - 41 * i], 263 * i + 400)
    ident = {n: 0.999 for n in list(w1) + list(w2)}
    W.ident_of = ident
    W.emit(path, sorted(w1), (0.999,) * 3, "junction_consensus", events=events, windows=w1)
    row = W.rows[0]
    assert int(row["support"]) == 7 and row["alt_seq"] != _seq_id(events[0].alt)
    view = _allele("c1", (P, "L"), sorted(w2), w2, ident, 2, None)
    W.one_sided = [view]
    W.absorb_views()
    assert view.used and int(row["support"]) == 12
    assert row["alt_seq"] == _seq_id(events[0].alt) and row["ins_size"] == row["size"] == len(events[0].alt)
    assert _seq_id(fo.getvalue().splitlines()[-1]) == row["alt_seq"]


def test_worker_processes_do_not_change_the_output(tmp_path):
    """big-events --threads (D5, 2026-10-07): the breakend groups of a contig run in forked workers and the parent
    appends their rows, one-sided alleles and FASTA records in group order, so the table and the exported sequences
    are the sequential run's byte for byte. Three deletions far apart (three groups) plus one array deletion."""
    ref = _rand(60000, 31) + _rand(60, 32) * 40 + _rand(60000, 33)
    carriers = []
    for k, (s, e) in enumerate(((10001, 10800), (30001, 32000), (50001, 50400))):
        carriers += [(f"d{k}_{i}", s - 4000 + 37 * i, s, e, e + 4000 - 23 * i) for i in range(4)]
    a = 60001
    carriers += [(f"t{i}", a - 3000, a + off, a + off + 299, a + 2400 + 3000) for i, off in enumerate((120, 600, 1200))]
    outs = []
    for t in (1, 3):
        d = tmp_path / f"t{t}"
        d.mkdir()
        fa_out = d / "ins.fa"
        out = _del_carriers(d, ref, carriers, min_size=50, min_support=2, fasta_out=str(fa_out), threads=t)
        outs.append((out.to_csv(sep="\t", index=False), fa_out.read_text()))
    assert len(outs[0][0].splitlines()) >= 4
    assert outs[0] == outs[1]


def test_profile_tsv_is_written_and_changes_no_output(tmp_path):
    """big-events --profile (2026-10-12): per-breakend-group timing and counter rows (molecules.PROFILE_COLUMNS) are
    pure instrumentation. The worker-process fixture above run with and without `profile=`, at threads 1 and 3: table
    and ins.fa byte-identical in all four arms; the TSV has one row per group (n_msa >= 0) and a #groups_total footer
    whose describe count is at least the number of alleles described, plus the parent-only phase rows."""
    ref = _rand(60000, 31) + _rand(60, 32) * 40 + _rand(60000, 33)
    carriers = []
    for k, (s, e) in enumerate(((10001, 10800), (30001, 32000), (50001, 50400))):
        carriers += [(f"d{k}_{i}", s - 4000 + 37 * i, s, e, e + 4000 - 23 * i) for i in range(4)]
    a = 60001
    carriers += [(f"t{i}", a - 3000, a + off, a + off + 299, a + 2400 + 3000) for i, off in enumerate((120, 600, 1200))]
    outs, profiles = [], {}
    for t in (1, 3):
        for prof in (False, True):
            d = tmp_path / f"t{t}_{int(prof)}"
            d.mkdir()
            fa_out = d / "ins.fa"
            kw = {}
            if prof:
                kw["profile"] = str(d / "profile.tsv")
                (d / "profile.tsv").write_text("\t".join(PROFILE_COLUMNS) + "\n")   # the CLI writes the header
            out = _del_carriers(d, ref, carriers, min_size=50, min_support=2, fasta_out=str(fa_out), threads=t, **kw)
            outs.append((out.to_csv(sep="\t", index=False), fa_out.read_text()))
            if prof:
                profiles[t] = pd.read_csv(d / "profile.tsv", sep="\t", dtype={"group": str})
    assert len(outs[0][0].splitlines()) >= 4
    assert all(o == outs[0] for o in outs[1:])
    for t, pr in profiles.items():
        groups = pr[~pr.group.str.startswith("#")]
        assert len(groups) >= 3 and (groups.n_msa >= 0).all() and (groups.wall_total >= 0).all()
        if t == 3:
            assert groups.worker_pid.nunique() > 1          # the rows came from the workers
        tot = pr[pr.group == "#groups_total"]
        assert len(tot) == 1 and int(tot.n_describe.iloc[0]) >= int(tot.n_alleles.iloc[0]) > 0
        assert tot.n_reads.iloc[0] >= sum(1 for _ in carriers)
        phases = set(pr[pr.group.str.startswith("#")].group)
        assert {"#index_build", "#resolve_one_sided", "#merge_same_event_rows", "#cis_views"} <= phases
        # every group row's phase walls sum to no more than its total (seven values written with 3 decimals: the
        # rounding alone can add up to 0.0035 s)
        walls = [c for c in groups.columns if c.startswith("wall_") and c != "wall_total"]
        assert (groups[walls].sum(axis=1) <= groups.wall_total + 0.01).all()


def _run_groups_with_a_killed_worker(q):
    """In a forked child: _groups_in_workers over four groups whose worker for group 2 dies by os._exit (what a
    SIGKILL from the OOM killer / the user cgroup's memory cap looks like to the parent); report what the parent saw."""
    import os
    import types
    from finddel import molecules
    def fake_group(c, k):
        if k == 2:
            os._exit(1)
        return k, [k], [], [], "", []
    molecules._run_group = fake_group
    W = types.SimpleNamespace(ref=types.SimpleNamespace(), fa=None, contig="c1", cref="", edge=None, ident_of={},
                              breakends={}, rows=[], one_sided=[], foreign=[], log=lambda m: None)
    groups = [types.SimpleNamespace(junctions=[], breakends=[(i, "R")]) for i in range(4)]
    try:
        molecules._groups_in_workers(W, groups, 3)
        q.put("returned")
    except RuntimeError as e:
        q.put("RuntimeError: " + str(e))
    except BaseException as e:            # anything else is reported, not swallowed
        q.put(type(e).__name__)


def test_a_killed_group_worker_stops_the_run_instead_of_hanging():
    """D5 code review (2026-10-08): with multiprocessing.Pool a worker killed by the kernel is replaced and the group
    it held never returns, so big-events waited forever holding its index memory. The executor breaks and the run
    raises within seconds."""
    import multiprocessing
    ctx = multiprocessing.get_context("fork")
    q = ctx.Queue()
    p = ctx.Process(target=_run_groups_with_a_killed_worker, args=(q,))
    p.start()
    p.join(60)
    hung = p.is_alive()
    if hung:
        p.kill()
        p.join()
    assert not hung, "the run hung on a dead worker"
    msg = q.get(timeout=5)
    assert msg.startswith("RuntimeError") and "died" in msg, msg


def test_signals_by_read_picks_the_row_the_pandas_lookup_picks():
    """`molecules.SignalsByRead.nearest` (the per-read lookup of a cluster read's own signal row) returns the row the
    table filter + abs + argsort returned, ties and reads with more rows than numpy's small-sort cutoff included."""
    import random as _r
    import numpy as np
    from finddel.molecules import SignalsByRead
    rng = _r.Random(5)
    kinds = ["CLIP_R", "CLIP_L", "CIGAR_DEL", "SPLIT_DEL", "CIGAR_INS"]
    rows = []
    for k in range(3000):
        r = f"r{rng.randrange(60)}"
        p = rng.choice([1000, 1010, 990, 1005, 995]) + rng.randrange(3) * 10      # many equal distances
        rows.append(dict(read_id=r, kind=rng.choice(kinds), pos=p, end=(p + 500.0 if rng.random() < 0.5 else np.nan)))
    sig = pd.DataFrame(rows)
    sig.index = sig.index[::-1]                                  # labels need not be positions
    by = SignalsByRead(sig)
    assert by.fast
    for r in [f"r{i}" for i in range(62)]:
        for fam in ({"CLIP_R"}, {"CIGAR_DEL", "SPLIT_DEL"}, set(kinds)):
            for s in (1000, 1003, 1020):
                sub = sig[(sig.read_id == r) & sig.kind.isin(fam)]
                got = by.nearest(r, fam, s)
                if not len(sub):
                    assert got is None
                    continue
                want = sub.iloc[(sub.pos - s).abs().argsort().iloc[0]]
                assert (got.kind, got.pos) == (want.kind, want.pos)
                assert (pd.isna(got.end) and pd.isna(want.end)) or got.end == want.end


def test_signals_by_read_sets_a_nan_pos_aside_like_pandas():
    """SignalsByRead's fast path with a float `pos` column holding NaN: pandas' argsort (nargsort) sorts the non-NaN
    distances alone and appends the NaN rows, so the fast path sets NaN rows aside the same way instead of quicksorting
    the whole array (which could order equal distances differently); a read whose rows are all NaN gets its first NaN
    row, as the pandas lookup returns."""
    import random as _r
    import numpy as np
    from finddel.molecules import SignalsByRead
    rng = _r.Random(9)
    kinds = ["CLIP_R", "CLIP_L", "CIGAR_DEL"]
    rows = []
    for k in range(2500):
        r = f"r{rng.randrange(40)}"
        p = float(rng.choice([1000, 1010, 990, 1005, 995]) + rng.randrange(3) * 10)
        if rng.random() < 0.2:
            p = np.nan
        rows.append(dict(read_id=r, kind=rng.choice(kinds), pos=p, end=np.nan))
    rows += [dict(read_id="allnan", kind="CLIP_R", pos=np.nan, end=np.nan) for _ in range(3)]
    sig = pd.DataFrame(rows)
    by = SignalsByRead(sig)
    assert by.fast and sig["pos"].isna().any()
    for r in [f"r{i}" for i in range(40)] + ["allnan"]:
        for fam in ({"CLIP_R"}, set(kinds)):
            for s in (1000, 1003, 1020):
                sub = sig[(sig.read_id == r) & sig.kind.isin(fam)]
                got = by.nearest(r, fam, s)
                if not len(sub):
                    assert got is None
                    continue
                want = sub.iloc[(sub.pos - s).abs().argsort().iloc[0]]
                assert got.kind == want.kind
                assert (np.isnan(got.pos) and np.isnan(want.pos)) or got.pos == want.pos


def _one_sided_walker(tmp_path, seed):
    """A Walker on a 200 kb random contig and a one-sided R haplotype [host ..P][X 2,000 bp] described from it."""
    import pysam
    from finddel.haplotype import describe
    from finddel.molecules import Walker
    from finddel.pair import RefIndex
    ref = _rand(200000, seed)
    X = _rand(2000, seed + 1)
    P = 100000
    fa = tmp_path / "ref.fa"
    fa.write_text(">c1\n" + "\n".join(ref[i:i + 80] for i in range(0, len(ref), 80)) + "\n")
    pysam.faidx(str(fa))
    W = Walker("c1", RefIndex(str(fa)), ref, lambda *a: 0, io.StringIO(), 2, 500, 20000, 20000)
    hap = ref[P - 3000:P] + X
    path = describe(hap, "c1", W.ref, hint_lo=P, hint_hi=P + 1, expect_r=P, jc=3000, side="R")
    assert path.anchoring == "one_sided_R" and path.jr == P
    return W, ref, X, P, path


def test_a_one_sided_row_needs_reads_that_cross_its_host_junction(tmp_path):
    # fp d100_none 1000382 (2026-10-08): a consensus no read carries described a one-sided junction, and the row took
    # every read of its molecule although neither crosses it. Reads of the reference through P support no junction at
    # P: the one-sided path gets the per-junction crossing test two-sided events pass (haplotype.event_reads)
    W, ref, X, P, path = _one_sided_walker(tmp_path, 171)
    w = {f"ref{i}": [(ref[P - 2500 + 41 * i:P + 3000 - 37 * i], 2500 - 41 * i)] for i in range(3)}
    W.ident_of = {n: 0.999 for n in w}
    assert W.emit(path, sorted(w), (0.999,) * 3, "junction_consensus", windows=w) == []
    assert W.rows == []


def test_a_one_sided_row_keeps_exactly_its_crossing_reads(tmp_path):
    # the genuine one-sided junction: reads [host][X...] cross P on the haplotype and the row is written with them;
    # reference reads of the same molecule list (a cluster's stray members) are not its support
    W, ref, X, P, path = _one_sided_walker(tmp_path, 181)
    w = {f"c{i}": [(ref[P - 2000 + 53 * i:P] + X[:600 + 211 * i], 2000 - 53 * i)] for i in range(3)}
    w["refread"] = [(ref[P - 2500:P + 3000], 2500)]
    W.ident_of = {n: 0.999 for n in w}
    rows = W.emit(path, sorted(w), (0.999,) * 3, "junction_consensus", windows=w)
    assert len(rows) == 1 and rows[0]["type"] == "CLIP_R_ONLY" and rows[0]["start"] == P
    assert int(rows[0]["support"]) == int(rows[0]["support_l"]) == 3
    assert set(rows[0]["reads"].split(",")) == {"c0", "c1", "c2"} and set(rows[0]["_reads"]) == {"c0", "c1", "c2"}
    assert set(rows[0]["_mol_reads"]) == set(w)


def test_two_reference_reads_clipped_inside_an_array_make_no_row(tmp_path):
    # fp d100_none 1000382 (2026-10-08), the whole path: two reads of the reference whose array starts the aligner
    # clipped at one unit boundary of a 150 bp x 60 array (indices 953 / 819, 4 bp apart). The representative's own
    # errors lie in array copies, so its junction segment fit best 11 units away, the second read's cut fell outside
    # it and the consensus was an array expansion no read carries, a one-sided L junction both reads took as support.
    # No read crosses that junction (molecules.Walker.emit) and a segment that fits several array copies names no cut
    # (haplotype._common_split): each alone removes the row; the reads are the reference, so no row at all
    import random
    import pysam
    from finddel.signals import write_signals_tsv
    rng = random.Random(1)
    rnd = lambda n: "".join(rng.choice("ACGT") for _ in range(n))
    unit = rnd(150)
    ref = rnd(3000) + unit * 60 + rnd(8000)

    def err(s, n):
        s = list(s)
        for _ in range(n):
            i = rng.randrange(len(s))
            s[i] = rng.choice([b for b in "ACGT" if b != s[i]])
        return "".join(s)
    J = 3000 + 150 * 40                                      # a unit boundary (0-based) inside the array
    a = ref[J - 953:J - 953 + 6280]
    a = err(a[:1500], 6) + a[1500:]                          # the representative's errors lie in array copies
    b = ref[J - 4 - 819:J - 4 - 819 + 6255]
    reads, sig = [], []
    for name, seq, c, st in (("rA", a, 953, J), ("rB", b, 819, J - 4)):
        reads.append((name, seq, "c1", st, f"{c}S{len(seq) - c}M", 60))
        sig.append(_S("c1", st + 1, CLIP_L, c, name, clip_seq=seq[:c], ident=0.997))
    fa = tmp_path / "ref.fa"
    fa.write_text(">c1\n" + "\n".join(ref[i:i + 80] for i in range(0, len(ref), 80)) + "\n")
    pysam.faidx(str(fa))
    tsv = tmp_path / "sig.tsv"
    write_signals_tsv(sig, str(tsv), with_seq=True)
    out = big_events(pd.read_csv(tsv, sep="\t"), {"c1": len(ref)}, ref_fasta=str(fa), signals_tsv=str(tsv),
                     bam_path=_bam(tmp_path, {"c1": ref}, reads), min_size=50, min_support=2, min_clip=300)
    assert len(out) == 0, out[["type", "start", "end", "support", "status"]]


def _element_copy_case(tmp_path, copy_mapq: int):
    """susan 4_C on the haplotype-first line (2026-10-09, FP_CATALOG M72 reopened): an element E has two identical
    copies on the contig (4_C's 2.4 kb / 3.7 kb elements: 8 and 9 copies). Two host reads carry a real one-sided
    junction at copy 1's end ([unique flank][copy 1][novel], MAPQ 60): their group's R breakend is the copy's end.
    Four reads of a molecule [E][unique sequence after F] are placed by the aligner on copy 1 with MAPQ `copy_mapq`
    (the copies are identical, so 0: the aligner declares the placement arbitrary) and on F with MAPQ 60. On the
    BAM the four reads' copy-1 alignments END at copy 1's end; read as reads of that breakend, their consensus is
    [copy 1][F..] and describe forced the copy as the host anchor: a deletion from copy 1's end to F (4_C DEL
    316962-1185922 869 kb, DEL 524815-1222274 697 kb, DEL 698150-1309819 612 kb). Returns (out, ref, c1_end, F, E)."""
    import pysam
    from finddel.signals import Signal, write_signals_tsv
    ref = _rand(200000, 91)
    E = _rand(1500, 92)
    c1, c2 = 60000, 150000                                   # 0-based starts of the two copies
    ref = ref[:c1] + E + ref[c1 + 1500:c2] + E + ref[c2 + 1500:]
    c1_end = c1 + 1500                                        # 1-based last base of copy 1
    F = 120000                                                # 1-based: the molecule continues at F + 1
    nov = _rand(800, 93)
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "c1", "LN": len(ref)}]}
    raw = str(tmp_path / "reads.unsorted.bam")
    sig = []
    with pysam.AlignmentFile(raw, "wb", header=header) as out:
        def rec(name, seq, start, cigar, mapq, flag, sa):
            a = pysam.AlignedSegment()
            a.query_name, a.query_sequence, a.flag = name, seq, flag
            a.reference_id, a.reference_start, a.mapping_quality, a.cigarstring = 0, start, mapq, cigar
            a.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
            if sa:
                a.set_tag("SA", sa)
            a.set_tag("NM", 0)
            out.write(a)
        for i in range(2):                                    # the host's own junction at copy 1's end
            a0 = c1 - 3000 + 97 * i
            seq = ref[a0:c1_end] + nov
            rec(f"host{i}", seq, a0, f"{c1_end - a0}M800S", 60, 0, None)
            sig.append(Signal("c1", c1_end, CLIP_R, 800, f"host{i}", "+", 60, clip_seq=nov, identity=0.999))
        for i in range(4):                                    # [E][F+1 ..]: placed on copy 1 at copy_mapq, on F at 60
            k = 300 + 211 * i                                 # the read begins k bases inside E
            far = ref[F:F + 2500 - 83 * i]
            seq = E[k:] + far
            n_e, n_f = 1500 - k, len(far)
            rec(f"mol{i}", seq, c1 + k, f"{n_e}M{n_f}S", copy_mapq, 2048, f"c1,{F + 1},+,{n_e}S{n_f}M,60,0;")
            rec(f"mol{i}", seq, F, f"{n_e}S{n_f}M", 60, 0, f"c1,{c1 + k + 1},+,{n_e}M{n_f}S,{copy_mapq},0;")
            sig.append(Signal("c1", F + 1, CLIP_L, n_e, f"mol{i}", "+", 60, clip_seq=E[k:], identity=0.999))
    bam = str(tmp_path / "reads.bam")
    pysam.sort("-o", bam, raw)
    pysam.index(bam)
    fa = tmp_path / "ref.fa"
    fa.write_text(">c1\n" + "\n".join(ref[i:i + 80] for i in range(0, len(ref), 80)) + "\n")
    pysam.faidx(str(fa))
    tsv = tmp_path / "sig.tsv"
    write_signals_tsv(sig, str(tsv), with_seq=True)
    df = pd.read_csv(tsv, sep="\t")
    out = big_events(df, {"c1": len(ref)}, min_size=50, min_support=2, min_clip=300, min_clip_support=2,
                     ref_fasta=str(fa), signals_tsv=str(tsv), fasta_out=str(tmp_path / "ins.fa"), bam_path=bam)
    return out, ref, c1_end, F, E


def test_an_arbitrarily_placed_copy_is_no_host_anchor(tmp_path):
    """The four [E][F..] reads' copy-1 alignments are MAPQ 0: the aligner declares the placement arbitrary, so
    their edge there is no junction (signals.py's rule A, M01, which these reads' signals already obey: they write
    the CLIP_L at F + 1 only), and an allele none of whose reads is placed at copy 1's end is no allele there
    (molecules._placed_here). No deletion from copy 1 to F; the molecule is the one-sided junction at F + 1 whose
    tail is the element, and the host's own junction at copy 1's end keeps its two reads."""
    out, ref, c1_end, F, E = _element_copy_case(tmp_path, copy_mapq=0)
    big = out[out["type"].isin(["DEL", "REP"]) & ((out["end"] - out["start"]) > 10000)]
    assert big.empty, out[["type", "start", "end", "support", "status"]]
    left = out[(out["type"] == "CLIP_L_ONLY") & ((out["start"] - (F + 1)).abs() <= 5)]
    assert len(left) == 1 and int(left.iloc[0]["support"]) == 4, out[["type", "start", "end", "support", "status"]]


def _in_element_meeting(tmp_path, copies_elsewhere, d):
    """M145: one read clipped at X whose tail is the first 1,100 bp of a 1.6 kb element E and one read clipped at
    Y = X + d whose tail is its last 1,000 bp (each the only read of its one-sided allele; the tails overlap by 500 bp
    inside E). E is absent from the analysed contig c1; the read pool holds the two reads and, for every one of
    `copies_elsewhere`, two reads of another place of E between its own unrelated flanks (another genome).
    Returns the rows resolve_one_sided writes."""
    import pysam
    from finddel.molecules import Walker, _allele
    from finddel.pair import RefIndex
    c1, E = _rand(200000, 1453), _rand(1600, 1455)
    fa = tmp_path / f"ref_{copies_elsewhere}_{d}.fa"
    fa.write_text(">c1\n" + c1 + "\n"); pysam.faidx(str(fa))
    X, Y = 100000, 100000 + d
    win = {"r1": (c1[X - 2500:X] + E[:1100], 2500), "l1": (E[-1000:] + c1[Y:Y + 2500], 1000)}
    ident = {"r1": 0.999, "l1": 0.999}
    import random
    pool = {"r1": win["r1"][0], "l1": win["l1"][0]}
    rng = random.Random(1456 + copies_elsewhere * 10 + d)
    for k in range(copies_elsewhere):
        C = "".join(rng.choice("ACGT") for _ in range(3000)); D = "".join(rng.choice("ACGT") for _ in range(3000))
        for j in range(2):                                   # two reads of the same other place: one context
            pool[f"copy{k}_{j}"] = C[j * 100:] + E + D[:3000 - j * 100]
    W = Walker("c1", RefIndex(str(fa)), c1, lambda *a: 0, None, 2, 500, 20000, 20000, pool=pool)
    W.ident_of = ident
    ra = _allele("c1", (X, "R"), ["r1"], {"r1": win["r1"]}, ident, 2, None)
    la = _allele("c1", (Y, "L"), ["l1"], {"l1": win["l1"]}, ident, 2, None)
    ra.path = W.walk(ra, expect_r=ra.expect)
    la.path = W.walk(la, expect_l=la.expect)
    W.one_sided = [ra, la]
    W.resolve_one_sided()
    return W.rows


def test_two_reads_meeting_inside_a_multicopy_element_are_not_one_molecule(tmp_path):
    """M145 (susan 2256_C REP 451295-471153, 2678_C INS 48228 / REP 983293, 543_C REP 1484906: 1 + 1 reads, WEAK_CLOSURE):
    a read leaving the host at X into an element and a read entering the host at Y from that element overlap inside
    the element, and the overlap was taken as the two walks meeting. The overlap is the element's own sequence; when
    the pool's reads carry the element in another context (another copy, 2026-11-04: the read form of the test; before,
    copies counted on --ref) any two molecules carrying it overlap there, so the join proves nothing and is no bridged
    allele (a 12 kb "replacement" X..Y, or an insertion at X = Y). With the element at ONE other place (one other
    context per side, as one assembled copy was) or novel to the reads, the overlap names one molecule and the two
    reads still close it."""
    for d in (12000, 0):
        rows = _in_element_meeting(tmp_path, 3, d)
        assert not [r for r in rows if r.get("closed_by") == "bridged_allele"], \
            [(r["type"], r["start"], r["end"], r.get("closed_by"), r.get("status", "")[:120]) for r in rows]
        for n in (0, 1):
            rows = _in_element_meeting(tmp_path, n, d)
            br = [r for r in rows if r.get("closed_by") == "bridged_allele"]
            assert len(br) == 1 and int(br[0]["support"]) == 2, [(r["type"], r["start"], r.get("closed_by")) for r in rows]
