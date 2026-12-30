"""One-sided breakpoints are walked, and the walked one-sided breakpoints are paired by their walks (2026-10-09).

Part A: a CLIP_R_ONLY / CLIP_L_ONLY row is extended by `extend_insertion(..., one_sided=side)` with the pair walk's
guards (walk_off, the high-copy brake, the repeat-seed anchor); the walked tail replaces the row's tail.
Part B: every walked one-sided side of a contig (one-sided rows, split-back sides of nominated pairs, open sides of
unclosed pairs) is offered the orientation-compatible walks of the other side - the 5 nearest by position plus any
walk at the host position its walk-off names - and judged by the walks' own closure rule (`rejoin_walks`); mutual
best, unique partner (two partners within the error budget = a multi-copy element, flagged, not paired).
"""
import random

import pandas as pd

from finddel.cli import main
from finddel.signals import CLIP_L, CLIP_R, Signal, write_signals_tsv


def _seq(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def _write_ref(tmp_path, genome):
    import pysam
    ref = tmp_path / "ref.fa"
    ref.write_text(">c1\n" + "\n".join(genome[i:i + 80] for i in range(0, len(genome), 80)) + "\n")
    pysam.faidx(str(ref))
    return ref


def _tile(seq, lo, hi, step=1000, length=8000, tag="w"):
    """Reads of `seq` starting every `step` bases from lo to hi."""
    return {f"{tag}{k}": seq[st:st + length] for k, st in enumerate(range(max(0, lo), max(0, hi), step))}


def _run(tmp_path, genome, sides, reads, extra=(), rows_extra=(), fasta_extra=""):
    """`sides`: list of (name, side, junction, tail): one CLIP_R_ONLY (junction = last aligned base) / CLIP_L_ONLY
    (junction = first aligned base) row per entry, its two own reads clipped there with `tail` (reference
    orientation), the tail written as the row's consensus PARTIAL seed. Runs `finddel extend`; returns (table, FASTA)."""
    ref = _write_ref(tmp_path, genome)
    rows, seeds, sig = [], [], []
    for name, side, j, tail in sides:
        names = [f"{name}_0", f"{name}_1"]
        rows.append(dict(contig="c1", start=j, end=j, type=f"CLIP_{side}_ONLY", size=len(tail), ins_size=len(tail),
                         support=2, support_l=2 if side == "R" else 0, support_r=2 if side == "L" else 0, edge=0,
                         id_median=0.999, id_min=0.998, id_max=1.0, reads=",".join(names), status="one-sided",
                         paired_by="", junction_r=j if side == "R" else None, junction_l=j if side == "L" else None,
                         shared_free="", site_id="", allele="", anchoring=f"one_sided_{side}"))
        seeds.append(f">c1:{j}-{j} CLIP_{side}_ONLY PARTIAL side={side} allele=1/1 reads=2 len={len(tail)} read={names[0]} by=consensus\n{tail}\n")
        for k, n in enumerate(names):
            t = tail[:len(tail) - 50 * k] if side == "R" else tail[50 * k:]
            sig.append(Signal("c1", j, CLIP_R if side == "R" else CLIP_L, len(t), n, "+", 60, end=None, clip_seq=t, identity=0.999))
    rows += list(rows_extra)
    cand_tsv = tmp_path / "cand.tsv"
    pd.DataFrame(rows).to_csv(cand_tsv, sep="\t", index=False)
    (tmp_path / "ins.fa").write_text("".join(seeds) + fasta_extra)
    tsv = tmp_path / "sig.tsv"
    write_signals_tsv(sig, str(tsv), with_seq=True)
    reads = dict(reads)
    reads["decoy"] = _seq(random.Random(5), 1200)
    pool = tmp_path / "pool.fa"
    pool.write_text("".join(f">{k}\n{v}\n" for k, v in reads.items()))
    out = tmp_path / "extended.tsv"
    assert main(["extend", str(cand_tsv), str(tsv), "--seeds-fasta", str(tmp_path / "ins.fa"), "--bam", str(tmp_path / "unused.bam"),
                 "--pool-fastq", str(pool), "--min-support", "1", "--ref", str(ref), "--depth-ratio", "0", "--max-rounds", "30",
                 "--fasta", str(tmp_path / "ext.fa"), "-o", str(out), *extra]) == 0
    return pd.read_csv(out, sep="\t"), (tmp_path / "ext.fa").read_text()


def test_a_one_sided_row_without_partner_keeps_its_longer_walked_tail(tmp_path):
    """(v) A CLIP_R_ONLY row whose reads continue past its 1.5 kb consensus tail: the walk grows the tail to the end of
    the reads and the row stays one-sided, its tail the walked one (`size`, a PARTIAL record `by=walk` named by one of
    its reads, the record vcf_out.own_tails picks)."""
    rng = random.Random(501)
    genome = _seq(rng, 100000)
    A = 40000
    X = _seq(rng, 7000)
    carrier = genome[:A] + X
    reads = _tile(carrier, A - 2000, A + 1000, step=500, length=8000, tag="x")
    out, fa = _run(tmp_path, genome, [("p", "R", A, X[:1500])], reads)
    assert len(out) == 1, out[["type", "start", "size", "status"]]
    row = out.iloc[0]
    assert row["type"] == "CLIP_R_ONLY" and int(row["start"]) == A, row
    assert int(row["size"]) >= 6800, (row["size"], row["status"])
    assert "one-sided walk" in str(row["status"]), row["status"]
    walk = [l for l in fa.splitlines() if l.startswith(">") and "by=walk" in l]
    assert len(walk) == 1 and f"len={int(row['size'])}" in walk[0] and "side=R" in walk[0] and "read=p_0" in walk[0], walk


def _replacement_case(tmp_path, rng, n_unrelated=5):
    """A 30 kb replacement: the interval A+1..B-1 replaced by a 3 kb insert X, seen from both junctions by one-sided
    rows only, with `n_unrelated` unrelated one-sided L rows just after A and as many R rows just before B (their tails
    novel, no reads to walk them): by position the true partner is no 5-nearest candidate from either side."""
    genome = _seq(rng, 150000)
    A, B = 50000, 80001
    X = _seq(rng, 3000)
    carrier = genome[:A] + X + genome[B - 1:]
    reads = _tile(carrier, A - 9000, A + len(X) + 12000, step=700, length=8000, tag="c")
    sides = [("r", "R", A, X[:1500]), ("l", "L", B, X[-1500:])]
    for k in range(n_unrelated):
        sides.append((f"ul{k}", "L", A + 1000 * (k + 1), _seq(rng, 1500)))
        sides.append((f"ur{k}", "R", B - 1000 * (k + 1), _seq(rng, 1500)))
    return genome, A, B, X, sides, reads


def test_the_walk_off_named_partner_closes_a_replacement_nearest_five_would_miss(tmp_path):
    """(i) Each walk crosses X into the host at the other junction (R names B, L names A); by position alone the five
    nearest candidates of either side are the unrelated breakpoints. The walk-off-named partner joins them: both walks
    name each other's junction and agree end to end (reentry_both), the R row becomes the REP of A+1..B-1 with the
    3 kb insert, closed by the extension; the L row is dropped (its reads are the closure's)."""
    from finddel.extend import pairing_candidates, WalkSide, ExtendResult
    rng = random.Random(502)
    genome, A, B, X, sides, reads = _replacement_case(tmp_path, rng)
    out, fa = _run(tmp_path, genome, sides, reads)
    rep = out[out["type"] == "REP"]
    assert len(rep) == 1, out[["type", "start", "end", "ins_size", "status"]]
    r = rep.iloc[0]
    # the same haplotype, up to a base of junction homology the description may give to either side
    st, en, ins = int(r["start"]), int(r["end"]), int(r["ins_size"])
    assert abs(st - (A + 1)) <= 2 and abs(en - (B - 1)) <= 2 and (en - st + 1) - ins == (B - 1 - A) - len(X), (st, en, ins)
    assert str(r["closed_by"]) == "extension", r["closed_by"]
    assert set(str(r["reads"]).split(",")) == {"r_0", "r_1", "l_0", "l_1"}, r["reads"]
    assert not ((out["type"] == "CLIP_L_ONLY") & (out["start"] == B)).any(), out[["type", "start"]]
    assert ((out["type"] == "CLIP_L_ONLY") | (out["type"] == "CLIP_R_ONLY")).sum() == 10, out[["type", "start"]]
    # the candidate rule itself: without the walk-off names the pair is not offered
    def side(key, s, pos, at=None):
        res = ExtendResult("x" if s == "R" else "", "x" if s == "L" else "", 1, None)
        if at is not None:
            res.reentry_at[s] = ("c1", at)
        return WalkSide(key, "c1", s, pos, res)
    ws = [side("r", "R", A), side("l", "L", B)] + [side(f"ul{k}", "L", A + 1000 * (k + 1)) for k in range(5)] \
        + [side(f"ur{k}", "R", B - 1000 * (k + 1)) for k in range(5)]
    assert ("r", "l") not in pairing_candidates(ws)
    ws[0] = side("r", "R", A, at=B)
    assert ("r", "l") in pairing_candidates(ws)


def test_walks_overlapping_inside_a_repeat_copy_stay_one_sided_m26(tmp_path):
    """(ii) Two copies of a 1.5 kb element 15 kb apart on the contig; an R breakpoint before them and an L breakpoint
    after them, whose tails are both the element. The walks overlap by the element itself, which the contig carries
    twice: no pairing evidence (M26), both stay one-sided. The control without the copies on the contig pairs them."""
    rng = random.Random(503)
    E = _seq(rng, 1500)
    base = _seq(rng, 100000)
    genome = base[:40000] + E + base[40000:55000] + E + base[55000:]
    A, B = 30000, 75001
    out, _ = _run(tmp_path, genome, [("r", "R", A, E), ("l", "L", B, E)], {})
    assert set(out["type"]) == {"CLIP_R_ONLY", "CLIP_L_ONLY"} and len(out) == 2, out[["type", "start", "status"]]
    assert out["status"].astype(str).str.contains("repeat copy").any(), out["status"].tolist()
    ctl = tmp_path / "control"
    ctl.mkdir()
    out_c, _ = _run(ctl, base + _seq(rng, 3000), [("r", "R", A, E), ("l", "L", B, E)], {})
    assert (out_c["type"].isin(["REP", "INS"])).sum() == 1, out_c[["type", "start", "end", "status"]]


def test_one_r_walk_fitting_two_l_walks_is_a_multi_copy_element_and_not_paired(tmp_path):
    """(iii) One R walk overlaps two L walks equally (the same novel element at two loci): which one is its partner the
    walks cannot tell. Neither pair is made and the R row's status says so."""
    rng = random.Random(504)
    genome = _seq(rng, 100000)
    E = _seq(rng, 1500)
    A, B1, B2 = 30000, 40001, 50001
    out, _ = _run(tmp_path, genome, [("r", "R", A, E), ("l1", "L", B1, E), ("l2", "L", B2, E)], {})
    assert set(out["type"]) == {"CLIP_R_ONLY", "CLIP_L_ONLY"} and len(out) == 3, out[["type", "start", "status"]]
    st = str(out[out["type"] == "CLIP_R_ONLY"].iloc[0]["status"])
    assert "multi-copy element" in st and "not paired" in st, st


def test_a_target_site_duplication_pair_of_one_sided_walks_closes_with_its_core_m55(tmp_path):
    """(iv) An insertion at a 10 bp target-site duplication O seen from one-sided rows only: the R reads leave after
    the first O (junction A = O's last base), the L reads re-enter at the second (junction B = O's first base,
    9 bp BEFORE A). Each walk crosses the body and walks off into the host at the other junction; the pair closes as
    an INS whose inserted haplotype carries the duplicated core (M55)."""
    rng = random.Random(505)
    genome = _seq(rng, 120000)
    A = 50000
    B = A - 9
    O = genome[B - 1:A]
    body = _seq(rng, 3000)
    carrier = genome[:A] + body + genome[B - 1:]
    reads = _tile(carrier, A - 9000, A + len(body) + 12000, step=700, length=8000, tag="t")
    out, _ = _run(tmp_path, genome, [("r", "R", A, body[:1500]), ("l", "L", B, body[-1500:])], reads)
    ins = out[out["type"] == "INS"]
    assert len(ins) == 1 and len(out) == 1, out[["type", "start", "end", "size", "status"]]
    r = ins.iloc[0]
    assert int(r["size"]) == len(body) + len(O) and str(r["closed_by"]) == "extension", r[["start", "size", "closed_by", "status"]]
    assert abs(int(r["start"]) - A) <= len(O), r["start"]


def test_a_one_sided_adjacency_whose_tail_is_host_keeps_its_tail(tmp_path):
    """A one-sided row whose consensus tail is host sequence from elsewhere on the contig (a duplication / translocation
    adjacency: the R reads leave A into 30001-36000, upstream, so trim_tail keeps it) walks off in round 1 and is cut
    to its novel prefix, 0 bp (stress_hostblock s1 398962 / 551992). The walk added nothing: the row keeps big-events'
    tail (an empty tail is M13's dissolved row and would be dropped) and only gains the far anchor."""
    rng = random.Random(506)
    genome = _seq(rng, 120000)
    A = 80000
    tail = genome[30000:36000]
    carrier = genome[:A] + genome[30000:52000]
    reads = _tile(carrier, A - 2000, A + 12000, step=700, length=8000, tag="d")
    out, fa = _run(tmp_path, genome, [("p", "R", A, tail)], reads)
    assert len(out) == 1, out[["type", "start", "size", "status"]]
    row = out.iloc[0]
    assert row["type"] == "CLIP_R_ONLY" and int(row["size"]) == len(tail), (row["size"], row["status"])
    assert "enters_reference" in str(row["status"]) and str(row["far_anchor"]).startswith("c1:"), (row["status"], row["far_anchor"])
    assert not [l for l in fa.splitlines() if l.startswith(">") and "by=walk" in l], fa[:300]


def test_a_one_sided_walk_has_its_own_length_budget(tmp_path):
    """Decision 1 (shuai, 2026-10-09: "不超过100k就行"): a one-sided walk's length budget is `--max-len-one-sided`
    (default 100 kb), not the pair walks' `--max-len` on the sum of both seeds. A budget, not evidence: the walk stops
    with status max_len and keeps what it walked. With a 3 kb one-sided budget the 7 kb walk of (v) stops at max_len;
    the pair budget alone (`--max-len 3000`) does not stop it."""
    from finddel.cli import build_parser
    assert build_parser().parse_args(["extend", "c", "s", "--bam", "b", "-o", "o"]).max_len_one_sided == 100000
    rng = random.Random(501)
    genome = _seq(rng, 100000)
    A = 40000
    X = _seq(rng, 7000)
    reads = _tile(genome[:A] + X, A - 2000, A + 6000, step=500, length=3000, tag="x")     # <= 2 kb per round
    d1 = tmp_path / "budget"; d1.mkdir()
    out, fa = _run(d1, genome, [("p", "R", A, X[:1500])], reads, extra=("--max-len-one-sided", "3000"))
    row = out.iloc[0]
    # the budget is a budget on the product (2026-10-09, real panel 2678_C 580431: the last round's read overshot a
    # 100 kb budget to 100,349 bp and vcf_out's MAX_SEQ dropped the tail, an ALT-less BND): a walk that reaches it
    # keeps exactly max_len bases of what it walked, the junction-side ones
    assert "one-sided walk: max_len" in str(row["status"]) and int(row["size"]) == 3000, (row["size"], row["status"])
    walk = [l for l in fa.splitlines() if l.startswith(">") and "by=walk" in l]
    seqs = fa.split(walk[0] + "\n")[1].split("\n")[0] if walk else ""
    assert len(walk) == 1 and "len=3000" in walk[0] and seqs == X[:3000], (walk, len(seqs))
    d2 = tmp_path / "pair_budget"; d2.mkdir()
    out2, _ = _run(d2, genome, [("p", "R", A, X[:1500])], reads, extra=("--max-len", "3000"))
    assert int(out2.iloc[0]["size"]) >= 6800, (out2.iloc[0]["size"], out2.iloc[0]["status"])


def _self_reentry_case(rng, side, second=0):
    """An insertion of a 2.5 kb element X between A and A + 1 (the hostblock s1 1099803 shape: a one-sided row whose
    walk crosses the whole insert and walks off into the host at its OWN breakpoint), seen from ONE side only.
    `second` > 0: the carriers also hold a second insertion of that many bases 2 kb into the host past X (hostblock s1:
    the IS_1030 insertion at 1101837, 2 kb past 1099803, in the reads the R walk took)."""
    genome = _seq(rng, 120000)
    A = 50000
    X = _seq(rng, 2500)
    Y = _seq(rng, second) if second else ""
    carrier = genome[:A] + X + genome[A:A + 2000] + Y + genome[A + 2000:]
    if side == "R":
        reads = _tile(carrier, A - 2000, A + len(X) + 1500, step=400, length=8000, tag="s")
        sides = [("p", "R", A, X[:1200])]
    else:
        reads = _tile(carrier, A - 7000, A - 1000, step=400, length=8000, tag="s")
        sides = [("p", "L", A + 1, X[-1200:])]
    return genome, A, X, sides, reads


def test_a_one_sided_walk_re_entering_at_its_own_breakpoint_is_an_insertion_candidate(tmp_path):
    """Decision 2 (shuai, 2026-10-09): a one-sided walk that crosses the whole insertion and walks off into the host
    within reentry_slack of its OWN junction (R: the first host base entered = A + 1; L: the last host base before its
    material = B - 1) is an INS candidate: the walked novel part is the allele, closed through `_closure` (polish,
    describe, rows_from_path by="extension" => closed_by = extension, so the graph's R1 judges it with the sample's
    reads), closure tier reentry_self (round 5's words, "re-entry at its own breakpoint"). Both sides."""
    for side in ("R", "L"):
        d = tmp_path / side; d.mkdir()
        genome, A, X, sides, reads = _self_reentry_case(random.Random(507), side)
        out, fa = _run(d, genome, sides, reads)
        ins = out[out["type"] == "INS"]
        assert len(ins) == 1 and len(out) == 1, (side, out[["type", "start", "size", "status"]])
        r = ins.iloc[0]
        assert abs(int(r["size"]) - len(X)) <= 2 and abs(int(r["start"]) - A) <= 2, (side, r[["start", "size", "status"]])
        assert str(r["closed_by"]) == "extension", r["closed_by"]
        assert "re-entry at its own breakpoint" in str(r["status"]), r["status"]
        from finddel.vcf_out import _closure
        assert _closure(str(r["status"]), "INS", "INS")[0] == "reentry_self", r["status"]
        assert any(l.startswith(">") and "INS" in l and "by=extension" in l for l in fa.splitlines()), fa[:400]


def test_a_one_sided_walk_off_far_on_its_own_host_side_closes_the_replacement(tmp_path):
    """M180 second form (2026-11-04). The R walk crosses X and walks off 20 kb downstream: the carrier haplotype is
    genome[:A] + X + genome[A + 20000:], a replacement of 20 kb by X. Until M180 this was the mirror CONTROL of the
    self re-entry: a walk-off far from its own junction named a far anchor only and the row stayed a one-sided
    breakpoint (the overlap grid's REP 286466-288465 reached refine as a one-sided BND of 9,002 bp). A walk-off on the
    walk's own host side states the haplotype flank | material | host from the landing, so `self_reentry` returns
    (A, landing), `as_pair` writes the REP_PAIR A + 1 .. landing - 1 and `_closure` describes it: REP 50001-70000 with
    X as the material, closed_by extension (the graph decides it on the reads crossing both junctions)."""
    rng = random.Random(508)
    genome = _seq(rng, 120000)
    A = 50000
    X = _seq(rng, 2500)
    carrier = genome[:A] + X + genome[A + 20000:]
    reads = _tile(carrier, A - 2000, A + len(X) + 1500, step=400, length=8000, tag="s")
    out, _ = _run(tmp_path, genome, [("p", "R", A, X[:1200])], reads)
    assert len(out) == 1 and out.iloc[0]["type"] == "REP", out[["type", "start", "size", "status"]]
    row = out.iloc[0]
    assert int(row["start"]) == A + 1 and int(row["end"]) == A + 20000 and int(row["size"]) == 20000, row
    assert abs(int(row["ins_size"]) - len(X)) <= 2, row["ins_size"]
    assert "re-entry on its own side" in str(row["status"]) and "replaces 50001-70000" in str(row["status"]), row["status"]
    assert row["closed_by"] == "extension"


def test_a_walk_off_through_a_second_insertion_still_names_its_host_position(tmp_path):
    """hostblock s1 1099803 itself: the R walk crossed the 2,537 bp IS and walked into the host through the reads of
    a SECOND insertion (IS_1030 at 1101837, AF 0.2). Its host chain (asm20, one chain over 1099803-1104517) carried the
    1,030 bp insertion as a gap, and `walk_off` read mlen / blen = 0.82 as a divergent relative's chromosome (M17's
    tier): no far anchor, no host position, so the walk-off at its own breakpoint closed nothing. A >= 50 bp indel
    inside a chain is another allele's structural difference, not divergence (`RefIndex.host_blocks` identity with
    such indels excluded, the polish's rule): the walk names 50001 and closes as the INS of X."""
    from finddel.pair import RefIndex
    from finddel.extend import walk_off
    d = tmp_path / "cli"; d.mkdir()
    genome, A, X, sides, reads = _self_reentry_case(random.Random(509), "R", second=1030)
    ref = RefIndex(str(_write_ref(tmp_path, genome)))
    Y = _seq(random.Random(9), 1030)
    hit = walk_off(X + genome[A:A + 2000] + Y + genome[A + 2000:A + 7000], "R", ref, "c1")
    assert hit is not None and hit[1] == "c1" and abs(hit[2] - (A + 1)) <= 2 and hit[3] is not None, hit
    out, _ = _run(d, genome, sides, reads)
    ins = out[out["type"] == "INS"]
    assert len(ins) == 1 and abs(int(ins.iloc[0]["size"]) - len(X)) <= 2, out[["type", "start", "size", "status"]]
    assert "re-entry at its own breakpoint" in str(ins.iloc[0]["status"]), ins.iloc[0]["status"]


def _mutate(seq, rate, rng):
    return "".join(rng.choice([b for b in "ACGT" if b != c]) if rng.random() < rate else c for c in seq)


def test_walk_off_divergence_is_substitutions_not_another_alleles_structural_indels(tmp_path):
    """H1 of the OX review (M151 against M17). The 2026-09-20 walk-off tails M17 was built on (108_C 540848, 2678_C
    591585, 4_C 1267078, 928_C 376230, 1230_C 609074, 7623_C 51149) are, measured again column by column against
    their own contigs, the HOST at 0.982-1.000 per aligned base; their quoted 0.67-0.87 identities were mlen / blen
    of chains carrying one to four >= 50 bp indels (108_C 540848: one chain over 551401-632629, 25,787 bp in two
    indels, mlen / blen 0.757, per column 0.997). A host block's identity therefore leaves those indels out and
    still counts substitutions and small indels, a relative's divergence.
    Positive (the real shape): the walk crosses X and enters the host with 0.3 % substitutions, a 1.5 kb insertion and
    a 1 kb deletion: the chain's mlen / blen is below COPY_ID (the first version's identity refused it), the walk
    names its host position. Negative: the same host at 6 % substitutions (a relative, asm20 still chains it with
    MAPQ 60): the walk walks off, and names no host position (M17's tier)."""
    from finddel.pair import RefIndex
    from finddel.extend import walk_off, COPY_ID
    rng = random.Random(511)
    genome = _seq(rng, 120000)
    A = 50000
    X = _seq(rng, 2500)
    ref = RefIndex(str(_write_ref(tmp_path, genome)))

    def walk(rate, seed):
        r = random.Random(seed)
        h = _mutate(genome[A:A + 9000], rate, r)
        return X + h[:2000] + _seq(r, 1500) + h[2000:6000] + h[7000:]
    same = walk(0.003, 7)
    raw = [h.mlen / h.blen for h in ref.scan_idx.map(same) if h.ctg == "c1"]
    assert raw and max(raw) < COPY_ID, raw              # the first version's identity: a "divergent relative"
    hit = walk_off(same, "R", ref, "c1")
    assert hit is not None and abs(hit[2] - (A + 1)) <= 2 and hit[3] is not None, hit
    rel = walk(0.06, 7)
    blocks = ref.host_blocks(rel, "c1")
    assert blocks and max(b[6] for b in blocks) < COPY_ID, blocks
    hit = walk_off(rel, "R", ref, "c1")
    assert hit is not None and hit[3] is None, hit


def test_a_self_re_entry_over_an_unproven_copy_of_itself_is_no_closure_m57(tmp_path):
    """Review M1(a): the self re-entry closure is judged by M57 like every other closure (`extend_insertion._reentry`,
    `rejoin_walks`). A one-sided R walk that went round a 2.5 kb element three times (circle reads, or a tandem array
    longer than the reads) and then walked off into the host at its own breakpoint holds the element three times;
    no read spans the 7.5 kb of copies with host on both sides, so the copy number is unproven and the walk closes
    nothing (`self_reentry` returns None with the reason). The same walk holding the element once closes."""
    from finddel.pair import RefIndex
    from finddel.extend import ExtendResult, self_reentry
    rng = random.Random(521)
    genome = _seq(rng, 120000)
    A = 50000
    E = _seq(rng, 2500)
    ref = RefIndex(str(_write_ref(tmp_path, genome)))
    carrier = genome[:A] + E * 3 + genome[A:]
    pool = _tile(carrier, A - 3000, A + 9000, step=400, length=6000, tag="s")    # reads shorter than the copies + flanks

    def walked(tail):
        res = ExtendResult(tail, "", 6, "enters_reference@c1:%d" % (A + 1))
        res.one_sided = "R"
        res.reentry_at["R"] = ("c1", A + 1)
        return res
    why = []
    assert self_reentry(walked(E * 3), "R", A, "c1", pool, ref, why=why) is None
    assert why and "M57" in why[0], why
    single = _tile(genome[:A] + E + genome[A:], A - 3000, A + 4000, step=400, length=6000, tag="t")
    assert self_reentry(walked(E), "R", A, "c1", single, ref) == (A, A + 1)


def test_a_walk_off_far_on_the_host_side_closes_a_replacement_m180(tmp_path):
    """M180 second form (2026-11-04, the overlap grid's REP 286466-288465): a one-sided R walk from junction A carries
    its material and walks off into the host 2,001 bp past A. Before, only a landing within REENTRY_SLACK of A + 1 was
    a self re-entry (an insertion) and a far landing named a far anchor only, so the replacement allele reached refine
    as a one-sided BND of the right length. Now the landing on the walk's own host side is the replacement
    A + 1 .. landing - 1 -> material, (A, landing) for `as_pair`; a landing on the wrong side (before A for an R walk)
    is no re-entry; M57 still judges the material."""
    from finddel.pair import RefIndex
    from finddel.extend import ExtendResult, self_reentry
    rng = random.Random(523)
    genome = _seq(rng, 120000)
    A = 50000
    E = _seq(rng, 3000)
    ref = RefIndex(str(_write_ref(tmp_path, genome)))
    carrier = genome[:A] + E + genome[A + 2000:]                     # 2,000 host bases replaced by E
    pool = _tile(carrier, A - 3000, A + 6000, step=400, length=6000, tag="s")

    def walked(tail, landing):
        res = ExtendResult(tail, "", 6, "enters_reference@c1:%d" % landing)
        res.one_sided = "R"
        res.reentry_at["R"] = ("c1", landing)
        return res
    assert self_reentry(walked(E, A + 2001), "R", A, "c1", pool, ref) == (A, A + 2001)
    assert self_reentry(walked(E, A + 1), "R", A, "c1", pool, ref) == (A, A + 1)        # the insertion form, unchanged
    assert self_reentry(walked(E, A - 2001), "R", A, "c1", pool, ref) is None          # wrong side: no re-entry
    # (a) material holding the host between the junction and the landing walked THROUGH an embedded host block
    # (stress_cpr s2 202623: IS, 878 bp of host, part of the next element, "landing" past it): no replacement
    why = []
    tail_a = E + genome[A:A + 878] + _seq(rng, 500)
    assert self_reentry(walked(tail_a, A + 879 + 500), "R", A, "c1", pool, ref, why=why) is None
    assert why and "embedded host block" in why[0], why
    # (b) material that --ref holds elsewhere (a host-derived element, one placement = its source) meets the host at
    # every insertion site, so its landing is not this walk's (M145; repeat_arena rel12 519128: 10 kb of a 24 kb
    # host-derived element, entering the host at the insertion site 178 kb away)
    genome2 = genome[:90000] + E + genome[90000:]                   # E is reference sequence from elsewhere (one placement)
    (tmp_path / "two").mkdir()
    ref2 = RefIndex(str(_write_ref(tmp_path / "two", genome2)))
    why = []
    assert self_reentry(walked(E, A + 2001), "R", A, "c1", pool, ref2, why=why) is None
    assert why and "M145" in why[0], why
    # (c) a material longer than the reads whose end other reads hold and continue into another host (the element
    # followed by the host 30 kb away, as a relative genome carrying the element elsewhere would): no read holds the
    # whole walk, and the landing is contested (review M2's test over every contig); alone, the same walk stands
    E9 = _seq(rng, 9000)
    pool9 = _tile(genome[:A] + E9 + genome[A + 2000:], A - 3000, A + 12000, step=400, length=6000, tag="n")
    assert self_reentry(walked(E9, A + 2001), "R", A, "c1", pool9, ref) == (A, A + 2001)
    other = _tile(genome[:A] + E9 + genome[A + 30000:], A - 3000, A + 12000, step=400, length=6000, tag="o")
    both = dict(pool9); both.update(other)
    why = []
    assert self_reentry(walked(E9, A + 2001), "R", A, "c1", both, ref, why=why) is None
    assert why and "contested" in why[0], why


def _two_site_case(rng, far_junctions=True):
    """One novel element N (5 kb, longer than the 3 kb reads) inserted at TWO sites of the contig, A and B - 1, 60 kb
    apart; A is seen from its R side only, B from its L side only (one-sided rows). No read spans N, so the walk from A
    crosses N by overlaps and at N's end may continue with a read of the OTHER site into the host at B, and the walk
    from B may continue into the host at A: two walks naming each other's junction (the M72 / M77 shape, review M2)."""
    g = _seq(rng, 200000)
    A, B = 50000, 110001
    N = _seq(rng, 5000)
    at_a = g[:A] + N + g[A:]
    at_b = g[:B - 1] + N + g[B - 1:]
    # far_junctions False: no read of A's site reaches past N into A + 1 (reads start <= A + |N| - 3000) and no read of
    # B's site holds the flank before B - 1 (reads start at N's start)
    hi = A + len(N) + 9000 if far_junctions else A + len(N) - 3000 + 1
    reads = _tile(at_a, A - 9000, hi, step=300, length=3000, tag="a")
    reads.update(_tile(at_b, (B - 1 - 9000) if far_junctions else (B - 1), B - 1 + len(N) + 9000, step=300, length=3000, tag="b"))
    return g, A, B, N, reads


def test_two_insertions_of_one_element_are_no_replacement_by_walk_off_names_m2(tmp_path):
    """Review M2: the walk-off-named pairing (part B) and the self re-entry rest on the position a walk-off names. At
    N's end the reads offered to the R walk from A continue into the host at A + 1 (A's own insertion) AND at B (B's):
    the element is at two loci, and which one the walk took was its read choice, not evidence. Unguarded, both walks
    named each other and closed as reentry_both: a 60 kb REP A+1..B-1 with N as insert, two clips and no read crossing
    either flank to the other. A walk-off names a host position only when no read holding the walk's end continues
    into the host elsewhere, or a read holding the whole walk from its junction's flank enters the host there
    (`contested_entry`): here neither walk names anything, so no pair and no self closure; both stay one-sided with
    the contest in STATUS."""
    g, A, B, N, reads = _two_site_case(random.Random(531))
    out, _ = _run(tmp_path, g, [("r", "R", A, N[:1500]), ("l", "L", B, N[-1500:])], reads)
    assert set(out["type"]) == {"CLIP_R_ONLY", "CLIP_L_ONLY"} and len(out) == 2, out[["type", "start", "end", "status"]]
    assert out["status"].astype(str).str.contains("contested").all(), out["status"].tolist()
    # control: without the reads of A's L junction and B's R junction nothing continues N elsewhere; the reads then
    # say one molecule [A flank][N][B flank], and the named walks close it as the replacement
    ctl = tmp_path / "control"; ctl.mkdir()
    g, A, B, N, reads = _two_site_case(random.Random(531), far_junctions=False)
    out, _ = _run(ctl, g, [("r", "R", A, N[:1500]), ("l", "L", B, N[-1500:])], reads)
    assert (out["type"] == "REP").sum() == 1 and len(out) == 1, out[["type", "start", "end", "status"]]


def test_a_walk_off_named_by_a_read_spanning_the_walk_is_not_contested(tmp_path):
    """The positive side of the contest: an IS-like element E (2.5 kb) inserted at A and also at a second site S; the
    reads (8 kb) span E with host on both sides. The R walk from A crosses E and enters the host at A + 1; reads of S's
    copy continue E into the host at S (a contest), but the walk's own reads hold the junction's flank, all of E and
    the host at A + 1: one molecule proves the entry and the self re-entry closes as the INS of E."""
    rng = random.Random(532)
    g = _seq(rng, 200000)
    A, S = 50000, 120000
    E = _seq(rng, 2500)
    at_a = g[:A] + E + g[A:]
    at_s = g[:S] + E + g[S:]
    reads = _tile(at_a, A - 2000, A + len(E) + 1500, step=400, length=8000, tag="a")
    reads.update(_tile(at_s, S - 6000, S + len(E) + 1500, step=400, length=8000, tag="s"))
    out, _ = _run(tmp_path, g, [("p", "R", A, E[:1200])], reads)
    ins = out[out["type"] == "INS"]
    assert len(ins) == 1 and abs(int(ins.iloc[0]["size"]) - len(E)) <= 2, out[["type", "start", "size", "status"]]


def test_one_walk_naming_the_others_junction_closes_nothing_by_itself():
    """Review M2, the closure rule pinned: `rejoin_walks` treats two one-sided walks as landings only when BOTH walked
    off at the other's junction; one walk naming the other (the L walk names nothing) falls back to the overlap test,
    and walks that do not overlap close nothing."""
    from finddel.extend import ExtendResult, rejoin_walks
    rng = random.Random(533)
    r = ExtendResult(_seq(rng, 3000), "", 5, "enters_reference@c1:80001"); r.one_sided = "R"
    l = ExtendResult("", _seq(rng, 3000), 5, "no_growth"); l.one_sided = "L"
    r.reentry_at["R"] = ("c1", 80001)
    why = []
    assert rejoin_walks(r, l, {}, contig="c1", junctions=(50000, 80001), why=why) is None and why == ["the walks do not overlap"], why
    l.reentry_at["L"] = ("c1", 50000)
    why = []
    assert rejoin_walks(r, l, {}, contig="c1", junctions=(50000, 80001), why=why) is None and "disagree" in why[0], why


def test_a_braked_pair_walk_offered_to_the_pairing_is_refused():
    """Review M6: a pair row's open side reaches part B as `side_view(res, side)`; a walk the high-copy brake stopped
    keeps that verdict through the view, and `rejoin_walks` refuses it instead of pairing it by overlap when the
    reads do not prove the meeting (round 28: here the stopped side has no measured host carrier)."""
    from finddel.extend import ExtendResult, side_view, rejoin_walks
    rng = random.Random(541)
    X = _seq(rng, 6000)
    pair = ExtendResult(X[:4000], X[-4000:], 7, "shared_sequence(R)")
    pair.braked["R"] = (1670, 18, 10)
    v = side_view(pair, "R")
    assert v.braked == {"R": (1670, 18, 10)} and v.seed_r == X[:4000] and v.seed_l == "" and v.one_sided == "R"
    l = ExtendResult("", X[-4000:], 5, "no_growth"); l.one_sided = "L"
    why = []
    assert rejoin_walks(v, l, {}, contig="c1", junctions=(50000, 50001), why=why) is None, why
    assert "brake" in why[0], why
    del pair.braked["R"]
    assert rejoin_walks(side_view(pair, "R"), l, {}, contig="c1", junctions=(50000, 50001)) is not None


def test_both_sides_of_one_insertion_walked_one_sided_give_one_record(tmp_path):
    """Review M6: an insertion seen only as two one-sided rows, R at A and L at A + 1, whose walks both cross X and
    walk off at the other's junction. Part B pairs them (reentry_both); neither is then self-closed, so the site is
    ONE INS of X, not two records of one event (the self re-entry runs only on sides no pair took)."""
    rng = random.Random(542)
    genome = _seq(rng, 120000)
    A = 50000
    X = _seq(rng, 2500)
    carrier = genome[:A] + X + genome[A:]
    reads = _tile(carrier, A - 7000, A + len(X) + 1500, step=400, length=8000, tag="s")
    out, _ = _run(tmp_path, genome, [("r", "R", A, X[:1200]), ("l", "L", A + 1, X[-1200:])], reads)
    ins = out[out["type"] == "INS"]
    assert len(ins) == 1 and len(out) == 1, out[["type", "start", "size", "status"]]
    assert abs(int(ins.iloc[0]["size"]) - len(X)) <= 2 and "paired by walks" in str(ins.iloc[0]["status"]), ins.iloc[0]["status"]


def _revcomp(s):
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def test_two_walks_into_an_inversion_name_no_replacement_d1(tmp_path):
    """Ladder D1 (grid_v4 main_af0.3_d10_s10 746205-754204, main_af0.1_d20_s4 367609-375608): an 8 kb inversion
    A+1..B-1 seen as two one-sided clips. Each clip tail IS the inverted segment, so the R walk at A walks off into the
    host at once on the MINUS strand ending at B - 1, and the L walk at B on the minus strand beginning at A + 1. Both
    walk-offs 'named' the other junction (`reentry_at` carried no strand), the two 0 bp walks 'agreed' and part B
    closed REP A..B with an empty insert (a mistyped record; at s4 the rows the inversion linker needed were consumed).
    A re-entry continues the reference past the partner on the plus strand (the landing test of a pair walk); a
    minus-strand walk-off is an inversion junction: the far anchor keeps its '-' strand for the inversion machinery,
    but it names no re-entry and no partner. Both rows stay one-sided."""
    rng = random.Random(551)
    genome = _seq(rng, 150000)
    A, B = 60000, 68001
    seg = genome[A:B - 1]
    carrier = genome[:A] + _revcomp(seg) + genome[B - 1:]
    reads = _tile(carrier, A - 7000, B + 1000, step=400, length=8000, tag="v")
    sides = [("r", "R", A, carrier[A:A + 1500]), ("l", "L", B, carrier[B - 1 - 1500:B - 1])]
    out, _ = _run(tmp_path, genome, sides, reads)
    assert not out["type"].isin(["REP", "REP_PAIR", "INS", "INS_PAIR", "DEL"]).any(), out[["type", "start", "end", "status"]]
    assert set(out["type"]) == {"CLIP_R_ONLY", "CLIP_L_ONLY"}, out[["type", "start", "status"]]
    for _, r in out.iterrows():
        assert str(r["far_anchor"]).endswith(":-"), (r["type"], r["far_anchor"], r["status"])


def test_a_pair_walk_entering_an_inversion_does_not_land_at_its_partner_d1(tmp_path):
    """D1 on a pair walk (`extend_insertion`'s own landing): an R walk at A whose material is the inverted segment of
    A+1..B-1 walks off on the minus strand ending at the partner B; `walk_off` reports the strand, and only a plus-strand
    walk-off lands. The walk stops (enters_reference) with its far anchor on '-', no landing, no re-entry position."""
    from finddel.extend import extend_insertion, walk_off
    from finddel.pair import RefIndex
    rng = random.Random(552)
    genome = _seq(rng, 150000)
    A, B = 60000, 68001
    carrier = genome[:A] + _revcomp(genome[A:B - 1]) + genome[B - 1:]
    ref = RefIndex(str(_write_ref(tmp_path, genome)))
    hit = walk_off(carrier[A:A + 7000], "R", ref, "c1")
    assert hit is not None and hit[4] == "-" and abs(hit[2] - (B - 1)) <= 2, hit
    X = _seq(rng, 600)
    pool = _tile(X + carrier[A:], 0, 4000, step=400, length=8000, tag="p")
    res = extend_insertion(X, _seq(rng, 600), pool, max_rounds=5, min_ext=100, ref=ref, contig="c1", a_pos=A,
                           b_pos=B, depth_ratio=0)
    assert not res.landed and "R" not in res.reentry_at, (res.status, res.landed, res.reentry_at)
    assert res.far_anchor.get("R") and res.far_anchor["R"][3] == "-", res.far_anchor


def test_a_one_sided_walk_over_its_budget_keeps_exactly_the_budget_both_sides():
    """The budget on the product, at the walk itself: a one-sided walk whose last round's read carries it past
    max_len is cut to max_len bases, the ones next to its junction (R: the first; L: the last), status max_len."""
    from finddel.extend import extend_insertion
    rng = random.Random(571)
    X = _seq(rng, 12000)
    for side in ("R", "L"):
        pool = {f"x{k}": X[st:st + 4000] for k, st in enumerate(range(0, 9000, 1200))}
        if side == "R":
            res = extend_insertion(X[:1500], "", pool, max_rounds=20, min_ext=100, max_len=5000, depth_ratio=0, one_sided="R")
            assert res.status == "max_len" and res.seed_r == X[:5000], (res.status, len(res.seed_r))
        else:
            res = extend_insertion("", X[-1500:], pool, max_rounds=20, min_ext=100, max_len=5000, depth_ratio=0, one_sided="L")
            assert res.status == "max_len" and res.seed_l == X[-5000:], (res.status, len(res.seed_l))


def test_a_self_re_entry_through_another_alleles_material_is_unproven_m145(tmp_path):
    """Real panel 2678_C 227230 (OXr_2678C_three_sites.md, site 1): a 3-read CLIP_R_ONLY row at A whose own reads hold
    its material O and the first part of a body Bd; the body is ALSO the insert of another allele of the same site (an
    exact INS at A + 2: [N][Bd], 44 reads in 2678_C). The walk crosses O, enters Bd on its own reads, is carried on by
    the other allele's reads to Bd's end and walks off into the host 2 bp past its junction: a self re-entry closure
    (REP 227230-227232 INSLEN 6,237 PASS on the branch), although nothing of this molecule reaches the right side.
    The walked part beyond the row's own seed shares >= 300 bp with the material of another allele of its site, so
    the reads that carried the walk from there are that allele's (M145's rule at one site): no closure; the row stays
    a one-sided breakpoint, its tail cut where the shared material begins, the refusal named."""
    from finddel.vcf_out import _seq_id
    rng = random.Random(581)
    genome = _seq(rng, 120000)
    A = 50000
    O, Bd, N = _seq(rng, 2000), _seq(rng, 4000), _seq(rng, 1500)
    own = genome[:A] + O + Bd
    other = genome[:A + 2] + N + Bd + genome[A + 2:]
    reads = _tile(own, A - 1500, A + len(O) - 400, step=250, length=3000, tag="o")       # end <= 1.6 kb into Bd
    reads.update(_tile(other, A - 4000, A + 2 + len(N) + len(Bd) + 6500, step=250, length=3000, tag="b"))
    ex = dict(contig="c1", start=A + 2, end=A + 2, type="INS", size=len(N + Bd), ins_size=len(N + Bd), support=44,
              support_l=22, support_r=22, edge=0, id_median=0.999, id_min=0.998, id_max=1.0, reads="b0,b1",
              status="junction_consensus", paired_by="", shared_free="", site_id="", allele="", anchoring="two_sided",
              alt_seq=_seq_id(N + Bd))
    fx = f">c1:{A + 2}-{A + 2} INS ins_size={len(N + Bd)} del_size=0 reads=44 by=junction_consensus\n{N + Bd}\n"
    out, fa = _run(tmp_path, genome, [("p", "R", A, O[:1200])], reads, rows_extra=[ex], fasta_extra=fx)
    row = out[(out["start"] == A) & (out["type"] == "CLIP_R_ONLY")]
    assert len(row) == 1, out[["type", "start", "end", "size", "status"]]
    st = str(row.iloc[0]["status"])
    assert "material of another allele" in st and "M145" in st, st
    assert not ((out["type"].isin(["INS", "REP"])) & (out["start"].between(A - 2, A + 1))).any(), out[["type", "start", "status"]]
    assert len(O) - 50 <= int(row.iloc[0]["size"]) <= len(O) + 50, (row.iloc[0]["size"], st)


def test_a_self_re_entry_through_its_own_alleles_material_still_closes_m157(tmp_path):
    """M157's control (grid_v4 long_af1.0_d30_s1 741326, the quick tier of 0eb9f6d): one-sided rows of the SAME
    insertion as a pair / exact row of the site walk through that row's material because it is their own; the part
    their own reads carry (the seed) is that row's material too, so the walk is a view of the same allele, not a switch
    into another molecule's reads: the self re-entry closes (a duplicate the graph folds), as before M157."""
    from finddel.vcf_out import _seq_id
    rng = random.Random(582)
    genome = _seq(rng, 120000)
    A = 50000
    M = _seq(rng, 3500)
    carrier = genome[:A] + M + genome[A:]
    reads = _tile(carrier, A - 2000, A + len(M) + 6500, step=250, length=3000, tag="s")
    ex = dict(contig="c1", start=A, end=A, type="INS", size=len(M), ins_size=len(M), support=20, support_l=10,
              support_r=10, edge=0, id_median=0.999, id_min=0.998, id_max=1.0, reads="s0,s1", status="junction_consensus",
              paired_by="", shared_free="", site_id="", allele="", anchoring="two_sided", alt_seq=_seq_id(M))
    fx = f">c1:{A}-{A} INS ins_size={len(M)} del_size=0 reads=20 by=junction_consensus\n{M}\n"
    out, _ = _run(tmp_path, genome, [("p", "R", A, M[:1200])], reads, rows_extra=[ex], fasta_extra=fx)
    st = " | ".join(out["status"].astype(str))
    assert "material of another allele" not in st, st
    assert out["status"].astype(str).str.contains("re-entry at its own breakpoint").any(), out[["type", "start", "status"]]


def _block_in_insert_case(rng, control=False):
    """M217's architecture (iso_pair kpn ERR10854400_1_C 3305189, 2026-12-05): an insertion at Y whose insert is
    [Ab novel][S' = a 97 % copy of host block S, ending at host L][K novel] and nothing of it else in the host. Reads
    from the insert's end hold S' + K + the flank after Y: aligned to the host they are S at L, K unaligned, the flank
    from Y + 1, a "REP" L+1..Y of K (big-events' row; here given). `control`: the REP is a real second allele, the
    replacement haplotype host ..L + K + host Y+1.., whose reads cross L from the host left of S."""
    genome = _seq(rng, 260000)
    Sb, L, Y = 99000, 100000, 200000             # S = host Sb+1..L (1-based), 1 kb
    Ab, K = _seq(rng, 9000), _seq(rng, 4000)
    Sp = _mutate(genome[Sb:L], 0.03, rng)
    insert = Ab + Sp + K
    carrier = genome[:Y] + insert + genome[Y:]
    reads = _tile(carrier, Y - 2000, Y + len(insert) + 1500, step=400, length=8000, tag="s")
    # the REP row's reads: the carrier's reads holding S' | K (from the insert's end)
    jx = Y + len(Ab) + len(Sp)                                    # carrier index of K's first base
    rep_reads = [k for k, st in zip(reads, range(Y - 2000, Y + len(insert) + 1500, 400)) if st + 300 < jx - 300 and st + 8000 > jx + 300]
    if control:
        repl = genome[:L] + K + genome[Y:]
        cr = _tile(repl, L - 7000, L - 300, step=400, length=8000, tag="r")      # cross L from the host left of S
        reads.update(cr)
        rep_reads = sorted(cr)
    return genome, L, Y, insert, K, reads, rep_reads


def _block_in_insert_rep(L, Y, K, rep_reads):
    from finddel.vcf_out import _seq_id
    ex = dict(contig="c1", start=L + 1, end=Y, type="REP", size=Y - L, ins_size=len(K), support=len(rep_reads),
              support_l=len(rep_reads), support_r=len(rep_reads), edge=0, id_median=0.999, id_min=0.998, id_max=1.0,
              reads=",".join(rep_reads), status="junction_consensus", paired_by="", shared_free="", site_id="", allele="",
              anchoring="two_sided", alt_seq=_seq_id(K), junction_r=L, junction_l=Y + 1)
    fx = f">c1:{L + 1}-{Y} REP ins_size={len(K)} del_size={Y - L} reads={len(rep_reads)} by=junction_consensus\n{K}\n"
    return ex, fx


def test_a_walk_through_a_rows_material_whose_reads_all_lie_on_the_walk_closes_m217(tmp_path):
    """M217 (kpn ERR10854400_1_C 3305189, 63.5 kb insertion printed as a BND beside a false REP 3115538-3305189): the
    one-sided R walk from Y crosses the whole insert and walks off at Y + 1. Its part beyond the seed runs through K,
    the material of the site's REP row, and M157 cut it there ("the material of another allele"). But every read of
    that REP lies on the walk's molecule end to end (host ..Y + insert + host Y+1..): the REP's junctions are the
    insert's internal junction S'|K and its target junction, the row has no read of its own. The walk closes (a self
    re-entry INS of the whole insert); M157's refusal is not given."""
    genome, L, Y, insert, K, reads, rep_reads = _block_in_insert_case(random.Random(2171))
    assert len(rep_reads) >= 3
    ex, fx = _block_in_insert_rep(L, Y, K, rep_reads)
    out, _ = _run(tmp_path, genome, [("p", "R", Y, insert[:1200])], reads, rows_extra=[ex], fasta_extra=fx)
    st = " | ".join(out["status"].astype(str))
    assert "material of another allele" not in st, st
    ins = out[(out["type"] == "INS") & (out["start"].between(Y - 2, Y + 2))]
    assert len(ins) == 1 and abs(int(ins.iloc[0]["size"]) - len(insert)) <= 2, out[["type", "start", "size", "status"]]
    assert "re-entry at its own breakpoint" in str(ins.iloc[0]["status"]), ins.iloc[0]["status"]


def test_a_walk_through_a_real_replacement_alleles_material_is_still_cut_m217_control(tmp_path):
    """M217's control: the same insertion, and at the site a REAL replacement allele host ..L + K + host Y+1.. whose
    reads cross L from the host left of the block S. Those reads do not lie on the insertion's molecule (the molecule
    holds the novel Ab before S', not the host before S): the REP has reads of its own, and the walk through K is
    refused by M157 as before."""
    genome, L, Y, insert, K, reads, rep_reads = _block_in_insert_case(random.Random(2171), control=True)
    ex, fx = _block_in_insert_rep(L, Y, K, rep_reads)
    out, _ = _run(tmp_path, genome, [("p", "R", Y, insert[:1200])], reads, rows_extra=[ex], fasta_extra=fx)
    row = out[(out["start"] == Y) & (out["type"] == "CLIP_R_ONLY")]
    assert len(row) == 1, out[["type", "start", "end", "size", "status"]]
    assert "material of another allele" in str(row.iloc[0]["status"]), row.iloc[0]["status"]


def test_two_walks_overlapping_in_a_rows_material_whose_reads_lie_on_the_joined_molecule_pair_m217(tmp_path):
    """M217 at the pairing of walked sides (M157's overlap test): the same insertion seen from both of its one-sided
    rows, each walk shorter than the insert (--max-len), so they meet inside it; their overlap holds K, the material
    of the site's REP row, and M157 refused the pair. Every read of that REP lies on the joined molecule (host ..Y +
    joined allele + host Y+1..): the pair closes into one insertion. The control (a real replacement allele beside
    it, reads crossing L from the host before S) keeps the refusal."""
    for control in (False, True):
        d = tmp_path / ("ctl" if control else "m217"); d.mkdir()
        genome, L, Y, insert, K, reads, rep_reads = _block_in_insert_case(random.Random(2171), control=control)
        ex, fx = _block_in_insert_rep(L, Y, K, rep_reads)
        out, _ = _run(d, genome, [("p", "R", Y, insert[:1200]), ("q", "L", Y + 1, insert[-1200:])], reads,
                      extra=("--max-len", "12000"), rows_extra=[ex], fasta_extra=fx)
        st = " | ".join(out["status"].astype(str))
        ins = out[(out["type"] == "INS") & (out["start"].between(Y - 2, Y + 2))]
        if control:
            assert "inside the material of REP" in st and not len(ins), out[["type", "start", "size", "status"]]
        else:
            assert "inside the material of" not in st, st
            assert len(ins) == 1 and abs(int(ins.iloc[0]["size"]) - len(insert)) <= 2, out[["type", "start", "size", "status"]]


def test_reads_on_molecule_fit_end_to_end_only_m217():
    """The read test of M217 (`haplotype.reads_on_molecule`): a read cut from the molecule fits (either strand, read
    errors at 1 %); a read running past the molecule's host flank fits (the flank is finite); a read that continues
    into host the molecule does not hold, or carries a 200 bp insertion the molecule lacks, does not; a read without
    the given material is not tested."""
    from finddel.haplotype import reads_on_molecule, revcomp
    rng = random.Random(2172)
    host = _seq(rng, 40000)
    ins = _seq(rng, 6000)
    mol = host[10000:20000] + ins + host[20000:30000]                # the insertion's molecule, 10 kb flanks
    reads = {
        "on": _mutate(mol[8000:16000], 0.01, rng),
        "on_minus": revcomp(mol[12000:19000]),
        "past_end": host[25000:33000],                               # runs past the molecule's right flank end
        "other_host": _seq(rng, 3000) + mol[11000:14000],           # another sequence, then the insert
        "left_host": host[5000:10000] + ins[:3000],                  # host before the flank, but not the flank: leaves it
        "big_indel": mol[9000:12000] + _seq(rng, 200) + mol[12000:15000],
        "no_material": mol[1000:7000],
    }
    fit, tested = reads_on_molecule(reads, mol, materials=(ins,))
    assert tested == set(reads) - {"no_material", "past_end"}, tested
    assert set(fit) == {"on", "on_minus"}, fit
    fit2, tested2 = reads_on_molecule(reads, mol)
    assert set(fit2) == {"on", "on_minus", "past_end", "no_material"}, fit2
    assert tested2 == set(reads)


def test_a_brake_stopped_one_sided_walk_whose_tip_is_host_is_a_walk_off_m159(tmp_path):
    """stress_hostblock s3 710290 (ladder full_7831aa5, 2026-10-10): the insertion [host block 1029926-1038659][novel
    1,503] at 710290, AF 0.10. The one-sided R walk from the block's source copy (CLIP_R_ONLY at 1038659, tail = novel)
    crosses the novel part in round 1 and walks on into the host at 710291; the high-copy brake stops it in round 4
    (72x of host reads over the brake window against 3-5 carriers) BEFORE a `walk_off` tip length (5 kb) of host was
    walked, and a stopped side was frozen ("nothing new to test"), so the tail kept 3,504 bp of host and the M95 bridge
    of the two one-sided tails (suffix of one = prefix of the other, both novel) failed: a 319,635 bp false DEL beside
    two BNDs instead of the insertion. The brake's verdict is about the window it measured; a host chain over that
    window is a walk-off at that chain (M159): the tail is cut to its material, the host entered is the far anchor."""
    rng = random.Random(159)
    genome = _seq(rng, 120000)
    Y, s, e = 20000, 80000, 88734                      # [s, e] (8,735 bp) + novel pasted after Y, upstream of the block
    block = genome[s - 1:e]
    novel = _seq(rng, 1500)
    carrier = genome[:Y] + block + novel + genome[Y:]
    j_c = Y + len(block)                               # carrier coordinate of the block's last base
    reads = _tile(carrier, j_c - 2600, j_c + 1200, step=600, length=3000, tag="s")     # ~5x over the junction
    # the host at Y + 1 at ~70x, one read per start, lengths 2,500 / 3,500 / 5,000 in turn: the brake window is the
    # pool's 25th-percentile length (2,500), the reads cover it with an overhang, and the longest-overlap choice grows
    # the walk by 1-2 kb a round, so the brake trips with ~3.5 kb of host walked, under `walk_off`'s 5 kb tip
    for k, st in enumerate(range(Y - 2900, Y + 6000, 50)):
        reads[f"h{k}"] = genome[st:st + (2500, 3500, 5000)[k % 3]]
    out, fa = _run(tmp_path, genome, [("p", "R", e, novel[:1300])], reads, extra=["--depth-ratio", "2"])
    assert len(out) == 1 and out.iloc[0]["type"] == "CLIP_R_ONLY", out[["type", "start", "size", "status"]]
    row = out.iloc[0]
    st = str(row["status"])
    assert "enters_reference@c1:" in st and "high-copy brake" in st, st
    far = str(row["far_anchor"])
    assert far.startswith("c1:"), far
    assert abs(int(far.split(":")[1].split("-")[0]) - (Y + 1)) <= 50, far
    assert abs(int(row["ins_size"]) - len(novel)) <= 50, (row["ins_size"], st)
    tail = [ln for ln in fa.split("\n") if ln and not ln.startswith(">")]
    assert tail and abs(len(tail[0]) - len(novel)) <= 50 and tail[0][:1000] == novel[:1000], len(tail[0])


def test_walk_off_without_a_contig_names_any_contig_of_the_reference(tmp_path):
    """2026-11-15 (finddel/seedwalk.py): a walk that started from a seed has no contig of its own; its tip inside ANY
    contig of the reference is where it has arrived. With a contig named, only that contig counts (unchanged)."""
    import pysam
    from finddel.pair import RefIndex
    from finddel.extend import walk_off
    rng = random.Random(611)
    g1, g2, X = _seq(rng, 40000), _seq(rng, 40000), _seq(rng, 6000)
    fa = tmp_path / "two.fa"
    fa.write_text(f">c1\n{g1}\n>c2\n{g2}\n")
    pysam.faidx(str(fa))
    ref = RefIndex(str(fa))
    walk = X + g2[12000:19000]                       # 6 kb of novel sequence, then 7 kb of contig c2
    hit = walk_off(walk, "R", ref, None)
    assert hit is not None and hit[1] == "c2" and abs(hit[0] - len(X)) <= 2 and abs(hit[2] - 12001) <= 2 and hit[4] == "+", hit
    assert walk_off(walk, "R", ref, "c1") is None    # the contig named: another contig is not this walk's host
    assert walk_off(walk, "R", ref, "c2")[1] == "c2"
    left = g1[3000:10000] + X                        # an L walk: contig c1 first, then the walk's material
    hit = walk_off(left, "L", ref, None)
    assert hit is not None and hit[1] == "c1" and abs(hit[0] - len(X)) <= 2 and abs(hit[2] - 10000) <= 2, hit
    assert walk_off(X + _seq(rng, 7000), "R", ref, None) is None
