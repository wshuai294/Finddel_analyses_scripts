"""The mask of a walk's seed (Nanopore R10.4.1). big-events writes the seed of a walk, the consensus PARTIAL tail of a
haplotype's reads (very often one or two reads), to a FASTA as plain text: the mask is dropped at that stage boundary
and a plain str is all confident, so every error of the seed's read counted at the both-confident columns of the walk
bars (kpn AF8_1_C:2291118, pair_bd61304 a = 1.0: 0.9896 over "4,232 both-confident" columns, 0.9979 with the mask).
`confseq.mask_from_reads` rebuilds the mask from the row's own tails; `finddel extend` calls it for every seed it reads
from `--seeds-fasta` on a platform with `confident_q`."""
import os
import random

import numpy as np
import pytest

from finddel import confseq, platform
from finddel.bridge import walk_agrees
from finddel.confseq import ConfSeq, is_masked, mask_from_reads, mask_of

PRESET = platform.PROFILES["ont"].map_preset


@pytest.fixture(autouse=True)
def _restore():
    before, env = platform.active().name, os.environ.get("FINDDEL_PLATFORM")
    try:
        yield
    finally:
        platform.set_active(before)
        if env is None:
            os.environ.pop("FINDDEL_PLATFORM", None)
        else:
            os.environ["FINDDEL_PLATFORM"] = env


def _rand(n, rng):
    return "".join(rng.choice("ACGT") for _ in range(n))


def _noisy(seq, rng, rate):
    """`seq` with substitutions at `rate`, as a ConfSeq whose wrong bases (and as many right ones) are unconfident."""
    out, mask = list(seq), np.ones(len(seq), dtype=bool)
    for i in range(len(seq)):
        if rng.random() < rate:
            out[i] = rng.choice([b for b in "ACGT" if b != seq[i]])
            mask[i] = False
        elif rng.random() < rate:
            mask[i] = False
    return ConfSeq("".join(out), mask)


def test_one_read_gives_the_seed_that_reads_mask():
    rng = random.Random(1)
    read = _noisy(_rand(4000, rng), rng, 0.02)
    seed = mask_from_reads(str(read), [read], preset=PRESET)
    assert isinstance(seed, ConfSeq) and str(seed) == str(read)
    assert (mask_of(seed) == mask_of(read)).all()


def test_a_base_is_confident_where_one_read_confirms_it_confidently():
    rng = random.Random(2)
    truth = _rand(3000, rng)
    a, b = _noisy(truth, rng, 0.02), _noisy(truth, rng, 0.02)
    seed = mask_from_reads(truth, [a, b], preset=PRESET)       # the consensus of the two happens to be the truth
    ta, tb = np.frombuffer(str(a).encode(), dtype="S1"), np.frombuffer(str(b).encode(), dtype="S1")
    tt = np.frombuffer(truth.encode(), dtype="S1")
    want = ((ta == tt) & mask_of(a)) | ((tb == tt) & mask_of(b))
    assert (mask_of(seed) == want).all()
    assert not mask_of(seed).all() and mask_of(seed).mean() > 0.99      # only where both reads were unsure


def test_a_base_no_read_confirms_is_unconfident_and_offsets_follow_the_alignment():
    rng = random.Random(3)
    truth = _rand(3000, rng)
    read = ConfSeq(truth[40:2500])                  # all confident, covers columns 40..2499 only
    seed = mask_from_reads(truth, [read], preset=PRESET)
    m = mask_of(seed)
    assert m[40:2500].all() and not m[:40].any() and not m[2500:].any()
    wrong = truth[:1000] + ("A" if truth[1000] != "A" else "C") + truth[1001:]
    m2 = mask_of(mask_from_reads(wrong, [ConfSeq(truth)], preset=PRESET))
    assert not m2[1000] and m2[:1000].all() and m2[1001:].all()     # the read contradicts the seed's base


def test_no_read_leaves_the_sequence_as_it_was():
    seq = _rand(500, random.Random(4))
    out = mask_from_reads(seq, [], preset=PRESET)
    assert out is seq and not isinstance(out, ConfSeq)
    assert mask_from_reads("", [ConfSeq("ACGT")], preset=PRESET) == ""
    # a read that cannot be placed says nothing about the sequence: unchanged (all confident, as with no read), not all
    # unconfident, which would fail every bar the sequence meets (review 2026-12-13)
    far = mask_from_reads(seq, [ConfSeq(_rand(800, random.Random(5)))], preset=PRESET)
    assert far is seq


def test_the_seed_of_one_read_agrees_with_the_closed_walk_only_with_its_mask():
    """The mechanism at B5b: a 4 kb seed of ONE read (2 % error, all at unconfident bases) against the closed sequence.
    As plain text the seed is all confident and its errors count (identity under 0.99: the closure is refused); with the
    mask rebuilt from the read they are left out and the walk agrees."""
    platform.set_active("ont")
    rng = random.Random(6)
    closed = ConfSeq(_rand(12000, rng))
    read = _noisy(str(closed[-4000:]), rng, 0.02)            # the L seed: the last 4 kb, read once
    ok_plain, why_plain = walk_agrees(closed, str(read), "L")
    assert not ok_plain and "< 0.99" in why_plain
    seed = mask_from_reads(str(read), [read])
    ok, why = walk_agrees(closed, seed, "L")
    assert ok, why


def test_extends_seed_loader_rebuilds_the_mask_only_when_asked():
    """`cli._seed_of` (the seed of one side of a row in `finddel extend`): the FASTA tail of the row's allele comes back
    with the mask of the row's tails on ont and untouched (the same plain str object) on hifi; a row without a FASTA tail
    takes its longest own tail, which carries its mask already."""
    from finddel.cli import _seed_of
    rng = random.Random(7)
    read = _noisy(_rand(3000, rng), rng, 0.02)
    other = _rand(2500, rng)
    recs = [("r9", other), ("r1", str(read))]
    tails = {"r1": read, "r2": read[:1200]}
    hifi = _seed_of(recs, {"r1", "r2"}, {k: str(v) for k, v in tails.items()}, False)
    assert hifi is recs[1][1] and not isinstance(hifi, ConfSeq)
    ont = _seed_of(recs, {"r1", "r2"}, tails, True)
    assert str(ont) == str(read) and (mask_of(ont) == mask_of(read)).all()
    only = _seed_of([("r9", str(read))], {"r1"}, tails, True)            # the only tail of the site and side
    assert (mask_of(only) == mask_of(read)).all()
    fallback = _seed_of(recs[:1] + [("r8", other)], {"r1", "r2"}, tails, True)     # two tails, neither the row's
    assert fallback is read
    assert _seed_of([], {"r1"}, {}, True) == ""


def test_mask_from_reads_exact_containment_needs_no_alignment(monkeypatch):
    """A read that holds the sequence itself at ONE place gives its own mask there without an alignment (the consensus
    of a one-read allele, a one-read seed); a sequence the read holds twice is placed by the alignment as before."""
    import random
    import mappy
    import numpy as np
    from finddel import confseq
    rng = random.Random(7)
    body = "".join(rng.choice("ACGT") for _ in range(3000))
    mask = np.array([rng.random() > 0.2 for _ in range(len(body))])
    read = confseq.ConfSeq(body, mask)
    seq = body[500:2500]

    class NoMap:
        def __init__(self, *a, **k):
            pass

        def map(self, *a, **k):
            raise AssertionError("an exact, unique containment must not be aligned")
    monkeypatch.setattr(mappy, "Aligner", NoMap)
    out = confseq.mask_from_reads(seq, [read])
    assert str(out) == seq and (confseq.mask_of(out) == mask[500:2500]).all()
    monkeypatch.undo()
    twice = confseq.ConfSeq(body[:1000] + body[:1000] + body[1000:], np.concatenate([mask[:1000], mask[:1000], mask[1000:]]))
    out2 = confseq.mask_from_reads(body[200:800], [twice])       # held twice: the alignment decides, same answer here
    assert (confseq.mask_of(out2) == mask[200:800]).all()


def test_mask_from_reads_short_sequence_and_no_placement():
    """A 60-base seed is placed in its noisy read by edlib (the map preset seeds nothing so short and the seed came back
    all unconfident, failing every bar); a sequence no read can be placed on comes back unchanged."""
    import random
    import numpy as np
    from finddel import confseq, platform
    platform.set_active("ont")
    try:
        rng = random.Random(3)
        seed = "".join(rng.choice("ACGT") for _ in range(60))
        flank = "".join(rng.choice("ACGT") for _ in range(400))
        noisy = list(seed)
        for i in (7, 31):                                        # two substitutions of the read, at unconfident bases
            noisy[i] = "A" if noisy[i] != "A" else "C"
        text = "".join(noisy) + flank
        mask = np.ones(len(text), dtype=bool)
        mask[[7, 31, 50]] = False
        out = confseq.mask_from_reads(seed, [confseq.ConfSeq(text, mask)], anchors=[(0, 0)])
        m = confseq.mask_of(out)
        assert confseq.is_masked(out) and not m[7] and not m[31] and not m[50] and m.sum() == 57
        other = "".join(rng.choice("ACGT") for _ in range(3000))
        seq = "".join(rng.choice("ACGT") for _ in range(1000))
        back = confseq.mask_from_reads(seq, [confseq.ConfSeq(other, np.ones(len(other), dtype=bool))])
        assert back is seq                                       # nothing known: unchanged, not all unconfident
    finally:
        platform.set_active("hifi")


def test_mask_from_reads_anchor_chooses_the_copy_in_a_tandem_array():
    """A sequence a read holds at several copies takes the mask of the copy its anchor names."""
    import random
    import numpy as np
    from finddel import confseq
    rng = random.Random(5)
    unit = "".join(rng.choice("ACGT") for _ in range(300))
    read_mask = np.ones(900, dtype=bool)
    read_mask[300:600] = False                                   # the middle unit of the read is unconfident
    read = confseq.ConfSeq(unit * 3, read_mask)
    first = confseq.mask_of(confseq.mask_from_reads(unit, [read], anchors=[(0, 0)]))
    middle = confseq.mask_of(confseq.mask_from_reads(unit, [read], anchors=[(300, 0)]))
    assert first.all() and not middle.any()


def test_overhang_agrees_skips_a_neighbour_with_too_few_both_confident_columns():
    """E2 on ont: a neighbour overhang that aligns but is almost wholly unconfident gives no opinion (it voted 0.0 and
    with one clean neighbour beside it the median said 'contradicted')."""
    import random
    import numpy as np
    from finddel import confseq, extend, platform
    platform.set_active("ont")
    try:
        rng = random.Random(11)
        body = "".join(rng.choice("ACGT") for _ in range(2000))
        full = np.ones(len(body), dtype=bool)
        dark = np.zeros(len(body), dtype=bool)
        dark[:100] = True                                        # 5 % of the columns confident: undecidable
        def ov(name, mask):
            return extend.Overhang(name, confseq.ConfSeq(body, mask), 1.0, len(body), 1)
        a, b, c = ov("a", full), ov("b", dark), ov("c", dark)
        assert confseq.stat_edlib(a.seq, b.seq, "NW", k=confseq.edit_cap(len(body)))[0] is None
        assert extend._overhang_agrees(a, [a, b, c], 0.99)
    finally:
        platform.set_active("hifi")


# ---- the mask travels with the PARTIAL record (`conf=` word): eco af1 AF3_1_C:4296677 R, Nanopore R10.4.1, 2026-12-13
# big-events gives a consensus the mask of the reads that made it; the rebuild from the row's own clip tails cannot
# confirm a consensus' far part when it is longer than every clip tail (a 16 kb seed against clip tails of 5 kb), so
# bases that confident reads wrote came back unconfident and the walk's tip was an "unreadable end".
import io

import pandas as pd

from finddel import candidates
from finddel.cli import _seed_of, _seeds_from_fasta


def _rand_seq(n, seed):
    return _rand(n, random.Random(seed))


N, CLIP = 3000, 800
SEQ = _rand_seq(N, 7)
MASK = np.ones(N, bool)
MASK[1200:1260] = False                      # an unconfident stretch the consensus's reads carry, beyond the clip tails
MASK[2900:] = False                          # and a ragged end


def _write(name):
    platform.set_active(name)
    cons = ConfSeq(SEQ, MASK) if confseq.active() else SEQ
    out = pd.DataFrame([dict(contig="c", start=100, end=100, type="CLIP_R_ONLY")])
    buf = io.StringIO()
    candidates.write_partial(buf, out, 0, {"rd1": cons}, {})
    return buf.getvalue()


def _read(text, tmp_path):
    p = tmp_path / "bridge.fa"
    p.write_text(text)
    partial, _ = _seeds_from_fasta(str(p))
    return partial[("c", 100, 100, "R")]


def test_partial_longer_than_the_clip_tails_keeps_its_far_bases_confident(tmp_path):
    text = _write("ont")
    assert " conf=1200-1260,2900-3000" in text
    recs = _read(text, tmp_path)
    tail = ConfSeq(SEQ[:CLIP], MASK[:CLIP])                       # the row's own (shorter) clip tail
    got = _seed_of(recs, ["rd1"], {"rd1": tail}, True, None)       # side None: the unreadable end is not asked here
    assert isinstance(got, ConfSeq) and str(got) == SEQ
    assert np.array_equal(got.mask, MASK)                          # the writer's mask, bit for bit
    rebuilt = confseq.mask_from_reads(SEQ, [tail], anchors=[(0, 0)])
    assert not rebuilt.mask[CLIP:].any()                           # what extend did before: every far base unconfident


def test_record_without_the_word_falls_back_to_the_rebuild(tmp_path):
    text = _write("ont").replace(" conf=1200-1260,2900-3000", "")
    recs = _read(text, tmp_path)
    assert type(recs[0][1]) is str
    tail = ConfSeq(SEQ[:CLIP], MASK[:CLIP])
    got = _seed_of(recs, ["rd1"], {"rd1": tail}, True, None)
    assert isinstance(got, ConfSeq) and not got.mask[CLIP:].any() and got.mask[:CLIP].all()


def test_all_confident_consensus_says_none(tmp_path):
    platform.set_active("ont")
    out = pd.DataFrame([dict(contig="c", start=100, end=100, type="CLIP_R_ONLY")])
    buf = io.StringIO()
    candidates.write_partial(buf, out, 0, {"rd1": ConfSeq(SEQ)}, {})
    assert " conf=none" in buf.getvalue()
    recs = _read(buf.getvalue(), tmp_path)
    assert isinstance(recs[0][1], ConfSeq) and recs[0][1].mask.all()


def test_hifi_writes_no_word_and_reads_a_plain_str(tmp_path):
    text = _write("hifi")
    assert "conf=" not in text
    recs = _read(text, tmp_path)
    assert type(recs[0][1]) is str
    platform.set_active("hifi")
    assert confseq.conf_word(ConfSeq(SEQ, MASK)) == ""
    assert confseq.with_conf_word(SEQ, "1200-1260") == SEQ


def test_conf_word_roundtrip():
    platform.set_active("ont")
    s = ConfSeq(SEQ, MASK)
    w = confseq.conf_word(s).split("=", 1)[1]
    assert np.array_equal(confseq.with_conf_word(SEQ, w).mask, MASK)


def test_a_word_longer_than_its_sequence_is_refused():
    """Code review 2026-12-13 (S3): the word and the sequence are written together; a sequence line shorter than the
    word's intervals was changed after it was written, and the mask must not be laid over what is left."""
    platform.set_active("ont")
    with pytest.raises(ValueError, match="changed after it was written"):
        confseq.with_conf_word("ACGT", "2-9")
    assert list(confseq.with_conf_word("ACGTACGTAC", "2-9").mask) == [True] * 2 + [False] * 7 + [True]
