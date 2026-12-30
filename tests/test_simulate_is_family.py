"""bench/simulate_is_family.py: the haplotype edits, the population model, and both modes running end to end."""
import os, random, subprocess, sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "bench"))
from simulate_is_family import _assign_cells, _conflict, _longest_free, _spots, apply_edits  # noqa: E402

SIM = os.path.join(os.path.dirname(__file__), "..", "bench", "simulate_is_family.py")


def _ref(tmp_path, n=120000, seed=3):
    rng = random.Random(seed)
    seq = "".join(rng.choice("ACGT") for _ in range(n))
    p = tmp_path / "base.fa"
    p.write_text(">base\n" + "\n".join(seq[i:i + 80] for i in range(0, len(seq), 80)) + "\n")
    return p


def _run(tmp_path, name, *extra):
    out = tmp_path / name
    cmd = [sys.executable, SIM, "--ref", str(_ref(tmp_path)), "--out", str(out), "--depth", "2", "--is-len", "800",
           "--is-copies", "2", "--copy-gap", "3000", "--is-del", "1", "--is-ins", "1", "--foreign", "0", *extra]
    subprocess.run(cmd, check=True, capture_output=True)
    return out


def test_apply_edits_coordinates():
    s = "AAAACCCCGGGGTTTT"
    # deletion 1-based closed; insertion after the 1-based base `pos`
    assert apply_edits(s, [(5, 8)], []) == "AAAAGGGGTTTT"
    assert apply_edits(s, [], [(4, "XX")]) == "AAAAXXCCCCGGGGTTTT"
    assert apply_edits(s, [(9, 12)], [(4, "XX")]) == "AAAAXXCCCCTTTT"


def test_longest_free_is_the_longest_span_spots_can_place():
    # one taken interval 40-50, gap 5, edge 10 on 100 bp: free 10..34 before (24 + 1 positions) and 56..89 after
    assert _longest_free(100, [(40, 50)], 5, 10) == 33
    assert _spots(1, 100, random.Random(1), [(40, 50)], 5, 10, span=33) == [56]
    try:
        _spots(1, 100, random.Random(1), [(40, 50)], 5, 10, span=34)
        assert False, "a span one longer than the free stretch was placed"
    except SystemExit:
        pass


def test_conflict_and_cells_never_hold_overlapping_events():
    assert _conflict(("DEL", 10, 20), ("DEL", 20, 30))
    assert not _conflict(("DEL", 10, 20), ("DEL", 21, 30))
    assert _conflict(("INS", 9, 9), ("DEL", 10, 20))          # insertion at the deletion's junction base
    assert not _conflict(("INS", 21, 21), ("DEL", 10, 20))
    assert _conflict(("INS", 5, 5), ("INS", 5, 5))
    events = [("DEL", 100, 200), ("DEL", 150, 250), ("INS", 120, 120), ("INS", 400, 400)]
    ev_cells, cell_events = _assign_cells(events, 4, 1, 3, random.Random(1))
    for evs in cell_events:
        assert not any(_conflict(x, y) for i, x in enumerate(evs) for y in evs[i + 1:])
    assert all(1 <= len(c) <= 3 for c in ev_cells)


def test_donor_mode_runs(tmp_path):
    """--cells 0 (the IS-family grid and the repeat-seed sets) died with UnboundLocalError: d597f99 moved the donor
    haplotype into the --singletons branch, which runs only in cells mode, so the donor was never built."""
    out = _run(tmp_path, "donor", "--af", "0.5", "--keep-away", "3000")
    assert (out / "reads.fq").stat().st_size > 0
    rows = (out / "truth.tsv").read_text().splitlines()
    assert rows[0].split("\t")[:4] == ["contig", "start", "end", "type"] and len(rows) == 3


def test_cells_mode_is_reproducible(tmp_path):
    a = _run(tmp_path, "a", "--cells", "4")
    b = _run(tmp_path, "b", "--cells", "4")
    assert (a / "cells.fa").read_bytes() == (b / "cells.fa").read_bytes()
    assert (a / "reads.fq").read_bytes() == (b / "reads.fq").read_bytes()


def test_circle_read_wraps_around_the_circle(monkeypatch):
    """A read of a circle starts anywhere on it and runs on past its end into its start, several times when it is
    longer than the circle: every read is a substring of the circle written out repeatedly (or its reverse
    complement)."""
    import simulate_is_family as sif
    monkeypatch.setattr(sif, "mutate_hifi", lambda s, rng: s)
    rng = random.Random(5)
    circle = "".join(rng.choice("ACGT") for _ in range(1000))
    many = circle * 8
    crossed = 0
    for _ in range(50):
        r = sif.circle_read(circle, 2500, rng)
        assert len(r) == 2500
        fwd = r if r in many else sif.rc(r)
        assert fwd in many
        crossed += (circle[-100:] + circle[:100]) in fwd
    assert crossed == 50        # a 2.5 kb read of a 1 kb circle always crosses the end -> start junction


def test_circle_set_truth_and_molecules(tmp_path):
    """--prophages / --circle-only / --tandem-controls / --is-circles: an insertion's circle is exactly its inserted
    sequence O + body, a deletion's is the reference interval it removes, a circle-only element is a CIRC truth row,
    and the circle and att columns exist only when the feature is on."""
    base = tmp_path / "big.fa"
    rng = random.Random(9)
    base.write_text(">base\n" + "".join(rng.choice("ACGT") for _ in range(260000)) + "\n")
    out = tmp_path / "circ"
    cmd = [sys.executable, SIM, "--ref", str(base), "--out", str(out), "--depth", "2", "--is-len", "800", "--is-copies", "2",
           "--copy-gap", "3000", "--is-del", "1", "--is-ins", "1", "--foreign", "0", "--cells", "4", "--keep-away", "0",
           "--prophages", "4", "--prophage-len", "3000,4000", "--circle-cn", "0,3", "--circle-only", "1",
           "--tandem-controls", "1", "--is-circles", "1"]
    subprocess.run(cmd, check=True, capture_output=True)
    import pandas as pd
    t = pd.read_csv(out / "truth.tsv", sep="\t", keep_default_na=False)
    assert {"circle", "att"} <= set(t.columns)
    assert (t.type == "CIRC").sum() == 1 and float(t[t.type == "CIRC"].circle.iloc[0]) > 0
    ref = "".join(l.strip() for l in open(out / "ref.fa") if not l.startswith(">"))
    mols = {}
    name = None
    for l in open(out / "circles.fa"):
        if l.startswith(">"):
            name = l[1:].split()[1]; mols[name] = ""
        else:
            mols[name] += l.strip()
    circ = t[t.circle.astype(float) > 0]
    assert len(circ) == len(mols) == 4          # INS cn 3, DEL cn 3, the circle-only element, one IS event
    for _, r in circ.iterrows():
        mol = mols[f"{r.type}:{r.start}-{r.end}"]
        if r.type == "INS":
            assert mol == r.seq
        else:                                   # DEL / CIRC: the reference interval; an element keeps its core at both ends
            assert mol == ref[r.start - 1:r.end]
            if int(r.att) > 0:
                assert ref[r.start - 1:r.start - 1 + int(r.att)] == ref[r.end:r.end + int(r.att)]
    tandem = t[(t.type == "INS") & (t.circle.astype(float) == 0) & (t["size"] > 2000)]
    assert any(s[:len(s) // 2] == s[len(s) // 2:] for s in tandem.seq)      # the dimer
    names = [l[1:].split("_")[0] for l in open(out / "reads.fq") if l.startswith("@circle")]
    assert set(names) == {f"circle{k}" for k in range(1, 5)}


def test_prophage_set_att_by_cn_cross(tmp_path):
    """--att-list / --prophage-kind ins (the prophage set, 2026-10-04, M55 / M56): the prophage insertions form the
    full cross att x circle cn, att 0 inserts the body alone, every att > 0 core O is the host's own bases right
    after POS (the carrier reads hl O body O hr), and each circle is O + body."""
    base = tmp_path / "big.fa"
    rng = random.Random(11)
    base.write_text(">base\n" + "".join(rng.choice("ACGT") for _ in range(300000)) + "\n")
    out = tmp_path / "pro"
    atts, cns = [0, 12, 60], [0.0, 1.0]
    cmd = [sys.executable, SIM, "--ref", str(base), "--out", str(out), "--depth", "2", "--is-len", "800", "--is-copies", "2",
           "--copy-gap", "3000", "--is-del", "0", "--is-ins", "0", "--foreign", "0", "--cells", "4", "--keep-away", "0",
           "--prophages", "6", "--prophage-kind", "ins", "--prophage-len", "3000,4000",
           "--att-list", ",".join(map(str, atts)), "--circle-cn", ",".join(map(str, cns))]
    subprocess.run(cmd, check=True, capture_output=True)
    import pandas as pd
    t = pd.read_csv(out / "truth.tsv", sep="\t", keep_default_na=False)
    ins = t[t.type == "INS"]
    assert len(ins) == 6 and (t.type == "DEL").sum() == 0
    cells = sorted((int(a), float(c)) for a, c in zip(ins.att, ins.circle))
    assert cells == sorted((a_, c_) for a_ in atts for c_ in cns)
    ref = "".join(l.strip() for l in open(out / "ref.fa") if not l.startswith(">"))
    for _, r in ins.iterrows():
        att = int(r.att)
        assert len(r.seq) == r.ins_size and 3000 + att <= len(r.seq) <= 4000 + att
        assert r.seq[:att] == ref[r.start:r.start + att]     # O is the host's own core after POS
    mols = {}
    name = None
    for l in open(out / "circles.fa"):
        if l.startswith(">"):
            name = l[1:].split()[1]; mols[name] = ""
        else:
            mols[name] += l.strip()
    circ = ins[ins.circle.astype(float) > 0]
    assert len(circ) == len(mols) == 3
    for _, r in circ.iterrows():
        assert mols[f"INS:{r.start}-{r.end}"] == r.seq


def test_run2_false_circle_structures(tmp_path):
    """--partial-copy / --dup-events / --foreign-dimers / --related-circles (the run2 false circles, 2026-09-26): the
    host flank after a partial-copy deletion's END begins with the element's start, a DUP cell carries its segment
    twice in tandem, a foreign dimer genome carries the element twice head to tail, and a related element's variant
    B circulates with A's end stretch unchanged; the truth tags each with `arch`."""
    import difflib
    import mappy
    import pandas as pd
    base = tmp_path / "big.fa"
    rng = random.Random(9)
    base.write_text(">base\n" + "".join(rng.choice("ACGT") for _ in range(300000)) + "\n")
    out = tmp_path / "arch"
    cmd = [sys.executable, SIM, "--ref", str(base), "--out", str(out), "--depth", "2", "--is-len", "800", "--is-copies", "2",
           "--copy-gap", "3000", "--is-del", "1", "--is-ins", "1", "--foreign", "0", "--cells", "4", "--keep-away", "0",
           "--prophages", "4", "--prophage-len", "3000,4000", "--circle-cn", "0,3", "--foreign-dimers", "2", "--partial-copy", "2",
           "--dup-events", "1", "--dup-len", "2000,3000", "--related-circles", "1", "--related-len", "8000,9000",
           "--related-shared", "3000,4000"]
    subprocess.run(cmd, check=True, capture_output=True)
    t = pd.read_csv(out / "truth.tsv", sep="\t", keep_default_na=False)
    arch = dict(zip(zip(t.type, t.start), t.arch))
    assert sorted(t.arch.unique()) == ["base", "foreign_dimer", "partial_copy", "related_circle", "tandem_duplication"]
    ref = "".join(l.strip() for l in open(out / "ref.fa") if not l.startswith(">"))
    # partial copy: the reference after END repeats the element's start (0.2 %), and the deletion is the element only
    for _, r in t[t.arch == "partial_copy"].iterrows():
        el = ref[r.start - 1:r.end]
        assert int(r["size"]) == len(el) == r.end - r.start + 1
        assert difflib.SequenceMatcher(None, el[:500], ref[r.end:r.end + 500], autojunk=False).ratio() > 0.98
    # DUP: a carrier cell holds the segment twice in tandem
    d = t[t.type == "DUP"].iloc[0]
    seg = ref[d.start - 1:d.end]
    cells = "".join(l.strip() if not l.startswith(">") else "|" for l in open(out / "cells.fa")).split("|")
    assert any(seg + seg in c for c in cells) and seg + seg not in ref
    # foreign dimer: an extra genome carries the element twice, head to tail
    genomes = {}
    for l in open(out / "genome.fa"):
        if l.startswith(">"):
            name = l[1:].split()[0]; genomes[name] = []
        else:
            genomes[name].append(l.strip())
    dimers = {k: "".join(v) for k, v in genomes.items() if k.startswith("dimerforeign")}
    assert len(dimers) == 2
    for _, r in t[t.arch == "foreign_dimer"].iterrows():
        el = r.seq if r.type == "INS" else ref[r.start - 1:r.end]
        hits = [h for g in dimers.values() for h in mappy.Aligner(seq=g, preset="map-hifi").map(el)
                if h.strand == 1 and h.q_en - h.q_st > 0.95 * len(el)]
        assert len(hits) >= 2
    # related circles: A (the inserted element) and B share A's end stretch exactly
    mols, name = {}, None
    for l in open(out / "circles.fa"):
        if l.startswith(">"):
            name = l[1:].split()[1]; mols[name] = ""
        else:
            mols[name] += l.strip()
    a_ = t[t.arch == "related_circle"].iloc[0]
    A, B = mols[f"INS:{a_.start}-{a_.end}"], mols[f"RELATED_B:{a_.start}-{a_.end}"]
    assert A == a_.seq and A[-3000:] == B[-3000:] and A[:1000] != B[:1000]
    assert arch[("INS", a_.start)] == "related_circle"


def test_species_genomes_and_the_alt_contig(tmp_path):
    """The foreign-reads set (2026-10-01): --species adds other species / strains (the host fragment mutated at each
    divergence, with their own events and two copies of every family), read at --species-depth and tagged
    species<g>_; --alt-contig writes cell 0's haplotype as host_alt and marks its events on_alt. The host's own
    streams are untouched: host reads, truth events and the host layout are byte-identical with and without them."""
    base = _run(tmp_path, "base", "--cells", "4", "--cell-af", "0.25,0.5", "--normal-events", "INS:500,DEL:700", "--seed", "5")
    sp = _run(tmp_path, "sp", "--cells", "4", "--cell-af", "0.25,0.5", "--normal-events", "INS:500,DEL:700", "--seed", "5",
              "--species", "0.01,0.1", "--species-depth", "2", "--species-events", "2", "--alt-contig", "whole")
    names = [l[1:].split()[0] for l in (sp / "genome.fa").read_text().splitlines() if l.startswith(">")]
    assert names == ["host_f1of1", "species1_d0.01", "species2_d0.1", "host_alt"]
    # host reads identical, species reads appended with their tags
    host_reads = lambda d: [l for l in (d / "reads.fq").read_text().splitlines() if l.startswith("@sim")]
    assert host_reads(base) == host_reads(sp)
    tags = {l.split("_")[0] for l in (sp / "reads.fq").read_text().splitlines() if l.startswith("@species")}
    assert tags == {"@species1", "@species2"}
    # truth: the same events, plus the on_alt column = carried by cell 0
    tb = [l.split("\t") for l in (base / "truth.tsv").read_text().splitlines()]
    ts = [l.split("\t") for l in (sp / "truth.tsv").read_text().splitlines()]
    assert ts[0] == tb[0] + ["on_alt"] and len(ts) == len(tb)
    cells_col = tb[0].index("cells")
    for rb, rs in zip(tb[1:], ts[1:]):
        assert rs[:-1] == rb and rs[-1] == ("1" if "0" in rb[cells_col].split(",") else "0")
    # host_alt is cell 0's haplotype
    cells = (sp / "cells.fa").read_text().split(">")[1:]
    cell0 = "".join(cells[0].splitlines()[1:])
    alt = "".join((sp / "genome.fa").read_text().split(">host_alt\n")[1].splitlines())
    assert alt == cell0
    # the species genomes carry their own events (species.tsv) and are reproducible from their streams
    ev = [l.split("\t") for l in (sp / "species.tsv").read_text().splitlines()[1:]]
    assert {e[0] for e in ev} == {"species1_d0.01", "species2_d0.1"} and sum(e[2] == "INS" for e in ev) == 4 and sum(e[2] == "DEL" for e in ev) == 4
    sp2 = _run(tmp_path, "sp2", "--cells", "4", "--cell-af", "0.25,0.5", "--normal-events", "INS:500,DEL:700", "--seed", "5",
               "--species", "0.01,0.1", "--species-depth", "2", "--species-events", "2", "--alt-contig", "whole")
    assert (sp2 / "genome.fa").read_bytes() == (sp / "genome.fa").read_bytes() and (sp2 / "reads.fq").read_bytes() == (sp / "reads.fq").read_bytes()
    # bubbles: one contig per cell-0 event = the allele with 10 kb of host flank on each side, nothing else changes
    # (every event in every cell, so cell 0 carries them all and each gets a bubble contig)
    bb = _run(tmp_path, "bb", "--cells", "4", "--cell-af", "1,1", "--normal-events", "INS:500,DEL:700", "--seed", "5",
              "--species", "0.01", "--species-depth", "1", "--species-events", "1", "--alt-contig", "bubbles", "--alt-flank", "3000")
    recs = (bb / "genome.fa").read_text().split(">")[1:]
    alts = {r.splitlines()[0]: "".join(r.splitlines()[1:]) for r in recs if r.startswith("host_alt_")}
    tbb = [l.split("\t") for l in (bb / "truth.tsv").read_text().splitlines()]
    n_alt = sum(r[-1] == "1" for r in tbb[1:])
    assert len(alts) == n_alt == len(tbb) - 1 >= 2
    host = "".join(recs[0].splitlines()[1:])
    for name, seq in alts.items():
        assert 3000 + 300 <= len(seq) <= 6000 + 20000           # flank + allele + flank
        assert seq[:3000] in host and seq[-3000:] in host


def test_compound_relatives_write_linked_truth_deletions(tmp_path):
    """M78: --compound-relatives K adds K host relatives lacking 2-4 short pieces within a few kb; every piece is a
    truth DEL at af = compound depth / depth with column `hap` = the relative, its reads are in reads.fq and the
    genome is in genome.fa. The other truth rows carry `.` in that column."""
    out = _run(tmp_path, "comp", "--cells", "2", "--cell-af", "0.5,0.5", "--compound-relatives", "2", "--compound-depth", "1",
               "--foreign", "0", "--keep-away", "0")
    rows = [l.rstrip("\n").split("\t") for l in open(out / "truth.tsv")]
    header, body = rows[0], rows[1:]
    assert "hap" in header
    k = header.index("hap")
    comp = [r for r in body if r[k] != "."]
    assert {r[k] for r in comp} == {"compound1", "compound2"}
    for name in ("compound1", "compound2"):
        mine = [r for r in comp if r[k] == name]
        assert 2 <= len(mine) <= 4 and all(r[header.index("type")] == "DEL" for r in mine)
        sizes = [int(r[header.index("size")]) for r in mine]
        assert all(100 <= s <= 500 for s in sizes)
        starts = sorted(int(r[header.index("start")]) for r in mine)
        assert all(200 <= b - a <= 3500 for a, b in zip(starts, starts[1:]))
        assert all(abs(float(r[header.index("af")]) - 0.5) < 1e-6 for r in mine)
    names = {l[1:].split("_")[0] for l in open(out / "reads.fq") if l.startswith("@compound")}
    assert names == {"compound1", "compound2"}
    assert ">compound1" in (out / "genome.fa").read_text()
    # the pre-existing rows are unchanged by the column: same count as the run without relatives
    base = _run(tmp_path, "base", "--cells", "2", "--cell-af", "0.5,0.5", "--foreign", "0", "--keep-away", "0")
    nb = sum(1 for _ in open(base / "truth.tsv")) - 1
    assert len(body) - len(comp) == nb


def test_host_block_architectures(tmp_path):
    """--host-block (the host-block set, 2026-10-05; FP_CATALOG M72 / M74-M77): every architecture's insert is built
    from the host as stated in hostblock.tsv, the H7 pair shares its deletion's cells, copy A of a two-copy element is
    in the reference and copy B in a foreign genome before the contig's first 1.4 kb, and the base events are the
    same with the flag off (only the cell assignment of the layout moves, which hostblock.tsv / truth record)."""
    base = tmp_path / "big.fa"
    rng = random.Random(12)
    base.write_text(">base\n" + "".join(rng.choice("ACGT") for _ in range(300000)) + "\n")
    common = [sys.executable, SIM, "--ref", str(base), "--depth", "2", "--is-len", "800", "--is-copies", "3",
              "--copy-gap", "3000", "--is-del", "1", "--is-ins", "1", "--foreign", "0", "--cells", "4", "--keep-away", "0",
              "--normal-events", "INS:300,DEL:500"]
    spec = ",".join(f"{k}:1" for k in ("copy_paste", "novel_element_block", "block_novel", "element_adjacent_block",
                                        "tandem_dup_extra", "two_copy_excision", "deletion_plus_variant", "inverted"))
    out = tmp_path / "hb"
    subprocess.run(common + ["--out", str(out), "--host-block", "1", "--host-block-spec", spec, "--host-block-len", "500,800;1500,2500"],
                   check=True, capture_output=True)
    off = tmp_path / "off"
    subprocess.run(common + ["--out", str(off)], check=True, capture_output=True)
    # copy A of a two-copy element is integrated into the reference (like a prophage deletion) and shifts every later
    # coordinate, so the base events are compared on a run without that architecture
    noint = tmp_path / "noint"
    subprocess.run(common + ["--out", str(noint), "--host-block", "1", "--host-block-len", "500,800;1500,2500",
                             "--host-block-spec", spec.replace("two_copy_excision:1,", "")], check=True, capture_output=True)
    import pandas as pd
    t = pd.read_csv(out / "truth.tsv", sep="\t", keep_default_na=False)
    t0 = pd.read_csv(off / "truth.tsv", sep="\t", keep_default_na=False)
    t1 = pd.read_csv(noint / "truth.tsv", sep="\t", keep_default_na=False)
    assert "arch" in t.columns and "arch" not in t0.columns
    key = lambda df: sorted((int(r.start), int(r.end), r.type, int(r.size), r.seq) for r in df.itertuples())
    assert key(t1[t1.arch == "base"]) == key(t0)
    hb = pd.read_csv(out / "hostblock.tsv", sep="\t", keep_default_na=False)
    assert sorted(hb.arch) == sorted(["copy_paste", "novel_element_block", "block_novel", "element_adjacent_block", "tandem_dup_extra",
                                      "two_copy_excision", "deletion_plus_variant", "deletion_plus_variant_copy", "inverted"])
    assert set(t.arch) == {"base"} | {f"hb_{a}" for a in hb.arch}
    ref = "".join(l.strip() for l in open(out / "ref.fa") if not l.startswith(">"))
    comp = {"A": "T", "C": "G", "G": "C", "T": "A"}
    seq_of = {(r.type, r.start, r.end): r.seq for r in t.itertuples()}
    cells_of = {(r.type, r.start, r.end): set(map(int, str(r.cells).split(","))) for r in t.itertuples() if str(r.cells)}
    for r in hb.itertuples():
        blk = ref[r.block_start - 1:r.block_end]
        s = seq_of[(r.type, r.pos, r.end)]
        if r.arch == "copy_paste":
            assert s == blk and abs(r.pos - r.block_start) >= 20000
        elif r.arch == "novel_element_block":
            assert s.endswith(blk) and len(s) == 800 + 800 + len(blk) or (s.endswith(blk) and len(s) > len(blk) + 800)
        elif r.arch == "block_novel":
            assert s.startswith(blk) and 800 <= len(s) - len(blk) <= 2000
        elif r.arch == "element_adjacent_block":
            cs, ce = (int(x) for x in r.extra.split("+")[0][len("copy"):].split("-"))
            assert ce + 1 == r.block_start and s == ref[cs - 1:ce] + blk      # the copy as it sits + the host after it
        elif r.arch == "tandem_dup_extra":
            assert r.pos == r.block_end and s.startswith(blk) and 300 <= len(s) - len(blk) <= 800
        elif r.arch == "inverted":
            assert "".join(comp[c] for c in reversed(s)).endswith(blk)
        elif r.arch == "two_copy_excision":
            assert r.type == "DEL" and r.end - r.pos + 1 == 1500
            genome = {}
            name = None
            for l in open(out / "genome.fa"):
                if l.startswith(">"):
                    name = l[1:].split()[0]; genome[name] = []
                else:
                    genome[name].append(l.strip())
            fg = "".join(genome["hbforeign1"])
            assert ref[:1400] in fg and abs(fg.index(ref[:1400]) - (30000 + 1500)) <= 20     # copy B is mutated (indels)
        elif r.arch == "deletion_plus_variant":
            cp = hb[(hb.arch == "deletion_plus_variant_copy") & (hb.extra == f"with_deletion_{r.pos}-{r.end}")].iloc[0]
            assert cp.pos == r.end + r.block_len and r.block_start == r.end + 1
            assert cells_of[("DEL", r.pos, r.end)] <= cells_of[("INS", cp.pos, cp.pos)]
            assert seq_of[("INS", cp.pos, cp.pos)] == ref[cp.block_start - 1:cp.block_end]


def test_element_junction_pairs(tmp_path):
    """--element-junction-pairs (M145): K pairs of one-read junctions into one element E, the R read at X and the L read
    at Y = X + 2-15 kb, their tails overlapping >= 400 bp inside E; E has --ejp-copies copies on element_hub (genome.fa
    only, absent from ref.fa); truth = two singleton insertions per pair. Off by default and byte-identical when off."""
    import mappy
    base = tmp_path / "big.fa"
    rng = random.Random(14)
    base.write_text(">base\n" + "".join(rng.choice("ACGT") for _ in range(300000)) + "\n")
    common = [sys.executable, SIM, "--ref", str(base), "--depth", "2", "--is-len", "800", "--is-copies", "3",
              "--copy-gap", "3000", "--is-del", "1", "--is-ins", "1", "--foreign", "0", "--cells", "4", "--keep-away", "0",
              "--normal-events", "INS:300,DEL:500", "--foreign-depth", "2"]
    off, off2, on = tmp_path / "off", tmp_path / "off2", tmp_path / "on"
    subprocess.run(common + ["--out", str(off)], check=True, capture_output=True)
    subprocess.run(common + ["--out", str(off2), "--element-junction-pairs", "0"], check=True, capture_output=True)
    for f in ("reads.fq", "truth.tsv", "genome.fa", "ref.fa", "layout.tsv"):
        assert (off / f).read_bytes() == (off2 / f).read_bytes(), f
    subprocess.run(common + ["--out", str(on), "--element-junction-pairs", "2"], check=True, capture_output=True)
    assert (on / "ref.fa").read_bytes() == (off / "ref.fa").read_bytes()
    import pandas as pd
    t = pd.read_csv(on / "truth.tsv", sep="\t", keep_default_na=False)
    t0 = pd.read_csv(off / "truth.tsv", sep="\t", keep_default_na=False)
    pairs = t[t.family == "element_hub"]
    assert len(pairs) == 4 and set(pairs.singleton) == {1} and set(pairs.type) == {"INS"}
    assert len(t) - len(pairs) == len(t0) and set(t[t.family != "element_hub"].singleton) == {0}
    E = pairs.seq.iloc[0]
    assert set(pairs.seq) == {E} and 1200 <= len(E) <= 2400
    lay = [l.rstrip("\n").split("\t") for l in open(on / "layout.tsv") if "\telement_junction_pair\t" in l]
    rpos = [(int(r[1]), int(r[6].split("mate L at ")[1].rstrip(")"))) for r in lay if r[6].startswith("R_junction")]
    assert len(rpos) == 2 and all(2000 <= y - x <= 15000 for x, y in rpos), rpos     # one fragment: layout X is its coordinate
    assert sorted(pairs.start) == sorted([x for x, _ in rpos] + [y for _, y in rpos])
    gen = {l[1:].split()[0]: None for l in open(on / "genome.fa") if l.startswith(">")}
    assert "element_hub" in gen and "element_hub" not in (on / "ref.fa").read_text()
    hub = mappy.Aligner(str(on / "genome.fa"), preset="map-hifi", best_n=20, extra_flags=0x800000)
    assert sum(1 for h in hub.map(E) if h.ctg == "element_hub" and h.q_en - h.q_st > 0.9 * len(E)) == 3
    reads = [l.strip() for l in open(on / "reads.fq")]
    ej = {reads[i][1:].split("_")[0]: reads[i + 1] for i in range(0, len(reads), 4) if reads[i].startswith("@ejpair")}
    assert set(ej) == {"ejpair1R", "ejpair1L", "ejpair2R", "ejpair2L"}
    el = mappy.Aligner(seq=E, preset="map-hifi")
    for i in (1, 2):
        cov = []
        for side in ("R", "L"):
            h = max(el.map(ej[f"ejpair{i}{side}"]), key=lambda h: h.mlen)
            cov.append((h.r_st, h.r_en))
        (r0, r1), (l0, l1) = cov
        assert r0 <= 10 and l1 >= len(E) - 10 and r1 - l0 >= 400, cov      # R holds E's start, L its end, overlap >= 400
