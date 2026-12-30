"""CRISPR spacers as seeds (finddel/crispr.py, 2026-11-15): arrays -> new spacers of the reads -> the InDel record
that holds them -> the elements the spacers come from (finddel/seedwalk.py)."""
import gzip
import os
import random

import pytest

from finddel.cli import main
from finddel.crispr import MINCED, hit_kind
from finddel.extend import revcomp

REPEAT = "GTTTCAATCCACGCGCCCACGCGGGGCGCGAC"


def _seq(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def _circle_reads(circle, n, rng, tag, lo=6000, hi=10000):
    L, out = len(circle), {}
    for i in range(n):
        ln, st = rng.randint(lo, hi), rng.randrange(L)
        r = (circle * 3)[st:st + ln]
        out[f"{tag}{i}"] = r if i % 2 else revcomp(r)
    return out


def _tile(seq, tag, step=700, length=8000):
    out = {}
    for k, st in enumerate(range(0, max(1, len(seq) - 2000), step)):
        r = seq[st:st + length]
        out[f"{tag}{k}"] = r if k % 2 else revcomp(r)
    return out


def _case(tmp_path, rng):
    """A host with one array of six spacers; two of them come from a 20 kb phage. Some cells have added a spacer at
    the left end (from the phage; three reads and an InDel record), one cell another (from a 12 kb plasmid; one read).
    The phage and the plasmid are circles in the sample, assembled by nobody."""
    phage, plasmid = _seq(rng, 20000), _seq(rng, 12000)
    old = [phage[3000:3034], _seq(rng, 35), phage[9000:9033], _seq(rng, 34), _seq(rng, 36), _seq(rng, 35)]
    new1, new2 = phage[15000:15034], plasmid[6000:6035]
    left, right = _seq(rng, 30000), _seq(rng, 30000)
    array = REPEAT + "".join(s + REPEAT for s in old)
    host = left + array + right
    var1 = left + REPEAT + new1 + array + right           # a new unit behind the first repeat = at the left end
    var2 = left + REPEAT + new2 + array + right
    at = len(left)
    reads = {**_tile(host, "h"), **_circle_reads(phage, 50, rng, "ph"), **_circle_reads(plasmid, 40, rng, "pl")}
    for i, st in enumerate((at - 5000, at - 3000, at - 1500)):
        reads[f"v1_{i}"] = var1[st:st + 8000]
    reads["v2_0"] = revcomp(var2[at - 4000:at + 4000])
    for i in range(30):
        reads[f"decoy{i}"] = _seq(rng, 7000)
    fq = tmp_path / "reads.fq.gz"
    with gzip.open(fq, "wt") as fh:
        for k, v in reads.items():
            fh.write(f"@{k}\n{v}\n+\n{'I' * len(v)}\n")
    ref = tmp_path / "host.fa"
    ref.write_text(">host_1_L\n" + "\n".join(host[i:i + 80] for i in range(0, len(host), 80)) + "\n")
    vcf = tmp_path / "host.vcf"
    pos = at + len(REPEAT)                                 # the base before the inserted unit
    vcf.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                   f"host_1_L\t{pos}\tINS_1\t{host[pos - 1]}\t{host[pos - 1]}{new1}{REPEAT}\t.\tPASS\t"
                   f"SVTYPE=INS;END={pos};SVLEN={len(new1) + len(REPEAT)};SUPPORT=3;AF=0.2\n")
    return dict(fq=str(fq), ref=str(ref), vcf=str(vcf), phage=phage, plasmid=plasmid, host=host, old=old, new1=new1,
                new2=new2, at=at)


def _rows(path):
    lines = open(path).read().splitlines()
    return [dict(zip(lines[0].split("\t"), l.split("\t"))) for l in lines[1:]]


def _same_circle(a, b):
    return len(a) == len(b) and (a in b + b or revcomp(a) in b + b)


@pytest.mark.skipif(not os.path.exists(MINCED), reason="minced is not installed")
def test_new_spacers_of_the_reads_lead_to_the_elements_they_come_from(tmp_path):
    c = _case(tmp_path, random.Random(201))
    bam = str(tmp_path / "host.bam")
    assert main(["map", "--ref", c["ref"], "--reads", c["fq"], "-o", bam, "--threads", "2"]) == 0
    out = str(tmp_path / "run" / "x")
    assert main(["crispr", "--ref", c["ref"], "--genome", "host", "--bam", bam, "--vcf", c["vcf"], "--pool-fastq", c["fq"],
                 "-o", out, "--threads", "2"]) == 0
    arrays = _rows(out + ".arrays.tsv")
    assert len(arrays) == 1 and arrays[0]["status"] == "clean" and arrays[0]["n_repeats"] == "7" and arrays[0]["leader_end"] == "left"
    sp = _rows(out + ".spacers.tsv")
    new = {s["seq"]: s for s in sp if s["new"] == "1"}
    assert set(new) == {c["new1"], c["new2"]}, [(s["spacer"], s["seq"]) for s in sp if s["new"] == "1"]
    # the reads are the source: three reads and the InDel record for one, a single read (below any VCF) for the other
    assert new[c["new1"]]["n_reads"] == "3" and new[c["new1"]]["record"] == "INS_1" and new[c["new1"]]["af"] == "0.2"
    assert new[c["new2"]]["n_reads"] == "1" and new[c["new2"]]["record"] == "" and new[c["new2"]]["source"] == "read"
    assert sum(1 for s in sp if s["new"] == "0") == 6
    els = _rows(out + ".elements.tsv")
    seqs = {}
    name = None
    for line in open(out + ".elements.fa"):
        if line.startswith(">"):
            name = line[1:].split()[0]
        else:
            seqs[name] = line.strip()
    assert len(els) == 2 and all(e["topology"] == "circular" for e in els), els
    ph = next(k for k, v in seqs.items() if _same_circle(v, c["phage"]))
    pl = next(k for k, v in seqs.items() if _same_circle(v, c["plasmid"]))
    # the array's own reads are no seed reads (the host is not an element)
    assert not any(r["read"].startswith(("h", "v")) for r in _rows(out + ".seed_reads.tsv"))
    # every spacer is placed on what was found: the phage holds the new spacer AND the two old ones of this host
    he = {r["target_id"]: r for r in _rows(out + ".host_element.tsv")}
    assert he[ph]["n_spacers"] == "3" and he[ph]["n_new_spacers"] == "1" and he[pl]["n_spacers"] == "1", he
    t = [r for r in _rows(out + ".targets.tsv") if r["target_id"] == ph and r["new"] == "1"]
    assert len(t) == 1 and t[0]["edits"] == "0" and len(t[0]["up"]) == 10 and len(t[0]["down"]) == 10


def test_a_copy_at_a_sequence_end_is_an_edge_not_a_target():
    rng = random.Random(202)
    s = _seq(rng, 120)
    assert hit_kind(s, 40, 74) == "edge" and hit_kind(_seq(rng, 1000) + s + _seq(rng, 1000), 1040, 1074) == "protospacer"


def test_a_spacer_whose_boundary_was_drawn_inside_the_repeat_is_still_in_its_array():
    """infant_27: 138 reads of a genome's own array were "protospacer" reads. A spacer as extracted may lack its first
    bases (drawn into the repeat) or carry the repeat's last ones; the word beside it then mixes repeat and spacer
    and does not recur. Asked SHIFT bases further out, or against the known repeat, the copy is in the array; and a
    copy at the end of a read that holds one repeat only is told by the repeat alone."""
    from finddel.crispr import Array, protospacer_veto
    rng = random.Random(203)
    spacers = [_seq(rng, 35) for _ in range(6)]
    array = REPEAT + "".join(s + REPEAT for s in spacers)
    host = _seq(rng, 3000) + array + _seq(rng, 3000)
    at = host.index(spacers[2])
    assert hit_kind(host, at, at + 35) == "array"
    assert hit_kind(host, at + 4, at + 35 - 3) == "array"              # the spacer drawn 4 / 3 bases short
    assert hit_kind(host, at - 5, at + 35 + 4) == "array"              # ... or with bases of the repeat
    lone = _seq(rng, 2000) + REPEAT + spacers[0] + _seq(rng, 2000)     # one repeat beside the copy, nothing recurs
    p = lone.index(spacers[0])
    assert hit_kind(lone, p, p + 35) == "protospacer" and hit_kind(lone, p, p + 35, (REPEAT,)) == "array"
    a = Array("g|a1", "g", "c1", 3001, 3000 + len(array), REPEAT, [])
    keep = protospacer_veto([a])
    assert not keep("c1", host, at, at + 35, "x") and not keep("read", lone, p, p + 35, "x")
    target = _seq(rng, 2000) + spacers[3] + _seq(rng, 2000)
    assert keep("phage", target, 2000, 2035, "x")
