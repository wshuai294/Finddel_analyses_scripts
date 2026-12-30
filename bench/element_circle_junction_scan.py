#!/usr/bin/env python
"""Head-to-tail (circle) junction reads of a few InDel elements in the raw reads of their sample.

Same acceptance rule as the CPR LSR scan (ladder/reports/lsr_element_circle_junctions_all_2026-11-16.md), one stage:

  build     per element (rec of the mobility-gene release: context.fna = 5 kb flank + element + 5 kb flank) write
            three probes into one reference: <id>|E3 (element x3), <id>|INT (FLANK bp + element + FLANK bp) and
            <id>|EMPTY (FLANK bp + FLANK bp); plus synthetic control reads (0.4 % substitutions, 0.2 % deletions):
            circle reads (the element rotated at a random point, 1 or 1.6 copies), linear integrated reads and
            empty-site reads.
  (map)     minimap2 -c -x map-hifi -N 50 -p 0.3 probes.fa reads.fq.gz > sample.paf   (scripts/
            run_circle_junction_scan_slurm.sh; all raw reads, so a free circle of an element absent from the
            reference is visible)
  classify  per read and element:
            head-to-tail = one alignment on E3 continuous across a copy boundary with >= S bp on each side,
                           S = min(1000, L/2 - 20), identity >= MIN_ID (longer than an internal inverted copy of the
                           element's own junction, which makes linear reads touch the boundary);
              circle_only  the E3 alignment covers >= 90 % of the read and the read has no flank
              tandem       the read also aligns >= 100 bp into a host flank of INT
              junction     neither (read end unresolved)
            relaxed tier (reported apart): the same with only >= 150 bp on each side of the copy boundary
              (head_to_tail_side150, tandem_side150); valid only for an element without an internal inverted copy
              of its own junction
            integrated   = alignment on INT across a flank / element boundary, >= 150 bp each side (left, right)
            empty        = alignment on EMPTY across the junction, >= 150 bp each side, and a better score there
                           than on INT
            Positions are 1-based closed on the probe.

Usage (env finddel):
  python bench/element_circle_junction_scan.py build <out dir> R14854:Ala R14853:Arg R14864:Val_ref ...
  python bench/element_circle_junction_scan.py classify <out dir> <sample>=<paf> [<sample>=<paf> ...]
"""
import collections
import csv
import random
import sys

MOB = "/groups/banfield/projects/multienv/findel/release/indel_mobility_gene_2026-11-16_sides"
FLANK = 2000
MIN_ID = 0.98
SIDE = 150


def read_fasta(path, want):
    seqs, name = {}, None
    for line in open(path):
        if line.startswith(">"):
            name = line[1:].split()[0]
            name = name if name in want else None
            if name:
                seqs[name] = []
        elif name:
            seqs[name].append(line.strip())
    return {k: "".join(v).upper() for k, v in seqs.items()}


def mutate(seq, rng, sub=0.004, dele=0.002):
    out = []
    for c in seq:
        r = rng.random()
        if r < dele:
            continue
        out.append(rng.choice([b for b in "ACGT" if b != c]) if r < dele + sub else c)
    return "".join(out)


def revcomp(s):
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))


def build(out, specs):
    recs = dict(s.split(":") for s in specs)
    meta = {r["rec"]: r for r in csv.DictReader(open(f"{MOB}/context_meta.tsv"), delimiter="\t") if r["rec"] in recs}
    ctx = read_fasta(f"{MOB}/context.fna", set(recs))
    rng = random.Random(1)
    with open(f"{out}/probes.fa", "w") as fa, open(f"{out}/probes.tsv", "w") as tb, \
            open(f"{out}/control_reads.fa", "w") as ctl:
        tb.write("id\trec\trecord_uid\tside\telement_bp\tS\n")
        for rec, name in recs.items():
            m = meta[rec]
            lf, L = int(m["left_flank"]), int(m["element_len"])
            s = ctx[rec]
            el, left, right = s[lf:lf + L], s[lf - FLANK:lf], s[lf + L:lf + L + FLANK]
            assert len(el) == L and len(left) == FLANK and len(right) == FLANK
            fa.write(f">{name}|E3\n{el * 3}\n>{name}|INT\n{left + el + right}\n>{name}|EMPTY\n{left + right}\n")
            tb.write(f"{name}\t{rec}\t{m['record_uid']}\t{m['side']}\t{L}\t{min(1000, L // 2 - 20)}\n")
            for k in range(3):                                # controls
                p = rng.randrange(100, L - 100)
                rot = el[p:] + el[:p]
                for tag, seq in ((f"circle1_{k}", rot), (f"circle1.6_{k}", rot + rot[:int(L * 0.6)]),
                                 (f"int_{k}", (left + el + right)[rng.randrange(0, 800):FLANK * 2 + L - rng.randrange(0, 800)]),
                                 (f"empty_{k}", (left + right)[rng.randrange(0, 800):FLANK * 2 - rng.randrange(0, 800)])):
                    seq = mutate(seq, rng)
                    ctl.write(f">ctl|{name}|{tag}\n{revcomp(seq) if k == 1 else seq}\n")
    print(f"probes: {out}/probes.fa ({len(recs)} elements x 3); controls: {out}/control_reads.fa")


def classify(out, pairs):
    probes = {r["id"]: r for r in csv.DictReader(open(f"{out}/probes.tsv"), delimiter="\t")}
    reads_out = open(f"{out}/circle_scan_reads.tsv", "w")
    reads_out.write("sample\telement\tread\tread_len\tclass\tprobe\tprobe_start\tprobe_end\tidentity\taligned_frac_of_read\n")
    summary = []
    for pair in pairs:
        sample, paf = pair.split("=")
        aln = collections.defaultdict(list)                   # (read, element) -> alignments
        for line in open(paf):
            f = line.rstrip("\n").split("\t")
            el, kind = f[5].split("|")
            tags = dict(t.split(":", 2)[::2] for t in f[12:])
            ident = int(f[9]) / max(1, int(f[10]))
            aln[(f[0], el)].append(dict(kind=kind, qlen=int(f[1]), qs=int(f[2]), qe=int(f[3]), ts=int(f[7]) + 1,
                                        te=int(f[8]), ident=ident, score=int(tags.get("AS", 0))))
        count = collections.defaultdict(collections.Counter)
        for (read, el), al in aln.items():
            L, S = int(probes[el]["element_bp"]), int(probes[el]["S"])
            good = [a for a in al if a["ident"] >= MIN_ID]
            inflank = any(a["kind"] == "INT" and (FLANK - a["ts"] + 1 >= 100 or a["te"] - (FLANK + L) >= 100) for a in good)
            cls, best = None, None
            for a in good:                                    # head-to-tail on E3
                if a["kind"] == "E3" and any(b - a["ts"] + 1 >= S and a["te"] - b >= S for b in (L, 2 * L)):
                    frac = (a["qe"] - a["qs"]) / a["qlen"]
                    c = "tandem" if inflank else ("circle_only" if frac >= 0.9 else "junction")
                    if best is None or a["score"] > best["score"]:
                        cls, best = c, dict(a, frac=frac)
            if cls is None:                                   # relaxed tier: >= SIDE bp on each side of the boundary
                for a in good:
                    if a["kind"] == "E3" and any(b - a["ts"] + 1 >= SIDE and a["te"] - b >= SIDE for b in (L, 2 * L)):
                        if best is None or a["score"] > best["score"]:
                            cls = "tandem_side150" if inflank else "head_to_tail_side150"
                            best = dict(a, frac=(a["qe"] - a["qs"]) / a["qlen"])
            if cls:
                count[el][cls] += 1
            else:
                sc = {k: max([a["score"] for a in good if a["kind"] == k], default=-1) for k in ("INT", "EMPTY")}
                for a in sorted(good, key=lambda a: -a["score"]):
                    frac = (a["qe"] - a["qs"]) / a["qlen"]
                    if a["kind"] == "INT" and sc["INT"] >= sc["EMPTY"]:
                        lj = FLANK - a["ts"] + 1 >= SIDE and a["te"] - FLANK >= SIDE
                        rj = FLANK + L - a["ts"] + 1 >= SIDE and a["te"] - (FLANK + L) >= SIDE
                        if lj or rj:
                            cls, best = ("integrated_both" if lj and rj else "integrated_left" if lj else "integrated_right"), dict(a, frac=frac)
                            break
                    if a["kind"] == "EMPTY" and sc["EMPTY"] > sc["INT"]:
                        if FLANK - a["ts"] + 1 >= SIDE and a["te"] - FLANK >= SIDE:
                            cls, best = "empty", dict(a, frac=frac)
                            break
                if cls:
                    count[el][cls] += 1
            if cls:
                reads_out.write(f"{sample}\t{el}\t{read}\t{best['qlen']}\t{cls}\t{best['kind']}\t{best['ts']}\t{best['te']}\t"
                                f"{best['ident']:.4f}\t{best['frac']:.3f}\n")
        for el in probes:
            summary.append((sample, el, probes[el]["element_bp"], count[el]))
    cols = ["circle_only", "junction", "tandem", "head_to_tail_side150", "tandem_side150", "integrated_both", "integrated_left", "integrated_right", "empty"]
    with open(f"{out}/circle_scan_summary.tsv", "w") as o:
        o.write("sample\telement\telement_bp\t" + "\t".join(cols) + "\n")
        print("sample\telement\telement_bp\t" + "\t".join(cols))
        for sample, el, L, c in summary:
            line = f"{sample}\t{el}\t{L}\t" + "\t".join(str(c[k]) for k in cols)
            o.write(line + "\n")
            print(line)
    print(f"tables: {out}/circle_scan_summary.tsv, {out}/circle_scan_reads.tsv")


if __name__ == "__main__":
    if len(sys.argv) < 4 or sys.argv[1] not in ("build", "classify"):
        sys.exit(__doc__)
    (build if sys.argv[1] == "build" else classify)(sys.argv[2], sys.argv[3:])
