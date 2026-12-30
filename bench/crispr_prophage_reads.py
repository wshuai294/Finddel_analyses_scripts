#!/usr/bin/env python
"""Read-level states of CRISPR arrays and polymorphic prophages in one genome (the generic form of the Methanoperedens
scripts results/borg_mp/shared/exclusion/classify_reads.py + spacer_orders.py).

Reads the tables of bench/crispr_prophage_screen.py (--screen: genomes.tsv, arrays.tsv, spacers.tsv, targets.tsv,
targets.fa) and, per genome of --genomes, writes into --out/<genome>/:

  cas_genes.tsv        Cas / CRISPR Pfam domains (pyrodigal + pyhmmer, GA cut-offs) within 20 kb of each array
  arrays_oriented.tsv  per array: terminal-repeat mismatches, cas side, reads with new spacers at each end, the leader
                       side and what decided it (degenerate terminal repeat = trailer > cas1 / cas2 side > the end
                       where reads carry new spacers)
  spacer_labels.tsv    every distinct spacer seen in the reads: a<k> = k-th reference spacer from the leader, n<k> = new;
                       its targets at <= 2 edits: P = a polymorphic viral record of the genome, E = another polymorphic
                       record, G = the genome elsewhere (outside arrays), F = a circular phage genome of the sample
  array_reads.tsv      one row per read holding the flank of an array end (identity >= 0.99): spacer order from that end
  array_states.tsv     distinct leader states (the first --state-len spacers) with read counts
  prophage_states.tsv  per polymorphic viral record: attL / attR / attB (and attP) reads, occupied fraction, Wilson 95 %
  exclusion.tsv        per array x prophage: fraction of array reads with a spacer against the prophage, the occupied
                       fraction, and their sum (necessary condition of mutual exclusion in one population: sum <= 1)
  protospacers.tsv     per spacer-target hit on a viral record: position, strand, gene, 10 nt flanks

Coordinates are 1-based closed. Reads come from the genome's non-competitive BAM (primary sequence of every read at the
locus; supplementary records are followed to their primary).
"""
import argparse
import collections
import csv
import math
import os
import re
import subprocess
import sys

import edlib
import pysam

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from crispr_prophage_screen import BATCH, rc, read_fasta, tsv_rows, write_tsv  # noqa: E402

PFAM = "/shared/db/pfam/36/Pfam-A.hmm"
CAS_RE = re.compile(r"cas|crispr|csn\d|csm\d|cmr\d|cse\d|csy\d|csd\d|csh\d|cst\d|csb\d|csx\d|csc\d|cascade", re.I)
FLANK, JUNC = 300, 150


def wilson(k, n, z=1.96):
    if n <= 0:
        return float("nan"), float("nan"), float("nan")
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return p, max(0.0, c - h), min(1.0, c + h)


def hw(query, target, k):
    """Best infix placement of query in target: (edit distance, start, end exclusive) or None."""
    a = edlib.align(query, target, mode="HW", task="locations", k=k)
    if a["editDistance"] < 0 or not a["locations"] or a["locations"][0][0] is None:
        return None
    s, e = a["locations"][0]
    return a["editDistance"], s, e + 1


# ---------------------------------------------------------------- reads of a locus
FLANK_IDENTITY = {}  # (array, side, read) -> identity over up to 2 kb of the flank outside the array
READ_IDENTITY = {}   # read name -> identity of its primary alignment (indels >= 50 bp not counted: the event itself)


def alignment_identity(r):
    if not r.has_tag("NM") or not r.cigartuples:
        return None
    big = sum(n for op, n in r.cigartuples if op in (1, 2) and n >= 50)
    cols = sum(n for op, n in r.cigartuples if op in (0, 1, 2, 7, 8)) - big
    return round(1 - (r.get_tag("NM") - big) / cols, 5) if cols > 0 else None


def locus_reads(bam, contig, start, end):
    """{name: full read sequence} of every read with a record in contig:start-end (1-based)."""
    seqs, need = {}, {}
    for r in bam.fetch(contig, max(0, start - 1), end):
        if r.is_secondary or r.query_sequence is None:
            continue
        if not r.is_supplementary:
            READ_IDENTITY[r.query_name] = alignment_identity(r)
        hard = any(op == 5 for op, _ in (r.cigartuples or []))
        if not hard:
            if len(r.query_sequence) > len(seqs.get(r.query_name, "")):
                seqs[r.query_name] = r.query_sequence
        elif r.has_tag("SA"):
            need[r.query_name] = r.get_tag("SA")
    for name, sa in need.items():
        if name in seqs:
            continue
        for part in sa.rstrip(";").split(";"):
            c, p = part.split(",")[:2]
            for r in bam.fetch(c, max(0, int(p) - 1), int(p) + 1):
                if r.query_name == name and not r.is_secondary and r.query_sequence and \
                        not any(op == 5 for op, _ in (r.cigartuples or [])):
                    seqs[name] = r.query_sequence
                    break
            if name in seqs:
                break
    return seqs


# ---------------------------------------------------------------- cas genes
_cas_hmms = None


def _s(x):
    """pyhmmer names are bytes before 0.11 and str from then on."""
    return x.decode() if isinstance(x, bytes) else (x or "")


def cas_hmms(cache):
    global _cas_hmms
    if _cas_hmms is None:
        import pyhmmer
        if not os.path.exists(cache) or os.path.getsize(cache) == 0:
            with pyhmmer.plan7.HMMFile(PFAM) as fh, open(cache + ".tmp", "wb") as out:
                for h in fh:
                    text = _s(h.name) + " " + _s(h.description)
                    if CAS_RE.search(text):
                        h.write(out)
            os.replace(cache + ".tmp", cache)
        with pyhmmer.plan7.HMMFile(cache) as fh:
            _cas_hmms = list(fh)
    return _cas_hmms


def cas_genes(ref, arrays, cache):
    import pyhmmer
    import pyrodigal
    finder = pyrodigal.GeneFinder(meta=True)
    rows = []
    for a in arrays:
        chrom = ref[a["contig"]]
        a0, a1 = int(a["start"]), int(a["end"])
        w0, w1 = max(1, a0 - 20000), min(len(chrom), a1 + 20000)
        genes = finder.find_genes(chrom[w0 - 1:w1].encode())
        alphabet = pyhmmer.easel.Alphabet.amino()
        seqs, where = [], {}
        for i, g in enumerate(genes):
            name = f"g{i}"
            try:
                text = pyhmmer.easel.TextSequence(name=name, sequence=g.translate().rstrip("*"))
            except TypeError:
                text = pyhmmer.easel.TextSequence(name=name.encode(), sequence=g.translate().rstrip("*"))
            seqs.append(text.digitize(alphabet))
            where[name] = (w0 + g.begin - 1, w0 + g.end - 1, g.strand)
        if not seqs:
            continue
        block = pyhmmer.easel.DigitalSequenceBlock(alphabet, seqs)
        best = {}
        for hits in pyhmmer.hmmsearch(cas_hmms(cache), block, bit_cutoffs="gathering", cpus=4):
            # pyhmmer >= 0.10 names the query through hits.query; older versions through hits.query_name
            q = getattr(hits, "query", None)
            qname = _s(q.name if q is not None else hits.query_name)
            for h in hits:
                if h.included and (_s(h.name) not in best or h.score > best[_s(h.name)][0]):
                    best[_s(h.name)] = (h.score, qname)
        for name, (score, pf) in best.items():
            s, e, strand = where[name]
            if e < a0:
                side, dist = "left", a0 - e
            elif s > a1:
                side, dist = "right", s - a1
            else:
                side, dist = "inside", 0
            rows.append(dict(array=a["array"], gene_start=s, gene_end=e, strand=strand, pfam=pf, score=round(score, 1),
                             side=side, distance=dist))
    return rows


# ---------------------------------------------------------------- array reads
def walk_array(seq, repeat, start):
    """Spacers of seq from `start` on: consecutive copies of the repeat, the first within 15 bp of start."""
    k = max(4, int(0.2 * len(repeat)))
    spacers, i, prev_end = [], start, None
    while True:
        window = seq[i:i + len(repeat) + (15 if prev_end is None else 75)]
        h = hw(repeat, window, k)
        if h is None:
            break
        _, s, e = h
        if prev_end is not None:
            gap = i + s - prev_end
            if not 15 <= gap <= 70:
                break
            spacers.append(seq[prev_end:i + s])
        prev_end = i + e
        i = prev_end
    return spacers, (prev_end if prev_end is not None else start)


def array_reads_one_side(reads, chrom, a, side):
    """Per read holding the flank of this end: the spacers from this end inwards (canonical: flank, then the array)."""
    a0, a1 = int(a["start"]), int(a["end"])
    if side == "left":
        flank, far, rep = chrom[max(0, a0 - 1 - FLANK):a0 - 1], chrom[a1:a1 + FLANK], a["repeat"]
        wide = chrom[max(0, a0 - 1 - 2100):a0 - 1]
    else:
        flank, far, rep = rc(chrom[a1:a1 + FLANK]), rc(chrom[max(0, a0 - 1 - FLANK):a0 - 1]), rc(a["repeat"])
        wide = rc(chrom[a1:a1 + 2100])
    if len(flank) < 100:
        return []
    k = max(1, int(0.01 * len(flank)))
    out = []
    for name, q in reads.items():
        t = q if side == "left" else rc(q)
        h = hw(flank, t, k)
        if h is None:
            continue
        ed, _, fe = h
        spacers, stop = walk_array(t, rep, max(0, fe - 5))
        if not spacers:
            continue
        complete = False
        if len(far) >= 100:
            f = hw(far, t[stop:stop + len(far) + 200], max(1, int(0.05 * len(far))))
            complete = f is not None and f[1] <= 120
        # identity of the read outside the array: up to 2 kb of the flank beyond this end (the read's whole-alignment
        # identity counts the array's own differences)
        part = t[max(0, fe - 2000):fe]
        if len(part) >= 600:
            w = edlib.align(part, wide, mode="HW", task="distance", k=int(0.06 * len(part)))["editDistance"]
            FLANK_IDENTITY[(a["array"], side, name)] = round(1 - w / len(part), 5) if w >= 0 else 0.94
        out.append((name, round(1 - ed / len(flank), 4), complete, spacers))
    return out


def label_spacers(found, ref_spacers, known_new):
    """a<k> for the k-th reference spacer (leader first, <= 2 edits), n<k> for a new one (clustered at <= 2 edits).
    An array can hold one spacer sequence at several positions (a duplicated spacer or block of spacers): among the
    reference spacers at the smallest distance the label is the first one AFTER the reference spacer this read showed
    last, so that a read with both copies gets both positions. Labelling by sequence alone gave both copies one
    position, and every read of a clonal isolate then showed a deletion of the other (2026-11-15)."""
    labels = []
    prev = -1
    for s in found:
        dist = [(edlib.align(s, r, mode="NW", task="distance")["editDistance"], i) for i, r in enumerate(ref_spacers)]
        best = min(dist, default=(99, -1))
        if best[0] <= 2:
            ties = [i for d, i in dist if d == best[0]]
            prev = next((i for i in ties if i > prev), ties[0])
            labels.append(f"a{prev + 1}")
            continue
        hit = None
        for seq, lab in known_new.items():
            if abs(len(seq) - len(s)) <= 2 and edlib.align(s, seq, mode="NW", task="distance", k=2)["editDistance"] != -1:
                hit = lab
                break
        if hit is None:
            hit = f"n{len(known_new) + 1}"
            known_new[s] = hit
        labels.append(hit)
    return labels


# ---------------------------------------------------------------- spacer targets
def spacer_targets(out, spacers, subjects, repeats, threads):
    """{spacer seq: [(set, subject, start, end, strand, edit)]} by blastn-short, <= 2 edits over the whole spacer;
    a hit beside a copy of any array repeat of the genome is an array and is dropped."""
    fa = f"{out}/spacers.fa"
    names = {}
    with open(fa, "w") as fh:
        for s in spacers:
            names[f"q{len(names)}"] = s
            fh.write(f">q{len(names) - 1}\n{s}\n")
    db = f"{out}/subjects.fa"
    seqs = {}
    with open(db, "w") as fh:
        for label, path, keep in subjects:
            for name, seq in read_fasta(path).items():
                if keep is not None and name not in keep:
                    continue
                key = f"{label}|{name}"
                seqs[key] = seq
                fh.write(f">{key}\n{seq}\n")
    subprocess.run(["makeblastdb", "-in", db, "-dbtype", "nucl"], check=True, stdout=subprocess.DEVNULL)
    res = subprocess.run(["blastn", "-task", "blastn-short", "-query", fa, "-db", db, "-word_size", "8", "-evalue", "1",
                          "-dust", "no", "-max_target_seqs", "5000", "-num_threads", str(threads), "-outfmt",
                          "6 qseqid sseqid length mismatch gapopen qstart qend sstart send qlen"],
                         check=True, capture_output=True, text=True)
    hits, seen = collections.defaultdict(list), set()
    for line in res.stdout.splitlines():
        q, t, alen, mm, gap, qs, qe, ss, se, qlen = line.split("\t")
        mm, gap, qs, qe, ss, se, qlen = map(int, (mm, gap, qs, qe, ss, se, qlen))
        edit = mm + gap + (qs - 1) + (qlen - qe)
        if edit > 2:
            continue
        lo, hi = min(ss, se), max(ss, se)
        flank = seqs[t][max(0, lo - 1 - 70):hi + 70]
        if any(hw(x, flank, int(0.2 * len(r))) for r in repeats for x in (r, rc(r))):
            continue
        key = (q, t, lo)
        if key in seen:
            continue
        seen.add(key)
        label, subject = t.split("|", 1)
        hits[names[q]].append((label, subject, lo, hi, "+" if ss < se else "-", edit))
    return hits, seqs


# ---------------------------------------------------------------- prophage states
def junction_probes(chrom, rec, insert, homlen=0):
    """attB / attL / attR / attP probes of a record (arms of JUNC bp + the junction homology: with an att repeat of
    150 bp the empty site and the occupied junction are the same sequence over a 150 bp arm, cow_bioreactor_2_297_C
    DEL_57); None when the record form is not handled."""
    pos, end = int(rec["pos"]), int(rec["end"])

    def parts(arm):
        if rec["svtype"] == "DEL":
            return chrom[pos - 1:end], chrom[max(0, pos - 1 - arm):pos - 1], chrom[end:end + arm]
        if rec["svtype"] == "INS" or (rec["svtype"] == "REP" and end - pos <= 1000):
            if insert is None:
                return None
            return insert, chrom[max(0, pos - arm):pos], (chrom[pos:pos + arm] if rec["svtype"] == "INS"
                                                          else chrom[end:end + arm])
        return None

    def run(x, y):
        """Length over which x and y agree from their starts (<= 10 % mismatches, ended by 8 mismatches in 20)."""
        mm, best, recent = 0, 0, []
        for i, (p, q) in enumerate(zip(x, y), 1):
            bad = p != q
            mm += bad
            recent.append(bad)
            if len(recent) > 20:
                recent.pop(0)
            if sum(recent) >= 8:
                break
            if mm <= 0.1 * i:
                best = i
        return best if best >= 15 else 0

    probe = parts(2000)
    if probe is None:
        return None
    body, left, right = probe
    # the att repeat: the allele's start repeats the right flank, its end repeats the left flank (the VCF's HOMLEN is
    # the exact junction homology only)
    own = max(run(body, right), run(body[::-1], left[::-1]))
    arm = JUNC + min(max(int(homlen), own), 1500)
    body, left, right = parts(arm)
    if len(body) < 2 * arm or len(left) < arm or len(right) < arm:
        return None
    return dict(attB=left + right, attL=left + body[:arm], attR=body[-arm:] + right, attP=body[-arm:] + body[:arm])


def classify_junction(seq, probes, margin=10):
    """The probe the read holds at identity >= 0.98, when every other probe is at least `margin` edits worse."""
    best = []
    for name, p in probes.items():
        k = int(0.02 * len(p))
        d = min((h[0] for h in (hw(p, t, k + margin) for t in (seq, rc(seq))) if h), default=None)
        if d is not None:
            best.append((d, name, k))
    best.sort()
    if not best or best[0][0] > best[0][2]:
        return None
    if len(best) > 1 and best[1][0] < best[0][0] + margin:
        return None
    return best[0][1]


# ---------------------------------------------------------------- one genome
def run_genome(g, screen, out, args):
    os.makedirs(out, exist_ok=True)
    ref = read_fasta(g["fa"])
    bam_path = args.bam.get(g["genome"]) or f"{BATCH}/{g['category']}/genomes/{g['genome']}/{g['genome']}.nc.bam"
    bam = pysam.AlignmentFile(bam_path)
    arrays = [a for a in screen["arrays"] if a["genome"] == g["genome"] and int(a["n_repeats"]) >= 4
              and float(a["redundant_fraction"]) <= 0.3]
    targets = [t for t in screen["targets"] if t["genome"] == g["genome"]]
    viral = [t for t in targets if t["viral"] and int(t["seq_len"]) >= 5000]
    ref_spacers = collections.defaultdict(list)
    for s in screen["spacers"]:
        if s["genome"] == g["genome"]:
            ref_spacers[s["array"]].append(s["seq"])
    units = {}
    minced = f"{args.screen}/minced/{g['category']}__{g['genome']}.txt"
    if os.path.exists(minced):
        from crispr_prophage_screen import parse_minced
        for n, (contig, u) in enumerate(parse_minced(minced), 1):
            units[f"{g['genome']}|a{n}"] = u

    cas = cas_genes(ref, arrays, f"{args.out}/cas_pfam.hmm") if arrays else []
    write_tsv(f"{out}/cas_genes.tsv", cas, ["array", "gene_start", "gene_end", "strand", "pfam", "score", "side",
                                            "distance"])

    # reads of both ends of every array
    raw = {}
    for a in arrays:
        reads = locus_reads(bam, a["contig"], int(a["start"]) - 500, int(a["end"]) + 500)
        for side in ("left", "right"):
            raw[(a["array"], side)] = array_reads_one_side(reads, ref[a["contig"]], a, side)

    # labels (per array and side: reference spacers counted from that end)
    labelled, all_spacers = {}, {}
    for a in arrays:
        for side in ("left", "right"):
            refs = ref_spacers[a["array"]] if side == "left" else [rc(s) for s in reversed(ref_spacers[a["array"]])]
            new = {}
            rows = []
            for name, ident, complete, spacers in raw[(a["array"], side)]:
                labs = label_spacers(spacers, refs, new)
                rows.append((name, ident, complete, spacers, labs))
                for s, lab in zip(spacers, labs):
                    all_spacers.setdefault(s, set()).add((a["array"], side, lab))
            for k, s in enumerate(refs, 1):
                all_spacers.setdefault(s, set()).add((a["array"], side, f"a{k}"))
            labelled[(a["array"], side)] = rows

    # targets of every spacer
    subjects = [("R", f"{args.screen}/targets.fa", {t["target"] for t in targets}), ("G", g["fa"], None)]
    phage = [p for p in screen["phage"] if p["sample"] == g["sample"] and g["sample"]]
    phage_fa = f"{out}/sample_phages.fa"
    if phage:
        with open(phage_fa, "w") as fh:
            for p in phage:
                path = f"{BATCH}/phage/genomes/{p['genome_id']}/{p['genome_id']}.fa"
                if os.path.exists(path):
                    for name, seq in read_fasta(path).items():
                        fh.write(f">{name}\n{seq}\n")
        subjects.append(("F", phage_fa, None))
    hits, subj_seqs = ({}, {})
    if all_spacers:
        hits, subj_seqs = spacer_targets(out, list(all_spacers), subjects, [a["repeat"] for a in arrays], args.threads)
    tinfo = {t["target"]: t for t in targets}

    def target_tags(seq):
        tags = []
        for label, subject, lo, hi, strand, edit in hits.get(seq, []):
            if label == "R":
                t = tinfo[subject]
                tags.append(("P" if t["viral"] and int(t["seq_len"]) >= 5000 else "E") + ":" + t["record"])
            elif label == "G":
                tags.append("G")
            else:
                tags.append("F:" + subject)
        order = {"P": 0, "E": 1, "G": 2, "F": 3}
        return sorted(set(tags), key=lambda x: (order[x[0]], x))

    lab_rows = []
    for seq, uses in all_spacers.items():
        tags = target_tags(seq)
        for array, side, lab in sorted(uses):
            lab_rows.append(dict(array=array, side=side, label=lab, seq=seq, targets=";".join(tags),
                                 hits=";".join(f"{l}|{s}:{lo}{st}~{e}" for l, s, lo, hi, st, e in hits.get(seq, []))))
    write_tsv(f"{out}/spacer_labels.tsv", lab_rows, ["array", "side", "label", "seq", "targets", "hits"])

    # read rows, states, orientation
    read_rows, state_rows, orient_rows = [], [], []
    for a in arrays:
        u = units.get(a["array"], [])
        mm = lambda x: sum(p != q for p, q in zip(x, a["repeat"])) + abs(len(x) - len(a["repeat"]))
        first_mm, last_mm = (mm(u[0][1]), mm(u[-1][1])) if u else ("", "")
        casn = [c for c in cas if c["array"] == a["array"] and re.search(r"cas1|cas2", c["pfam"], re.I)]
        cas_side = min(casn, key=lambda c: c["distance"])["side"] if casn else ""
        any_cas = sorted({c["pfam"] for c in cas if c["array"] == a["array"]})
        new_at = {}
        for side in ("left", "right"):
            rows = labelled[(a["array"], side)]
            states = collections.Counter()
            n_new = 0
            for name, ident, complete, spacers, labs in rows:
                lead_new = []
                for lab in labs:
                    if lab.startswith("a"):
                        break
                    lead_new.append(lab)
                first_ref = next((int(x[1:]) for x in labs if x.startswith("a")), 0)
                n_new += bool(lead_new)
                tags = [";".join(target_tags(s)) for s in spacers]
                viral_any = sorted({t.split(":", 1)[1] for tag in tags for t in tag.split(";") if t.startswith("P:")})
                states[" ".join(f"{x}[{t}]" if t else x for x, t in list(zip(labs, tags))[:args.state_len])] += 1
                read_rows.append(dict(genome=g["genome"], array=a["array"], side=side, read=name, flank_identity=ident,
                                      read_identity=READ_IDENTITY.get(name, ""),
                                      flank2k_identity=FLANK_IDENTITY.get((a["array"], side, name), ""),
                                      complete=int(complete), n_spacers=len(labs), n_new_leader=len(lead_new),
                                      first_ref_index=first_ref,
                                      new_leader_targets=",".join(t or "-" for t in tags[:len(lead_new)]),
                                      viral_any=",".join(viral_any),
                                      order=" ".join(f"{x}[{t}]" if t else x for x, t in zip(labs, tags))))
            for state, n in states.most_common():
                state_rows.append(dict(genome=g["genome"], array=a["array"], side=side, reads=n, state=state))
            new_at[side] = (n_new, len(rows))
        if first_mm != "" and abs(first_mm - last_mm) >= 2:
            leader, basis = ("right" if first_mm > last_mm else "left"), "degenerate terminal repeat = trailer"
        elif cas_side in ("left", "right"):
            leader, basis = cas_side, "cas1 / cas2 side"
        elif new_at["left"][0] != new_at["right"][0]:
            leader, basis = max(new_at, key=lambda s: new_at[s][0]), "end where reads carry new spacers"
        else:
            leader, basis = "", "undecided"
        orient_rows.append(dict(genome=g["genome"], array=a["array"], contig=a["contig"], start=a["start"], end=a["end"],
                                n_repeats=a["n_repeats"], repeat=a["repeat"], first_repeat_mm=first_mm,
                                last_repeat_mm=last_mm, cas1_cas2_side=cas_side, cas_pfam=",".join(any_cas),
                                reads_left=new_at["left"][1], reads_new_left=new_at["left"][0],
                                reads_right=new_at["right"][1], reads_new_right=new_at["right"][0],
                                leader=leader, basis=basis))
    write_tsv(f"{out}/array_reads.tsv", read_rows, ["genome", "array", "side", "read", "flank_identity",
                                                    "read_identity", "flank2k_identity", "complete",
                                                    "n_spacers", "n_new_leader", "first_ref_index",
                                                    "new_leader_targets", "viral_any", "order"])
    write_tsv(f"{out}/array_states.tsv", state_rows, ["genome", "array", "side", "reads", "state"])
    write_tsv(f"{out}/arrays_oriented.tsv", orient_rows, ["genome", "array", "contig", "start", "end", "n_repeats",
                                                          "repeat", "first_repeat_mm", "last_repeat_mm",
                                                          "cas1_cas2_side", "cas_pfam", "reads_left", "reads_new_left",
                                                          "reads_right", "reads_new_right", "leader", "basis"])

    # prophage states
    tfa = pysam.FastaFile(f"{args.screen}/targets.fa")
    recruited = {}
    rpath = f"{g['dir']}/{g['genome']}.extended.recruited.fa"
    if os.path.exists(rpath):
        recruited = read_fasta(rpath)
    pro_rows, att_rows = [], []
    homlen, graph = {}, {}
    with open(g["vcf"]) as fh:
        for line in fh:
            if not line.startswith("#"):
                f = line.split("\t", 8)
                m = re.search(r"(?:^|;)HOMLEN=(\d+)", f[7])
                homlen[f[2]] = int(m.group(1)) if m else 0
                m = re.search(r"(?:^|;)GRAPH_AF=([0-9.]+)", f[7])
                graph[f[2]] = m.group(1) if m else ""
    for t in viral:
        contig = next(iter(ref)) if len(ref) == 1 else None
        contig = contig or t["target"]
        chrom = ref[contig] if contig in ref else None
        if chrom is None:
            continue
        insert = tfa.fetch(t["target"]) if t["svtype"] != "DEL" else None
        probes = junction_probes(chrom, t, insert, homlen.get(t["record"], 0))
        if probes is None:
            pro_rows.append(dict(genome=g["genome"], record=t["record"], svtype=t["svtype"], pos=t["pos"], end=t["end"],
                                 seq_len=t["seq_len"], vcf_af=t["af"], vcf_support=t["support"], note="form not handled"))
            continue
        pos, end = int(t["pos"]), int(t["end"])
        arm = JUNC + min(homlen.get(t["record"], 0), 1000)
        reads = locus_reads(bam, contig, pos - arm - 50, pos + arm + 50)
        if t["svtype"] == "DEL":
            reads.update(locus_reads(bam, contig, end - arm - 50, end + arm + 50))
        calls = {name: classify_junction(q, probes) for name, q in reads.items()}
        counts = collections.Counter(filter(None, calls.values()))
        ids = collections.defaultdict(list)
        for name, c in calls.items():
            if c:
                att_rows.append(dict(genome=g["genome"], record=t["record"], read=name, junction=c,
                                     read_identity=READ_IDENTITY.get(name, "")))
                if READ_IDENTITY.get(name) is not None:
                    ids["occupied" if c in ("attL", "attR") else c].append(READ_IDENTITY[name])
        med = lambda v: round(sorted(v)[len(v) // 2], 5) if v else ""
        attp_rec = sum(1 for q in recruited.values() if classify_junction(q, {"attP": probes["attP"]}) == "attP")
        occ = (counts["attL"] + counts["attR"]) / 2
        p, lo, hi = wilson(occ, occ + counts["attB"])
        pro_rows.append(dict(genome=g["genome"], record=t["record"], svtype=t["svtype"], pos=pos, end=end,
                             seq_len=t["seq_len"], vcf_af=t["af"], vcf_support=t["support"], filter=t["filter"],
                             graph_af=graph.get(t["record"], ""), homlen=homlen.get(t["record"], 0),
                             attL=counts["attL"], attR=counts["attR"], attB=counts["attB"], attP_bam=counts["attP"],
                             attP_recruited=attp_rec, f_occupied=round(p, 4), lo=round(lo, 4), hi=round(hi, 4),
                             id_median_occupied=med(ids["occupied"]), id_median_attB=med(ids["attB"]), note=""))
    write_tsv(f"{out}/prophage_states.tsv", pro_rows, ["genome", "record", "svtype", "pos", "end", "seq_len", "vcf_af",
                                                       "vcf_support", "filter", "graph_af", "homlen", "attL", "attR", "attB",
                                                       "attP_bam",
                                                       "attP_recruited", "f_occupied", "lo", "hi", "id_median_occupied",
                                                       "id_median_attB", "note"])
    write_tsv(f"{out}/prophage_reads.tsv", att_rows, ["genome", "record", "read", "junction", "read_identity"])

    # exclusion bound, per oriented array x prophage
    leader_of = {o["array"]: o["leader"] for o in orient_rows}
    pro = {r["record"]: r for r in pro_rows if r.get("note") == ""}
    exc = []
    for a in arrays:
        side = leader_of.get(a["array"])
        if not side:
            continue
        rows = [r for r in read_rows if r["array"] == a["array"] and r["side"] == side]
        complete = [r for r in rows if r["complete"]]
        use, basis = (complete, "reads spanning the array") if len(complete) >= 20 else (rows, "reads holding the leader flank")
        for rec, pr in pro.items():
            k = sum(1 for r in use if rec in r["viral_any"].split(","))
            if not k and not any(rec in r["viral_any"].split(",") for r in rows):
                continue
            f, lo, hi = wilson(k, len(use))
            exc.append(dict(genome=g["genome"], array=a["array"], leader=side, record=rec, array_reads=len(use),
                            reads_with_spacer=k, f_spacer=round(f, 4), f_spacer_lo=round(lo, 4), f_spacer_hi=round(hi, 4),
                            f_occupied=pr["f_occupied"], f_occupied_lo=pr["lo"], f_occupied_hi=pr["hi"],
                            sum=round(f + pr["f_occupied"], 4), sum_hi=round(hi + pr["hi"], 4), read_basis=basis,
                            distance_bp=min(abs(int(pr["pos"]) - int(a["end"])), abs(int(a["start"]) - int(pr["end"])))))
    write_tsv(f"{out}/exclusion.tsv", exc, ["genome", "array", "leader", "record", "array_reads", "reads_with_spacer",
                                            "f_spacer", "f_spacer_lo", "f_spacer_hi", "f_occupied", "f_occupied_lo",
                                            "f_occupied_hi", "sum", "sum_hi", "read_basis", "distance_bp"])

    # protospacers on the viral records
    genes = collections.defaultdict(list)
    for sub in ("annot", "annot_gap500"):
        path = f"{g['dir']}/{sub}/sv_genes.tsv"
        if os.path.exists(path):
            for r in tsv_rows(path):
                if r["start"].isdigit() and r.get("feature_type", "cds").lower() == "cds":
                    genes[r["sv_id"]].append(r)
    proto = []
    for seq, uses in all_spacers.items():
        for label, subject, lo, hi, strand, edit in hits.get(seq, []):
            if label != "R" or not (tinfo[subject]["viral"] and int(tinfo[subject]["seq_len"]) >= 5000):
                continue
            s = subj_seqs[f"R|{subject}"]
            up, down = s[max(0, lo - 11):lo - 1], s[hi:hi + 10]
            if strand == "-":
                up, down = rc(down), rc(up)
            rec = tinfo[subject]["record"]
            gene = [x["product"] for x in genes.get(rec, []) if int(x["start"]) <= lo <= int(x["end"])]
            for array, side, lab in sorted(uses):
                proto.append(dict(genome=g["genome"], array=array, side=side, label=lab, spacer=seq, record=rec,
                                  start=lo, end=hi, strand=strand, edit=edit, flank5=up, flank3=down,
                                  gene=gene[0] if gene else "intergenic"))
    write_tsv(f"{out}/protospacers.tsv", proto, ["genome", "array", "side", "label", "spacer", "record", "start", "end",
                                                 "strand", "edit", "flank5", "flank3", "gene"])
    print(f"{g['genome']}: arrays {len(arrays)}, array reads {len(read_rows)}, viral records {len(viral)}, "
          f"leaders {[(o['array'].split('|')[1], o['leader'], o['basis']) for o in orient_rows]}", flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--screen", required=True, help="output folder of crispr_prophage_screen.py")
    ap.add_argument("--out", required=True)
    ap.add_argument("--genomes", nargs="+", required=True)
    ap.add_argument("--bam", nargs="*", default=[], help="genome=path overrides of the BAM")
    ap.add_argument("--state-len", type=int, default=8)
    ap.add_argument("--threads", type=int, default=8)
    args = ap.parse_args()
    args.bam = dict(x.split("=", 1) for x in args.bam)
    os.makedirs(args.out, exist_ok=True)
    screen = dict(arrays=list(tsv_rows(f"{args.screen}/arrays.tsv")), spacers=list(tsv_rows(f"{args.screen}/spacers.tsv")),
                  targets=list(tsv_rows(f"{args.screen}/targets.tsv")), phage=[])
    pm = f"{BATCH}/phage/manifest.tsv"
    if os.path.exists(pm):
        screen["phage"] = list(tsv_rows(pm))
    genomes = {g["genome"]: g for g in tsv_rows(f"{args.screen}/genomes.tsv")}
    for name in args.genomes:
        run_genome(genomes[name], screen, f"{args.out}/{name}", args)


if __name__ == "__main__":
    csv.field_size_limit(1 << 30)
    main()
