#!/usr/bin/env python
"""Are there integron cassette InDels (cassette gain, loss, replacement = "shuffling") among the InDels of a release?
(shuai 2026-12-08: "看看我们的indel set 有整合子的cassette shuffling 吗".)

An integron = an integrase gene intI (tyrosine recombinase with the IntI-specific insert), the attI site beside it and
an array of gene cassettes, each ending in an attC site. IntI excises a cassette as a circle (attC x attC) and
inserts it at attI, so cells of one population differ in which cassettes the array holds and in their order: against
ONE assembled genome that is a deletion (a cassette the genome has and some cells lost), an insertion (a cassette some
cells have and the genome lacks) or a replacement, with both ends at attC / attI sites.

Evidence used (no gene annotation is trusted for it)
  genome   IntegronFinder 2 (--local-max --circ) on every circular genome of the release: `complete` integron (intI +
           attC array), `In0` (intI alone), `CALIN` (attC cluster lacking an integrase).
  insert   cmsearch of IntegronFinder's attC model (attc_4.cm, -Z 6 -E 1) over the InDel sequences: an inserted
           cassette is not in the reference genome, so the genome scan cannot see its attC.
  record   an InDel record is a cassette event when it lies in or at an integron: its interval overlaps the integron
           interval widened by --pad bp (default 500; an insertion at attI sits just outside the first attC), or it is
           an INS / REP within the same window. Classes:
             cassette_array   in a complete integron or a CALIN, and the record's own sequence (or the genome
                              interval it removes) holds >= 1 attC: one or more whole cassettes gained / lost
             in_array_no_attC in a complete integron or a CALIN, no attC in the record: a change inside a cassette or
                              a cassette whose attC the model does not find
             at_In0           at an intI without an array (the first cassette of an empty platform, or another event)
           and separately `attC_elsewhere`: a record whose sequence holds >= 2 attC sites but no integron is called
           near it in the genome (an array the genome lacks altogether, or a CALIN below IntegronFinder's rule).

Steps
  list       -> W/chunks/chunk_<k>.tsv (genome_id, genome FASTA), W/indel_seqs.fna (link)
  (SLURM)    scripts/run_integron_finder_slurm.sh W   (array: task 0 = attC in the InDel sequences, 1..N = genomes)
  collect    -> W/integrons.tsv (one row per integron: genome, type, interval, n attC, n intI, cassette ORFs),
                W/integron_elements.tsv (every intI / attC / protein row), W/genomes_scanned.tsv
  intersect  -> W/cassette_records.tsv (one row per record in or at an integron, with its class and the attC sites
                it spans), W/summary.md
  relocate   -> W/relocation/inserted_vs_own_genome.tsv (is an inserted sequence a copy of a cassette of the same
                array, of another integron, of another place, or new to the genome)
  stats      -> W/stats.md (enrichment, ends at attC, records per integron, sizes, sources), W/records_with_source.tsv
An integron that wraps the origin of its circular genome is written with start > end.

usage (env sv_bench): python bench/integron_shuffling.py list|collect|intersect|relocate|stats [--work W] [--release D] [--chunks 12]
                             [--pad 500]
"""
import argparse
import collections
import csv
import glob
import os

F = "/groups/banfield/projects/multienv/findel"
W_DEFAULT = f"{F}/integron_shuffling/2026-12-08"
RELEASE_DEFAULT = f"{F}/release/complete_indels_2026-11-24"
csv.field_size_limit(10 ** 9)


def tsv(fn):
    with open(fn) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(fn, header, rows):
    with open(fn, "w", newline="") as fo:
        w = csv.writer(fo, delimiter="\t")
        w.writerow(header)
        w.writerows(rows)
    print(f"{fn}: {len(rows)} rows")


def step_list(a):
    W = a.work
    os.makedirs(f"{W}/chunks", exist_ok=True)
    gen = tsv(f"{a.release}/genomes.tsv")
    bad = [g["genome_id"] for g in gen
           if os.path.splitext(os.path.basename(g["genome_fasta"]))[0] != g["genome_id"]]
    # IntegronFinder names its result folder after the FASTA file: the collect step needs the map when they differ
    write_tsv(f"{W}/genome_fasta_stems.tsv", ["genome_id", "fasta_stem", "genome_fasta"],
              [[g["genome_id"], os.path.splitext(os.path.basename(g["genome_fasta"]))[0], g["genome_fasta"]]
               for g in gen])
    print(f"{len(gen)} genomes; FASTA stem differs from the genome id in {len(bad)}")
    stems = collections.Counter(os.path.splitext(os.path.basename(g["genome_fasta"]))[0] for g in gen)
    dup = [s for s, n in stems.items() if n > 1]
    assert not dup, f"two genomes share a FASTA stem (their result folders would collide): {dup[:5]}"
    gen.sort(key=lambda g: -int(g["genome_length"]))             # round robin by size: chunks of equal work
    for k in range(a.chunks):
        with open(f"{W}/chunks/chunk_{k + 1}.tsv", "w") as fo:
            for g in gen[k::a.chunks]:
                fo.write(f"{os.path.splitext(os.path.basename(g['genome_fasta']))[0]}\t{g['genome_fasta']}\n")
    link = f"{W}/indel_seqs.fna"
    if not os.path.lexists(link):
        os.symlink(f"{a.release}/complete_indels_ge500bp.fna", link)
    print(f"submit: sbatch -c 24 --qos standard_expand --array=0-{a.chunks}%6 scripts/run_integron_finder_slurm.sh {W}")


def step_collect(a):
    W = a.work
    stems = {r["fasta_stem"]: r["genome_id"] for r in tsv(f"{W}/genome_fasta_stems.tsv")}
    length = {g["genome_id"]: int(g["genome_length"]) for g in tsv(f"{a.release}/genomes.tsv")}
    integ, elems, scanned = [], [], []
    for stem, gid in sorted(stems.items()):
        d = f"{W}/genomes/Results_Integron_Finder_{stem}"
        summ = glob.glob(f"{d}/*.summary")
        if not summ:
            scanned.append([gid, 0, "", "", ""])
            continue
        s = [l for l in open(summ[0]) if not l.startswith("#")]
        n = dict(CALIN=0, complete=0, In0=0)
        for line in s[1:]:
            f = dict(zip(s[0].split(), line.split()))
            for k in n:
                n[k] += int(f[k])
        scanned.append([gid, 1, n["complete"], n["In0"], n["CALIN"]])
        rows = [l for l in open(glob.glob(f"{d}/*.integrons")[0]) if not l.startswith("#")]
        if len(rows) < 2:
            continue
        hdr = rows[0].rstrip("\n").split("\t")
        by = collections.defaultdict(list)
        for line in rows[1:]:
            f = dict(zip(hdr, line.rstrip("\n").split("\t")))
            by[(f["ID_replicon"], f["ID_integron"])].append(f)
            elems.append([gid, f["ID_replicon"], f["ID_integron"], f["type"], f["type_elt"], f["annotation"],
                          f["element"], f["pos_beg"], f["pos_end"], f["strand"], f["evalue"], f["model"]])
        for (rep, iid), fl in sorted(by.items()):
            # IntegronFinder --circ joins elements across the origin of the circular replicon: such an integron is
            # the interval from the element after the largest gap to the element before it, written start > end
            # (the min / max of its positions would be the whole genome: wwtp_slu1_9_C, soil_s1_2_58_C)
            iv = sorted((int(f["pos_beg"]), int(f["pos_end"])) for f in fl)
            lo, hi = iv[0][0], max(e for _, e in iv)
            bp = hi - lo + 1
            gaps = [(iv[k + 1][0] - max(e for _, e in iv[:k + 1]), k) for k in range(len(iv) - 1)]
            if gaps and max(gaps)[0] > length[gid] / 2:
                k = max(gaps)[1]
                lo, hi = iv[k + 1][0], max(e for _, e in iv[:k + 1])
                bp = length[gid] - lo + 1 + hi
            attc = sorted((int(f["pos_beg"]), int(f["pos_end"])) for f in fl if f["type_elt"] == "attC")
            inti = [f for f in fl if f["annotation"] == "intI"]
            prot = [f for f in fl if f["type_elt"] == "protein" and f["annotation"] != "intI"]
            integ.append([gid, rep, iid, fl[0]["type"], lo, hi, bp, len(attc), len(inti), len(prot),
                          ";".join(f"{b}-{e}" for b, e in attc),
                          ";".join(f"{f['pos_beg']}-{f['pos_end']}" for f in inti)])
    write_tsv(f"{W}/genomes_scanned.tsv", ["genome_id", "scanned", "complete", "In0", "CALIN"], scanned)
    write_tsv(f"{W}/integrons.tsv", ["genome_id", "replicon", "integron", "type", "start", "end", "bp", "n_attC",
                                     "n_intI", "n_cassette_orfs", "attC_sites", "intI_genes"], integ)
    write_tsv(f"{W}/integron_elements.tsv", ["genome_id", "replicon", "integron", "type", "type_elt", "annotation",
                                             "element", "pos_beg", "pos_end", "strand", "evalue", "model"], elems)
    miss = [r[0] for r in scanned if not r[1]]
    print(f"scanned {len(scanned) - len(miss)} / {len(scanned)} genomes; not scanned: {miss[:10]}")
    print("integrons by type:", dict(collections.Counter(r[3] for r in integ)))
    print("genomes with >= 1:", len({r[0] for r in integ}))


def segments(it, pad=0, length=None):
    """Linear intervals of an integron row (two when it wraps the origin, start > end)."""
    s, e = int(it["start"]) - pad, int(it["end"]) + pad
    if int(it["start"]) <= int(it["end"]):
        return [(s, e)]
    return [(s, length or 10 ** 12), (1, e)]


def overlaps(it, s, e, pad=0):
    return any(s <= hi and e >= lo for lo, hi in segments(it, pad))


def insert_attc(W):
    """{sequence name: [(start, end, strand, evalue)]} of the attC hits in the InDel sequences."""
    out = collections.defaultdict(list)
    fn = f"{W}/indel_attc.tbl"
    if not os.path.exists(fn):
        return None
    for line in open(fn):
        if line.startswith("#"):
            continue
        f = line.split()
        s, e = sorted((int(f[7]), int(f[8])))
        out[f[0]].append((s, e, f[9], float(f[15])))
    return out


def step_intersect(a):
    W = a.work
    integ = tsv(f"{W}/integrons.tsv")
    by_genome = collections.defaultdict(list)
    for r in integ:
        by_genome[r["genome_id"]].append(r)
    gen = {g["genome_id"]: g for g in tsv(f"{a.release}/genomes.tsv")}
    ins_attc = insert_attc(W)
    assert ins_attc is not None, "run task 0 of scripts/run_integron_finder_slurm.sh first (indel_attc.tbl)"
    rows, elsewhere, n_rec = [], [], 0
    with open(f"{a.release}/complete_indels_ge500bp.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            n_rec += 1
            uid = r["record_uid"]
            s, e = int(r["start"]), int(r["end"])
            hits = {k: v for k, v in ins_attc.items() if k == uid or k.startswith(uid + "|")} \
                if (uid in ins_attc or f"{uid}|inserted" in ins_attc or f"{uid}|removed" in ins_attc) else {}
            n_ins = sum(len(v) for k, v in hits.items() if not k.endswith("|removed"))
            n_rem = sum(len(v) for k, v in hits.items() if k.endswith("|removed"))
            if r["type"] == "DEL":                               # the sequence of a DEL is the removed segment
                n_rem, n_ins = n_ins, 0
            best = None
            for it in by_genome.get(r["genome_id"], []):
                if overlaps(it, s, e, a.pad):
                    best = it if best is None or int(it["n_attC"]) > int(best["n_attC"]) else best
            if best is None:
                if n_ins + n_rem >= 2:
                    elsewhere.append([uid, r["genome_id"], r["tax_phylum"], r["tax_genus"], r["habitat"], r["type"],
                                      r["start"], r["end"], r["removed_bp"], r["inserted_bp"], r["af"], r["support"],
                                      r["filter"], n_ins, n_rem, r["sv_class"]])
                continue
            genome_attc = [x for x in best["attC_sites"].split(";") if x]
            spanned = [x for x in genome_attc if s <= int(x.split("-")[1]) and e >= int(x.split("-")[0])]
            n_att = n_ins + n_rem if (n_ins + n_rem) else len(spanned)
            if best["type"] == "In0":
                cls = "at_In0"
            elif n_att >= 1:
                cls = "cassette_array"
            else:
                cls = "in_array_no_attC"
            rows.append([uid, r["genome_id"], r["tax_phylum"], r["tax_genus"], r["tax_species"], r["habitat"],
                         r["type"], r["start"], r["end"], r["removed_bp"], r["inserted_bp"], r["af"], r["support"],
                         r["filter"], r["closure"], cls, best["integron"], best["type"], best["start"], best["end"],
                         best["n_attC"], best["n_intI"], n_ins, n_rem, len(spanned), ";".join(spanned),
                         r["sv_class"], r["key_genes"]])
    write_tsv(f"{W}/cassette_records.tsv",
              ["record_uid", "genome_id", "phylum", "genus", "species", "habitat", "type", "start", "end",
               "removed_bp", "inserted_bp", "af", "support", "filter", "closure", "class", "integron",
               "integron_type", "integron_start", "integron_end", "integron_n_attC", "integron_n_intI",
               "attC_in_inserted_seq", "attC_in_removed_seq", "genome_attC_spanned", "genome_attC_spanned_sites",
               "finddel_sv_class", "key_genes"], rows)
    write_tsv(f"{W}/attC_elsewhere_records.tsv",
              ["record_uid", "genome_id", "phylum", "genus", "habitat", "type", "start", "end", "removed_bp",
               "inserted_bp", "af", "support", "filter", "attC_in_inserted_seq", "attC_in_removed_seq",
               "finddel_sv_class"], elsewhere)
    scanned = tsv(f"{W}/genomes_scanned.tsv")
    with open(f"{W}/summary.md", "w") as fo:
        def say(line=""):
            print(line)
            fo.write(line + "\n")
        say("# Integron cassette InDels in release " + os.path.basename(a.release))
        say()
        say(f"- genomes scanned by IntegronFinder: {sum(int(r['scanned']) for r in scanned)} / {len(scanned)}")
        t = collections.Counter(r["type"] for r in integ)
        say(f"- integrons: complete {t['complete']}, In0 {t['In0']}, CALIN {t['CALIN']}, in "
            f"{len({r['genome_id'] for r in integ})} genomes")
        ph = collections.Counter(gen[r["genome_id"]]["tax_phylum"] for r in integ if r["type"] == "complete")
        say(f"- complete integrons by phylum: {dict(ph.most_common())}")
        say(f"- InDel records in the table: {n_rec}; in or at an integron (pad {a.pad} bp): {len(rows)}")
        c = collections.Counter((r[15], r[6]) for r in rows)
        for cls in ("cassette_array", "in_array_no_attC", "at_In0"):
            say(f"  - {cls}: {sum(v for (k, _t), v in c.items() if k == cls)} "
                f"({', '.join(f'{t} {v}' for (k, t), v in sorted(c.items()) if k == cls)}), genomes "
                f"{len({r[1] for r in rows if r[15] == cls})}")
        say(f"- records with >= 2 attC in their own sequence and no integron called at the site: {len(elsewhere)}")
    print(f"{W}/summary.md")


def step_relocate(a):
    """Where in its own genome is the sequence a record inserts? -> W/relocation/inserted_vs_own_genome.tsv

    The inserted sequence of every INS / REP record in a complete integron or a CALIN is mapped to its genome
    (minimap2 -x asm10); the hit that covers most of it says `same integron` (a cassette of the same array at a second
    place), `another integron`, `elsewhere` or, without a hit, a sequence new to the genome."""
    import subprocess
    W = a.work
    os.makedirs(f"{W}/relocation", exist_ok=True)
    recs = [r for r in tsv(f"{W}/cassette_records.tsv")
            if r["type"] in ("INS", "REP") and r["integron_type"] in ("complete", "CALIN")]
    integ = collections.defaultdict(list)
    for it in tsv(f"{W}/integrons.tsv"):
        integ[it["genome_id"]].append(it)
    gen = {g["genome_id"]: g for g in tsv(f"{a.release}/genomes.tsv")}
    want = {r["record_uid"] if r["type"] == "INS" else r["record_uid"] + "|inserted": r for r in recs}
    seqs, name = {}, None
    for line in open(f"{W}/indel_seqs.fna"):
        if line.startswith(">"):
            name = line[1:].split()[0]
            name = name if name in want else None
            if name:
                seqs[name] = []
        elif name:
            seqs[name].append(line.strip())
    by = collections.defaultdict(list)
    for name, r in want.items():
        if name in seqs:
            by[r["genome_id"]].append((name, r, "".join(seqs[name])))
    rows = []
    for gid, items in sorted(by.items()):
        q = f"{W}/relocation/{gid}.fa"
        with open(q, "w") as fo:
            for name, r, s in items:
                fo.write(f">{name}\n{s}\n")
        paf = subprocess.run([a.minimap2, "-x", "asm10", "-c", "--secondary=yes", "-N", "50", "-t", "4",
                              gen[gid]["genome_fasta"], q], check=True, capture_output=True, text=True).stdout
        os.remove(q)
        best = {}
        for line in paf.splitlines():
            f = line.split("\t")
            cov = (int(f[3]) - int(f[2])) / int(f[1])
            if f[0] not in best or cov > best[f[0]][0]:
                best[f[0]] = (cov, int(f[9]) / int(f[10]), int(f[7]) + 1, int(f[8]))
        for name, r, s in items:
            own = next(it for it in integ[gid] if it["integron"] == r["integron"])
            where, cov, idn, gs, ge = "no hit", "", "", "", ""
            if name in best:
                cov, idn, gs, ge = best[name]
                if overlaps(own, gs, ge):
                    where = "same integron"
                elif any(overlaps(it, gs, ge) for it in integ[gid]):
                    where = "another integron"
                else:
                    where = "elsewhere in the genome"
                cov, idn = round(cov, 3), round(idn, 4)
            rows.append([r["record_uid"], r["type"], r["class"], r["integron"], len(s), r["attC_in_inserted_seq"],
                         r["af"], cov, idn, gs, ge, where])
    write_tsv(f"{W}/relocation/inserted_vs_own_genome.tsv",
              ["record_uid", "type", "class", "integron", "inserted_bp", "attC_in_inserted_seq", "af", "best_cov",
               "best_identity", "genome_start", "genome_end", "where"], rows)


def step_stats(a):
    """The numbers of the report -> W/stats.md (enrichment, boundaries at attC, alleles per integron, sources)."""
    W = a.work
    integ = tsv(f"{W}/integrons.tsv")
    recs = tsv(f"{W}/cassette_records.tsv")
    gen = {g["genome_id"]: g for g in tsv(f"{a.release}/genomes.tsv")}
    scanned = [r["genome_id"] for r in tsv(f"{W}/genomes_scanned.tsv") if int(r["scanned"])]
    n_by_genome = collections.Counter()
    with open(f"{a.release}/complete_indels_ge500bp.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            n_by_genome[r["genome_id"]] += 1
    out = []

    def say(line=""):
        print(line)
        out.append(line)

    say("# Integron cassette InDels: numbers (bench/integron_shuffling.py stats)")
    say()
    wrap = [it for it in integ if int(it["start"]) > int(it["end"])]
    say(f"- integrons {len(integ)} in {len({it['genome_id'] for it in integ})} genomes; "
        f"{len(wrap)} wrap the origin ({', '.join(it['genome_id'] for it in wrap)}); longest {max(int(it['bp']) for it in integ)} bp")
    total_bp = sum(int(gen[g]["genome_length"]) for g in scanned)
    with_int = {it["genome_id"] for it in integ}
    bp_int = sum(int(it["bp"]) + 2 * a.pad for it in integ)
    n_all = sum(n_by_genome[g] for g in scanned)
    f_seq, f_rec = bp_int / total_bp, len(recs) / n_all
    say(f"- sequence in an integron (+- {a.pad} bp): {bp_int} of {total_bp} bp = {100 * f_seq:.3f} %; records in or at "
        f"an integron: {len(recs)} of {n_all} = {100 * f_rec:.2f} %; enrichment {f_rec / f_seq:.1f}x")
    bp_g = sum(int(gen[g]["genome_length"]) for g in with_int)
    n_g = sum(n_by_genome[g] for g in with_int)
    say(f"- within the {len(with_int)} genomes with an integron: {100 * bp_int / bp_g:.2f} % of the sequence, "
        f"{100 * len(recs) / n_g:.2f} % of {n_g} records; enrichment {len(recs) / n_g / (bp_int / bp_g):.1f}x")
    c = collections.Counter((r["class"], r["type"]) for r in recs)
    for cls in ("cassette_array", "in_array_no_attC", "at_In0"):
        say(f"- {cls}: {sum(v for (k, _), v in c.items() if k == cls)} "
            f"({', '.join(f'{t} {v}' for (k, t), v in sorted(c.items()) if k == cls)}), "
            f"{len({r['genome_id'] for r in recs if r['class'] == cls})} genomes")
    per = collections.Counter((r["genome_id"], r["integron"]) for r in recs)
    say(f"- integrons with >= 1 / >= 2 / >= 5 records: {len(per)} / {sum(v >= 2 for v in per.values())} / "
        f"{sum(v >= 5 for v in per.values())}; most: {per.most_common(3)}")
    # boundaries: the farther end of a record to the nearest attC end or intI end of its integron
    key = {(it["genome_id"], it["integron"]): it for it in integ}
    for t in ("DEL", "INS", "REP"):
        d = []
        for r in recs:
            if r["class"] != "cassette_array" or r["type"] != t:
                continue
            it = key[(r["genome_id"], r["integron"])]
            ends = [int(x) for site in (it["attC_sites"] + ";" + it["intI_genes"]).split(";") if site
                    for x in site.split("-")]
            s, e = int(r["start"]), int(r["end"])
            pts = [s] if t == "INS" else [s, e]
            d.append(max(min(abs(p - x) for x in ends) for p in pts))
        d.sort()
        say(f"- cassette_array {t}: {len(d)} records, both ends within 20 bp of an attC / intI end {sum(x <= 20 for x in d)}, "
            f"within 100 bp {sum(x <= 100 for x in d)}, median {d[len(d) // 2] if d else 'NA'} bp")
    ca = [r for r in recs if r["class"] == "cassette_array"]
    for t, col in (("INS", "inserted_bp"), ("DEL", "removed_bp")):
        v = sorted(int(r[col]) for r in ca if r["type"] == t)
        say(f"- cassette_array {t} size: median {v[len(v) // 2]} bp ({v[0]} to {v[-1]})")
    af = sorted(float(r["af"]) for r in ca if r["af"])
    say(f"- cassette_array AF: median {af[len(af) // 2]}")
    fn = f"{W}/relocation/inserted_vs_own_genome.tsv"
    if os.path.exists(fn):
        rel = tsv(fn)
        full = collections.Counter(r["where"] for r in rel if r["best_cov"] and float(r["best_cov"]) >= 0.8)
        part = sum(1 for r in rel if r["best_cov"] and float(r["best_cov"]) < 0.8)
        say(f"- inserted sequences in complete integrons / CALIN: {len(rel)}; no hit in the genome "
            f"{sum(r['where'] == 'no hit' for r in rel)}; >= 80 % of the length in one hit: {dict(full)}; "
            f"partial hit only: {part}")
        att = [r for r in rel if int(r["attC_in_inserted_seq"] or 0) >= 1]
        full = collections.Counter(r["where"] for r in att if r["best_cov"] and float(r["best_cov"]) >= 0.8)
        say(f"  - of the {len(att)} that carry an attC: no hit {sum(r['where'] == 'no hit' for r in att)}, "
            f">= 80 % in one hit {dict(full)}")
    # Finddel's own source annotation (SVCLASS DISPERSED_DUP / TRANSLOCATION with SOURCE)
    by = collections.defaultdict(dict)
    for r in recs:
        by[r["genome_id"]][r["record_uid"].split("|")[1]] = r
    ig = collections.defaultdict(list)
    for it in integ:
        ig[it["genome_id"]].append(it)
    src_rows, cnt = [], collections.Counter()
    for gid, d in sorted(by.items()):
        for line in open(f"{a.release}/{gen[gid]['vcf']}"):
            if line.startswith("#"):
                continue
            f = line.split("\t")
            if f[2] not in d:
                continue
            info = dict(x.split("=", 1) for x in f[7].split(";") if "=" in x)
            if "SOURCE" not in info:
                continue
            r = d[f[2]]
            first = info["SOURCE"].split(",")[0]
            s, e = map(int, first.rsplit(":", 2)[1].split("-"))
            own = key[(gid, r["integron"])]
            where = "same integron" if overlaps(own, s, e) else (
                "another integron" if any(overlaps(it, s, e) for it in ig[gid]) else "outside integrons")
            cnt[(info.get("SVCLASS", ""), where)] += 1
            src_rows.append([r["record_uid"], r["type"], r["class"], r["integron"], r["integron_type"], r["start"],
                             r["inserted_bp"], r["af"], r["support"], info.get("SVCLASS", ""), info.get("EVENT", ""),
                             info["SOURCE"], where])
    write_tsv(f"{W}/records_with_source.tsv",
              ["record_uid", "type", "class", "integron", "integron_type", "start", "inserted_bp", "af", "support",
               "svclass", "event", "source", "source_where"], src_rows)
    say(f"- records whose VCF line names a SOURCE interval (Finddel's dispersed duplication / translocation call): "
        f"{len(src_rows)}: " + ", ".join(f"{k[0]} {k[1]} {v}" for k, v in cnt.most_common()))
    with open(f"{W}/stats.md", "w") as fo:
        fo.write("\n".join(out) + "\n")
    print(f"{W}/stats.md")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("step", choices=["list", "collect", "intersect", "relocate", "stats"])
    ap.add_argument("--work", default=W_DEFAULT)
    ap.add_argument("--release", default=RELEASE_DEFAULT)
    ap.add_argument("--chunks", type=int, default=12)
    ap.add_argument("--pad", type=int, default=500)
    ap.add_argument("--minimap2", default="/home/shuaiw/miniconda3/envs/sv_bench/bin/minimap2")
    a = ap.parse_args()
    globals()[f"step_{a.step}"](a)


if __name__ == "__main__":
    main()
