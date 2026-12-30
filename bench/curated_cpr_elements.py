"""Distinct elements among the annotated complete records of the curated CPR round (shuai 2026-11-07: annotate ALL
records, not the ten longest). Input: a finddel annotate output folder as scripts/run_curated_annotate_slurm.sh writes
it (work/findel_sv.fna = every annotated sequence, sv_annotation.tsv, sv_genes.tsv). The sequences are clustered by
minimap2 asm20 all-vs-all: two records are one element when an alignment at identity >= MIN_ID covers >= MIN_COV of
the shorter sequence (a DEL's reference segment on one reference and the INS on another are then one element; a
3'-truncated copy joins the full one). Greedy, longest first: a record joins the longest representative that covers >= MIN_COV of it and of which it covers >= 50 %
(a truncated copy joins, a module that is only part of a larger element is its own element, `within` names the container);
the representative is the longest member. Output:
<dir>/elements.tsv (one row per element: size, class vote, mobility, T4SS / defense / metal, members, references,
samples, sites, products) and <dir>/members.tsv (record -> element).
usage: python bench/curated_cpr_elements.py <annot dir> [--min-id 0.95] [--min-cov 0.8] [--threads 8]"""
import argparse, collections, csv, os, re, subprocess, sys
import os, sys
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # repo root: finddel.naming (stdlib only)
from finddel.naming import annotation_prefix

ap = argparse.ArgumentParser(); ap.add_argument("dir"); ap.add_argument("--min-id", type=float, default=0.95)
ap.add_argument("--min-cov", type=float, default=0.8); ap.add_argument("--threads", type=int, default=8)
a = ap.parse_args(); D = a.dir
fna = os.path.join(D, "work", annotation_prefix(os.path.join(D, "work")) + ".fna")
ann = {r["sv_id"]: r for r in csv.DictReader(open(os.path.join(D, "sv_annotation.tsv")), delimiter="\t")}
genes = collections.defaultdict(list)
for r in csv.DictReader(open(os.path.join(D, "sv_genes.tsv")), delimiter="\t"): genes[r["sv_id"]].append(r)
lens = {}
for l in open(fna + ".fai") if os.path.exists(fna + ".fai") else []: f = l.split(); lens[f[0]] = int(f[1])
if not lens:
    for l in open(fna):
        if l[0] == ">": k = l[1:].split()[0]; lens[k] = 0
        else: lens[k] += len(l.strip())
# all-vs-all
paf = os.path.join(D, "allvsall.paf")
if not os.path.exists(paf):
    subprocess.run(f"minimap2 -x asm20 -c -t {a.threads} -X {fna} {fna} > {paf} 2> {paf}.log", shell=True, check=True)
cov = collections.defaultdict(int)   # (q, t) -> aligned bases at >= min_id
for l in open(paf):
    f = l.split("\t"); q, t = f[0], f[5]
    if q == t: continue
    m, bl = int(f[9]), int(f[10])
    if bl and m / bl >= a.min_id: cov[(q, t)] += int(f[3]) - int(f[2]); cov[(t, q)] += int(f[8]) - int(f[7])
# greedy, longest first: a record joins the LONGEST representative that covers >= min_cov of the record's own length
# (no transitive chaining: a short fragment shared by two elements joins the longer one and links nothing)
# a record joins the longest representative that covers >= min_cov of the record AND of which the record covers >= half
# (a 3'-truncated copy joins its element; a 7 kb module that is only part of a 42 kb element is its own element, with the
# containing element named in `within`, so that the module's own gains and losses are not filed under the big element)
reps, member_of, within = [], {}, {}
for k in sorted(lens, key=lambda k: -lens[k]):
    for r in reps:
        if cov.get((k, r), 0) >= a.min_cov * lens[k] and cov.get((r, k), 0) >= 0.5 * lens[r]: member_of[k] = r; break
    else:
        reps.append(k); member_of[k] = k
        within[k] = ";".join(r for r in reps[:-1] if cov.get((k, r), 0) >= a.min_cov * lens[k])
groups = collections.defaultdict(list)
for k, r in member_of.items(): groups[r].append(k)
def rec_fields(sv):   # genome, sample, record id from <gid>_<sample>_finddel_<...>
    m = re.match(r"(Sacchari_\w+?)_(RES_\w+?)_(findd?el_.*)$", sv); return m.groups() if m else (sv, "", "")
def vote(vals):
    c = collections.Counter(v for v in vals if v); return c.most_common(1)[0][0] if c else ""
rows, members = [], []
for rep_key, mem in groups.items():
    mem.sort(key=lambda k: -lens[k]); rep = mem[0]; ar = ann.get(rep, {})
    gids = sorted({rec_fields(k)[0] for k in mem}); samples = sorted({rec_fields(k)[1] for k in mem})
    sites = sorted({f"{ann[k]['contig'].split('_')[2].split('-')[1] if 'Saccharibacteria-' in ann[k]['contig'] else ann[k]['contig']}:{int(ann[k]['pos']) // 1000}k" for k in mem if k in ann})
    types = collections.Counter(ann[k]["svtype"] for k in mem if k in ann)
    classes = collections.Counter(ann[k]["sv_class"] for k in mem if k in ann)
    prods = collections.Counter()
    for g in genes.get(rep, []):
        p = g["product"]
        if p and "hypothetical" not in p: prods[re.sub(r"^\(.*?\) ", "", p)] += 1
    rec_genes = [g for g in genes.get(rep, []) if re.search(r"recombinase|integrase|resolvase", g["product"] + " " + g["pfam"], re.I)]
    rows.append(dict(element=f"E{len(rows)+1:03d}", representative=rep, size_bp=lens[rep], size_min=min(lens[k] for k in mem),
                     n_records=len(mem), types=";".join(f"{t}:{n}" for t, n in sorted(types.items())),
                     class_vote=vote(ann[k]["sv_class"] for k in mem if k in ann), classes=";".join(f"{c}:{n}" for c, n in classes.most_common()),
                     confidence=ar.get("confidence", ""), mobility_edge=vote(ann[k]["mobility_edge"] for k in mem if k in ann),
                     mobility_edge_gene=ar.get("mobility_edge_gene", ""), n_integrase=ar.get("n_integrase", ""), n_transposase=ar.get("n_transposase", ""),
                     n_t4ss=ar.get("n_t4ss", ""), n_relaxase=ar.get("n_relaxase", ""), n_phage_structural=ar.get("n_phage_structural", ""),
                     n_defense=ar.get("n_defense", ""), n_metal=ar.get("n_metal", ""), n_amr=ar.get("n_amr", ""),
                     gn_plasmid=ar.get("gn_plasmid_score", ""), gn_virus=ar.get("gn_virus_score", ""), n_cds=ar.get("n_cds", ""),
                     recombinases=";".join(f"{g['start']}-{g['end']}{g['strand']} {g['product'][:40]}" for g in rec_genes),
                     n_references=len(gids), references=";".join(gids), within=within.get(rep, ""), n_samples=len(samples), sites=";".join(sites),
                     max_af=max((float(ann[k]["af"] or 0) for k in mem if k in ann), default=0),
                     products=";".join(f"{p}" + (f" x{n}" if n > 1 else "") for p, n in prods.most_common(12)), pfam=ar.get("pfam_domains", "")[:400]))
    for k in mem: members.append(dict(record=k, element=rows[-1]["element"], size_bp=lens[k], svtype=ann.get(k, {}).get("svtype", ""), sv_class=ann.get(k, {}).get("sv_class", "")))
rows.sort(key=lambda r: -r["size_bp"])
ren = {r["element"]: f"E{i+1:03d}" for i, r in enumerate(rows)}
for r in rows: r["element"] = ren[r["element"]]
for m in members: m["element"] = ren[m["element"]]
with open(os.path.join(D, "elements.tsv"), "w") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t"); w.writeheader(); w.writerows(rows)
with open(os.path.join(D, "members.tsv"), "w") as fh:
    w = csv.DictWriter(fh, fieldnames=list(members[0]), delimiter="\t"); w.writeheader(); w.writerows(sorted(members, key=lambda m: (m["element"], m["record"])))
print(f"{len(lens)} records -> {len(rows)} elements; classes: {collections.Counter(r['class_vote'] for r in rows).most_common()}")
print(f"with T4SS: {sum(1 for r in rows if (r['n_t4ss'] or '0') not in ('0', ''))}, with a recombinase/integrase: {sum(1 for r in rows if r['recombinases'])}, "
      f">= 10 kb: {sum(1 for r in rows if r['size_bp'] >= 10000)}, on >= 2 references: {sum(1 for r in rows if r['n_references'] >= 2)}")
