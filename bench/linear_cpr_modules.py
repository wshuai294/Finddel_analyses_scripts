#!/usr/bin/env python
"""Whole KEGG modules carried by the new CPR InDel elements of the linear contigs (shuai 2026-11-23: "哪些带整条通路的").

KOs: every KO of bench/linear_cpr_biosynthesis.py (<bio dir>/kofam_hits.tsv: KOfam, adaptive thresholds, best KO per protein)
on the proteins inside the new CPR elements; an element's KO set is the union over its linear records (the records of one
sequence cluster are the same element).
Modules: KEGG MODULE (/shared/db/kegg/ftp/latest/module/module.gz), every DEFINITION line. Completeness = satisfied steps /
steps, a step being a top-level space-separated unit of the definition: "," = OR, " " = AND, "+" = complex member (required),
"-" = optional complex member (ignored), a step "--" (no KO known) is left out of the denominator, a module reference counts
as not satisfied. The best DEFINITION line of a module is kept. Only modules with >= 2 counted steps are reported.
Writes <bio dir>/element_modules.tsv (every element x module with >= 1 satisfied step, completeness, steps, KOs found, missing
steps) and prints the elements with a module of completeness >= 0.75.
usage (env finddel): python bench/linear_cpr_modules.py <bio dir>
"""
import collections
import csv
import gzip
import re
import sys

BIO = sys.argv[1]
MOD = "/shared/db/kegg/ftp/latest/module/module.gz"


def split_top(s, sep):
    out, depth, cur = [], 0, ""
    for ch in s:
        if ch == "(":
            depth += 1
        elif ch == ")":
            depth -= 1
        if ch == sep and depth == 0:
            out.append(cur)
            cur = ""
        else:
            cur += ch
    out.append(cur)
    return [x.strip() for x in out if x.strip()]


def strip_par(s):
    s = s.strip()
    while s.startswith("(") and s.endswith(")"):
        depth = 0
        for i, ch in enumerate(s):
            depth += ch == "("
            depth -= ch == ")"
            if depth == 0 and i < len(s) - 1:
                return s
        s = s[1:-1].strip()
    return s


def sat(e, kos):
    e = strip_par(e)
    alts = split_top(e, ",")
    if len(alts) > 1:
        return any(sat(a, kos) for a in alts)
    parts = split_top(e, " ")
    if len(parts) > 1:
        return all(sat(p, kos) for p in parts)
    # complex: K1+K2-K3 (members joined by + required, - optional)
    toks = re.split(r"(?=[+-])", e)
    if len(toks) > 1 and all(t[0] in "+-" for t in toks[1:]):
        req = [toks[0]] + [t[1:] for t in toks[1:] if t[0] == "+"]
        return all(sat(t, kos) for t in req if t)
    return e in kos


mods = {}
cur = None
for line in gzip.open(MOD, "rt"):
    if line.startswith("ENTRY"):
        cur = dict(id=line.split()[1], name="", defs=[], cls="")
        mods[cur["id"]] = cur
        key = ""
    elif line.startswith("///"):
        cur = None
    elif cur is not None:
        if line[:12].strip():
            key = line[:12].strip()
        val = line[12:].strip()
        if key == "NAME":
            cur["name"] = val
        elif key == "DEFINITION":
            cur["defs"].append(val)
        elif key == "CLASS":
            cur["cls"] = val
# element -> KO set (and KO -> protein definition) from the gene-level tables
pro2el = {}
for r in csv.DictReader(open(f"{BIO}/biosynthesis_genes.tsv"), delimiter="\t"):
    pass
# every protein of a new element: rebuild the protein -> element map from proteins.faa ids and the ie records
import importlib.util  # noqa: E402
F = "/groups/banfield/projects/multienv/findel"
IE = f"{F}/bench/linear_element_derep_2026-11-23/ie"
DER = f"{F}/bench/linear_element_derep_2026-11-23_omni"
meta = {}
for r in csv.DictReader(open(f"{DER}/work/records_all.tsv"), delimiter="\t"):
    meta[f"{r['source']}|{r['genome_id']}|{r['sample']}|{r['id']}"] = r
cl = {r["name"]: r["cluster"] for r in csv.DictReader(open(f"{DER}/work/clusters_single.tsv"), delimiter="\t")}
rec2el = {f"{meta[n]['genome_id']}|{meta[n]['id']}": cl[n].split("|", 1)[1] for n in cl if meta[n]["source"] == "linear"}
recs = {r["rec"]: r for r in csv.DictReader(open(f"{IE}/records.tsv"), delimiter="\t")}
for g in csv.DictReader(open(f"{IE}/context_genes.tsv"), delimiter="\t"):
    r = recs.get(g["rec"])
    if g["class"] != "flank" and r is not None and r["record_uid"] in rec2el:
        pro2el[g["protein"]] = (rec2el[r["record_uid"]], r)
best = {}
for r in csv.DictReader(open(f"{BIO}/kofam_hits.tsv"), delimiter="\t"):
    if r["protein"] not in best or float(r["score"]) > best[r["protein"]][1]:
        best[r["protein"]] = (r["ko"], float(r["score"]))
elko = collections.defaultdict(set)
elinfo = {}
for p, (ko, s) in best.items():
    el, r = pro2el[p]
    elko[el].add(ko)
    info = elinfo.setdefault(el, dict(records=set(), genomes=set(), host=set(), bp=0, mob=set(), trna=set()))
    info["records"].add(r["record_uid"])
    info["genomes"].add(r["genome_id"])
    info["host"].add(f"{r['tax_class']}; {r['tax_genus']}")
    info["bp"] = max(info["bp"], int(r["length"]))
    info["mob"].add(r["class_in_element"])
    if r["tRNA_junction_class"] == "3prime_end_of_tRNA":
        info["trna"].add(r["tRNA"])
rows = []
for el, kos in elko.items():
    for m in mods.values():
        bestd = None
        for d in m["defs"]:
            steps = [s for s in split_top(d, " ") if s != "--"]
            if len(steps) < 2:
                continue
            ok = [sat(s, kos) for s in steps]
            n = sum(ok)
            if n and (bestd is None or n / len(steps) > bestd[0]):
                found = sorted(k for k in set(re.findall(r"K\d{5}", d)) if k in kos)
                bestd = (n / len(steps), n, len(steps), found, [s for s, o in zip(steps, ok) if not o])
        if bestd:
            i = elinfo[el]
            rows.append(dict(element=el, genomes=",".join(sorted(i["genomes"])), host=" | ".join(sorted(i["host"])), element_bp=i["bp"],
                             mobility_gene=",".join(sorted(i["mob"])), tRNA_site=",".join(sorted(i["trna"])), module=m["id"],
                             module_name=m["name"], module_class=m["cls"], completeness=f"{bestd[0]:.2f}", steps_found=bestd[1],
                             steps_total=bestd[2], kos_found=",".join(bestd[3]), missing_steps=" | ".join(bestd[4])))
rows.sort(key=lambda x: (-float(x["completeness"]), -x["steps_found"], x["element"]))
with open(f"{BIO}/element_modules.tsv", "w") as fo:
    w = csv.DictWriter(fo, fieldnames=list(rows[0]), delimiter="\t")
    w.writeheader()
    w.writerows(rows)
for x in rows:
    if float(x["completeness"]) >= 0.75 and x["steps_found"] >= 2:
        print(x["completeness"], f"{x['steps_found']}/{x['steps_total']}", x["module"], x["module_name"][:70], "|", x["genomes"], x["element_bp"],
              x["mobility_gene"], x["tRNA_site"], "|", x["kos_found"], "| missing:", x["missing_steps"][:80])
