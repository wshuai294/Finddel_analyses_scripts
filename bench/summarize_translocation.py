"""Summarize the translocation grid (bench/run_translocation_grid.sh) from evaluate.py's tables.

Usage: python bench/summarize_translocation.py <outroot> <run> <manifest.tsv>

Reports, per caller:
  halves     recall of the truth rows (a TRA is two rows: the source DEL and the target INS; a DDUP one INS row),
             strict precision over all calls (every non-TP record counts against it)
  events     recall of whole events: every half TP; for Finddel also LINKED (all halves' records share one INFO
             EVENT and carry the right SVCLASS: TRA -> TRANSLOCATION, DDUP / M72 -> DISPERSED_DUP)
  strata     event recall by class / orientation / size / distance / AF
  false      non-TP records by type and size (the far DEL / DUP / INV records a translocation's target junctions
             make are the failure this grid was built to show)
"""
import os
import sys
from collections import defaultdict

import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # bench/_naming.py finds finddel/naming.py
import _naming as naming  # noqa: E402


def vcf_events(path):
    """{record id: (EVENT, SVCLASS)} of a Finddel VCF."""
    out = {}
    if not os.path.exists(path):
        return out
    for line in open(path):
        if line.startswith("#"):
            continue
        f = line.split("\t")
        info = dict(kv.split("=", 1) for kv in f[7].split(";") if "=" in kv)
        out[f[2]] = (info.get("EVENT", ""), info.get("SVCLASS", ""))
    return out


def main():
    root, run, manifest = sys.argv[1], sys.argv[2], sys.argv[3]
    man = pd.read_csv(manifest, sep="\t")
    m = naming.normalize_frame(pd.read_csv(os.path.join(root, f"{run}_matches.tsv"), sep="\t"))
    calls = naming.normalize_frame(pd.read_csv(os.path.join(root, f"{run}_calls.tsv"), sep="\t"))
    truth = []
    for c in man.itertuples():
        t = pd.read_csv(os.path.join(c.case_dir, "truth.tsv"), sep="\t", keep_default_na=False)
        t["case"] = os.path.basename(c.case_dir.rstrip("/"))
        t["case_dir"] = c.case_dir
        truth.append(t)
    truth = pd.concat(truth, ignore_index=True)
    key = ["case", "type", "start", "end"]
    truth = truth.rename(columns={"distance": "dist_class"})      # evaluate's matches carry their own `distance`
    m = m.merge(truth[key + ["event_id", "event_class", "part", "strand", "dist_class", "size_class", "case_dir"]],
                on=key, how="left")
    want = {"TRA": "TRANSLOCATION", "DDUP": "DISPERSED_DUP", "M72": "DISPERSED_DUP"}
    # M72S (the single-junction form, 2026-10-02): the insert's start junction is never placed, so no EVENT link is
    # expected; the truth INS is scored like a control (recall), and the false far DEL / INV its reads made at HEAD
    # show up as the arm's FP count
    ev_cache = {}

    print(f"== {run}: {len(truth)} truth rows, {truth.groupby(['case', 'event_id']).ngroups} events, "
          f"{len(man)} cases\n")
    print("== halves: recall (TP / truth rows) and strict precision (TP / all calls)")
    for caller, g in m.groupby("caller"):
        cg = calls[calls.caller == caller]
        tp = (g.status == "TP").sum()
        print(f"  {caller:22s} recall {tp}/{len(g)} = {tp / len(g):.3f}   precision {(cg.status == 'TP').sum()}/{len(cg)} = "
              f"{(cg.status == 'TP').sum() / max(len(cg), 1):.3f}")

    print("\n== events: every half TP (Finddel: and linked by one EVENT with the right SVCLASS)")
    rows = []
    for (caller, case, ev), g in m.groupby(["caller", "case", "event_id"]):
        cls = g.event_class.iloc[0]
        ok = (g.status == "TP").all()
        linked = ""
        if caller == "Finddel" and ok and cls in want:
            cd = g.case_dir.iloc[0]
            if cd not in ev_cache:
                ev_cache[cd] = vcf_events(naming.find_vcf(os.path.join(cd, "sim")))
            tags = {ev_cache[cd].get(cid, ("", "")) for cid in g.call_id}
            linked = len(tags) == 1 and next(iter(tags))[0] != "" and next(iter(tags))[1] == want[cls]
        rows.append(dict(caller=caller, case=case, event=ev, cls=cls, strand=g.strand.iloc[0], size=g.size_class.iloc[0],
                         distance=g.dist_class.iloc[0], af=g.af.iloc[0], ok=ok, linked=linked))
    ev = pd.DataFrame(rows)
    for caller, g in ev.groupby("caller"):
        tra = g[g.cls.isin(want)]
        msg = f"  {caller:22s} translocation-class events {tra.ok.sum()}/{len(tra)} = {tra.ok.mean():.3f}"
        if caller == "Finddel":
            msg += f"   linked {int((tra.linked == True).sum())}/{len(tra)}"
        ctl = g[~g.cls.isin(want)]
        msg += f"   controls {ctl.ok.sum()}/{len(ctl)}"
        print(msg)

    print("\n== event recall by stratum (translocation-class events)")
    tra = ev[ev.cls.isin(want)]
    for col in ("cls", "strand", "size", "distance", "af"):
        tab = tra.groupby([col, "caller"]).ok.mean().unstack()
        print(f"-- {col}\n{tab.round(3).to_string()}\n")
    fl = tra[tra.caller == "Finddel"]
    if len(fl):
        print("-- Finddel linked by stratum")
        for col in ("cls", "strand", "size", "distance", "af"):
            print(fl.groupby(col).linked.apply(lambda s: (s == True).mean()).round(3).to_string(), "\n")

    print("== non-TP records by type (size >= 50 kb in brackets)")
    bad = calls[calls.status != "TP"]
    for caller, g in bad.groupby("caller"):
        parts = []
        for t, h in g.groupby("type"):
            big = (pd.to_numeric(h["size"], errors="coerce").abs() >= 50000).sum()
            parts.append(f"{t} {len(h)} [{big}]")
        print(f"  {caller:22s} {len(g):4d}: " + ", ".join(parts))
    print("\n== Finddel non-TP events (translocation class)")
    for r in fl[~fl.ok | (fl.linked != True)].itertuples():
        g = m[(m.caller == "Finddel") & (m.case == r.case) & (m.event_id == r.event)]
        print(f"  {r.case} {r.event} {r.cls} {r.strand} {r.size} {r.distance}: " +
              "; ".join(f"{x.part} {x.type} {x.start} -> {x.status} {x.call_id} {x.call_type} {x.call_size}" for x in g.itertuples()) +
              ("" if r.ok else "") + ("" if r.linked == True else "  [not linked]"))


if __name__ == "__main__":
    main()
