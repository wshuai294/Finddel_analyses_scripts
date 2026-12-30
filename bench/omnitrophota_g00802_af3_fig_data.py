"""Data for the g00802 AF3 segment-model figure: per-residue table, per-domain pLDDT,
segment table, and TPR superposition (S03/S04 vs A01) via PyMOL.
Run: /home/shuaiw/miniconda3/envs/sv_bench/bin/python bench/omnitrophota_g00802_af3_fig_data.py
"""
import csv, os, subprocess, tempfile, json
import numpy as np

AF = "/groups/banfield/projects/multienv/findel/omnitrophota_giant/2026-11-24_g00802_af3"
DM = "/groups/banfield/projects/multienv/findel/bench/figures/omnitrophota_g00802_del64_protein/source_data"
OUT = "/groups/banfield/projects/multienv/findel/bench/figures/omnitrophota_g00802_af3/source_data"
PYMOL = "/home/shuaiw/miniconda3/envs/pymol/bin/pymol"
os.makedirs(OUT, exist_ok=True)
rd = lambda p: list(csv.DictReader(open(p)))

segs = rd(f"{AF}/segments.tsv".replace("segments.tsv", "segments.tsv")) if False else list(csv.DictReader(open(f"{AF}/segments.tsv"), delimiter="\t"))
scores = {r["seg"]: r for r in csv.DictReader(open(f"{AF}/scores.tsv"), delimiter="\t")}
doms = rd(f"{DM}/domains.csv")
tms = rd(f"{DM}/tm_helices.csv")
reps = rd(f"{DM}/internal_repeats.csv")
N = 15478
cls = ["none"] * (N + 1)
dname = [""] * (N + 1)
for d in doms:
    for a in range(int(d["start_aa"]), int(d["end_aa"]) + 1):
        cls[a] = d["class"]; dname[a] = d["label"]
tm = [0] * (N + 1)
for t in tms:
    for a in range(int(t["start_aa"]), int(t["end_aa"]) + 1):
        tm[a] = 1

# per-residue
rows = []
pl = {}
for r in csv.DictReader(open(f"{AF}/plddt_per_residue.csv")):
    pl.setdefault(r["seg"], []).append(float(r["plddt"]))
seginfo = {}
for s in segs:
    a0, a1 = map(int, s["aa_range"].split("-"))
    seginfo[s["seg"]] = (a0, a1, s["allele"])
    assert len(pl[s["seg"]]) == a1 - a0 + 1, s["seg"]
    for i, p in enumerate(pl[s["seg"]]):
        g = a0 + i
        if s["allele"] == "alt":
            c = "fs_tail" if g >= 4141 else (cls[g] if g <= N else "none")
            rows.append([s["seg"], i + 1, g, p, c, dname[g] if g <= 4140 else "frameshift tail", tm[g] if g <= 4140 else 0])
        else:
            rows.append([s["seg"], i + 1, g, p, cls[g], dname[g], tm[g]])
with open(f"{OUT}/g00802_af3_per_residue.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["seg", "local_resi", "aa_in_allele_numbering", "plddt", "domain_class", "domain", "tm_helix"])
    w.writerows(rows)

# per-domain mean pLDDT (ref segments; a domain spanning segments is pooled)
dd = []
for d in doms:
    a, b = int(d["start_aa"]), int(d["end_aa"])
    v = [r[3] for r in rows if r[0] != "A01" and a <= r[2] <= b]
    sg = sorted({r[0] for r in rows if r[0] != "A01" and a <= r[2] <= b})
    dd.append(dict(item=d["label"], kind="domain", start_aa=a, end_aa=b, segments="+".join(sg), n_res=len(v),
                   mean_plddt=round(float(np.mean(v)), 1), median_plddt=round(float(np.median(v)), 1),
                   frac_plddt_ge70=round(float(np.mean(np.array(v) >= 70)), 2), weak=d["weak"]))
# TM helices pooled, repeat spans, and the TPR in A01 + tail
v = [r[3] for r in rows if r[0] != "A01" and r[6] == 1]
dd.append(dict(item="all TM helices (ref, tmhmm)", kind="tm", start_aa="", end_aa="", segments="", n_res=len(v),
               mean_plddt=round(float(np.mean(v)), 1), median_plddt=round(float(np.median(v)), 1),
               frac_plddt_ge70=round(float(np.mean(np.array(v) >= 70)), 2), weak=0))
for lab, a, b in [("TPR in A01 (alt numbering)", 3542, 4032), ("ref 4033-4140 kept in A01", 4033, 4140), ("frameshift tail (A01)", 4141, 4151)]:
    v = [r[3] for r in rows if r[0] == "A01" and a <= r[2] <= b]
    dd.append(dict(item=lab, kind="alt", start_aa=a, end_aa=b, segments="A01", n_res=len(v),
                   mean_plddt=round(float(np.mean(v)), 1), median_plddt=round(float(np.median(v)), 1),
                   frac_plddt_ge70=round(float(np.mean(np.array(v) >= 70)), 2), weak=0))
v = [r[3] for r in rows if r[0] == "S04" and 3542 <= r[2] <= 4032]
dd.append(dict(item="TPR in S04 (ref)", kind="alt", start_aa=3542, end_aa=4032, segments="S04", n_res=len(v),
               mean_plddt=round(float(np.mean(v)), 1), median_plddt=round(float(np.median(v)), 1),
               frac_plddt_ge70=round(float(np.mean(np.array(v) >= 70)), 2), weak=0))
with open(f"{OUT}/g00802_af3_domain_plddt.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(dd[0])); w.writeheader(); w.writerows(dd)

# segment table
st = []
for s in segs:
    k = s["seg"]; a0, a1, al = seginfo[k]
    v = np.array(pl[k])
    st.append(dict(seg=k, allele=al, aa_start=a0, aa_end=a1, length=a1 - a0 + 1, retained_in_alt=s["retained_in_alt"],
                   contents=s["contents"], ptm=scores[k]["ptm"], mean_plddt=round(float(v.mean()), 1),
                   frac_plddt_lt50=round(float((v < 50).mean()), 2), fraction_disordered=scores[k]["fraction_disordered"]))
with open(f"{OUT}/g00802_af3_segments.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(st[0])); w.writeheader(); w.writerows(st)

# TPR superposition with PyMOL (CA). A01 local i = alt aa 3399+i; S03 local i = 2250+i; S04 local i = 3500+i
py = f'''
from pymol import cmd
import json
M="{AF}/models/"
for k in ("S03","S04","A01"): cmd.load(M+k+".cif",k)
res={{}}
def al(name,mob,mobsel,ref,refsel):
    r=cmd.align(f"{{mob}} and name CA and resi {{mobsel}}",f"{{ref}} and name CA and resi {{refsel}}",cycles=5,transform=1)
    # r = rmsd_after, n_atoms_after, cycles, rmsd_before, n_atoms_before, score, n_res
    rr=cmd.align(f"{{mob}} and name CA and resi {{mobsel}}",f"{{ref}} and name CA and resi {{refsel}}",cycles=0,transform=0)
    res[name]=dict(rmsd_refined=round(r[0],2),n_ca_refined=r[1],rmsd_all_pairs_fit_free=round(rr[3],2) if rr[3]>0 else None,n_ca_all=rr[4])
# A01 local 1-741 = aa 3400-4140
# TPR region aa 3542-4032: A01 143-633, S04 42-532
al("TPR_3542_4032_A01_vs_S04","A01","143-633","S04","42-532")
al("TPR_core_3542_4032_best_core","A01","143-633","S04","42-532")
# ref 4033-4140 tail-side segment: A01 634-741, S04 533-640
al("aa4033_4140_A01_vs_S04_after_TPR_fit","A01","634-741","S04","533-640")
# overlap S03/S04 aa 3400-3500: A01 1-101, S03 1150-1250
al("aa3400_3500_A01_vs_S03","A01","1-101","S03","1150-1250")
# whole shared 3400-4140, A01 vs S04 for 3501-4140 only (A01 102-741, S04 1-640)
al("aa3501_4140_A01_vs_S04","A01","102-741","S04","1-640")
# windows of 100 aa along the TPR (A01 143-633 vs S04 42-532), each fitted on its own
for w0 in range(0,491,100):
    a=143+w0; b=min(a+99,633)
    al(f"window_aa{{3399+a}}_{{3399+b}}","A01",f"{{a}}-{{b}}","S04",f"{{a-101}}-{{b-101}}")
# sequence-independent structural alignment of the TPR
cmd.alter("all","segi=''")
sr=cmd.super("A01 and name CA and resi 143-633","S04 and name CA and resi 42-532")
res["super_TPR_seq_independent"]=dict(rmsd=round(sr[0],2),n_atoms=sr[1])
json.dump(res,open("{OUT}/tpr_superposition.json","w"),indent=1)
'''
with tempfile.NamedTemporaryFile("w", suffix=".py", delete=False) as f:
    f.write(py); tmp = f.name
subprocess.run([PYMOL, "-cq", tmp], check=True)
print(json.dumps(json.load(open(f"{OUT}/tpr_superposition.json")), indent=1))
for r in dd: print(r)
