"""Is there a read of the bare tRNA-Glu(TTC) site of Sacchari_3, the tRNA followed directly by the outermost host (no element unit
at all, not even the 1.2 kb segment)? (shuai 2026-11-10: "找一下这个")

Open-ended, from the reads: every read of the 30 RES samples on Sacchari_3 (bams/Sacchari_3/<sample>/Sacchari_3.nc.bam, full
sequences, -Y) that overlaps the site +- 30 kb and holds the last 100 nt up to the tRNA's 3' end (edlib, <= 3 edits, either strand)
is read on from there in the tRNA's orientation: the next 40 nt are compared with what follows the tRNA in each known state
(<= 4 edits, the best one): 1.2 kb segment (= the empty site of the site matrix), Cu-ICE core, module A, module B, and the bare
site = the host that follows the outermost TCACCA copy. Anything else = "other", its 40 nt written out. Reads with < 40 nt after
the tRNA are not counted.
Output: <summary>/trna_glu_synteny/bare_site_reads.tsv (one row per read) and the per-sample counts on screen.
usage: python bench/cpr_trna_glu_bare_site.py <summary dir>   (env finddel)"""
import collections, csv, glob, os, sys
import edlib, pysam

S = sys.argv[1].rstrip("/"); C = os.path.dirname(os.path.dirname(S)); G = f"{S}/site_gene_maps"; OUT = f"{S}/trna_glu_synteny"
SRC = "/groups/banfield/projects/multienv/findel/bench/figures/cpr_trna_glu_synteny"
RC = str.maketrans("ACGTN", "TGCAN")
def rc(s): return s[::-1].translate(RC)


def fasta(fn):
    d = {}; k = None
    for l in open(fn):
        if l.startswith(">"): k = l[1:].split()[0]; d[k] = []
        else: d[k].append(l.strip())
    return {k: "".join(v) for k, v in d.items()}


win = fasta(f"{G}/windows.fna"); AT = list(csv.DictReader(open(f"{SRC}/cpr_trna_glu_synteny_att_copies.csv")))
tstart = {r["allele"]: int(r["copy_end"]) for r in AT if r["unit"].startswith("tRNA")}          # window position of the tRNA's 3' end
outer = int(next(r["copy_end"] for r in AT if r["allele"] == "E001" and r["unit"] == "1.2 kb segment"))   # where the outermost TCACCA copy ends
w1 = win["E001"]; anchor = rc(w1[tstart["E001"] - 1:tstart["E001"] + 99])                        # 100 nt ending at the tRNA's 3' end
NEXT = {"Cu-ICE core": rc(w1[tstart["E001"] - 41:tstart["E001"] - 1]), "module A": rc(win["E020"][tstart["E020"] - 41:tstart["E020"] - 1]),
        "module B": rc(win["E018"][tstart["E018"] - 41:tstart["E018"] - 1]), "1.2 kb segment (empty site)": rc(w1[6000 - 40:6000]),
        "BARE (outermost host)": rc(w1[outer - 41:outer - 1])}
for k, v in NEXT.items(): print(f"{k:30s} {v.lower()}")
s3 = next(iter(fasta(f"{C}/bams/Sacchari_3/RES_22_05_18_D1_D1_B_MG_PACBIO/Sacchari_3.fa").items()))
p = s3[1].find(w1[tstart["E001"] - 1:tstart["E001"] + 99]); assert p >= 0; site = p + 1; print("tRNA 3' end on Sacchari_3:", site, "contig", s3[0])

rows = []; cnt = collections.defaultdict(collections.Counter)
for bam in sorted(glob.glob(f"{C}/bams/Sacchari_3/*/Sacchari_3.nc.bam")):
    sm = os.path.basename(os.path.dirname(bam)).replace("_MG_PACBIO", ""); seen = set()
    for a in pysam.AlignmentFile(bam).fetch(s3[0], max(0, site - 66000), site + 30000):          # the far flank lies 35.5 kb before the tRNA
        if a.query_name in seen or a.query_sequence is None or a.is_secondary: continue
        seen.add(a.query_name); q = a.query_sequence
        for st, seq in (("+", q), ("-", rc(q))):
            r = edlib.align(anchor, seq, mode="HW", task="locations", k=3)
            if r["editDistance"] < 0: continue
            e = r["locations"][0][1] + 1; nxt = seq[e:e + 40]
            if len(nxt) < 40: cnt[sm]["too short after the tRNA"] += 1; break
            d = {k: edlib.align(v, nxt, mode="NW", task="distance")["editDistance"] for k, v in NEXT.items()}; best = min(d, key=d.get)
            state = best if d[best] <= 4 else "other"; cnt[sm][state] += 1
            rows.append(dict(sample=sm, read=a.query_name, read_len=len(q), strand=st, after_tRNA_bp=len(seq) - e, state=state, edits=d[best], next40=nxt.lower()))
            break
with open(f"{OUT}/bare_site_reads.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, list(rows[0].keys()), delimiter="\t"); w.writeheader(); w.writerows(rows)
states = list(NEXT) + ["other", "too short after the tRNA"]
print("\t".join(["sample"] + states))
for sm in sorted(cnt): print("\t".join([sm] + [str(cnt[sm][k]) for k in states]))
print("\t".join(["ALL"] + [str(sum(c[k] for c in cnt.values())) for k in states]))
for r in rows:
    if r["state"] in ("other", "BARE (outermost host)"): print("  ", r["sample"], r["read"], r["state"], "edits", r["edits"], "after tRNA", r["after_tRNA_bp"], r["next40"])
print("table:", f"{OUT}/bare_site_reads.tsv")
