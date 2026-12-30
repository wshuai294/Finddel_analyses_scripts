"""Array length per read at the 1,515 bp unit array: distance between the 500 bp unique anchors just outside the array.
Both anchors in the read = exact array length; one anchor = lower bound (array bp from the anchor to the read end)."""
import pysam, edlib, sys, collections
def rc(s): return s[::-1].translate(str.maketrans("ACGTN","TGCAN"))
gid, ctg, a0, a1, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]   # array 1-based closed
G=f"/groups/banfield/projects/multienv/findel/batch/mine/genomes/{gid}/{gid}.fa"
fa=pysam.FastaFile(G); A=500
Lf=fa.fetch(ctg,a0-1-A,a0-1); Rf=fa.fetch(ctg,a1,a1+A)
bam=pysam.AlignmentFile(G.replace(".fa",".nc.bam")); reads={}
for a in bam.fetch(ctg,a0-3000,a1+3000):
    if not a.is_secondary and not a.is_supplementary: reads[a.query_name]=a.query_sequence
rows=[]
for n,s in reads.items():
    best=None
    for q in (s,rc(s)):
        l=edlib.align(Lf,q,mode="HW",task="locations",k=25); r=edlib.align(Rf,q,mode="HW",task="locations",k=25)
        hl=l["editDistance"]>=0; hr=r["editDistance"]>=0
        if hl and hr:
            le=l["locations"][0][1]; rs=r["locations"][0][0]
            if rs>le: best=("both",rs-le-1,len(s)); break
        elif hl and best is None:
            best=("left_only",len(q)-1-l["locations"][0][1],len(s))
        elif hr and best is None:
            best=("right_only",r["locations"][0][0],len(s))
    if best: rows.append((n,)+best)
with open(out,"w") as fh:
    fh.write("read\tanchors\tarray_bp\tread_len\n")
    for r in rows: fh.write("\t".join(map(str,r))+"\n")
ref_len=a1-a0+1
print(gid,"ref array",ref_len,"bp; +1 =",ref_len+1554,"; +4 =",ref_len+6099)
b=sorted(r[2] for r in rows if r[1]=="both"); print(" both anchors (exact array length):",b)
for side in ("left_only","right_only"):
    v=sorted((r[2] for r in rows if r[1]==side),reverse=True)
    print(f" {side} n={len(v)} lower bounds > ref:",[x for x in v if x>ref_len+50][:30], " > +1:",sum(x>ref_len+1554+50 for x in v))
