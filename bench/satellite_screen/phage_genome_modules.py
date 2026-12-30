"""Is a reference "phage" of the batch phage set itself a satellite? (shuai 2026-11-12; part B of the screen for
mobile elements inside phage genomes, ladder/reports/phage_inside_screen_2026-11-12.md)

The phage set (bench/batch_select_genomes.py select_phage) took circular contigs with >= 2 of terminase / major capsid
/ portal. A capsid-forming PICI carries its own capsid, terminase and portal and no tail, so it can pass that filter:
an InDel in such a genome is an InDel in a satellite, not in a phage. The module rule of finddel/satellite.py (shared
with `finddel annotate` and call_satellites.py) is run on every whole genome; on 2026-11-09 this was done by hand for
the 10 marker-carrying genomes (phage_all_sizes/marker_carriers/), here it is a script for all of them.

Stages (env finddel):
  build   pyrodigal (meta) genes of every genome of batch/phage/manifest.tsv -> <out>/elements/{elements.tsv,
          proteins.faa, proteins.tsv} in the layout of collect_elements.py (element ids G00001.., set phage_genome)
  (then)  sbatch -c 24 --qos standard_expand scripts/run_satellite_screen_slurm.sh <out>/elements <out>/hmm
          <out>/satellitefinder ; python bench/satellite_screen/call_satellites.py --root <out>
  judge   <out>/calls.tsv -> <out>/genome_modules.tsv: the linear call, and the same rule on the gene order rotated
          by half a genome (the contigs are circular and start at an arbitrary base, so a module across the origin is
          split in the linear order); the virion gene census of each genome.
usage: python bench/satellite_screen/phage_genome_modules.py build|judge [--out DIR] [--threads N]
"""
import argparse, collections, csv, hashlib, multiprocessing, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.environ.get("FINDDEL_ROOT", os.path.dirname(os.path.dirname(HERE))))
from finddel import satellite as SAT

R = "/groups/banfield/projects/multienv/findel"
ap = argparse.ArgumentParser()
ap.add_argument("stage", choices=("build", "judge"))
ap.add_argument("--out", default=f"{R}/satellites/2026-11-12_phage_inside/genomes")
ap.add_argument("--manifest", default=f"{R}/batch/phage/manifest.tsv")
ap.add_argument("--threads", type=int, default=int(os.environ.get("SLURM_CPUS_ON_NODE", 8)))
a = ap.parse_args()
OUT = a.out
ECOLS = ("element set genome_id sample lineage sv_id svtype contig pos end size af support filter sv_class confidence "
         "mobility_edge mobility_edge_gene n_integrase n_t4ss n_relaxase n_trna rna_products gn_flag gn_provirus_bp "
         "n_proteins protein_source flag md5 annot_dir cluster cluster_size cluster_carriers").split()


def tsv(path):
    return list(csv.DictReader(open(path), delimiter="\t"))


def genes_of(job):
    import pyrodigal
    eid, fa = job
    seq = "".join(l.strip() for l in open(fa) if l[0] != ">")
    finder = pyrodigal.GeneFinder(meta=True)
    genes = [(g.begin, g.end, "+" if g.strand == 1 else "-", g.translate().rstrip("*")) for g in finder.find_genes(seq)]
    return eid, len(seq), hashlib.md5(seq.encode()).hexdigest()[:12], genes


def stage_build():
    os.makedirs(f"{OUT}/elements", exist_ok=True)
    man = tsv(a.manifest)
    jobs = [(f"G{i:05d}", f"{R}/batch/phage/genomes/{m['genome_id']}/{m['genome_id']}.fa") for i, m in enumerate(man, 1)]
    with multiprocessing.Pool(a.threads) as pool:
        res = {eid: (L, md5, genes) for eid, L, md5, genes in pool.imap_unordered(genes_of, jobs, chunksize=8)}
    n = 0
    with open(f"{OUT}/elements/elements.tsv", "w") as fe, open(f"{OUT}/elements/proteins.faa", "w") as fp, \
            open(f"{OUT}/elements/proteins.tsv", "w") as ft:
        fe.write("\t".join(ECOLS) + "\n")
        ft.write("element\tprotein\trank\tstart\tend\tstrand\tsource\tproduct\tpfam\tlength_aa\n")
        for (eid, _), m in zip(jobs, man):
            L, md5, genes = res[eid]
            row = dict(element=eid, set="phage_genome", genome_id=m["genome_id"], sample=m["sample"],
                       lineage=m["classification"], sv_id="whole_genome", svtype="GENOME", contig=m["contig"], pos=1,
                       end=L, size=L, n_proteins=len(genes), protein_source="pyrodigal", md5=md5, cluster=eid,
                       cluster_size=1)
            fe.write("\t".join(str(row.get(c, "")) for c in ECOLS) + "\n")
            for k, (s, e, strand, aa) in enumerate(genes, 1):
                pid = f"{eid}_{k:04d}"
                fp.write(f">{pid}\n{aa}\n")
                ft.write(f"{eid}\t{pid}\t{k}\t{s}\t{e}\t{strand}\tpyrodigal\t\t\t{len(aa)}\n")
                n += 1
    print(f"{len(jobs)} genomes, {n} proteins -> {OUT}/elements")


def call_of(m, L, n_relax, n_t4ss):
    """the call of call_satellites.py for one module."""
    if m is None:
        return "none", "", ""
    j = SAT.judge_module(m, seq_len=L, n_relaxase=n_relax, n_t4ss=n_t4ss)
    if j.satellite:
        return ("satellite_helper_composite" if j.composite else "satellite_with_cargo" if j.cargo else "satellite"), j.family, ""
    if m.n_core == 1 and j.refused == "one core marker only":
        return "satellite_like_unproven", j.family, j.refused
    return "none", j.family, j.refused


def stage_judge():
    calls = {r["element"]: r for r in tsv(f"{OUT}/calls.tsv")}
    prots = collections.defaultdict(list)
    for g in tsv(f"{OUT}/elements/proteins.tsv"):
        prots[g["element"]].append(g)
    rows = []
    for el in tsv(f"{OUT}/elements/elements.tsv"):
        eid, L = el["element"], int(el["size"])
        c = calls[eid]
        by = {}
        for item in filter(None, c["marker_genes"].split(";")):
            p, cat = item.rsplit(":", 1)
            by[p] = set(cat.split("/"))
        genes = sorted(prots[eid], key=lambda g: int(g["start"]))
        cats = [by.get(g["protein"], set()) for g in genes]
        coords = [(int(g["start"]), int(g["end"])) for g in genes]
        n = len(genes)
        cnt = lambda cat: sum(1 for x in cats if cat in x)
        n_relax, n_t4ss = cnt("relaxase"), cnt("t4ss")
        h = n // 2
        rot_cats = cats[h:] + cats[:h]
        rot_coords = coords[h:] + [(s + L, e + L) for s, e in coords[:h]]
        m_rot = SAT.satellite_module(rot_cats, rot_coords) if n else None
        call_rot, fam_rot, ref_rot = call_of(m_rot, L, n_relax, n_t4ss)
        tail_like = cnt("tail") + cnt("holin") + cnt("virion")
        core = sorted({x for s in cats for x in s if x in SAT.CORE})
        sat = [x for x in (c["call"], call_rot) if x.startswith("satellite") and x != "satellite_like_unproven"]
        rows.append(dict(genome=eid, genome_id=el["genome_id"], sample=el["sample"], length=L, lineage=el["lineage"],
                         n_genes=n, n_integrase=cnt("int_tyr") + cnt("int_ser"), core_markers=";".join(core),
                         n_terL=cnt("terL"), n_terS=cnt("terS"), n_capsid=cnt("capsid"), n_portal=cnt("portal"),
                         n_headtail=cnt("headtail"), n_tail_holin=tail_like, n_relaxase=n_relax, n_t4ss=n_t4ss,
                         call_linear=c["call"], family_linear=c["family"], notes_linear=c["notes"],
                         satellitefinder=c["satellitefinder"],
                         call_rotated=call_rot, family_rotated=fam_rot, refused_rotated=ref_rot,
                         module_rotated=(f"{m_rot.span[0]}-{m_rot.span[1]}:{';'.join(m_rot.core)}" if m_rot else ""),
                         no_tail_no_portal=int(tail_like == 0 and cnt("portal") == 0),
                         satellite_call=sat[0] if sat else ""))
    cols = list(rows[0].keys())
    with open(f"{OUT}/genome_modules.tsv", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")
    tab = collections.Counter((r["call_linear"], r["call_rotated"]) for r in rows)
    print(f"{len(rows)} genomes -> {OUT}/genome_modules.tsv")
    for (x, y), k in sorted(tab.items(), key=lambda t: -t[1]):
        print(f"  linear {x:28s} rotated {y:28s} {k}")
    print("no tail / holin and no portal by these profiles:", sum(r["no_tail_no_portal"] for r in rows))
    print("SatelliteFinder systems:", sum(1 for r in rows if r["satellitefinder"]))
    for r in rows:
        if r["satellite_call"] or r["satellitefinder"]:
            print("  ", r["genome_id"], r["length"], r["satellite_call"] or "-", r["family_linear"] or r["family_rotated"],
                  "SF", r["satellitefinder"] or "-", "core", r["core_markers"], "terL", r["n_terL"], "capsid", r["n_capsid"],
                  "portal", r["n_portal"], "tail", r["n_tail_holin"])


if __name__ == "__main__":
    {"build": stage_build, "judge": stage_judge}[a.stage]()
