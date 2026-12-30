"""Annotate every event of the run2 habitat / phylum figure (bench/plot_run2_indels.py) in ONE bakta + geNomad run.

`finddel annotate` works on one VCF against one reference; the cost of bakta is its database load, not the input
(finddel/annotate.py bakta_command), so thousands of per-contig runs would spend hours loading the same database.
This driver collects the figure's events from every contig VCF (each with its own sample's assembly), gives them
unique ids (<sample>|<contig>|<VCF id>), writes one FASTA and then runs exactly the steps of
finddel.annotate.annotate (bakta, geNomad, collect_evidence, classify, build_rows, write_tables). Nothing in
finddel/ is changed.

The event set is the figure's: the contigs of <fig_dir>/run2_indels_source_data.csv minus the dropped samples /
habitats (plot_run2_indels defaults), and on those contigs the complete INS / DEL of 500 bp to 100 kb with AF < 1
(plot_run2_indels.figure_event_mask).

--reuse-tools classifies from the bakta / geNomad output in <out>/work/bakta and <out>/work/genomad; FASTA ids are
the event ids (<sample>_<contig>_<VCF id>), so the output of a larger event set serves a subset of it (the AF < 1
set of 2026-09-25 was classified from the 2026-09-24 run's output, linked into its work folder).

Runs in the sv_bench env (pysam + pandas + matplotlib for the shared import); bakta / geNomad are called by path.

usage: annotate_run2_events.py --summary PREFIX --susan DIR --fig-dir DIR --out-dir DIR [--threads 32]
"""
from __future__ import annotations

import argparse
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from finddel import annotate as an  # noqa: E402
from plot_run2_indels import figure_event_mask, load_susan  # noqa: E402
import os, sys
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # repo root: finddel.naming (stdlib only)
from finddel.naming import find_vcf

RUN2 = "/home/shuaiw/borg/paper/run2"
ROOT = "/groups/banfield/projects/multienv/findel/results/run2"
SUSAN_REF = "/home/shuaiw/methylation/curation/data/susan/CoronaMine_BoilerAditFilter_100nm_15_12_2024_PB_scaffold.fa"
DROP = ["soil_2", "soil_s1_1", "soil_s1_2", "soil_s3_1", "soil_s4_1", "soil_s4_2"]
DROP_HAB = ["asthma_airway"]


def figure_events(summary: str, susan: str, fig_dir: str) -> pd.DataFrame:
    ct = pd.read_csv(os.path.join(fig_dir, "run2_indels_source_data.csv"), dtype={"contig": str})
    ct = ct[~ct["sample"].isin(DROP) & ~ct.habitat.isin(DROP_HAB)]
    ev = pd.read_csv(f"{summary}_events.tsv", sep="\t", dtype={"contig": str})
    _, sev = load_susan(susan)
    ev = pd.concat([ev, sev], ignore_index=True)
    ev = ev[figure_event_mask(ev)]
    ev = ev.merge(ct[["sample", "contig", "habitat", "phylum"]].rename(columns={"phylum": "phylum_fig"}),
                  on=["sample", "contig"])
    return ev


def vcf_and_ref(sample: str, contig: str, susan: str):
    if sample == "susan":
        return find_vcf(os.path.join(susan, contig, contig)), SUSAN_REF
    return (find_vcf(os.path.join(ROOT, sample, "phylum", contig, contig)),
            f"{RUN2}/{sample}/{sample}.hifiasm.p_ctg.rename.fa")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--summary", required=True)
    ap.add_argument("--susan", required=True)
    ap.add_argument("--fig-dir", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--threads", type=int, default=32)
    ap.add_argument("--prepare-only", action="store_true", help="write the FASTA and map, run no tool")
    ap.add_argument("--reuse-tools", action="store_true",
                    help="classify from the bakta / geNomad output already in <out>/work (after a rule change)")
    a = ap.parse_args()
    work = os.path.join(a.out_dir, "work")
    os.makedirs(work, exist_ok=True)
    log = lambda m: print(m, file=sys.stderr, flush=True)  # noqa: E731

    ev = figure_events(a.summary, a.susan, a.fig_dir)
    ev.to_csv(os.path.join(a.out_dir, "events.tsv"), sep="\t", index=False)
    log(f"{len(ev)} events on {ev.groupby(['sample', 'contig']).ngroups} contigs "
        f"(INS {int((ev.type == 'INS').sum())}, DEL {int((ev.type == 'DEL').sum())})")

    svs, meta = [], {}
    for (sample, contig), g in ev.groupby(["sample", "contig"]):
        vcf, ref = vcf_and_ref(sample, contig, a.susan)
        want = set(g["id"])
        for s in an.load_sv_sequences(vcf, ref, min_len=200, log=lambda m: None):
            if s.sv_id in want:
                row = g[g["id"] == s.sv_id].iloc[0]
                s.sv_id = f"{sample}|{contig}|{s.sv_id}"
                meta[s.sv_id] = (sample, contig, row.habitat, row.phylum_fig)
                svs.append(s)
    missing = len(ev) - len(svs)
    log(f"{len(svs)} sequences collected ({sum(len(s.seq) for s in svs) / 1e6:.1f} Mb); {missing} events without a sequence")
    an.assign_fasta_ids(svs, log=log)
    an.write_map(svs, os.path.join(work, "sv_seqs.map.tsv"))
    fasta = os.path.join(work, an.FASTA_PREFIX + ".fna")
    tmp = fasta + ".tmp"
    new_md5 = an.write_sv_fasta(svs, tmp)
    if os.path.exists(fasta) and an._md5(fasta) == new_md5:
        os.remove(tmp)
    else:
        os.replace(tmp, fasta)
    if a.prepare_only:
        return

    bakta_dir, genomad_dir = os.path.join(work, "bakta"), os.path.join(work, "genomad")
    bakta_tsv = os.path.join(bakta_dir, an.FASTA_PREFIX + ".tsv")
    if an._fresh(bakta_tsv, fasta) or a.reuse_tools:
        log(f"reusing {bakta_tsv}")
    else:
        tmp_dir = os.path.join(work, "tmp")
        os.makedirs(bakta_dir, exist_ok=True); os.makedirs(tmp_dir, exist_ok=True)
        an._run(an.bakta_command(fasta, bakta_dir, threads=a.threads, tmp_dir=tmp_dir), log=log)
    feats = an.parse_bakta_tsv(bakta_tsv) if os.path.exists(bakta_tsv) else {}
    hyp = os.path.join(bakta_dir, an.FASTA_PREFIX + ".hypotheticals.tsv")
    if feats and os.path.exists(hyp):
        an.attach_pfam(feats, an.parse_bakta_hypotheticals(hyp))
    os.makedirs(genomad_dir, exist_ok=True)
    if a.reuse_tools:
        log(f"reusing {genomad_dir}")
    else:
        an._run(an.genomad_command(fasta, genomad_dir, threads=a.threads), log=log)
    gtab = an.parse_genomad(genomad_dir)

    full_rows, prof_rows, gene_rows = [], [], []
    for sv in svs:
        e, rows = an.collect_evidence(sv, feats.get(sv.fasta_id, []), gtab, ran_bakta=bool(feats), ran_genomad=gtab.ran)
        f_row, p_row = an.build_rows(sv, e, an.classify(e))
        full_rows.append(f_row); prof_rows.append(p_row); gene_rows += rows
    out = os.path.join(a.out_dir, "sv_annotation.tsv")
    an.write_tables(full_rows, prof_rows, gene_rows, out, an._profile_path(out), os.path.join(a.out_dir, "sv_genes.tsv"))
    prof = pd.read_csv(an._profile_path(out), sep="\t")
    m = pd.DataFrame([(k, *v) for k, v in meta.items()], columns=["sv_id", "sample", "contig_short", "habitat", "phylum"])
    prof = m.merge(prof, on="sv_id")
    prof.to_csv(os.path.join(a.out_dir, "sv_annotation.profile.habitat.tsv"), sep="\t", index=False)
    log("classes: " + prof.sv_class.value_counts().to_string().replace("\n", "; "))


if __name__ == "__main__":
    main()
