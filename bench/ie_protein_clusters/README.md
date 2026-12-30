# Protein-cluster annotation of Finddel's long integrative elements (the novel-element method)

First run: the 54 CPR integrative elements of batch run 2026-11-05_a2a5675; results and REPORT.md in
/groups/banfield/projects/multienv/findel/batch/runs/2026-11-05_a2a5675/CPR_IE_protein_clusters/. The scripts run in that
work directory (relative paths; R = run dir, W = work dir where asked). Order:

1. `prep.py` (env finddel): element proteins (pyrodigal, >= 50 % inside), bakta join -> proteins.faa / .tsv, elements.tsv
2. hmmsearch --cut_ga full Pfam 36 -> pfam36.domtbl; mmseqs easy-cluster at 90 / 50 / 30 % -> clu{90,50,30}_cluster.tsv
3. `hh_prep.py`, `run_hh_slurm.sh` (+ `run_hh_rev_slurm.sh` to halve the time), `hh_parse.py`, `pdb_titles.py`:
   HH-suite profiles (UniRef30), HHpred-style PDB100 hits, superfamilies. hhsuitedb.py fails under mpirun: build famdb by
   hand (hhmake per a3m, ffindex_build without file extensions, cstranslate; see REPORT.md)
4. `analyze.py`: element groups, host lineages, family / superfamily prevalence, co-occurrence
5. `run_elsewhere_slurm.sh` + `elsewhere_parse.py` (needs pyarrow: env dna): UniProtKB, IMG/VR, IMG/PR, other IEs, assemblies
6. `struct_select.py`, `run_colabfold_slurm.sh` (gpu QOS: <= 12 GB), `run_foldseek_slurm.sh` (full AFDB needs 450 GB),
   `afdb_tax.sh` (+ `afdb_tax.py`; login node, ~9 min): NCBI lineage of every full-AFDB relative (CPR-restricted fold or broad)
7. `master.py` (one row per superfamily), `fig_data.py` + ../plot_cpr_ie_families.py (env sv_bench: matplotlib)
