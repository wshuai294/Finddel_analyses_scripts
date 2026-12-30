#!/bin/bash
#SBATCH -J ie_fs
#SBATCH -p standard
#SBATCH -c 24
#SBATCH --qos standard_expand
#SBATCH --mem 200G
#SBATCH -o struct/slurm_fs_%j.log
# Step 6b: foldseek easy-search of the rank-1 ColabFold models vs PDB, AFDB-SwissProt, AFDB-UniProt (full) and BFVD
# (viral protein structures); e <= 1e-3, TM-score / probability / lineage columns.
set -euo pipefail
W=/groups/banfield/projects/multienv/findel/batch/runs/2026-11-05_a2a5675/CPR_IE_protein_clusters/struct
D=/shared/db/foldseek/latest/db; FS=/shared/software/bin/foldseek; N=${SLURM_CPUS_ON_NODE:-4}
cd $W; mkdir -p q fs tmp; for f in cf/*_unrelaxed_rank_001_*.pdb; do b=$(basename $f); ln -sf ../$f q/${b%%_unrelaxed*}.pdb; done
F=query,target,fident,alnlen,evalue,bits,prob,alntmscore,qtmscore,ttmscore,qstart,qend,qlen,tstart,tend,tlen,theader
for db in pdb alphafold_swissprot bfvd alphafold_uniprot; do
  echo "[$(date +%T)] $db"
  [ -s fs/$db.m8 ] || $FS easy-search q $D/$db fs/$db.m8 tmp/$db -e 1e-3 --threads $N --format-output $F > fs/$db.log 2>&1
done
echo "[$(date +%T)] foldseek done"
