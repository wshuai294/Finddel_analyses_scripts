#!/bin/bash
#SBATCH -J ie_hh
#SBATCH -p standard
#SBATCH -c 24
#SBATCH --qos standard_expand
#SBATCH --mem 120G
#SBATCH -o hh/slurm_%j.log
# Step 3b of the CPR IE protein-cluster annotation: per 30 % family, hhblits 2 iterations vs UniRef30_2020_06
# (enriched profile), hhsearch of that profile vs PDB100 (HHpred-style annotation) and vs the database of all
# family profiles (superfamily links). 6 families at a time x 4 threads.
set -euo pipefail
export PATH=/shared/software/hhsuite/v3.2/bin:/shared/software/hhsuite/v3.2/scripts:$PATH
W=/groups/banfield/projects/multienv/findel/batch/runs/2026-11-05_a2a5675/CPR_IE_protein_clusters/hh
UNI=/shared/db/uniclust/30_2020_06/UniRef30_2020_06
PDB=/shared/db/rosettafold/rosettafold2/pdb100_2021Mar03/pdb100_2021Mar03
T=4; J=$(( ${SLURM_CPUS_ON_NODE:-4} / T ))
cd $W; mkdir -p uni pdb self
one() { f=$1; b=$(basename $f .a3m)
  [ -s uni/$b.a3m ] || hhblits -i $f -d $UNI -n 2 -e 1e-3 -cpu $T -oa3m uni/$b.a3m -o /dev/null -v 0
  [ -s pdb/$b.hhr ] || hhsearch -i uni/$b.a3m -d $PDB -o pdb/$b.hhr -cpu $T -z 10 -b 10 -v 0
  echo "$b done"; }
export -f one; export UNI PDB T
ls fam/*.a3m | parallel -j $J one {} | awk 'NR%50==0{print NR" families"; fflush()}'
echo "profiles done $(ls uni | wc -l)"
rm -f famdb_*; python3 /shared/software/hhsuite/v3.2/scripts/hhsuitedb.py --ia3m "uni/*.a3m" -o famdb --cpu ${SLURM_CPUS_ON_NODE:-4} --force
selfone() { b=$(basename $1 .a3m); [ -s self/$b.hhr ] || hhsearch -i $1 -d $PWD/famdb -o self/$b.hhr -cpu 1 -z 50 -b 50 -v 0; }
export -f selfone
ls uni/*.a3m | parallel -j ${SLURM_CPUS_ON_NODE:-4} selfone {}
echo "self search done $(ls self | wc -l)"
