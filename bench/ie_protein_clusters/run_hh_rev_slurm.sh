#!/bin/bash
#SBATCH -J ie_hh_rev
#SBATCH -p standard
#SBATCH -c 24
#SBATCH --qos standard_expand
#SBATCH --mem 120G
#SBATCH -o hh/slurm_rev_%j.log
# Helper of run_hh_slurm.sh (job 53172): the per-family profile + PDB100 phase over the family list in REVERSE
# order, so the two jobs meet in the middle; existing outputs are skipped. The famdb / self search stays in 53172.
set -euo pipefail
export PATH=/shared/software/hhsuite/v3.2/bin:/shared/software/hhsuite/v3.2/scripts:$PATH
W=/groups/banfield/projects/multienv/findel/batch/runs/2026-11-05_a2a5675/CPR_IE_protein_clusters/hh
UNI=/shared/db/uniclust/30_2020_06/UniRef30_2020_06
PDB=/shared/db/rosettafold/rosettafold2/pdb100_2021Mar03/pdb100_2021Mar03
T=4; J=$(( ${SLURM_CPUS_ON_NODE:-4} / T ))
cd $W
one() { f=$1; b=$(basename $f .a3m)
  [ -s uni/$b.a3m ] || [ -e uni/.claim_$b ] || { touch uni/.claim_$b; hhblits -i $f -d $UNI -n 2 -e 1e-3 -cpu $T -oa3m uni/$b.a3m -o /dev/null -v 0; }
  [ -s uni/$b.a3m ] && { [ -s pdb/$b.hhr ] || hhsearch -i uni/$b.a3m -d $PDB -o pdb/$b.hhr -cpu $T -z 10 -b 10 -v 0; }
  echo "$b done"; }
export -f one; export UNI PDB T
ls fam/*.a3m | sort -r | parallel -j $J one {} 2>/dev/null | awk 'NR%50==0{print NR" families"; fflush()}'
echo "reverse pass done"
