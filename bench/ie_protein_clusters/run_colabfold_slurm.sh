#!/bin/bash
#SBATCH -J ie_cf
#SBATCH -p gpu
#SBATCH --gres=gpu:1
#SBATCH -c 8
#SBATCH --mem 12G
#SBATCH -o struct/slurm_cf_%j.log
# Step 6 of the CPR IE protein-cluster annotation: ColabFold (localcolabfold 1.5.5 container) on the 32 superfamily
# representatives with their hhblits UniRef30 MSAs (struct/input/*.a3m), 5 models, 3 recycles, ranked by pLDDT.
set -euo pipefail
W=/groups/banfield/projects/multienv/findel/batch/runs/2026-11-05_a2a5675/CPR_IE_protein_clusters/struct
cd $W; mkdir -p cf
nvidia-smi -L
colabfold_batch --num-recycle 3 --num-models 5 --rank plddt input cf
echo "colabfold done $(ls cf/*rank_001*.pdb | wc -l) models"
