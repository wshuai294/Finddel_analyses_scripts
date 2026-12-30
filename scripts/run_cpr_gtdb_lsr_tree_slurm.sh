#!/bin/bash
#SBATCH -p standard
#SBATCH -c 12
#SBATCH --mem 64G
#SBATCH -J cpr_gtdb_lsr_tree
#SBATCH -t 5-00:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/cpr_gtdb_lsr_tree_%j.out
# IQ-TREE 3 of a CPR + GTDB LSR alignment (bench/cpr_gtdb_lsr_tree.py: <work dir>/align.trim.aln), model fixed to the
# best fit of the 2026-11-16 tree (Q.pfam+F+I+R10; ModelFinder on thousands of tips costs a day), UFBoot 1000 +
# SH-aLRT 1000, midpoint root. No -redo: a resubmission after the walltime continues from the checkpoint.
# Usage: sbatch -c 24 --qos standard_expand scripts/run_cpr_gtdb_lsr_tree_slurm.sh <work dir> [model]
set -euo pipefail
export PATH=/shared/software/bin:$PATH
W=$1; M=${2:-Q.pfam+F+I+R10}
T=${SLURM_CPUS_ON_NODE:-1}
echo "start $(date) host $(hostname) cpus $T work $W model $M seqs $(grep -c '>' $W/align.trim.aln)"
iqtree -s $W/align.trim.aln -m $M -B 1000 -alrt 1000 -T $T --seed 1 --prefix $W/iqtree >> $W/iqtree.stdout 2>&1
grep -E "Log-likelihood of the tree" $W/iqtree.iqtree || true
/home/shuaiw/miniconda3/envs/sv_bench/bin/python -c "
import sys
from Bio import Phylo
# IQ-TREE writes '+' of a tip name as '_': give every tip its alignment name back before rooting
orig = {l[1:].split()[0].replace('+', '_'): l[1:].split()[0] for l in open(sys.argv[3]) if l[0] == '>'}
t = Phylo.read(sys.argv[1], 'newick')
for c in t.get_terminals(): c.name = orig[c.name]
t.root_at_midpoint(); Phylo.write(t, sys.argv[2], 'newick')
" $W/iqtree.treefile $W/iqtree.rooted.nwk $W/align.trim.aln
echo "done $(date)"
