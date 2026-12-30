#!/bin/bash
#SBATCH -p standard
#SBATCH -c 24
#SBATCH --mem 64G
#SBATCH -J cpr_all_lsr_tree
#SBATCH -t 72:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/cpr_all_lsr_tree_%j.out
# Final tree of the complete CPR LSR set (bench/cpr_all_lsr_set.py, align step wrote W/align.trim.aln): IQ-TREE 3,
# ModelFinder (LG, WAG, JTT, Q.pfam, VT with +G / +R), UFBoot 1000 + SH-aLRT 1000, midpoint root afterwards.
# Usage: sbatch -c 24 --qos standard_expand scripts/run_cpr_all_lsr_tree_slurm.sh [work dir]
#        (the default QOS caps at 12 threads: sbatch -c 12 scripts/run_cpr_all_lsr_tree_slurm.sh)
set -euo pipefail
export PATH=/shared/software/bin:$PATH
W=${1:-/groups/banfield/projects/multienv/findel/cpr_all_lsr/2026-11-16}
T=${SLURM_CPUS_ON_NODE:-12}
echo "start $(date) host $(hostname) cpus $T work $W seqs $(grep -c '>' $W/align.trim.aln)"
iqtree -s $W/align.trim.aln -m MFP -mset LG,WAG,JTT,Q.pfam,VT -B 1000 -alrt 1000 -bnni -T $T --seed 1 -redo \
    --prefix $W/iqtree > $W/iqtree.stdout 2>&1
grep -E "Best-fit model|Log-likelihood of the tree" $W/iqtree.iqtree || true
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
