#!/bin/bash
#SBATCH -p standard
#SBATCH -c 12
#SBATCH --mem 64G
#SBATCH -J indel_ser_tree
#SBATCH -t 96:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/indel_serine_tree_%j.out
# Catalytic-domain tree of every serine recombinase (small and large) carried by an InDel of a release, with the
# SCC / SCCmec ccr recombinases and the LSR / proMGE references in it (bench/indel_serine_tree.py): IQ-TREE 3
# (ModelFinder over LG, WAG, JTT, Q.pfam, VT; UFBoot 1000 + SH-aLRT 1000), midpoint root, then the placement stats.
# The alignment (align.trim.aln) is written before the submission by `indel_serine_tree.py align` on the login node
# (hmmalign is seconds); this job is the tree and nothing else.
# Usage: sbatch -c 24 --qos standard_expand scripts/run_indel_serine_tree_slurm.sh [work dir] [code dir]
#   work dir  default /groups/banfield/projects/multienv/findel/indel_serine_tree/2026-12-06
#   code dir  a FROZEN copy of bench/indel_serine_tree.py (default <work dir>/code); the repo copy is not read by the
#             job, so it can be edited while the job runs
# A step whose output exists is skipped (IQ-TREE resumes from its checkpoint), so a resubmission continues.
set -euo pipefail
export PATH=/shared/software/bin:$PATH
W=${1:-/groups/banfield/projects/multienv/findel/indel_serine_tree/2026-12-06}
CODE=${2:-$W/code}
T=${SLURM_CPUS_ON_NODE:-12}
PY=/home/shuaiw/miniconda3/envs/sv_bench/bin/python
echo "start $(date) host $(hostname) cpus $T work $W tips $(grep -c '>' $W/align.trim.aln)"

if [ ! -s $W/iqtree.treefile ]; then
    iqtree -s $W/align.trim.aln -m MFP -mset LG,WAG,JTT,Q.pfam,VT -B 1000 -alrt 1000 -bnni -T $T --seed 1 \
        --prefix $W/iqtree > $W/iqtree.stdout 2>&1
fi
grep -E "Best-fit model|Log-likelihood of the tree" $W/iqtree.iqtree || true

$PY $CODE/indel_serine_tree.py root $W/iqtree.treefile $W/iqtree.rooted.nwk --work $W
$PY $CODE/indel_serine_tree.py stats $W/iqtree.rooted.nwk $W/stats --work $W
$PY $CODE/indel_serine_tree.py report $W/stats --work $W
echo "done $(date)"
