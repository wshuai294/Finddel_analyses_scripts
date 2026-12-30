#!/bin/bash
#SBATCH -p standard
#SBATCH -c 12
#SBATCH --mem 64G
#SBATCH -J all_lsr_fulltree
#SBATCH -t 96:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/all_lsr_fulltree_%j.out
# Full-length tree of the all-genome LSR set (bench/all_genome_lsr_fulltree.py): mafft L-INS-i de novo, trimAl,
# a FastTree preview, then IQ-TREE 3 (ModelFinder over LG, WAG, JTT, Q.pfam, VT; UFBoot 1000 + SH-aLRT 1000), midpoint
# root. The IQ-TREE command is the one of scripts/run_cpr_all_lsr_tree_slurm.sh.
# Usage: sbatch -c 24 --qos standard_expand scripts/run_all_genome_lsr_fulltree_slurm.sh [work dir] [code dir]
#   work dir  default /groups/banfield/projects/multienv/findel/all_genome_lsr_tree/2026-11-21 (holds reps.faa and
#             full/align.faa, written by `all_genome_lsr_fulltree.py input` before the submission)
#   code dir  a FROZEN copy of bench/all_genome_lsr_fulltree.py (default <work dir>/full/code); the repo copy is not
#             read by the job, so it can be edited while the job runs
# A step whose output exists is skipped (IQ-TREE resumes from its checkpoint), so a resubmission continues.
set -euo pipefail
export PATH=/shared/software/bin:$PATH
W=${1:-/groups/banfield/projects/multienv/findel/all_genome_lsr_tree/2026-11-21}
CODE=${2:-$W/full/code}
D=$W/full
T=${SLURM_CPUS_ON_NODE:-12}
PY=/home/shuaiw/miniconda3/envs/sv_bench/bin/python
FASTTREE=/home/shuaiw/miniconda3/envs/dgr/bin/FastTreeMP
echo "start $(date) host $(hostname) cpus $T work $W seqs $(grep -c '>' $D/align.faa)"

if [ ! -s $D/align.raw.aln ]; then
    mafft --localpair --maxiterate 1000 --thread $T --reorder --quiet $D/align.faa > $D/align.raw.aln.tmp 2> $D/mafft.log
    mv $D/align.raw.aln.tmp $D/align.raw.aln
fi
echo "aligned $(date)"

if [ ! -s $D/align.trim.aln ]; then
    $PY $CODE/all_genome_lsr_fulltree.py trim --work $W
fi

if [ ! -s $D/preview.rooted.nwk ]; then
    OMP_NUM_THREADS=$T $FASTTREE -lg -gamma $D/align.trim.aln > $D/preview.nwk 2> $D/preview.fasttree.log
    $PY $CODE/all_genome_lsr_fulltree.py root $D/preview.nwk $D/preview.rooted.nwk --work $W
fi
echo "preview tree $(date)"

if [ ! -s $D/iqtree.treefile ]; then
    iqtree -s $D/align.trim.aln -m MFP -mset LG,WAG,JTT,Q.pfam,VT -B 1000 -alrt 1000 -bnni -T $T --seed 1 \
        --prefix $D/iqtree > $D/iqtree.stdout 2>&1
fi
grep -E "Best-fit model|Log-likelihood of the tree" $D/iqtree.iqtree || true
$PY $CODE/all_genome_lsr_fulltree.py root $D/iqtree.treefile $D/iqtree.rooted.nwk --work $W
echo "done $(date)"
