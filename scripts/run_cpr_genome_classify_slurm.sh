#!/bin/bash
#SBATCH -p standard
#SBATCH -c 12
#SBATCH --mem 200G
#SBATCH -J findel_cpr_classify
#SBATCH -t 48:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/cpr_genome_classify_%j.out
# One GTDB release for every tip of the CPR genome tree: GTDB-Tk classify (2.7.2, db r232) on the 95 genomes, from the
# identify + align output of scripts/run_cpr_genome_tree_slurm.sh. The release table's taxonomy mixes two GTDB
# releases (17 soil genomes carry the older names: p__Patescibacteria, c__Paceibacteria, c__ABY1), so two genomes of
# one organism can carry two class names there.
# Usage: sbatch scripts/run_cpr_genome_classify_slurm.sh [work dir]
set -euo pipefail
export PATH=/shared/software/bin:$PATH
export GTDBTK_DATA_PATH=/shared/db/gtdbtk/r232
W=${1:-/groups/banfield/projects/multienv/findel/cpr_genome_tree/2026-11-11}
T=${SLURM_CPUS_ON_NODE:-12}
echo "start $(date) host $(hostname) cpus $T work $W genomes $(ls $W/genomes/*.fa | wc -l)"
mkdir -p $W/tmp
gtdbtk classify --genome_dir $W/genomes -x fa --align_dir $W/gtdbtk --out_dir $W/gtdbtk_classify --cpus $T \
    --pplacer_cpus 1 --tmpdir $W/tmp
S=$W/gtdbtk_classify/gtdbtk.bac120.summary.tsv
echo "classified $(tail -n +2 $S | wc -l) genomes -> $S"
cut -f2 $S | tail -n +2 | cut -d';' -f2,3 | sort | uniq -c
echo "done $(date)"
