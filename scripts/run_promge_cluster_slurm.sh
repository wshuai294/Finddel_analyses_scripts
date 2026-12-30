#!/bin/bash
#SBATCH -p standard
#SBATCH -c 24
#SBATCH --mem 96G
#SBATCH -J findel_promge_clu
#SBATCH -t 24:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/promge_clu_%j.out
# 50 % protein clusters of the proMGE recombinases of one family (db/promge/recombinases/<family>.faa, built by
# bench/promge_recombinase_db.py): mode `fast` = mmseqs easy-linclust (linear time; at 50 % identity it misses part of
# the remote members, so it gives MORE clusters), mode `sens` = mmseqs easy-cluster (cascaded, sensitive). Both with
# bidirectional coverage 0.8. Output clusters/<family>.<mode>50_cluster.tsv (representative, member) + _rep_seq.fasta.
# Usage: sbatch --qos standard_expand scripts/run_promge_cluster_slurm.sh <fast|sens> <serine|tyrosine|huh|cas1> [min id=0.5]
set -euo pipefail
export PATH=/shared/software/bin:$PATH
MODE=${1:?fast|sens}; FAM=${2:?family}; ID=${3:-0.5}
D=/groups/banfield/projects/multienv/findel/db/promge/recombinases; T=${SLURM_CPUS_ON_NODE:-24}
TAG=$FAM.${MODE}$(echo "$ID" | awk '{printf "%d", $1 * 100}'); TMP=$D/clusters/tmp_$TAG; mkdir -p $D/clusters
echo "start $(date) host $(hostname) cpus $T $TAG: $(grep -c '>' $D/$FAM.faa) proteins"
if [ "$MODE" = fast ]; then
  mmseqs easy-linclust $D/$FAM.faa $D/clusters/$TAG $TMP --min-seq-id $ID -c 0.8 --cov-mode 0 --threads $T > $D/clusters/$TAG.log 2>&1
else
  mmseqs easy-cluster $D/$FAM.faa $D/clusters/$TAG $TMP --min-seq-id $ID -c 0.8 --cov-mode 0 --threads $T > $D/clusters/$TAG.log 2>&1
fi
echo "$TAG clusters: $(cut -f1 $D/clusters/${TAG}_cluster.tsv | uniq | wc -l)"
echo "done $(date)"
