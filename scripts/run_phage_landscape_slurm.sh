#!/bin/bash
#SBATCH -p standard
#SBATCH -c 12
#SBATCH --mem 48G
#SBATCH -J findel_phage_landscape
#SBATCH -t 24:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/phage_landscape_%A_%a.out
# Phage InDel landscape (shuai 2026-11-12), the two searches behind bench/phage_indel_landscape_data.py:
#   blast   all-vs-all blastn (dc-megablast) of the 1,082 phage genomes for bench/phage_genome_clusters.py
#           (vOTUs and genus-like groups); input <OUT>/clusters/genomes.fna (stage `fasta`), output blast.tsv
#   phrog   PHROG profiles x proteins (bench/phage_phrog_search.py), one array task per part k of N:
#           FAA = the protein FASTA, PREFIX = the output prefix
# Usage (CODE = a `git archive` copy of the commit, never the live tree):
#   sbatch -c 12 --export=ALL,CODE=$CODE scripts/run_phage_landscape_slurm.sh blast $OUT
#   sbatch -c 12 --array=0-3%4 --export=ALL,CODE=$CODE,NPART=4 scripts/run_phage_landscape_slurm.sh phrog $FAA $PREFIX
# (`-c 24 --qos standard_expand` when that lane is free.)
set -uo pipefail
source /shared/software/miniconda3/latest/etc/profile.d/conda.sh && conda activate finddel
export PATH=/shared/software/bin:$PATH
MODE=${1:?blast | phrog}
CODE=${CODE:-/home/shuaiw/Finddel}
T=${SLURM_CPUS_ON_NODE:-12}
echo "start $(date) host $(hostname) cpus $T mode $MODE code $CODE"

if [ "$MODE" = blast ]; then
  OUT=${2:-/groups/banfield/projects/multienv/findel/phage_indels/2026-11-12}
  C=$OUT/clusters
  makeblastdb -in $C/genomes.fna -dbtype nucl -out $C/genomes > $C/makeblastdb.log 2>&1
  blastn -task dc-megablast -query $C/genomes.fna -db $C/genomes -evalue 1e-3 -max_target_seqs 10000 \
      -outfmt "6 std qlen slen" -num_threads $T -out $C/blast.tsv.tmp && mv $C/blast.tsv.tmp $C/blast.tsv
  echo "exit $? ; $(wc -l < $C/blast.tsv) HSPs"
elif [ "$MODE" = phrog ]; then
  FAA=${2:?protein FASTA}; PREFIX=${3:?output prefix}
  FINDDEL_ROOT=$CODE python $CODE/bench/phage_phrog_search.py search --faa $FAA --out $PREFIX \
      --part ${SLURM_ARRAY_TASK_ID:-0}/${NPART:-1} --threads $T
  echo "exit $?"
else
  echo "unknown mode $MODE"; exit 2
fi
echo "done $(date)"
