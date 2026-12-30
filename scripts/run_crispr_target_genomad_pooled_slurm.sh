#!/bin/bash
#SBATCH -J ps_gnm_pool
#SBATCH -c 12
#SBATCH --mem 64G
#SBATCH -p standard
# geNomad once on the target contigs of all samples of a job list that have no geNomad run of their own (after the
# array of scripts/run_crispr_linkage_sample_slurm.sh in MODE search). The classification is per contig, so one pooled
# run gives what the per-sample runs give; contig names carry the sample. bench/crispr_spacer_linkage_fig_data.py reads
# it with --genomad-pooled OUT/_pooled_genomad.
# Usage: sbatch -o LOG scripts/run_crispr_target_genomad_pooled_slurm.sh JOBS.tsv OUT
set -euo pipefail
JOBS=$1; OUT=$2
export PATH=/shared/software/bin:$PATH
T=${SLURM_CPUS_ON_NODE:-1}
P=$OUT/_pooled_genomad
mkdir -p "$P"
echo "host $(hostname) threads $T start $(date)"
: > "$P/target_contigs.fa"; : > "$P/samples.txt"; : > "$P/samples_without_search.txt"
while IFS=$'\t' read -r SAMPLE _; do
    [ -e "$OUT/$SAMPLE/genomad/done" ] && continue
    if [ -e "$OUT/$SAMPLE/target_contigs.fa" ]; then
        cat "$OUT/$SAMPLE/target_contigs.fa" >> "$P/target_contigs.fa"; echo "$SAMPLE" >> "$P/samples.txt"
    else
        echo "$SAMPLE" >> "$P/samples_without_search.txt"
    fi
done < "$JOBS"
echo "$(wc -l < "$P/samples.txt") samples, $(grep -c '>' "$P/target_contigs.fa" || true) contigs; without a search: $(wc -l < "$P/samples_without_search.txt")"
if [ -s "$P/target_contigs.fa" ]; then
    SINGULARITYENV_PREPEND_PATH=/opt/conda/bin APPTAINERENV_PREPEND_PATH=/opt/conda/bin \
        genomad end-to-end --cleanup --threads "$T" "$P/target_contigs.fa" "$P" /shared/db/genomad/latest/db
fi
touch "$P/done"
echo "end $(date)"
