#!/bin/bash
#SBATCH -J ps_link_all
#SBATCH -c 12
#SBATCH --mem 64G
#SBATCH -p standard
# The spacer panel of the CRISPR figure for one sample, start to end (one line of a job list per array task):
#   1. the spacers of the sample's genomes (spacer_labels.tsv of the screen) against the sample assembly, the real
#      search and the shuffled-spacer control (bench/crispr_spacer_contig_targets.py --hits-only)
#   2. the contigs with a hit (bench/crispr_spacer_linkage_fig_data.py --write-targets)
#   3. geNomad on them (the call of scripts/run_crispr_target_genomad_slurm.sh)
# Usage: sbatch --array=1-N%10 -o LOGDIR/%A_%a.out scripts/run_crispr_linkage_sample_slurm.sh JOBS.tsv SCREEN OUT CODE [MODE]
#   MODE      all (default) | search = step 1 without the shuffled control and step 2 only; geNomad then runs once on
#             the targets of all samples (scripts/run_crispr_target_genomad_pooled_slurm.sh: its start-up costs ~5 min
#             per run, more than the classification of one sample's few contigs)
#   JOBS.tsv  sample <tab> assembly FASTA [<tab> environment], no header: the --assemblies table of the figure script
#   SCREEN    the screen directory (reads_all/, profile/);  OUT = SCREEN/walks/contig_targets
#   CODE      a frozen copy of bench/ (crispr_spacer_contig_targets.py, crispr_spacer_linkage_fig_data.py and imports)
set -euo pipefail
JOBS=$1; SCREEN=$2; OUT=$3; CODE=$4; MODE=${5:-all}
IFS=$'\t' read -r SAMPLE ASM _ < <(sed -n "${SLURM_ARRAY_TASK_ID}p" "$JOBS")
PY=/home/shuaiw/miniconda3/envs/finddel/bin/python
T=${SLURM_CPUS_ON_NODE:-1}
export PATH=/home/shuaiw/miniconda3/envs/finddel/bin:/shared/software/bin:$PATH
echo "host $(hostname) threads $T sample $SAMPLE start $(date)"
[ -s "$ASM.fai" ] || { echo "no faidx index beside $ASM"; exit 1; }
if [ ! -e "$OUT/$SAMPLE/genomad/done" ]; then
    MODES="real shuffle"; [ "$MODE" = search ] && MODES=real
    for m in $MODES; do
        D=$OUT/$SAMPLE; X=""; [ $m = shuffle ] && { D=$OUT/$SAMPLE.shuffled; X="--shuffle-seed 1"; }
        [ -e "$D/done" ] || $PY "$CODE/crispr_spacer_contig_targets.py" --sample "$SAMPLE" --spacers "$OUT/$SAMPLE/spacers.tsv" \
            --labels-dir "$SCREEN/reads_all" --assembly "$ASM" --hits-only --threads "$T" --out "$D" $X
        rm -f "$D"/assembly_db.n*                        # the BLAST database of the assembly, once per search
    done
    $PY "$CODE/crispr_spacer_linkage_fig_data.py" --targets "$OUT" --screen "$SCREEN" --assemblies "$JOBS" \
        --samples "$SAMPLE" --write-targets --out "$OUT/$SAMPLE"
    if [ "$MODE" = search ]; then
        echo "search only: geNomad runs pooled"
    elif [ -s "$OUT/$SAMPLE/target_contigs.fa" ]; then
        SINGULARITYENV_PREPEND_PATH=/opt/conda/bin APPTAINERENV_PREPEND_PATH=/opt/conda/bin \
            genomad end-to-end --cleanup --threads "$T" "$OUT/$SAMPLE/target_contigs.fa" "$OUT/$SAMPLE/genomad" \
            /shared/db/genomad/latest/db
    else
        mkdir -p "$OUT/$SAMPLE/genomad"                  # no contig with a hit: nothing to classify
    fi
    [ "$MODE" = search ] || touch "$OUT/$SAMPLE/genomad/done"
fi
echo "end $(date)"
