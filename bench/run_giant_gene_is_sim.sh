#!/bin/bash
# IS insertions / deletions inside giant genes vs elsewhere, on real Omnitrophota backbones (2026-11-20; report
# ladder/reports/omnitrophota_giant_detectability_sim_2026-11-20.md). One case = bench/simulate_giant_is.py (the stratified
# design) + the Finddel stages EXACTLY as bench/run_is_family_case.sh runs them (map, signals, big-events, extend, refine, vcf;
# one-genome mapping, the contig alone as --ref, min support 2, min identity 0.98; competitors are not run) + bench/evaluate.py.
# Usage: bench/run_giant_gene_is_sim.sh <outroot> "<genome_id>:<depth>:<seed> ..." [parallel=3] [threads=4]
#   e.g. bench/run_giant_gene_is_sim.sh $DATA/sim/giant_gene_is_2026-11-20 "susan2_1096_C:92:1 susan2_163_C:53:1" 3 4
# Env: N_INS_GIANT / N_DEL_GIANT / N_INS_OUT / N_DEL_OUT (15 each), CELLS (10), FINDDEL_ROOT (default /home/shuaiw/Finddel).
# Case directory <outroot>/<genome_id>_d<depth>_s<seed>; resumable by stage (reads.fq / sim.bam / sim.finddel.vcf exist -> skipped).
# Scoring by stratum: python bench/score_giant_gene_is.py <outroot>.
set -uo pipefail
ROOT=${1:?outroot}; CASES=${2:?cases}; PAR=${3:-3}; T=${4:-4}
DATA=/groups/banfield/projects/multienv/findel
export FINDDEL_ROOT=${FINDDEL_ROOT:-/home/shuaiw/Finddel}
mkdir -p $ROOT
[ -s $ROOT/real_IS_families.fa ] || { echo "missing $ROOT/real_IS_families.fa (real IS sequences, see the report)"; exit 1; }
JOBS=$ROOT/jobs.txt; : > $JOBS
for c in $CASES; do
  g=${c%%:*}; r=${c#*:}; d=${r%%:*}; s=${r#*:}
  echo "bash $FINDDEL_ROOT/bench/run_giant_gene_is_case.sh $g $d $s $ROOT $T > $ROOT/${g}_d${d}_s${s}.log 2>&1" >> $JOBS
done
echo "start $(date): $(wc -l < $JOBS) cases, $PAR in parallel, $T threads each, code $(git -C $FINDDEL_ROOT rev-parse --short HEAD)"
xargs -d '\n' -n 1 -P $PAR bash -c < $JOBS
echo "done $(date)"
