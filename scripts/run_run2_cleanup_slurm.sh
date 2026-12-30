#!/bin/bash
#SBATCH -p standard
#SBATCH -c 1
#SBATCH -J findel_r2clean
#SBATCH -t 1:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/run2_clean_%j.out
# After the contig array of ONE run2 sample: delete the sample's recruitment pool (16-100 GB) when EVERY contig of
# contigs.txt has its final VCF; otherwise keep it and list what is missing, so the missing tasks can be resubmitted
# without rebuilding the pool (shuai, 2026-09-22: delete the pools once a sample is done). Submitted by
# scripts/run2_submit.sh with --dependency=afterany:<array>.
# Usage: sbatch scripts/run_run2_cleanup_slurm.sh <sample>
set -uo pipefail
SAMPLE=${1:?run2 sample name}
ROOT=${ROOT:-/groups/banfield/projects/multienv/findel/results/run2}
D=$ROOT/$SAMPLE
missing=0; n=0
while read -r C; do
  [ -n "$C" ] || continue
  n=$((n+1))
  { [ -s $D/phylum/$C/$C.finddel.vcf ] || [ -s $D/phylum/$C/$C.findel.vcf ]; } || { echo "missing: $C"; missing=$((missing+1)); }
done < $D/contigs.txt
left=$(ls $D/phylum/*.bam 2>/dev/null | wc -l)
echo "$SAMPLE: $n contigs, $missing without a final VCF, $left temporary BAM(s) left in phylum/"
if [ "$missing" -eq 0 ]; then
  echo "deleting $D/pool ($(du -sh $D/pool 2>/dev/null | cut -f1))"; rm -rf $D/pool
else
  echo "pool kept at $D/pool; resubmit the missing tasks"
fi
