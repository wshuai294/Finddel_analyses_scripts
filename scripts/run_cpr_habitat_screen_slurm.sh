#!/bin/bash
#SBATCH -p standard
#SBATCH -c 12
#SBATCH --mem 48G
#SBATCH -J cpr_habitat_map
#SBATCH -t 12:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/cpr_habitat_map_%A_%a.out
# Habitat-wide CPR screen, mapping step (shuai 2026-11-21): ALL contigs of one assembly against the CPR contig set of
# its habitat group (bench/cpr_habitat_screen_prepare.py wrote <run>/manifest.tsv and <run>/cpr/<group>.fa).
# minimap2 -cx asm20 -N 50 (as the release screen of 2026-11-21, cpr_host_screen/2026-11-21/map_all.sh); alignments
# with an alignment block >= 1 kb are kept. One array task = the manifest row whose idx equals the task id; rows with
# map = no (no CPR contig in the group) exit at once. A finished task leaves <paf>.done and is skipped on resubmission.
# No `timeout`: SLURM owns the walltime.
# Usage: sbatch --array=1-N%10 scripts/run_cpr_habitat_screen_slurm.sh <run dir>      (N = last idx of manifest.tsv)
set -uo pipefail
RUN=${1:?run dir}
T=${SLURM_CPUS_ON_NODE:-8}
ROW=$(awk -F'\t' -v i=${SLURM_ARRAY_TASK_ID:?array task} '$1==i' $RUN/manifest.tsv)
[ -n "$ROW" ] || { echo "no manifest row with idx $SLURM_ARRAY_TASK_ID"; exit 0; }
# fields by awk: `IFS=$'\t' read` collapses empty fields (tab is IFS whitespace), so a row with no GTDB table
# (soil_60 / 80 / 90 / 115) shifted and its MAP read as empty (2026-11-21: four tasks skipped as "no CPR contig")
f() { awk -F'\t' -v k=$1 '{print $k}' <<< "$ROW"; }
IDX=$(f 1); GROUP=$(f 2); SAMPLE=$(f 4); ASM=$(f 5); MAP=$(f 10)
echo "start $(date) host $(hostname) cpus $T  idx $IDX group $GROUP sample $SAMPLE"
echo "  assembly $ASM"; echo "  target   $RUN/cpr/$GROUP.fa"
[ "$MAP" = yes ] || { echo "group $GROUP has no CPR contig: nothing to map"; exit 0; }
OUT=$RUN/paf/$(printf "%03d" $IDX).$SAMPLE.paf
[ -s $OUT.done ] && { echo "exists: $OUT"; exit 0; }
/shared/software/bin/minimap2 -cx asm20 -N 50 -I 32G -t $T $RUN/cpr/$GROUP.fa "$ASM" 2> $RUN/logs/$(printf "%03d" $IDX).$SAMPLE.log \
  | awk '$11>=1000' > $OUT.tmp
RC=${PIPESTATUS[0]}
[ $RC -eq 0 ] || { echo "ERROR: minimap2 exit $RC, see $RUN/logs/$(printf "%03d" $IDX).$SAMPLE.log"; exit 1; }
mv $OUT.tmp $OUT && echo ok > $OUT.done
echo "alignments >= 1 kb: $(wc -l < $OUT)"
echo "done $(date)"
