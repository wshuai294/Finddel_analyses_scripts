#!/bin/bash
#SBATCH -p standard
#SBATCH -c 12
#SBATCH --mem 24G
#SBATCH -J findel_batchmap
#SBATCH -t 8:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/batchmap_%A_%a.out
# One non-competitive BAM per complete genome of the batch dataset (shuai, 2026-11-04: "准备好98% non-competitive
# bam（不要冗余的reads，节约空间）"). One array task = one row of a category manifest written by
# bench/batch_select_genomes.py. The task maps the sample's WHOLE metagenome reads (the category's reads/<sample>.fq.gz
# link) to the genome ALONE: the genome's contig is cut from the assembly into <out>/<genome_id>.fa and `finddel map
# --ref <genome_id>.fa` runs (minimap2 map-hifi --secondary=no -> map-filter at identity 0.98 -> sorted BAM; unmapped
# and < 0.98 records are never written, so the BAM holds only the reads the pipeline uses). That FASTA is --ref of
# every later Finddel stage (2026-11-04: Finddel's --ref is the genome; --map-contigs is gone).
# A genome deeper than TARGET x is subsampled to TARGET with `samtools view -s` (read-name hash, split reads stay
# complete; the rule of run_susan_circular_slurm.sh) and only the subsampled BAM is kept (shuai: "截到 300x");
# depth.tsv records the full depth. A genome whose <genome_id>.nc.bam.bai exists is skipped, so a resubmitted
# array redoes only what is missing. No `timeout` anywhere: SLURM owns the walltime.
# Usage: sbatch --array=1-N%20 --qos standard_expand scripts/run_batch_nc_map_slurm.sh <manifest.tsv> [target=300]
#   N = data rows of the manifest (row = task id + 1 + OFFSET; export OFFSET for a manifest above the array limit).
#   Manifest columns: category sample genome_id contig length phylum classification depth_est ref_fa reads_fq out_dir
set -uo pipefail
source /shared/software/miniconda3/latest/etc/profile.d/conda.sh && conda activate finddel
MANIFEST=${1:?manifest.tsv}; TARGET=${2:-300}
MI=0.98
ROOT=${ROOT:-/groups/banfield/projects/multienv/findel/batch}
T=${SLURM_CPUS_ON_NODE:-8}

# Frozen copy of the COMMITTED code (several windows edit /home/shuaiw/Finddel while arrays run; the lock serialises
# the first tasks' extraction, see run_susan_circular_slurm.sh).
SNAP=${SNAP:-$ROOT/.code/job_${SLURM_ARRAY_JOB_ID:-${SLURM_JOB_ID:-local}}}
mkdir -p $(dirname $SNAP)
flock $SNAP.lock bash -c "[ -s $SNAP/finddel/cli.py ] || { mkdir -p $SNAP && git -C /home/shuaiw/Finddel archive HEAD | tar -x -C $SNAP; }; bash /home/shuaiw/Finddel/bench/snapshot_analyses.sh $SNAP"
export FINDDEL_ROOT=$SNAP
cd $SNAP

LINE=$(( ${SLURM_ARRAY_TASK_ID:-1} + 1 + ${OFFSET:-0} ))
ROW=$(sed -n "${LINE}p" "$MANIFEST")
[ -n "$ROW" ] || { echo "no row $LINE in $MANIFEST"; exit 0; }
IFS=$'\t' read -r CAT SAMPLE GID CTG LEN PHYLUM CLASS DEPTH_EST REF READS OUT <<< "$ROW"
echo "code: $(git -C /home/shuaiw/Finddel rev-parse --short HEAD) frozen in $SNAP"
echo "start $(date) host $(hostname) cpus $T  $CAT $SAMPLE $GID ($CTG, $LEN bp, depth_est $DEPTH_EST) target ${TARGET}x"
echo "  ref   $REF"; echo "  reads $READS -> $(readlink -f $READS)"; echo "  out   $OUT"

if [ -s $OUT/$GID.nc.bam.bai ]; then echo "exists: $OUT/$GID.nc.bam, skipping"; exit 0; fi
[ -s "$REF.fai" ] || { echo "ERROR: $REF.fai missing"; exit 1; }
[ -e "$READS" ] || { echo "ERROR: reads $READS missing"; exit 1; }
mkdir -p $OUT
echo "$CTG" > $OUT/contig.txt
FULL=$OUT/$GID.full.bam
rm -f $FULL $FULL.bai
# the genome's own FASTA: the mapping target and --ref of every later stage
samtools faidx $REF $CTG > $OUT/$GID.fa && samtools faidx $OUT/$GID.fa || { echo "ERROR: cannot cut $CTG from $REF"; exit 1; }

${TIME_BIN:-/usr/bin/time} -f "map wall %e s, RSS %M KB" python -m finddel.cli map --ref $OUT/$GID.fa --reads $READS \
  -o $FULL --threads $T --min-identity $MI 2> $OUT/map.log
grep -E "wall|map-filter\]" $OUT/map.log
[ -s $FULL.bai ] || { echo "ERROR: finddel map failed, see $OUT/map.log"; exit 1; }

read -r DEPTH <<< "$(samtools coverage -r $CTG $FULL | awk 'NR==2{printf "%.1f", $7}')"
NREADS_FULL=$(samtools view -c -F 0x900 $FULL)
NC=$OUT/$GID.nc.bam
if awk -v d=$DEPTH -v t=$TARGET 'BEGIN{exit !(d > t)}'; then
  FRAC=$(awk -v t=$TARGET -v d=$DEPTH 'BEGIN{printf "%.4f", t/d}')
  echo "subsampling $GID from ${DEPTH}x to ${TARGET}x (fraction $FRAC)"
  samtools view -@ $T -b -s $FRAC $FULL > $NC && samtools index -@ $T $NC && rm -f $FULL $FULL.bai
  SUB=yes
else
  mv -f $FULL $NC && mv -f $FULL.bai $NC.bai
  FRAC=1; SUB=no
fi
[ -s $NC.bai ] || { echo "ERROR: $NC not written"; exit 1; }
USED=$(samtools coverage -r $CTG $NC | awk 'NR==2{printf "%.1f", $7}')
NREADS=$(samtools view -c -F 0x900 $NC)
printf "genome_id\tcontig\tlength\tdepth_full\tdepth_used\tfraction\treads_full\treads_used\tsubsampled\tmin_identity\tbam_bytes\n%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
  "$GID" "$CTG" "$LEN" "$DEPTH" "$USED" "$FRAC" "$NREADS_FULL" "$NREADS" "$SUB" "$MI" "$(stat -c %s $NC)" > $OUT/depth.tsv
cat $OUT/depth.tsv
echo "done $(date)"
