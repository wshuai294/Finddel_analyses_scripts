#!/bin/bash
#SBATCH -p standard
#SBATCH -c 12
#SBATCH -J findel_ctg
#SBATCH -t 16:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/circ_%A_%a.out
# The complete Finddel pipeline on ONE circular susan contig per array task (shuai, 2026-09-19: "susan genome
# 里面所有的circular跑一下，深度超过300x的都subsample到300"). A contig deeper than TARGET is subsampled with
# `samtools view -s` first, which keeps all alignments of a chosen read (the hash is on the read name), so split
# reads stay complete. Output goes to results/susan_nc/circular/<contig>/ so it cannot collide with the per-contig
# runs of the earlier batches under contigs/. A third argument sends the output somewhere else under
# results/susan_nc/ instead, which is how the contigs carrying a GTDB phylum were run (shuai, 2026-09-20:
# "把susan的所有有phylum 注释的contig都跑一遍") without disturbing the circular results.
# Usage: sbatch --array=1-364%20 --qos unlimit-submit-20-run scripts/run_susan_circular_slurm.sh <list> [target=300] [subdir=circular]
#   <list> = one short contig name per line (e.g. 108_C), longest first.
set -uo pipefail
source /shared/software/miniconda3/latest/etc/profile.d/conda.sh && conda activate finddel
LIST=${1:?list of contig names}; TARGET=${2:-300}; SUBDIR=${3:-circular}
# Run from a frozen copy of the COMMITTED code: several windows edit /home/shuaiw/Finddel while jobs run, and a job
# that imports the live tree step by step mixes code versions (2026-09-17: seven of forty genomes lost their VCF).
SNAP=/groups/banfield/projects/multienv/findel/results/susan_nc/.code/job_${SLURM_ARRAY_JOB_ID:-${SLURM_JOB_ID:-local}}
# The first 20 tasks of an array start together and all find no snapshot, so the extraction is serialised with a
# lock (2026-09-21, job 1208129: twenty concurrent `tar -x` into one directory printed "Cannot open: File exists";
# the result was intact that time, but a python import during another task's unlink + rewrite would not be).
mkdir -p $(dirname $SNAP)
flock $SNAP.lock bash -c "[ -s $SNAP/finddel/cli.py ] || { mkdir -p $SNAP && git -C /home/shuaiw/Finddel archive HEAD | tar -x -C $SNAP; }; bash /home/shuaiw/Finddel/bench/snapshot_analyses.sh $SNAP"
export FINDDEL_ROOT=$SNAP
cd $SNAP

# The dataset. Defaults are susan (the 100nm assembly); susan2 (2500nm) is run by exporting these, which keeps
# one wrapper and one procedure for both metagenomes (shuai, 2026-09-20: "把susan另一个数据也跑了").
P=${PREFIX:-CoronaMine_BoilerAditFilter_100nm_15_12_2024_PB}
REF=${REF:-/home/shuaiw/methylation/curation/data/susan/${P}_scaffold.fa}
ROOT=${ROOT:-/groups/banfield/projects/multienv/findel/results/susan_nc}
BAM=${BAM:-$ROOT/susan.nc.bam}
POOL=${POOL:-/groups/banfield/projects/multienv/findel/results/susan/extend_test/pool}   # full raw-read pool
OUT=$ROOT/$SUBDIR; mkdir -p $OUT
T=${SLURM_CPUS_ON_NODE:-32}

C=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$LIST")
[ -n "$C" ] || { echo "no entry $SLURM_ARRAY_TASK_ID in $LIST"; exit 0; }
CTG=${P}_$C; NAME=$C
echo "code: $(git -C /home/shuaiw/Finddel rev-parse --short HEAD) frozen in $SNAP"
echo "start $(date) host $(hostname) cpus $T contig $C target ${TARGET}x out $OUT"
echo "  ref $REF"; echo "  bam $BAM"; echo "  pool $POOL"

read -r LEN DEPTH <<< "$(samtools coverage -r $CTG $BAM | awk 'NR==2{printf "%d %.0f", $3-$2+1, $7}')"
USE=$BAM
if [ "$DEPTH" -gt "$TARGET" ]; then
  FRAC=$(awk -v t=$TARGET -v d=$DEPTH 'BEGIN{printf "%.4f", t/d}')
  USE=$OUT/$NAME.${TARGET}x.bam
  echo "subsampling $C from ${DEPTH}x to ${TARGET}x (fraction $FRAC)"
  samtools view -@ $T -b -s $FRAC $BAM $CTG > $USE && samtools index -@ $T $USE
else
  echo "$C mean depth ${DEPTH}x over ${LEN} bp, using the full BAM"
fi
USED=$(samtools coverage -r $CTG $USE | awk 'NR==2{printf "%.1f", $7}')

bash bench/run_contig.sh $NAME $CTG $REF $USE $POOL 0.98 2 $T 2>&1 | sed "s/^/[$C] /"
SRC=$(dirname $USE)/$NAME                 # run_contig.sh writes next to the BAM it was given
[ -d "$SRC" ] && [ "$SRC" != "$OUT/$NAME" ] && mv -f "$SRC" "$OUT/" 2>/dev/null
printf "contig\tlength\tdepth_full\tdepth_used\tsubsampled\n%s\t%s\t%s\t%s\t%s\n" \
  "$C" "$LEN" "$DEPTH" "$USED" "$([ "$USE" = "$BAM" ] && echo no || echo yes)" > $OUT/$NAME/depth.tsv
echo "done $(date)"
