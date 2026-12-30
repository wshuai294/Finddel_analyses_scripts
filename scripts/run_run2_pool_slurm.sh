#!/bin/bash
#SBATCH -p standard
#SBATCH -c 12
#SBATCH -J findel_r2pool
#SBATCH -t 12:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/run2_pool_%j.out
# The recruitment pool of ONE run2 sample: every QC'd HiFi read (the file hifiasm assembled, <s>.hifi.qc.HR.fq.gz),
# indexed once and shared by all contig tasks of the sample (stage 2 of scripts/run_megap_slurm.sh; DESIGN.md: the
# pool is ALL raw reads, never the BAM's unmapped, and the run2 align.bam holds no unmapped reads anyway).
# Idempotent on pool/pool.fa.mmi. The cleanup job (run_run2_cleanup_slurm.sh) deletes the pool once every contig
# of the sample has its VCF (shuai, 2026-09-22: delete the pools, they are 2.7 TB over 64 samples).
# Usage: sbatch [-p memory] scripts/run_run2_pool_slurm.sh <sample>
#   SNAP (exported by scripts/run2_submit.sh) = the frozen code directory; without it a per-job snapshot is made.
set -uo pipefail
source /shared/software/miniconda3/latest/etc/profile.d/conda.sh && conda activate finddel
SAMPLE=${1:?run2 sample name (e.g. infant_2)}
RUN2=${RUN2:-/home/shuaiw/borg/paper/run2}
ROOT=${ROOT:-/groups/banfield/projects/multienv/findel/results/run2}
FQ=${FQ:-$RUN2/$SAMPLE/$SAMPLE.hifi.qc.HR.fq.gz}   # FQ: isolates use <s>.hifi.qc.fq.gz
OUT=$ROOT/$SAMPLE; mkdir -p $OUT
T=${THREADS:-${SLURM_CPUS_ON_NODE:-8}}

# Frozen copy of the COMMITTED code (several windows edit the live tree while jobs run; 2026-09-17: seven of forty
# genomes lost their VCF to a live-tree edit). The extraction is serialised with a lock (2026-09-21, job 1208129).
SNAP=${SNAP:-$ROOT/.code/job_${SLURM_JOB_ID:-local}}
mkdir -p $(dirname $SNAP)
flock $SNAP.lock bash -c "[ -s $SNAP/finddel/cli.py ] || { mkdir -p $SNAP && git -C /home/shuaiw/Finddel archive HEAD | tar -x -C $SNAP; }; bash /home/shuaiw/Finddel/bench/snapshot_analyses.sh $SNAP"
export FINDDEL_ROOT=$SNAP
cd $SNAP
echo "code: $(cat $SNAP/.sha 2>/dev/null || git -C /home/shuaiw/Finddel rev-parse --short HEAD) frozen in $SNAP"
echo "start $(date) host $(hostname) cpus $T sample $SAMPLE reads $FQ ($(stat -c %s $FQ | awk '{printf "%.1f GB", $1/1e9}'))"
[ -s $FQ ] || { echo "no reads at $FQ"; exit 1; }

POOL=$OUT/pool
if [ -s $POOL/pool.fa.mmi ]; then
  echo "pool: reusing $POOL"
else
  ${TIME_BIN:-/usr/bin/time} -f "pool wall %e s, RSS %M KB" python -c "
from finddel.pool import ReadPool
p = ReadPool.from_fastq('$FQ', '$POOL', n_threads=$T)
print(f'pool: {p.n} reads, index {p.index_seconds}s -> $POOL')"
fi
ls -la $POOL | awk 'NR>1 && $5>0 {printf "  %s %.2f GB\n", $9, $5/1e9}'
echo "done $(date)"
