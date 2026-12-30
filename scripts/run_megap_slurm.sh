#!/bin/bash
#SBATCH -p standard
#SBATCH -c 12
#SBATCH -J findel_megap
#SBATCH -t 24:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/megap_%j.out
# The complete Finddel pipeline on the curated megaplasmid(s) of ONE sample (shuai, 2026-09-22: "run finddel in the
# megap ... Map whole metagenome reads on them and detect indels"; decision in chat: the pMEGAs belong to two
# samples, each sample's whole-metagenome HiFi reads are mapped at 98 % identity to the pMEGA(s) curated from that
# sample, the pMEGA FASTA alone being the reference). Stages, each skipped when its output already exists:
#   1. finddel map (minimap2 map-hifi --secondary=no, identity >= 0.98)         -> <out>/<sample>.nc.bam
#   2. the recruitment pool = ALL raw reads of the sample, indexed once         -> <out>/pool/pool.fa(.mmi)
#   3. per pMEGA contig: subsample to TARGET x if deeper (samtools view -s hashes the read name, so split reads
#      stay complete), then bench/run_contig.sh (signals -> big-events -> extend -> refine -> vcf) at mapping
#      identity 0.98 and min support 2, the susan settings                      -> <out>/<pMEGAn>/<pMEGAn>.finddel.vcf
# Usage: sbatch scripts/run_megap_slurm.sh <sample> <pmega_ref.fa> <reads.fq.gz> [target_depth=300]
#   <pmega_ref.fa> = the curated pMEGA sequence(s) of that sample (results/megap/ref/<sample>.pmega.fa), faidx'ed.
#   <sample> = the sequencing sample name (NANO_2_INF1330004_4G1, NANO_2_INF1340011_4G1), not the run2 alias.
#   The result directory of a contig is its name up to the first '_' (pMEGA1_NANO_3_..._final_1 -> pMEGA1).
#   ROOT (default results/megap) and SLURM_CPUS_ON_NODE can be exported for a terminal smoke test.
#   NAME_SED: sed expression mapping a contig name to its result directory (default: the name up to the first '_');
#   CONTIGS: file of contig names to run in step 3 (default: every contig of <ref>; the whole <ref> stays the
#   mapping reference). Used for the jumbo phages (2026-10-07): NAME_SED='s/.*PACBIO-HIFI_//'.
set -uo pipefail
source /shared/software/miniconda3/latest/etc/profile.d/conda.sh && conda activate finddel
SAMPLE=${1:?sample name}; REF=${2:?curated pMEGA fasta}; FQ=${3:?raw reads fastq(.gz)}; TARGET=${4:-300}
ROOT=${ROOT:-/groups/banfield/projects/multienv/findel/results/megap}
OUT=$ROOT/$SAMPLE; mkdir -p $OUT
T=${SLURM_CPUS_ON_NODE:-8}
MI=0.98; MS=2

# Run from a frozen copy of the COMMITTED code: several windows edit /home/shuaiw/Finddel while jobs run
# (2026-09-17: seven of forty genomes lost their VCF to a live-tree edit).
SNAP=$ROOT/.code/job_${SLURM_JOB_ID:-local}
mkdir -p $(dirname $SNAP)
flock $SNAP.lock bash -c "[ -s $SNAP/finddel/cli.py ] || { mkdir -p $SNAP && git -C /home/shuaiw/Finddel archive HEAD | tar -x -C $SNAP; }; bash /home/shuaiw/Finddel/bench/snapshot_analyses.sh $SNAP"
export FINDDEL_ROOT=$SNAP
cd $SNAP

[ -s $REF.fai ] || samtools faidx $REF
echo "code: $(git -C /home/shuaiw/Finddel rev-parse --short HEAD) frozen in $SNAP"
echo "start $(date) host $(hostname) cpus $T sample $SAMPLE target ${TARGET}x out $OUT"
echo "  ref $REF ($(cut -f1 $REF.fai | tr '\n' ' '))"; echo "  reads $FQ"

# 1. map: the non-competitive, identity-filtered BAM (the line of scripts/run_nc_pipeline_slurm.sh)
BAM=$OUT/$SAMPLE.nc.bam
if [ -s $BAM.bai ]; then
  echo "map: reusing $BAM"
else
  /usr/bin/time -f "map wall %e s, RSS %M KB" python -m finddel.cli map --ref $REF --reads $FQ -o $BAM --threads $T --min-identity $MI
fi
echo "idxstats (contig, length, mapped, unmapped):"; samtools idxstats $BAM

# 2. pool: every raw read of the sample, once (DESIGN.md: the recruitment pool is ALL reads, not the BAM's unmapped)
#    POOL_LOW_MEM=1: pool.fa only, no whole-pool index (run_contig.sh then runs extend / vcf with --low-mem). A failed
#    build stops the run: an index killed mid-write (OOM, 2026-10-07: the user cgroup's 400 GiB limit) was read
#    back as an empty index and extend silently recruited nothing.
POOL=$OUT/pool
if [ -n "${POOL_LOW_MEM:-}" ] && [ -s $POOL/pool.fa ] && [ -s $POOL/pool.fa.fai ]; then
  echo "pool: reusing $POOL/pool.fa (low-mem)"
elif [ -z "${POOL_LOW_MEM:-}" ] && [ -s $POOL/pool.fa.mmi ] && [ -e $POOL/.pool_ok ]; then
  echo "pool: reusing $POOL"
else
  rm -f $POOL/pool.fa.mmi $POOL/pool.fa.fai $POOL/.pool_ok
  /usr/bin/time -f "pool wall %e s, RSS %M KB" python -c "
from finddel.pool import ReadPool
p = ReadPool.from_fastq('$FQ', '$POOL', n_threads=$T, low_mem=bool('${POOL_LOW_MEM:-}'))
print(f'pool: {p.n} reads, index {p.index_seconds}s -> $POOL')"
  rc=$?
  if [ $rc -ne 0 ]; then echo "ERROR: pool build failed (exit $rc), stopping"; rm -f $POOL/pool.fa.mmi $POOL/pool.fa.fai; exit 1; fi
  touch $POOL/.pool_ok
fi

# 3. one complete run per pMEGA contig
for CTG in $(if [ -n "${CONTIGS:-}" ]; then cat $CONTIGS; else cut -f1 $REF.fai; fi); do
  if [ -n "${NAME_SED:-}" ]; then NAME=$(echo "$CTG" | sed "$NAME_SED"); else NAME=${CTG%%_*}; fi
  echo "=== $NAME ($CTG) $(date)"
  read -r LEN DEPTH <<< "$(samtools coverage -r $CTG $BAM | awk 'NR==2{printf "%d %.0f", $3-$2+1, $7}')"
  USE=$BAM
  if [ "$DEPTH" -gt "$TARGET" ]; then
    FRAC=$(awk -v t=$TARGET -v d=$DEPTH 'BEGIN{printf "%.4f", t/d}')
    USE=$OUT/$NAME.${TARGET}x.bam
    echo "subsampling $NAME from ${DEPTH}x to ${TARGET}x (fraction $FRAC)"
    [ -s $USE.bai ] || { samtools view -@ $T -b -s $FRAC $BAM $CTG > $USE && samtools index -@ $T $USE; }
  else
    echo "$NAME mean depth ${DEPTH}x over ${LEN} bp, using the full BAM"
  fi
  USED=$(samtools coverage -r $CTG $USE | awk 'NR==2{printf "%.1f", $7}')
  VCF=$(python -m finddel.naming vcf $OUT/$NAME/$NAME) || { echo "finddel.naming failed (no finddel package on this code path?)" >&2; exit 1; }
  if [ -s "$VCF" ]; then
    echo "$NAME: final VCF exists, skipping"
  else
    bash bench/run_contig.sh $NAME $CTG $REF $USE $POOL $MI $MS $T 2>&1 | sed "s/^/[$NAME] /"
  fi
  printf "contig\tlength\tdepth_full\tdepth_used\tsubsampled\n%s\t%s\t%s\t%s\t%s\n" \
    "$CTG" "$LEN" "$DEPTH" "$USED" "$([ "$USE" = "$BAM" ] && echo no || echo yes)" > $OUT/$NAME/depth.tsv
done
echo "done $(date)"
