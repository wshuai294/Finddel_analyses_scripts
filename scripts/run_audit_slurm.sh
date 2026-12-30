#!/bin/bash
#SBATCH -p standard
#SBATCH -c 12
#SBATCH -J audit_records
#SBATCH -t 12:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/audit_%j.out
# Read-level audit of Finddel records (CLAUDE.md "Optimization round: audit-driven", step 2): bench/audit_records.py on
# a records.tsv (from bench/select_audit_records.py or written by hand) against the per-contig outputs of one run.
# Needs a node: the whole-assembly index (6 GB for susan), the BAM windows and the raw pool are all read here.
# Usage: sbatch scripts/run_audit_slurm.sh <records.tsv> <run_root> <out_dir>
#   defaults are susan; susan2 or another sample is run by exporting PREFIX / REF / BAM / POOL / ILLUMINA.
set -uo pipefail
source /shared/software/miniconda3/latest/etc/profile.d/conda.sh && conda activate finddel
# audit_records.py imports finddel (aln_identity -> finddel.signals._edit_distance). `python <path>/bench/audit_records.py`
# puts only bench/ on sys.path, never the repo root and never the cwd, so the import depends on PYTHONPATH being set
# in the submitting shell; without it the run dies ~1 minute in, after the VCF and the marker genes are read
# (job 127940, 2026-11-23). Set it here so the wrapper does not need help from the environment.
export PYTHONPATH=/home/shuaiw/Finddel${PYTHONPATH:+:$PYTHONPATH}
RECORDS=${1:?records.tsv}; RUN=${2:?run root}; OUT=${3:?output dir}
P=${PREFIX:-CoronaMine_BoilerAditFilter_100nm_15_12_2024_PB}
REF=${REF:-/home/shuaiw/methylation/curation/data/susan/${P}_scaffold.fa}
BAM=${BAM:-/groups/banfield/projects/multienv/findel/results/susan_nc/susan.nc.bam}
POOL=${POOL:-/groups/banfield/projects/multienv/findel/results/susan/extend_test/pool/pool.fa}
ILLUMINA=${ILLUMINA:-/home/shuaiw/methylation/curation/data/susan/illumina.bam}
T=${SLURM_CPUS_ON_NODE:-16}
mkdir -p $OUT
# the script that produced the table travels with it (results are compared across rounds)
cp /home/shuaiw/Finddel/bench/audit_records.py $OUT/audit_records.py.used
[ "$(readlink -f $RECORDS)" = "$(readlink -f $OUT/records.tsv)" ] || cp $RECORDS $OUT/records.tsv
echo "code $(git -C /home/shuaiw/Finddel rev-parse --short HEAD) start $(date) host $(hostname) cpus $T"
echo "  records $RECORDS run $RUN out $OUT"; echo "  ref $REF"; echo "  bam $BAM"; echo "  pool $POOL"; echo "  illumina $ILLUMINA"
IL=""; [ -s "$ILLUMINA" ] && IL="--illumina $ILLUMINA"
PL=""; [ -s "$POOL" ] && PL="--pool $POOL"
python /home/shuaiw/Finddel/bench/audit_records.py --records $OUT/records.tsv --run-root $RUN --ref $REF --bam $BAM \
    --prefix ${P}_ --out $OUT --threads $T $PL $IL
echo "done $(date)"
