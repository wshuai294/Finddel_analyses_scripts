#!/bin/bash
# One repeat-arena case: eight insertions whose SEQUENCE has repeat structure, three arms on the same reads.
#
# Arm A  the pipeline as it is        (finddel extend -> refine -> vcf)
# Arm B  greedy with backtracking     (bench/path_search.py, every branch of the same walk)
# Arm C  recruit and assemble         (bench/recruit_assemble.py, the whole pool re-assembled every round)
#
# The three arms share the BAM, the candidate rows and the clipped tails: they differ only in what is done with
# the seeds, so a difference between them is a difference between the methods and nothing else.
#
# Usage: bench/run_repeat_arena_case.sh <ref.fa> <outdir> <af> <depth> <relatives> <relative_depth> [threads] [seed] [arms]
set -uo pipefail
REF=$1; OUT=$2; AF=$3; DEPTH=$4; NREL=$5; RELD=$6; T=${7:-8}; SEED=${8:-1}; ARMS=${9:-B,C}
CONDA=${CONDA_SH:-/shared/software/miniconda3/latest/etc/profile.d/conda.sh}
LENS=${ARENA_LENS:-/groups/banfield/projects/multienv/findel/sim/susan_read_lengths.txt}
MI=0.98          # the identity cutoff of `finddel map` and of the analysis, as on susan
MS=2
cd ${FINDDEL_ROOT:-/home/shuaiw/Finddel}
mkdir -p $OUT
source $CONDA && conda activate finddel

if [ ! -s $OUT/sim.bam.bai ]; then
  python bench/simulate_repeat_insertions.py --ref $REF --out $OUT --depth $DEPTH --af $AF \
    --relatives $NREL --relative-depth $RELD --read-lengths $LENS --seed $SEED > $OUT/simulate.log 2>&1 || \
    { echo "simulate failed"; tail -5 $OUT/simulate.log; exit 1; }
  python -m finddel.cli map --ref $OUT/ref_multi.fa --reads $OUT/reads.fq -o $OUT/sim.bam --threads $T \
    --min-identity $MI > $OUT/map.log 2>&1 || { echo "map failed"; tail -5 $OUT/map.log; exit 1; }
fi
CTG=$(head -1 $OUT/ref.fa | sed 's/^>//; s/ .*//')
echo "$CTG" > $OUT/contig.txt

python -m finddel.cli signals $OUT/sim.bam --contigs $OUT/contig.txt --seq --ref $OUT/ref_multi.fa --min-identity $MI \
  -o $OUT/sim.signals.tsv 2> $OUT/signals.log
python -m finddel.cli big-events --threads $T $OUT/sim.signals.tsv --bam $OUT/sim.bam --ref $OUT/ref_multi.fa --min-size 50 \
  --min-support $MS --min-clip 300 --bridge --bridge-fasta $OUT/sim.ins.fa --pool-fastq $OUT/reads.fq --workdir $OUT/sim.pool -o $OUT/sim.big1k.tsv 2> $OUT/bigevents.log

# ---------------------------------------------------------------- arm A: the pipeline
python -m finddel.cli extend $OUT/sim.big1k.tsv $OUT/sim.signals.tsv --seeds-fasta $OUT/sim.ins.fa --bam $OUT/sim.bam --ref $OUT/ref_multi.fa \
  --pool-fastq $OUT/reads.fq --workdir $OUT/sim.pool --min-support $MS --threads $T --fasta $OUT/sim.extended.fa \
  -o $OUT/sim.extended.tsv 2> $OUT/extend.log
python -m finddel.cli refine $OUT/sim.extended.tsv --bam $OUT/sim.bam --ref $OUT/ref_multi.fa --min-identity $MI $([ -s $OUT/sim.ins.fa ] && echo --ins-fasta $OUT/sim.ins.fa) $([ -s $OUT/sim.extended.fa ] && echo --ins-fasta $OUT/sim.extended.fa) \
  --threads $T --pool-fastq $OUT/reads.fq --workdir $OUT/sim.pool -o $OUT/sim.refined.tsv 2> $OUT/refine.log
python -m finddel.cli vcf $OUT/sim.refined.tsv --ref $OUT/ref_multi.fa --bam $OUT/sim.bam \
  --ins-fasta $OUT/sim.ins.fa --ins-fasta $OUT/sim.extended.fa --sample sim --min-support $MS \
  -o $OUT/sim.finddel.vcf 2> $OUT/vcf.log

# ---------------------------------------------------------------- arms B and C: same seeds, same pool
if [ -n "$ARMS" ]; then
  python bench/arena_arms.py --sim-dir $OUT --candidates $OUT/sim.big1k.tsv --signals $OUT/sim.signals.tsv \
    --out $OUT/arms --arms $ARMS --rules ${ARENA_RULES:-S0} --max-nodes ${ARENA_MAX_NODES:-600} \
    --rounds ${ARENA_ROUNDS:-8} --threads $T > $OUT/arms_stdout.log 2>&1
fi

python bench/arena_report.py --sim-dir $OUT --vcf $OUT/sim.finddel.vcf --fasta $OUT/sim.ins.fa \
  --fasta $OUT/sim.extended.fa --arms-dir $OUT/arms --case "$(basename $OUT)" \
  --label "$(basename $OUT) af=$AF depth=${DEPTH}x relatives=${NREL}x${RELD}x seed=$SEED" \
  --out $OUT/arena.tsv | tee $OUT/arena_report.txt
