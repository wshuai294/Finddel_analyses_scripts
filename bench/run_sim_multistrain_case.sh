#!/bin/bash
# One simulation case in the REAL regime: susan's read lengths, a low carrier fraction, and a related genome on a
# second contig so the BAM is non-competitive and the site's clipped reads are a mixture of genomes (2026-09-20).
#
# Why this exists (2026-09-20, the mapping of that date; secondaries are not recorded since 2026-11-04): the standard
# grid (bench/run_sim_case.sh) maps ONE genome's reads, so 2.8 % of its clip signals were secondary and every
# insertion has 9-32 qualifying reads per extension round. susan's circular contigs sat at the other end - 84 % of
# the extension seeds at the insertions of >= 10 kb were secondary clips, the median site was split into 12 "tail
# alleles", and 151 of 181 long insertions stayed lower bounds. No fix to the extension is measurable on a benchmark
# that never leaves the first regime.
#
# Usage: bench/run_sim_multistrain_case.sh <ref.fa> <outdir> <af> <depth> <relative_depth> [threads] [events] [seed] [div] [relatives]
set -uo pipefail
REF=$1; OUT=$2; AF=$3; DEPTH=$4; RELD=$5; T=${6:-8}
EVENTS=${7:-"INS:10000,INS:20000,INS:35000,INS:60000,DEL:12000,REP:10000:15000"}
SEED=${8:-7}
DIV=${9:-0.015}
NREL=${10:-1}
CONDA=${CONDA_SH:-/shared/software/miniconda3/latest/etc/profile.d/conda.sh}
LENS=/groups/banfield/projects/multienv/findel/sim/susan_read_lengths.txt   # median 2,364 bp, the susan pool
MI=0.98                                   # identity cutoff of `finddel map` and of the analysis, as on susan
MS=2
cd ${FINDDEL_ROOT:-/home/shuaiw/Finddel}
mkdir -p $OUT
source $CONDA && conda activate finddel
if [ ! -s $OUT/sim.bam.bai ]; then
  python bench/simulate.py --ref $REF --out $OUT --events "$EVENTS" --depth $DEPTH --read-lengths $LENS --af $AF \
    --seed $SEED --relative-depth $RELD --relative-div $DIV --relatives $NREL ${SIM_EXTRA:-} > $OUT/simulate.log 2>&1 || \
    { echo "simulate failed"; tail -5 $OUT/simulate.log; exit 1; }
  # non-competitive mapping against reference + relative, exactly as susan is mapped. With --relative-depth 0
  # (the control) the simulator writes no ref_multi.fa and the mapping reference is the reference alone, so the
  # only difference between a case and its control is the reads of the relative.
  [ -s $OUT/ref_multi.fa ] || cp $REF $OUT/ref_multi.fa
  python -m finddel.cli map --ref $OUT/ref_multi.fa --reads $OUT/reads.fq -o $OUT/sim.bam --threads $T \
    --min-identity $MI > $OUT/map.log 2>&1
fi
CTG=$(head -1 $REF | sed 's/^>//; s/ .*//')
echo "$CTG" > $OUT/contig.txt
python -m finddel.cli signals $OUT/sim.bam --contigs $OUT/contig.txt --seq --ref $OUT/ref_multi.fa --min-identity $MI -o $OUT/sim.signals.tsv 2> $OUT/signals.log
python -m finddel.cli big-events --threads $T $OUT/sim.signals.tsv --bam $OUT/sim.bam --ref $OUT/ref_multi.fa --min-size 50 --min-support $MS \
  --min-clip 300 --bridge --bridge-fasta $OUT/sim.ins.fa --pool-fastq $OUT/reads.fq --workdir $OUT/sim.pool -o $OUT/sim.big1k.tsv 2> $OUT/bigevents.log
python -m finddel.cli extend $OUT/sim.big1k.tsv $OUT/sim.signals.tsv --seeds-fasta $OUT/sim.ins.fa --bam $OUT/sim.bam --ref $OUT/ref_multi.fa \
  --pool-fastq $OUT/reads.fq --workdir $OUT/sim.pool --min-support $MS --threads $T --fasta $OUT/sim.extended.fa -o $OUT/sim.extended.tsv 2> $OUT/extend.log
python -m finddel.cli refine $OUT/sim.extended.tsv --bam $OUT/sim.bam --ref $OUT/ref_multi.fa --min-identity $MI --threads $T $([ -s $OUT/sim.ins.fa ] && echo --ins-fasta $OUT/sim.ins.fa) $([ -s $OUT/sim.extended.fa ] && echo --ins-fasta $OUT/sim.extended.fa) \
  --pool-fastq $OUT/reads.fq --workdir $OUT/sim.pool -o $OUT/sim.refined.tsv 2> $OUT/refine.log
python -m finddel.cli vcf $OUT/sim.refined.tsv --ref $OUT/ref_multi.fa --bam $OUT/sim.bam --ins-fasta $OUT/sim.ins.fa \
  --ins-fasta $OUT/sim.extended.fa --sample sim --min-support $MS -o $OUT/sim.finddel.vcf 2> $OUT/vcf.log
python bench/closure_report.py --truth $OUT/truth.tsv --vcf $OUT/sim.finddel.vcf --extend-log $OUT/extend.log --fasta $OUT/sim.ins.fa --fasta $OUT/sim.extended.fa \
  --label "$(basename $OUT) af=$AF depth=${DEPTH}x relatives=${NREL}x${RELD}x div=$DIV" --out $OUT/closure.tsv
