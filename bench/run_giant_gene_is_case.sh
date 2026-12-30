#!/bin/bash
# One case of bench/run_giant_gene_is_sim.sh. Usage: bench/run_giant_gene_is_case.sh <genome_id> <depth> <seed> <outroot> [threads=4]
# Stages 2-6 are copied from bench/run_is_family_case.sh (same options); competitors are not run.
set -uo pipefail
G=$1; DEPTH=$2; SEED=$3; ROOT=$4; T=${5:-4}
DATA=/groups/banfield/projects/multienv/findel
OUT=$ROOT/${G}_d${DEPTH}_s${SEED}
cd ${FINDDEL_ROOT:-/home/shuaiw/Finddel}
source bench/vcf_name.sh   # vcf_of: the VCF of a case under either spelling (cases from before the rename)
source ${CONDA_SH:-/shared/software/miniconda3/latest/etc/profile.d/conda.sh} && conda activate finddel
mkdir -p $OUT
MI=0.98; MS=2
GFA=$DATA/batch/mine/genomes/$G/$G.fa
HDR=$(head -1 $GFA | sed 's/^>//; s/ .*//')
if [ ! -s $OUT/reads.fq ] || [ ! -s $OUT/truth.tsv ]; then
  python bench/simulate_giant_is.py --genome-fa $GFA --contig-in "$HDR" --name $G --genes $DATA/omnitrophota_giant/2026-11-20/genes_$G.tsv \
    --is-fasta $ROOT/real_IS_families.fa --out $OUT --depth $DEPTH --seed $SEED --read-lengths $DATA/sim/susan_read_lengths.txt \
    --n-ins-giant ${N_INS_GIANT:-15} --n-del-giant ${N_DEL_GIANT:-15} --n-ins-out ${N_INS_OUT:-15} --n-del-out ${N_DEL_OUT:-15} --cells ${CELLS:-10} \
    > $OUT/simulate.log 2>&1 || { echo "simulate failed"; tail -5 $OUT/simulate.log; exit 1; }
fi
R=$OUT/ref.fa
if [ ! -s $OUT/sim.bam.bai ]; then
  python -m finddel.cli map --ref $R --reads $OUT/reads.fq -o $OUT/sim.bam --threads $T --min-identity $MI > $OUT/map.log 2>&1 || { echo "map failed"; exit 1; }
fi
if [ ! -s "$(vcf_of $OUT/sim)" ]; then
python -m finddel.cli signals $OUT/sim.bam --contigs $OUT/contig.txt --seq --ref $R --min-identity $MI -o $OUT/sim.signals.tsv 2> $OUT/signals.log
python -m finddel.cli big-events --threads $T $OUT/sim.signals.tsv --bam $OUT/sim.bam --ref $R --min-size 50 --min-support $MS \
  --min-clip 300 --bridge --bridge-fasta $OUT/sim.ins.fa --pool-fastq $OUT/reads.fq --workdir $OUT/sim.pool -o $OUT/sim.big1k.tsv 2> $OUT/bigevents.log
python -m finddel.cli extend $OUT/sim.big1k.tsv $OUT/sim.signals.tsv --seeds-fasta $OUT/sim.ins.fa --bam $OUT/sim.bam --ref $R \
  --pool-fastq $OUT/reads.fq --workdir $OUT/sim.pool --min-support $MS --threads $T --fasta $OUT/sim.extended.fa -o $OUT/sim.extended.tsv 2> $OUT/extend.log
python -m finddel.cli refine $OUT/sim.extended.tsv --bam $OUT/sim.bam --ref $R --min-identity $MI --threads $T $([ -s $OUT/sim.ins.fa ] && echo --ins-fasta $OUT/sim.ins.fa) $([ -s $OUT/sim.extended.fa ] && echo --ins-fasta $OUT/sim.extended.fa) \
  --pool-fastq $OUT/reads.fq --workdir $OUT/sim.pool -o $OUT/sim.refined.tsv 2> $OUT/refine.log
python -m finddel.cli vcf $OUT/sim.refined.tsv --ref $R --bam $OUT/sim.bam --ins-fasta $OUT/sim.ins.fa \
  --ins-fasta $OUT/sim.extended.fa --sample sim --min-support $MS --pool-fastq $OUT/reads.fq --workdir $OUT/sim.pool --threads $T -o $OUT/sim.finddel.vcf 2> $OUT/vcf.log
fi
echo "$(basename $OUT): $(grep -vc '^#' $(vcf_of $OUT/sim)) records"
echo "$(git rev-parse HEAD)" > $OUT/finddel_commit.txt
