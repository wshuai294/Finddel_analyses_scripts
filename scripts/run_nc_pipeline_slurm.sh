#!/bin/bash
#SBATCH -p standard
#SBATCH -c 12
#SBATCH -J findel_nc
#SBATCH -t 12:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/nc_%j.out
# One-genome pipeline: finddel map (all reads against <ref.fa>, one genome, identity filter) -> signals -> big-events
# (--ref) -> refine -> vcf.
# Usage: sbatch scripts/run_nc_pipeline_slurm.sh <name> <ref.fa> <reads.fq.gz> [min_identity]
set -uo pipefail
source /shared/software/miniconda3/latest/etc/profile.d/conda.sh && conda activate finddel
cd /home/shuaiw/Finddel
NAME=${1:?}; REF=${2:?}; FQ=${3:?}; MI=${4:-0.98}; T=${SLURM_CPUS_ON_NODE:-8}
OUT=/groups/banfield/projects/multienv/findel/results/${NAME}_nc; PER=$OUT/per_chunk; mkdir -p $PER $OUT/chunks
echo "start $(date) host $(hostname) cpus $T sample $NAME min_identity $MI"
/usr/bin/time -f "map wall %e s, RSS %M KB" python -m finddel.cli map --ref $REF --reads $FQ -o $OUT/$NAME.nc.bam --threads $T --min-identity $MI 2> $OUT/map.log
grep 'map-filter\|wall' $OUT/map.log; ls -la $OUT/$NAME.nc.bam | awk '{printf "BAM %.2f GB\n", $5/1e9}'
echo "records $(samtools view -c $OUT/$NAME.nc.bam)"
BAM=$OUT/$NAME.nc.bam
samtools idxstats $BAM | awk '$3>0 {print $1}' > $OUT/contigs.txt
rm -f $OUT/chunks/c_*; split -n l/$(( T * 4 )) -d -a 4 $OUT/contigs.txt $OUT/chunks/c_
export BAM PER OUT REF MI
ls $OUT/chunks | xargs -P $T -I{} sh -c '[ -s "$PER"/{}.signals.tsv ] || python -m finddel.cli signals "$BAM" --contigs "$OUT"/chunks/{} --seq --ref "$REF" --min-identity $MI -o "$PER"/{}.signals.tsv'
set -- $PER/*.signals.tsv; head -1 "$1" > $OUT/$NAME.signals.tsv; tail -q -n +2 $PER/*.signals.tsv >> $OUT/$NAME.signals.tsv
echo "signals $(date): $(($(wc -l < $OUT/$NAME.signals.tsv) - 1))"; cut -f4 $OUT/$NAME.signals.tsv | tail -n +2 | sort | uniq -c
/usr/bin/time -f "big-events wall %e s, RSS %M KB" python -m finddel.cli big-events --threads $T $OUT/$NAME.signals.tsv --bam $BAM --ref $REF --min-size 50 --min-clip 300 --bridge --bridge-fasta $OUT/$NAME.ins.fa --pool-fastq $FQ --workdir $OUT/pool -o $OUT/$NAME.big1k.tsv 2> $OUT/bigevents.log
tail -2 $OUT/bigevents.log
/usr/bin/time -f "refine wall %e s, RSS %M KB" python -m finddel.cli refine $OUT/$NAME.big1k.tsv --bam $BAM --ref $REF --threads $T --min-identity $MI $([ -s $OUT/$NAME.ins.fa ] && echo --ins-fasta $OUT/$NAME.ins.fa) --pool-fastq $FQ --workdir $OUT/pool -o $OUT/$NAME.refined.tsv
python -m finddel.cli vcf $OUT/$NAME.refined.tsv --ref $REF --bam $BAM --ins-fasta $OUT/$NAME.ins.fa --sample $NAME -o $OUT/$NAME.finddel.vcf
echo "final $(date)"; awk -F'\t' 'NR>1 && $10==0 {print $4}' $OUT/$NAME.big1k.tsv | sort | uniq -c; grep -vc '^#' $OUT/$NAME.finddel.vcf
