#!/bin/bash
#SBATCH -p standard
#SBATCH -c 12
#SBATCH -J findel_annot
#SBATCH -t 12:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/annot_ctg_%A_%a.out
# Annotate one per-contig Finddel VCF per array task (bakta + geNomad, default scope: DEL reference segments and
# resolved INS/REP inserts). Events longer than MAXLEN are dropped from the input first: a "deletion" of 20-80 %
# of a circular contig is a mis-assembly or a repeat placement, and annotating it means annotating the whole host
# genome again (2026-09-17: 20 such rows carried 17.1 of the 21.5 Mb of annotation input).
# Usage: sbatch --array=1-<N>%20 --qos unlimit-submit-20-run scripts/run_annotate_contigs_slurm.sh <list_file> [maxlen=100000]
set -uo pipefail
source /shared/software/miniconda3/latest/etc/profile.d/conda.sh && conda activate finddel
cd /home/shuaiw/Finddel
export PATH=/shared/software/bin:$PATH          # geNomad singularity wrapper
LIST=${1:?list of contig directory names}; MAXLEN=${2:-100000}
ROOT=/groups/banfield/projects/multienv/findel/results/susan_nc/contigs
REF=/home/shuaiw/methylation/curation/data/susan/CoronaMine_BoilerAditFilter_100nm_15_12_2024_PB_scaffold.fa
T=${SLURM_CPUS_ON_NODE:-16}
N=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$LIST")
[ -n "$N" ] || { echo "no entry $SLURM_ARRAY_TASK_ID in $LIST"; exit 0; }
D=$ROOT/$N; VCF=$(python -m finddel.naming vcf $D/$N) || { echo "finddel.naming failed (no finddel package on this code path?)" >&2; exit 1; }
[ -s "$VCF" ] || { echo "$N: no VCF"; exit 0; }
mkdir -p $D/annot
IN=$D/annot/input.vcf
awk -F'\t' -v m=$MAXLEN 'BEGIN{OFS="\t"} /^#/{print; next} {keep=1; if($8 ~ /SVTYPE=DEL/){match($8,/END=[0-9]+/); e=substr($8,RSTART+4,RLENGTH-4); if(e-$2>=m) keep=0} if(keep) print}' "$VCF" > "$IN"
echo "start $(date) host $(hostname) cpus $T contig $N"
echo "  records $(grep -vc '^#' $VCF) -> $(grep -vc '^#' $IN) after dropping DEL >= $MAXLEN bp"
/usr/bin/time -f "$N annotate wall %e s, RSS %M KB" \
  python -m finddel.cli annotate "$IN" --ref $REF --workdir $D/annot/work --threads $T \
    --genes-out $D/annot/sv_genes.tsv -o $D/annot/sv_annotation.tsv > $D/annot/run.log 2>&1
grep -E "sequences to annotate|classes:|wall" $D/annot/run.log | sed "s/^/[$N] /"
echo "done $(date)"
