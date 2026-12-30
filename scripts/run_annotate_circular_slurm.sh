#!/bin/bash
#SBATCH -p standard
#SBATCH -c 12
#SBATCH -J findel_annot_circ
#SBATCH -t 12:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/annot_circ_%A_%a.out
#SBATCH --exclude=node-48-256g-2,node-48-256g-3,node-48-256g-8,node-48-256g-9,node-48-256g-12,node-48-256g-13,node-48-256g-14
# Why the exclude list: $CONDA/envs/bakta_env/bin/pilercr is compiled with AVX2 (322 %ymm operands in its
# disassembly) and one generation of this cluster's 48-core nodes is an Ivy Bridge (E5-2695 v2) that has AVX but
# NOT AVX2, so the binary dies with SIGILL and bakta stops in its dependency check ("PilerCR could not be
# executed"), 3 s in, before reading any input. The binary cannot be fixed from here (no network to fetch a
# portable build), so the job is sent to hardware that can execute it.
# The generation is identified by RealMemory, which splits the 48-core nodes exactly: 257854 MB = nodes
# 2 3 8 9 12 13 14 (AVX only), 257821-257823 MB = nodes 17-20 (AVX2). Measured 2026-09-20: node-14 returned
# "Illegal instruction" (exit 132) under srun; on nodes 8 9 12 13, 301 of 377 annotation tasks failed and the
# only "successes" there were contigs with ZERO sequences to annotate, where bakta never runs. Every 64-core
# node succeeded.
# Annotate one circular contig's Finddel VCF per array task (bakta + geNomad, default scope: DEL reference segments
# and resolved INS/REP inserts). Same procedure as scripts/run_annotate_contigs_slurm.sh (window B, 2026-09-18),
# pointed at results/susan_nc/circular/ instead of contigs/.
# Events longer than MAXLEN are dropped from the input first: a "deletion" of 20-80 % of a circular contig is a
# mis-assembly or a repeat placement, and annotating it means annotating the whole host genome again (2026-09-17:
# 20 such rows carried 17.1 of the 21.5 Mb of annotation input).
# The third and fourth arguments move the run to another result directory and another assembly, which is how the
# contigs carrying a GTDB phylum and the susan2 (2500nm) metagenome were annotated with the same procedure.
# A fifth argument `complete` also drops every record whose FILTER carries LOWER_BOUND (an insertion whose ALT is
# only the assembled part of the sequence), so that only complete elements are annotated (shuai, 2026-09-21:
# "注释跑出来的完整元件").
# Usage: sbatch --array=1-<N>%20 --qos unlimit-submit-20-run scripts/run_annotate_circular_slurm.sh <list> [maxlen=100000] [root=<results dir>] [ref=<assembly.fa>] [complete]
set -uo pipefail
source /shared/software/miniconda3/latest/etc/profile.d/conda.sh && conda activate finddel
cd /home/shuaiw/Finddel
export PATH=/shared/software/bin:$PATH          # geNomad singularity wrapper
LIST=${1:?list of contig directory names}; MAXLEN=${2:-100000}
ROOT=${3:-/groups/banfield/projects/multienv/findel/results/susan_nc/circular}
REF=${4:-/home/shuaiw/methylation/curation/data/susan/CoronaMine_BoilerAditFilter_100nm_15_12_2024_PB_scaffold.fa}
COMPLETE=${5:-}
T=${SLURM_CPUS_ON_NODE:-16}
N=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$LIST")
[ -n "$N" ] || { echo "no entry $SLURM_ARRAY_TASK_ID in $LIST"; exit 0; }
D=$ROOT/$N; VCF=$(python -m finddel.naming vcf $D/$N) || { echo "finddel.naming failed (no finddel package on this code path?)" >&2; exit 1; }
[ -s "$VCF" ] || { echo "$N: no VCF"; exit 0; }
mkdir -p $D/annot
IN=$D/annot/input.vcf
awk -F'\t' -v m=$MAXLEN -v c="$COMPLETE" 'BEGIN{OFS="\t"} /^#/{print; next} {keep=1; if($8 ~ /SVTYPE=DEL/){match($8,/END=[0-9]+/); e=substr($8,RSTART+4,RLENGTH-4); if(e-$2>=m) keep=0} if(c!="" && $7 ~ /LOWER_BOUND/) keep=0; if(keep) print}' "$VCF" > "$IN"
echo "start $(date) host $(hostname) cpus $T contig $N root $ROOT"
echo "  records $(grep -vc '^#' $VCF) -> $(grep -vc '^#' $IN) after dropping DEL >= $MAXLEN bp${COMPLETE:+ and LOWER_BOUND insertions}"
/usr/bin/time -f "$N annotate wall %e s, RSS %M KB" \
  python -m finddel.cli annotate "$IN" --ref $REF --workdir $D/annot/work --threads $T \
    --genes-out $D/annot/sv_genes.tsv -o $D/annot/sv_annotation.tsv > $D/annot/run.log 2>&1
grep -E "sequences to annotate|classes:|wall" $D/annot/run.log | sed "s/^/[$N] /"
echo "done $(date)"
