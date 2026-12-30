#!/bin/bash
# Submit `finddel crispr` for whole samples: every genome of the sample in the CRISPR screen's genome table (fa,
# one-genome BAM, Finddel VCF), the sample's assembly and ALL its raw reads (one pool per sample).
# Usage: scripts/crispr_sample_submit.sh CODE OUT_ROOT SAMPLE [SAMPLE ...]
#   CODE      a frozen copy of the repository (git archive <commit> | tar -x -C CODE)
#   OUT_ROOT  <OUT_ROOT>/<sample>/{manifest.tsv, pool/, <tag>/<sample>.*, run_<tag>.log}; tag = the name of CODE
# Environment: QOS (default standard = the default QOS, 12 threads; standard_expand = 24 threads), MEM (default
#   250G; the mine sample needs 400G), SCREEN (the screen folder with genomes.tsv), EXTRA (further options),
#   SUFFIX (appended to the tag: a second run of the same code with other options, e.g. _i98).
# The pool of a sample is built once (<OUT_ROOT>/<sample>/pool) and reused by later submissions.
set -euo pipefail
CODE=$1; ROOT=$2; shift 2
SCREEN=${SCREEN:-/groups/banfield/projects/multienv/findel/bench/crispr_prophage_2026-11-15}
BATCH=/groups/banfield/projects/multienv/findel/batch
QOS=${QOS:-standard}; MEM=${MEM:-250G}
[ "$QOS" = standard_expand ] && CPUS=24 || CPUS=12
TAG=$(basename "$CODE" | sed 's/^\.code_//')${SUFFIX:-}
for S in "$@"; do
  D=$ROOT/$S; mkdir -p "$D"
  awk -F'\t' -v s="$S" 'BEGIN{OFS="\t"; print "genome","fa","bam","vcf"}
       $3==s {bam=$6; sub(/\.fa$/, ".nc.bam", bam); print $4,$6,bam,$7}' "$SCREEN/genomes.tsv" > "$D/manifest.tsv"
  N=$(($(wc -l < "$D/manifest.tsv") - 1))
  [ "$N" -gt 0 ] || { echo "$S: no genome in $SCREEN/genomes.tsv" >&2; continue; }
  FQ=$(ls $BATCH/*/reads/$S.fq.gz 2>/dev/null | head -1)
  [ -n "$FQ" ] || { echo "$S: no reads under $BATCH/*/reads" >&2; continue; }
  ASM=$(ls /groups/banfield/projects/multienv/findel/public/*/$S/$S.hifiasm.p_ctg.rename.fa \
           /home/shuaiw/borg/paper/run2/$S/$S.hifiasm.p_ctg.rename.fa 2>/dev/null | head -1 || true)
  [ "$S" = susan ] && ASM=/home/shuaiw/methylation/curation/data/susan/CoronaMine_BoilerAditFilter_100nm_15_12_2024_PB_scaffold.fa
  POOL="--pool-fastq $FQ --workdir $D/pool"
  [ -s "$D/pool/pool.fa.mmi" ] && POOL="--reuse-pool $D/pool"
  ID=$(sbatch --parsable --qos "$QOS" -c "$CPUS" --mem "$MEM" -J "cr_$S" -o "$D/run_$TAG.log" \
       "$CODE/scripts/run_seed_extend_slurm.sh" "$CODE" crispr --manifest "$D/manifest.tsv" ${ASM:+--assembly $ASM} \
       $POOL -o "$D/$TAG/$S" ${EXTRA:-})
  echo "$S: job $ID, $N genomes, reads $FQ, assembly ${ASM:-none}, log $D/run_$TAG.log"
done
