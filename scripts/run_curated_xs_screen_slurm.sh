#!/bin/bash
#SBATCH -p standard
#SBATCH -c 12
#SBATCH --mem 16G
#SBATCH -J curated_xs
#SBATCH -t 12:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/curated_xs_%A_%a.out
# The cross-sample batch screen of ONE curated genome per array task (shuai 2026-11-06: "对于长insertion，或许从一个样本
# 招募reads不太够。如果不行，就从多个样本招募"; DESIGN "Cross-sample recruitment", the structure that closed Sacchari-3's
# 936453). Step 1: every own-pool run of the genome ($RUN/<gid>/<sample>/, scripts/run_curated_finddel_slurm.sh)
# writes its pass-1 targets with `finddel extend --cross-sample-targets` (the host contig whole as host:<contig>, every
# walkable site's trimmed seed tips with 2 kb of host flank as tip:<contig>:<site>:<row>, the exact inserts; opens no
# pool, walks nothing). Step 2: the targets of all 30 runs are concatenated (the 30 identical host entries stream once:
# sha1 of name + sequence) and bench/screen_sources.sh streams EVERY sample's raw reads once past them (3 sources at a
# time, 4 threads each; ~11 min and 1.3 GB per 9 GB source), keeping per source the reads that reach >= 200 bp into a
# tip's novel part when the source carries the genome's strain (>= 50 reads at >= 0.99 over >= 1 kb on the host).
# Output $C/xs/<gid>/foreign_hits/<sample>.fa (+ .paf.summary, .DONE: resumable); the cross-sample Finddel arm loads
# them with FOREIGN_HITS (each run skips its own sample's file). Array task i = row i of genomes.tsv.
# Usage: sbatch --array=1-6 --qos standard_expand --export=ALL,RUN=<own-pool run dir>,SNAP=<frozen code> \
#          scripts/run_curated_xs_screen_slurm.sh
set -uo pipefail
source /shared/software/miniconda3/latest/etc/profile.d/conda.sh && conda activate finddel
C=${C:-/groups/banfield/projects/multienv/findel/curated_cpr}
RUN=${RUN:?RUN=<own-pool run dir>}
T=${SLURM_CPUS_ON_NODE:-12}; P=3
SNAP=${SNAP:-$RUN/.code}
[ -s $SNAP/finddel/cli.py ] || { echo "ERROR: no frozen code at $SNAP"; exit 1; }
export FINDDEL_ROOT=$SNAP; cd $SNAP
LINE=$(( ${SLURM_ARRAY_TASK_ID:-1} + 1 ))
IFS=$'\t' read -r GID CTG LEN FA <<< "$(sed -n "${LINE}p" $C/genomes.tsv)"
[ -n "${GID:-}" ] || { echo "no row $LINE in $C/genomes.tsv"; exit 0; }
XS=$C/xs/$GID; mkdir -p $XS/targets
echo "start $(date) host $(hostname) cpus $T genome $GID ($CTG) run $RUN -> $XS"
N=0
while IFS=$'\t' read -r S FQ; do
  D=$RUN/$GID/$S
  [ -s $D/$S.big1k.tsv ] || { echo "  $S: no big1k.tsv in $D, skipped"; continue; }
  if [ ! -s $XS/targets/$S.targets.fa ]; then
    python -m finddel.cli extend $D/$S.big1k.tsv $D/$S.signals.tsv --seeds-fasta $D/$S.ins.fa --bam $C/bams/$GID/$S/$GID.nc.bam \
      --ref $C/bams/$GID/$S/$GID.fa --min-support 2 --partner-fasta $D/$S.ins.fa.partner.fa --sample $S \
      --cross-sample-targets $XS/targets/$S.targets.fa -o $XS/targets/$S.devnull.tsv 2> $XS/targets/$S.targets.log \
      || { echo "  $S: --cross-sample-targets FAILED (see $XS/targets/$S.targets.log)"; continue; }
    rm -f $XS/targets/$S.devnull.tsv
  fi
  echo "  $S: $(grep -c '^>tip:' $XS/targets/$S.targets.fa) tip target(s)"; N=$((N+1))
done < <(tail -n +2 $C/samples.tsv)
cat $XS/targets/*.targets.fa > $XS/targets.fa
echo "targets of $N run(s): $(grep -c '^>' $XS/targets.fa) entries ($(grep -c '^>tip:' $XS/targets.fa) tips) in $XS/targets.fa"
[ -s $XS/targets.fa ] || { echo "no targets, nothing to screen"; exit 0; }
tail -n +2 $C/samples.tsv > $XS/sources.tsv     # screen_sources.sh takes every line as a source: no header
bash bench/screen_sources.sh $XS/targets.fa $XS/sources.tsv $XS $P $(( T / P ))
echo "done $(date): $(ls $XS/foreign_hits/*.DONE 2>/dev/null | wc -l) / $(( $(wc -l < $C/samples.tsv) - 1 )) sources screened"
