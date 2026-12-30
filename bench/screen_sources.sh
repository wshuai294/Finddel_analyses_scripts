#!/bin/bash
# Cross-sample read screening, once per batch (part C1): every source sample's raw HiFi reads are streamed ONCE
# past the targets of ALL contigs of a run, so a 500-contig sample does not read 30 fastqs 500 times. Per source:
# `pigz -dc fastq | minimap2 -x map-hifi -c -P targets -` (all chains), the strain test per target group, then one
# fetch pass for the kept reads (finddel.pool.screen_source). Per-contig runs load the result with
# ReadPool.add_foreign_fasta(sample, <out>/foreign_hits/<sample>.fa, groups=[<contig>]).
#
# The per-sample recipe (part C, 2026-10-09):
#   1. per contig run, after big-events: `finddel extend <big1k.tsv> <signals.tsv> --seeds-fasta <ins.fa> --bam <bam>
#      --ref <ref> --min-support <ms> --cross-sample-targets <contig>.targets.fa -o /dev/null` writes that run's pass-1
#      targets (the host contig whole as host:<contig>, every walkable site's trimmed seeds with 2 kb of host flank as
#      tip:<contig>:<site>:<row> novel=a-b, the exact inserts) and stops before any walk (no pool is opened);
#   2. cat every contig's targets into one targets.fa and run this script once per sample (sources.tsv = the OTHER
#      samples' raw reads);
#   3. every contig run: FOREIGN_HITS=<outdir>/foreign_hits bash bench/run_contig.sh ... (finddel extend --foreign-hits:
#      reads with groups= are loaded for their own contig only). A batch screen is ONE pass over the seeds' tips; the
#      iterated form (grown tips screened again) is finddel extend --pool-sources, per run.
#
# usage: bash bench/screen_sources.sh <targets.fa> <sources.tsv> <outdir> [P=3] [T=6]
#   targets.fa  : `host:<group>[:k]` = host sequence of one host contig (the strain test: >= 50 reads at >= 0.99 over
#                 >= 1 kb, so give the whole contig as S3 did), `tip:<group>:<site>` = a site's flank + tail; the
#                 novel part of a tip is `novel=a-b` or `flank=N tipside=R|L` in the header comment (else the whole
#                 target). A read is kept only when it reaches >= 200 bp into a tip's novel part of a group whose
#                 strain the source carries.
#   sources.tsv : sample<TAB>fastq(.gz), one source per line (# lines ignored)
#   outdir      : writes foreign_hits/<sample>.fa (groups= in the header), <sample>.paf.summary,
#                 <sample>.minimap2.log, <sample>.DONE (resumable), times.tsv
#   P x T       : sources in parallel x minimap2 threads each (~1.2 GB RSS per source on small targets); under
#                 SLURM the default T is the node's CPUs over P (CLAUDE.md), else 6 (a login-node cgroup share)
set -euo pipefail
TGT=$(readlink -f "$1"); SRC=$(readlink -f "$2"); OUT=$3; P=${4:-3}
T=${5:-$( [ -n "${SLURM_CPUS_ON_NODE:-}" ] && echo $(( SLURM_CPUS_ON_NODE / P > 0 ? SLURM_CPUS_ON_NODE / P : 1 )) || echo 6 )}
source "${CONDA_SH:-/shared/software/miniconda3/latest/etc/profile.d/conda.sh}" && conda activate finddel
cd ${FINDDEL_ROOT:-/home/shuaiw/Finddel}
mkdir -p $OUT/foreign_hits; OUT=$(readlink -f $OUT)
export TGT OUT T
grep -v '^#' "$SRC" | awk -F'\t' 'NF >= 2 {print $1"\t"$2}' | xargs -d '\n' -P $P -n 1 bash -c '
  S=$(cut -f1 <<< "$0"); FQ=$(cut -f2 <<< "$0"); D=$OUT/foreign_hits
  [ -f $D/$S.DONE ] && { echo "$S done, skipped"; exit 0; }
  start=$(date +%s)
  ${TIME_BIN:-/usr/bin/time} -f "%e\t%M" -o $D/$S.time \
    python -m finddel.pool screen --sample "$S" --fastq "$FQ" --targets $TGT --out-dir $D --threads $T > $D/$S.out \
    || { echo "$S FAILED (see $D/$S.minimap2.log)"; exit 1; }
  cat $D/$S.out
  printf "%s\t%s\t%s\n" "$S" "$(cut -f1 $D/$S.time | tail -1)" "$(cut -f2 $D/$S.time | tail -1)" >> $OUT/times.tsv
  touch $D/$S.DONE'
echo "screened: $(ls $OUT/foreign_hits/*.DONE 2>/dev/null | wc -l) sources; kept reads:"
grep -H "^kept" $OUT/foreign_hits/*.paf.summary | sed 's#.*/##; s/.paf.summary:kept//'
