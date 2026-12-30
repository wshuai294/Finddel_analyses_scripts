#!/bin/bash
# Finddel on the batch2 isolates, locally (shuai, 2026-10-08: no SLURM; pure isolates, one per species, contigs >= 100 kb
# at > 10x; bench/select_isolate_contigs.py wrote <root>/<iso>/contigs.txt). One isolate per xargs slot:
#   pool     scripts/run_run2_pool_slurm.sh <iso>   (FQ = <iso>.hifi.qc.fq.gz, the reads hifiasm assembled)
#   contigs  scripts/run_run2_contig_slurm.sh <iso>, OFFSET = line - 1, MIN_DEPTH 10 (re-measured after map-filter)
#   cleanup  the pool is deleted once every contig has a final VCF or SKIP_LOWDEPTH; <iso>/DONE written
# Isolates run in a seeded shuffle order (an interim summary is an unbiased sample), resumable (DONE / existing VCFs
# skipped). The code is ONE frozen snapshot of the committed HEAD (<root>/.code/<sha>), shared through SNAP.
# Usage: [PAR=2] [THREADS=4] [SEED=1] nohup bash bench/run_isolates_local.sh [iso ...] > <root>/launcher.log 2>&1 &
set -uo pipefail
export RUN2=${RUN2:-/home/shuaiw/borg/paper/isolation/batch2_results}
export ROOT=${ROOT:-/groups/banfield/projects/multienv/findel/results/isolates_batch2}
PAR=${PAR:-2}; export THREADS=${THREADS:-4}; SEED=${SEED:-1}
export MIN_DEPTH=${MIN_DEPTH:-10}; export TARGET=${TARGET:-300}
cd /home/shuaiw/Finddel
source bench/vcf_name.sh   # vcf_of: the VCF of a case under either spelling (cases from before the rename)
if [ -n "$(git status --short finddel/)" ]; then
  echo "uncommitted changes under finddel/ (the runs use git archive HEAD): commit or stash first"; exit 1
fi
SHA=$(git rev-parse --short HEAD)
export SNAP=$ROOT/.code/$SHA
mkdir -p $(dirname $SNAP) $ROOT/logs
flock $SNAP.lock bash -c "[ -s $SNAP/finddel/cli.py ] || { mkdir -p $SNAP && git archive HEAD | tar -x -C $SNAP && echo $SHA > $SNAP/.sha; }; bash /home/shuaiw/Finddel/bench/snapshot_analyses.sh $SNAP"

one_isolate() {
  local s=$1 D=$ROOT/$1 log=$ROOT/logs/$1.log
  [ -e $D/DONE ] && { echo "$s: DONE"; return 0; }
  local n; n=$(grep -c . $D/contigs.txt 2>/dev/null || echo 0)
  [ "$n" -gt 0 ] || { echo "$s: no contig selected"; touch $D/DONE; return 0; }
  {
    echo "== $s: $n contigs, code $(cat $SNAP/.sha), threads $THREADS, start $(date)"
    FQ=$RUN2/$s/$s.hifi.qc.fq.gz bash /home/shuaiw/Finddel/scripts/run_run2_pool_slurm.sh $s
    for i in $(seq 1 $n); do
      OFFSET=$((i-1)) bash /home/shuaiw/Finddel/scripts/run_run2_contig_slurm.sh $s $TARGET
    done
    local miss=0
    while read -r c; do
      [ -n "$c" ] || continue
      [ -s "$(vcf_of $D/phylum/$c/$c)" ] || [ -e $D/phylum/$c/SKIP_LOWDEPTH ] || { echo "missing: $c"; miss=$((miss+1)); }
    done < $D/contigs.txt
    if [ $miss -eq 0 ]; then rm -rf $D/pool; date > $D/DONE; echo "== $s: done $(date), pool deleted"
    else echo "== $s: $miss contigs without a VCF, pool kept"; fi
  } >> $log 2>&1
  echo "$s: $( [ -e $D/DONE ] && echo done || echo INCOMPLETE ) $(date +%T)"
}
export -f one_isolate

if [ $# -gt 0 ]; then LIST=$(printf "%s\n" "$@")
else LIST=$(ls $ROOT | while read -r s; do [ -s $ROOT/$s/contigs.txt ] && echo $s; done \
  | awk -v seed=$SEED 'BEGIN{srand(seed)} {print rand()"\t"$0}' | sort -k1,1g | cut -f2); fi
echo "code $SHA in $SNAP; $(echo "$LIST" | grep -c .) isolates; PAR $PAR x THREADS $THREADS; start $(date)"
echo "$LIST" | xargs -d '\n' -n 1 -P $PAR bash -c 'one_isolate "$0"'
echo "launcher finished $(date)"
