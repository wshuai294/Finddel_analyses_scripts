#!/bin/bash
# Annotation gap-fill of a complete-InDel release (shuai 2026-11-13): the rows of complete_indels_ge500bp.tsv whose
# `annotated` column says "no: below the annotation scope" (CPR / DPANN were annotated from 10 kb, most other datasets
# from 1 kb) get a finddel annotate class from a second annotation folder annot_gap500/ beside each genome's annot/.
# Nothing existing is edited or re-annotated; bench/release_complete_indels.py merges the two folders by record id.
#
#   scripts/gapfill_annot_submit.sh prepare <release folder>   freeze HEAD into <gap run>/.code, write tasks.tsv
#   scripts/gapfill_annot_submit.sh local <gap run> <jobs> <threads> [task ids...]   run on the login node
#   scripts/gapfill_annot_submit.sh submit <gap run> [conc=15] [cpus=24] [npack=0]   one SLURM array
#   scripts/gapfill_annot_submit.sh status <gap run>                                 tasks done / missing
#
# <gap run> = $B/runs/annot_gap_<date>_<sha> (printed by prepare). One code version per gap run: the task wrapper and
# run_batch_annotate_slurm.sh are read from its .code, never from the live tree (no script is edited under a job).
set -euo pipefail
B=/groups/banfield/projects/multienv/findel/batch
PY=/home/shuaiw/miniconda3/envs/sv_bench/bin/python
CMD=${1:?prepare | local | submit | status}
REPO=$(cd "$(dirname "$0")/.." && pwd)

if [ "$CMD" = prepare ]; then
  REL=${2:?release folder}
  cd $REPO
  [ -z "$(git status --short --untracked-files=no finddel/)" ] || { echo "uncommitted changes under finddel/: commit first"; exit 1; }
  SHA=$(git rev-parse --short HEAD); GAP=$B/runs/annot_gap_$(date +%F)_$SHA
  [ ! -e $GAP/tasks.tsv ] || { echo "$GAP/tasks.tsv exists: one task list per gap run"; exit 1; }
  mkdir -p $GAP/.code $GAP/manifests
  git archive HEAD | tar -x -C $GAP/.code && echo $SHA > $GAP/.code/.sha && bash /home/shuaiw/Finddel/bench/snapshot_analyses.sh $GAP/.code
  cp scripts/run_gapfill_annot_task.sh scripts/gapfill_annot_submit.sh $GAP/.code/scripts/   # not committed yet: frozen by copy
  $PY - "$REL" "$GAP" "$B" <<'EOF'
import os, sys
import pandas as pd
sys.path.insert(0, ".")   # cwd = the repo (finddel.naming is stdlib only)
from finddel.naming import find_vcf
rel, gap, B = sys.argv[1:4]
R05, R06, R09 = (f"{B}/runs/{t}" for t in ("2026-11-05_a2a5675", "2026-11-06_a900177", "2026-11-09_f87bb97"))
RUNS = {"CPR": (R05, 10000), "DPANN": (R05, 10000), "human": (R05, 1000), "phage": (R06, 1000),
        **{c: (R09, 1000) for c in ("mock", "mouse", "sugarcane", "ocean", "cow", "soil", "rice")}}
t = pd.read_csv(f"{rel}/complete_indels_ge500bp.tsv", sep="\t", dtype=str)
g = t[t.annotated.str.startswith("no: below the annotation scope")]
rows, task = [], 0
for ds, x in g.groupby("dataset", sort=False):
    run, maxlen = RUNS[ds]                       # a dataset not listed here has no gap by construction: KeyError
    scope = x.annotated.str.extract(r"< (\d+) bp")[0].astype(int)
    assert (scope == maxlen).all(), f"{ds}: the release says scope {set(scope)}, this script {maxlen}"
    assert (x.event_bp.astype(int) < maxlen).all() and (x.event_bp.astype(int) >= 500).all()
    man = pd.read_csv(f"{B}/{ds}/manifest.tsv", sep="\t", dtype=str)
    need = x.groupby("genome_id").size()
    sub = man[man.genome_id.isin(need.index)].reset_index(drop=True)
    assert len(sub) == len(need), f"{ds}: {len(need)} genomes, {len(sub)} manifest rows"
    assert (sub.category == ds).all()
    mpath = f"{gap}/manifests/{ds}.tsv"
    sub.to_csv(mpath, sep="\t", index=False)
    for i, r in sub.iterrows():
        vcf = find_vcf(f"{run}/{ds}/{r.genome_id}/{r.genome_id}")
        assert os.path.getsize(vcf) > 0, vcf
        task += 1
        rows.append((task, ds, run, maxlen, mpath, i + 1, r.genome_id, need[r.genome_id]))
out = pd.DataFrame(rows, columns=["task", "dataset", "run", "maxlen", "manifest", "manifest_row", "genome_id",
                                  "release_rows_without_class"])
out.to_csv(f"{gap}/tasks.tsv", sep="\t", index=False)
print(out.groupby("dataset", sort=False).agg(tasks=("task", "size"), first=("task", "min"), last=("task", "max"),
                                             rows=("release_rows_without_class", "sum")).to_string())
print(f"{len(out)} tasks, {out.release_rows_without_class.sum()} release rows -> {gap}/tasks.tsv")
EOF
  cat > $GAP/README.md <<EOF
# Annotation gap-fill $(basename $GAP)

Code: Finddel commit $SHA (frozen in .code/; scripts/run_gapfill_annot_task.sh and gapfill_annot_submit.sh copied in).
Release read: $REL (rows with annotated = "no: below the annotation scope").
Each task annotates one genome's records of 500 bp up to the dataset's old lower bound (tasks.tsv maxlen) with the
unchanged scripts/run_batch_annotate_slurm.sh into <run>/<dataset>/<genome_id>/annot_gap500/; annot/ is not touched.
EOF
  echo "gap run $GAP"
  exit 0
fi

GAP=${2:?gap run folder}; TASKS=$GAP/tasks.tsv; W=$GAP/.code/scripts/run_gapfill_annot_task.sh
[ -s $TASKS ] && [ -s $W ] || { echo "$GAP is not a prepared gap run"; exit 1; }
N=$(( $(wc -l < $TASKS) - 1 ))
done_file() { awk -F'\t' 'NR>1{print $3"/"$2"/"$7"/annot_gap500/sv_annotation.profile.tsv\t"$1}' $TASKS; }

case $CMD in
  status)
    D=0; MISS=""
    while IFS=$'\t' read -r f t; do if [ -s $f ]; then D=$((D+1)); else MISS="$MISS $t"; fi; done < <(done_file)
    echo "$(date '+%F %T') gap-fill $D / $N tasks done"; [ -z "$MISS" ] || echo "missing:$MISS" | cut -c1-400 ;;
  local)
    J=${3:?parallel jobs}; T=${4:?threads per job}; shift 4
    IDS=${*:-$(seq 1 $N)}
    mkdir -p $GAP/logs
    printf "%s\n" $IDS | xargs -P $J -I{} bash -c "SLURM_ARRAY_TASK_ID={} SLURM_CPUS_ON_NODE=$T bash $W $TASKS > $GAP/logs/task_{}.log 2>&1 || echo 'task {} FAILED'"
    bash $0 status $GAP ;;
  submit)
    CONC=${3:-15}; CPUS=${4:-24}     # the inputs are a few kb per genome: 12 threads leave the QOS CPU cap to other runs
    NPACK=${5:-0}                     # > 0: that many jobs, each a share of the genomes (QOS submit limit, see the task wrapper)
    A=$([ "$NPACK" -gt 0 ] && echo $NPACK || echo $N)
    # QOS=standard_expand (default; up to 24 threads) or QOS=default: no --qos flag, the default QOS (<= 12 threads,
    # 10 running jobs), for when standard_expand's 200 submitted jobs per user are taken by other runs
    QOS=${QOS:-standard_expand}; QFLAG=$([ "$QOS" = default ] || echo "--qos $QOS")
    J=$(sbatch --parsable --array=1-$A%$CONC -c $CPUS -t 24:00:00 $QFLAG --export=ALL,NPACK=$NPACK $W $TASKS)
    printf "%s\t%s\t%s\tnpack=%s\tcpus=%s\tqos=%s\n" "$(date '+%F %T')" "$J" "1-$A%$CONC" "$NPACK" "$CPUS" "$QOS" >> $GAP/jobs.tsv
    echo "submitted array $J (1-$A%$CONC, npack $NPACK, $CPUS cpus)" ;;
  *) echo "unknown command $CMD"; exit 1 ;;
esac
