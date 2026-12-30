#!/bin/bash
#SBATCH -p standard
#SBATCH -c 4
#SBATCH --mem 16G
#SBATCH -J ont_pair_screen
#SBATCH -t 12:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/ont_pair_screen/%A_%a.out
# Step 1 of the Nanopore isolate-pair screen (bench/select_isolate_pairs.py --layout ont): ONE array task = ONE line of
# <outroot>/hosts.txt (`<code>\t<host>`, written by step 0); the task aligns every relative of that host in
# pairs_todo_<code>.tsv (minimap2 asm5 + asm10, paftools call, collapsing) and writes pairs/<host>/<rel>.tsv + .summary.tsv
# (finished pairs are skipped on a resubmission). Afterwards: `python bench/select_isolate_pairs.py --layout ont --gather`.
# Code = a FROZEN SNAPSHOT directory (an in-place edit must not reach a running array): the 2nd argument or $SNAPSHOT, a
# directory holding bench/select_isolate_pairs.py (+ finddel/ for bench's naming helper). Make one from a commit with
#   mkdir -p $S && git -C <repo> archive <commit> | tar -x -C $S
# or, for uncommitted work in a worktree, `rsync -a --exclude .git --exclude .claude <worktree>/ $S/`.
# Usage: mkdir -p /groups/banfield/projects/multienv/findel/logs/ont_pair_screen
#        sbatch --array=1-$(wc -l < <outroot>/hosts.txt)%30 scripts/run_ont_pair_screen_slurm.sh <outroot>/hosts.txt <SNAPSHOT>
set -uo pipefail
HOSTS=${1:?hosts.txt (<code><TAB><host> per line)}
SNAP=$(readlink -f "${2:-${SNAPSHOT:?give the frozen code snapshot directory as 2nd argument or SNAPSHOT}}")
[ -s "$SNAP/bench/select_isolate_pairs.py" ] && [ -s "$SNAP/bench/iso_layout.py" ] || { echo "no bench/select_isolate_pairs.py + iso_layout.py under $SNAP"; exit 2; }
LINE=$(sed -n "${SLURM_ARRAY_TASK_ID:-1}p" "$HOSTS")
[ -n "$LINE" ] || { echo "no host at line ${SLURM_ARRAY_TASK_ID:-1} of $HOSTS"; exit 2; }
CODE=$(echo "$LINE" | cut -f1); HOST=$(echo "$LINE" | cut -f2)
OUT=$(dirname "$(readlink -f "$HOSTS")")
source /shared/software/miniconda3/latest/etc/profile.d/conda.sh && conda activate finddel
echo "== $(date '+%F %T') task ${SLURM_ARRAY_TASK_ID:-1} $CODE $HOST threads ${SLURM_CPUS_ON_NODE:-4} code $SNAP"
python "$SNAP/bench/select_isolate_pairs.py" --layout ont --out "$OUT" --task "$CODE" "$HOST" --threads "${SLURM_CPUS_ON_NODE:-4}"
rc=$?
echo "== $(date '+%F %T') exit $rc"
exit $rc
