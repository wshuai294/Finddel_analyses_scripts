#!/bin/bash
# The per-change regression check (tier 1, shuai 2026-10-09: "一个很小型的回归集，大概10分钟可以跑完的那种，每次修改完代码可以测试。
# 修改积累的多了，再跑一次全面的回归测试"): pytest, then the `quick` set of bench/run_ladder.sh on a frozen snapshot of ONE
# commit, compared record by record with a baseline arm of main; `--full` runs the deduplicated full ladder (tier 2)
# the same way. No finddel/ change. Default: the terminal under the 20-CPU cgroup (PAR 5 x 4 threads); `--slurm`
# (2026-10-12) runs pytest and every ladder case as SLURM jobs (run_ladder.sh MODE=slurm: arrays of -c 4 elements,
# 10 at a time; the baseline arm the same way) and only the compare on the login node.
#
# Usage: bench/quick_check.sh [<commit>=HEAD] [--full | --ont] [--slurm] [--baseline <tag>] [--no-pytest] [--par N] [--threads N]
#   <commit>        the commit to check (a branch name, HEAD, a hash); the working tree is NOT used: commit (WIP) first
#   --full          the `full` set (tag full_<hash>) instead of `quick` (tag q_<hash>)
#   --ont           the Nanopore tier 1 (2026-12-13): set `ont_quick` (12 simulated cases with ontq reads, every stage under
#                   FINDDEL_PLATFORM=ont; bench/build_ont_quick.sh), tag oq_<hash>; the baseline is the newest finished
#                   oq_ arm (or oq_main_<hash> built first, which on a commit without the ont profile is the hifi
#                   profile on ont reads: name the baseline arm explicitly, --baseline oq_<commit>)
#   --baseline TAG  compare with this arm; default: the newest finished arm of the same set whose commit is an ancestor
#                   of <commit> on main (git merge-base); none -> the baseline arm of main's merge-base commit is BUILT
#                   first (q_main_<hash> / full_main_<hash>, once per main commit)
#   --no-pytest     skip tier 0 (pytest -n 12 --dist load, ~85 s; a failure stops the check). Tier 0 runs INSIDE the
#                   commit's snapshot <LADDER_ROOT>/.code/<tag> (git archive of <commit>: finddel/; tests/ bench/ of a commit after 68cba02 from the analysis repository), never
#                   the working tree, so the tests certify the commit the tag names (HIGH-3, 2026-10-14: before, a
#                   check of a branch or an older hash tested whatever tree another window had checked out)
# Stage reuse: REUSE_FROM=<baseline> REUSE_STAGES=auto (run_ladder.sh: stages whose finddel modules did not change
# between the two commits are copied from the baseline arm). Exit 0 only when EVERY expected case of the set is DONE
# (a case FAILED, killed without a terminal STATUS or never submitted is named: HIGH-2), every set was scored and no
# score is MISSING in either arm (<set>/SCORE_STATUS, scores.tsv delta MISSING_A / MISSING_B: HIGH-1), and no
# substantive record differs (bench/ladder_compare.py: substantive + only_A + only_B = 0).
# Log: <LADDER_ROOT>/<tag>/quick_check.log
set -uo pipefail
# old env var name (mechanism 2 of the rename): other windows still export it, ignoring it would silently test the wrong
# code; one note line, resolved and exported under the new name so run_ladder.sh / ladder_snapshot.sh stay quiet
if [ -z "${FINDDEL_REPO:-}" ] && [ -n "${FINDEL_REPO:-}" ]; then echo "note: FINDEL_REPO (the old name of FINDDEL_REPO) is set: used as FINDDEL_REPO" >&2; fi
REPO=${FINDDEL_REPO:-${FINDEL_REPO:-/home/shuaiw/Finddel}}; export FINDDEL_REPO=$REPO
LADDER_ROOT=${LADDER_ROOT:-/groups/banfield/projects/multienv/findel/ladder}
CONDA_SH=${CONDA_SH:-/shared/software/miniconda3/latest/etc/profile.d/conda.sh}
SET=quick; PFX=q; BASE=""; PYTEST=1; PAR=${PAR:-5}; THREADS=${THREADS:-4}; COMMIT=HEAD; SLURM=0
[ "${MODE:-}" = slurm ] && SLURM=1
while [ $# -gt 0 ]; do case $1 in
  --full) SET=full; PFX=full; shift ;;
  --ont) SET=ont_quick; PFX=oq; shift ;;
  --slurm) SLURM=1; shift ;;
  --baseline) BASE=$2; shift 2 ;;
  --no-pytest) PYTEST=0; shift ;;
  --par) PAR=$2; PAR_SET=1; shift 2 ;;
  --threads) THREADS=$2; shift 2 ;;
  -h|--help) sed -n '2,22p' "$0"; exit 0 ;;
  *) COMMIT=$1; shift ;;
esac; done
die() { echo "ERROR: $*" >&2; exit 2; }
cd $REPO
FULL=$(git rev-parse --verify "$COMMIT^{commit}" 2>/dev/null) || die "no commit $COMMIT"
SHORT=${FULL:0:7}
# the Finddel code comes from the COMMIT (ladder_snapshot.sh); the harness (bench/) is frozen from the live tree by
# run_ladder.sh itself, so only finddel/ must be clean for "HEAD" to mean what it says
PKG=finddel; [ -d finddel ] || PKG=findel   # mechanism 1: the checked-out tree may be one from before the rename
if [ "$(git rev-parse HEAD)" = "$FULL" ] && [ -n "$(git status --short $PKG/)" ]; then
  die "the working tree differs from $COMMIT in $PKG/: commit (WIP) first, the snapshot never takes the tree"
fi
TAG=${PFX}_$SHORT
source "$CONDA_SH" && conda activate finddel
if [ $SLURM = 1 ]; then export MODE=slurm; [ -n "${PAR_SET:-}" ] || PAR=20; fi   # 20 running jobs per user (QOS standard_expand, shuai 2026-11-04)
SLURM_EXCLUDE=${SLURM_EXCLUDE-node-48-256g-18}; export SLURM_EXCLUDE   # run_ladder.sh's default: the node that never runs its jobs

# ---------------------------------------------------------------- snapshot, then tier 0 inside it
bash bench/ladder_snapshot.sh $FULL $TAG || die "snapshot failed"
CODE=$LADDER_ROOT/.code/$TAG
# mechanism 1: the commit may be from before the rename (package under the old name)
PKG=finddel; [ -d $CODE/finddel ] || PKG=findel
[ -d $CODE/tests ] && [ -d $CODE/$PKG ] || die "snapshot $CODE has no tests/ or $PKG/ (git archive of $SHORT; bench/snapshot_analyses.sh)"
if [ $PYTEST = 1 ]; then
  echo "== pytest on the snapshot $CODE (commit $SHORT, not the working tree) ($(date '+%T'))"
  PL=$(mktemp -p $LADDER_ROOT pytest_${SHORT}_XXXX.log)   # shared disk: a --slurm job writes it from a compute node (login-node /tmp is not there)
  # cwd = the snapshot: `python -m pytest` puts it first on sys.path, so `import finddel` and the tests' bench/ are the
  # commit's; no bytecode is left in the snapshot
  PT="cd $CODE && PYTHONDONTWRITEBYTECODE=1 python -m pytest -q -n 12 --dist load -p no:cacheprovider tests/"
  if [ $SLURM = 1 ]; then   # the 12-worker pytest as one job (-c 12 = the cluster's per-job thread cap)
    sbatch --wait -p standard --qos ${SLURM_QOS-standard_expand} -c 12 --mem 46G -t 1:00:00 ${SLURM_EXCLUDE:+--exclude=$SLURM_EXCLUDE} -J finddel_pytest -o $PL --wrap "$PT" > /dev/null 2>&1; RC=$?
  else bash -c "$PT" > $PL 2>&1; RC=$?; fi
  tail -3 $PL; [ $RC -eq 0 ] || { echo "pytest log: $PL"; die "pytest failed on the snapshot of $SHORT"; }; rm -f $PL
fi

# ---------------------------------------------------------------- baseline
arm_done() { [ -s $LADDER_ROOT/$1/cases.tsv ] && [ -z "$(grep -L '^DONE' $(awk -F'\t' -v r=$LADDER_ROOT/$1 '{print r"/"$1"/"$2"/STATUS"}' $LADDER_ROOT/$1/cases.tsv) 2>&1)" ]; }
if [ -z "$BASE" ]; then
  MB=$(git merge-base main $FULL)
  # the newest finished arm of this set whose commit is an ancestor of <commit>, by snapshot time
  for d in $(ls -t -d $LADDER_ROOT/.code/${PFX}_* $LADDER_ROOT/.code/${PFX}_main_* 2>/dev/null); do
    t=$(basename $d); c=$(cat $d/LADDER_COMMIT 2>/dev/null) || continue
    [ "$c" = "$FULL" ] && continue
    git merge-base --is-ancestor $c $FULL 2>/dev/null || continue
    arm_done $t || continue
    BASE=$t; break
  done
  if [ -z "$BASE" ]; then
    BASE=${PFX}_main_${MB:0:7}
    echo "== no finished baseline arm: building $BASE (main's merge-base ${MB:0:7}) first ($(date '+%T'))"
    bash bench/ladder_snapshot.sh $MB $BASE || die "baseline snapshot failed"
    mkdir -p $LADDER_ROOT/$BASE; PAR=$PAR THREADS=$THREADS bash bench/run_ladder.sh $BASE $SET > $LADDER_ROOT/$BASE/quick_check.log 2>&1
    arm_done $BASE || die "baseline arm $BASE did not finish every case: $LADDER_ROOT/$BASE/quick_check.log"
  fi
fi
echo "== arm $TAG ($SET, commit $SHORT) vs baseline $BASE ($(cat $LADDER_ROOT/.code/$BASE/LADDER_COMMIT | cut -c1-7)); $(date '+%T')"

# ---------------------------------------------------------------- the arm
T0=$(date +%s); mkdir -p $LADDER_ROOT/$TAG
PAR=$PAR THREADS=$THREADS REUSE_FROM=$BASE REUSE_STAGES=${REUSE_STAGES:-auto} \
  bash bench/run_ladder.sh $TAG $SET > $LADDER_ROOT/$TAG/quick_check.log 2>&1; RC_LADDER=$?
grep -h "stage reuse\|auto reuse\|SCORING FAILED\|no_terminal_status\|not_submitted\|REFUSED" $LADDER_ROOT/$TAG/quick_check.log | sed 's/^/  /'
EL=$(( $(date +%s) - T0 ))
# completeness against the EXPECTED case list (run_ladder.sh --list), not against the STATUS files that happen to exist:
# a case killed without a terminal STATUS or never submitted must not be counted as absent from the set (HIGH-2)
EXPECTED=$(bash bench/run_ladder.sh --list $TAG $SET 2>/dev/null | cut -f1,2)
N_EXP=$(echo "$EXPECTED" | grep -c .)
N_DONE=0; N_FAIL=0; N_INC=0; INC_LIST=""
while IFS=$'\t' read -r s c; do [ -n "$s" ] || continue
  st=$(head -1 $LADDER_ROOT/$TAG/$s/$c/STATUS 2>/dev/null)
  case "$st" in DONE*) N_DONE=$((N_DONE+1)) ;; FAILED*) N_FAIL=$((N_FAIL+1)) ;; *) N_INC=$((N_INC+1)); INC_LIST="$INC_LIST $s/$c(${st:-absent})" ;; esac
done <<< "$EXPECTED"
echo "== cases expected $N_EXP: DONE $N_DONE FAILED $N_FAIL without a terminal STATUS $N_INC, run_ladder exit $RC_LADDER, wall $EL s ($(date '+%T'))"
[ $N_FAIL -eq 0 ] || grep -l '^FAILED' $LADDER_ROOT/$TAG/*/*/STATUS | sed 's#.*/'"$TAG"'/##; s#/STATUS##; s/^/  FAILED: /'
[ $N_INC -eq 0 ] || echo "  INCOMPLETE:$INC_LIST"
# scoring: every set of the arm must hold SCORE_STATUS OK (run_ladder.sh score_status: the scorer ran with the arm's
# snapshot importable, exited 0 and wrote its output file; HIGH-1's ModuleNotFoundError was invisible before)
SCORE_BAD=""
for s in $(echo "$EXPECTED" | cut -f1 | sort -u); do
  sc=$(cat $LADDER_ROOT/$TAG/$s/SCORE_STATUS 2>/dev/null || echo none)
  [ "$sc" = OK ] || SCORE_BAD="$SCORE_BAD $s($sc)"
done
[ -z "$SCORE_BAD" ] || echo "  SCORING FAILED:$SCORE_BAD"

# ---------------------------------------------------------------- compare
CMP=$LADDER_ROOT/compare_${BASE}_vs_${TAG}
python bench/ladder_compare.py $BASE $TAG --sets "$(bash bench/run_ladder.sh --list $TAG $SET 2>/dev/null | cut -f1 | sort -u | tr '\n' ' ')" > $CMP.log 2>&1
echo "== scores that moved ($CMP/scores.tsv)"
awk -F'\t' 'NR>1 && $5!="" && $5!=0 && $2 !~ /records|wall|rss/' $CMP/scores.tsv | sed 's/^/  /' | head -40
N_MISS=$(awk -F'\t' 'NR>1 && $5 ~ /MISSING/' $CMP/scores.tsv | wc -l)
[ $N_MISS -eq 0 ] || echo "  $N_MISS score(s) MISSING in one arm (a blank score is no comparison: rescore the arm with run_ladder.sh --score)"
echo "== records to read (substantive / only_A / only_B; info_only differences left out)"
awk -F'\t' 'NR>1 && $3!="info_only"' $CMP/record_diff.tsv | cut -f1-8 | sed 's/^/  /' | head -60
N_READ=$(awk -F'\t' 'NR>1 && $3!="info_only"' $CMP/record_diff.tsv | wc -l)
N_INFO=$(awk -F'\t' 'NR>1 && $3=="info_only"' $CMP/record_diff.tsv | wc -l)
tail -1 $CMP.log
if [ $N_FAIL -ne 0 ]; then echo "VERDICT: $N_FAIL case(s) FAILED"; exit 1; fi
if [ $N_INC -ne 0 ]; then echo "VERDICT: INCOMPLETE, $N_INC of $N_EXP expected case(s) without a terminal STATUS (killed / never run):$INC_LIST"; exit 1; fi
if [ -n "$SCORE_BAD" ] || [ $N_MISS -ne 0 ]; then echo "VERDICT: SCORING FAILED or MISSING (sets:${SCORE_BAD:- -}; $N_MISS missing score(s) in $CMP/scores.tsv): no score comparison was made"; exit 1; fi
if [ $N_READ -eq 0 ]; then echo "VERDICT: NO substantive record differences ($N_INFO info_only); every one of $N_EXP case(s) DONE and scored; wall $EL s"; exit 0; fi
echo "VERDICT: $N_READ record(s) to read ($N_INFO info_only): awk -F'\\t' '\$3 != \"info_only\"' $CMP/record_diff.tsv"; exit 1
