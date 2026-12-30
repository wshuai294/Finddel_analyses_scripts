#!/bin/bash
# Complete a code snapshot with bench/, scripts/ and tests/.
#
# Since 68cba02 (2026-12-29) the software repository (wshuai294/Finddel) holds the software only, so `git archive` of
# a later commit brings finddel/ and example/ and no bench/, scripts/ or tests/. The three folders are the repository
# Finddel_analyses_scripts (git directory /home/shuaiw/Finddel_analyses_scripts/.git; its working tree is the Finddel
# directory itself). Every script that freezes the code calls this after its `git archive ... | tar -x`:
#   - a folder the snapshot lacks is extracted from a COMMIT of the analysis repository (never from the working tree,
#     as for finddel/: an uncommitted edit of bench/ is not in a snapshot), and that commit's hash is written to
#     <snapshot>/ANALYSES_COMMIT; with bench/ come its data tables (*.tsv), which are in no repository: copied from
#     the working tree as they are at that moment;
#   - a snapshot of a software commit up to 4774bce holds its own three folders: nothing is done, no ANALYSES_COMMIT;
#   - a snapshot completed earlier from another commit of the analysis repository is KEPT as it is (jobs may be
#     running from it) and one note line says so: a snapshot is named by the software commit alone, so a change of
#     bench/ or tests/ without a software commit needs a new snapshot (another tag, or the old one removed).
# Uncommitted changes under the three folders are counted in a note line.
#
# Usage: bash /home/shuaiw/Finddel/bench/snapshot_analyses.sh <snapshot dir>
#   FINDDEL_ANALYSES_GIT  git directory of the analysis repository (default /home/shuaiw/Finddel_analyses_scripts/.git)
#   FINDDEL_ANALYSES_REV  the commit, branch or tag to take (default HEAD)
set -euo pipefail
SNAP=${1:?snapshot directory}
G=${FINDDEL_ANALYSES_GIT:-/home/shuaiw/Finddel_analyses_scripts/.git}
REV=${FINDDEL_ANALYSES_REV:-HEAD}
die() { echo "ERROR snapshot_analyses: $*" >&2; exit 1; }
[ -d "$SNAP" ] || die "no snapshot directory $SNAP"
NEED=()
for d in bench scripts tests; do [ -e "$SNAP/$d" ] || NEED+=("$d"); done
if [ ${#NEED[@]} -eq 0 ] && [ ! -s "$SNAP/ANALYSES_COMMIT" ]; then exit 0; fi      # the software commit's own folders
[ -d "$G" ] || die "no analysis repository at $G (FINDDEL_ANALYSES_GIT)"
FULL=$(git --git-dir="$G" rev-parse --verify "$REV^{commit}" 2> /dev/null) || die "no commit $REV in $G"
if [ ${#NEED[@]} -eq 0 ]; then
  HAVE=$(cat "$SNAP/ANALYSES_COMMIT")
  [ "$HAVE" = "$FULL" ] || echo "note snapshot_analyses: $SNAP keeps bench/ scripts/ tests/ of analyses commit ${HAVE:0:7}; the repository is at ${FULL:0:7} (a new snapshot takes it)" >&2
  exit 0
fi
if [ -s "$SNAP/ANALYSES_COMMIT" ] && [ "$(cat "$SNAP/ANALYSES_COMMIT")" != "$FULL" ]; then
  die "$SNAP lacks ${NEED[*]} and holds the other folders of analyses commit $(cut -c1-7 "$SNAP/ANALYSES_COMMIT"), not ${FULL:0:7}: remove the snapshot"
fi
git --git-dir="$G" archive --format=tar "$FULL" "${NEED[@]}" | tar -x -C "$SNAP"
for d in "${NEED[@]}"; do [ -d "$SNAP/$d" ] || die "analyses commit ${FULL:0:7} has no $d/"; done
echo "$FULL" > "$SNAP/ANALYSES_COMMIT"
# The data tables of bench/ (*.tsv: the sample lists of bench/public_hifi, lineage names, tables of the paper) are in
# no repository (analysis code only, shuai 2026-12-29), and wrappers read them from the snapshot: they are copied
# from the working tree as they are now, frozen by the copy. bench/figures is never copied.
NT=0
if [[ " ${NEED[*]} " == *" bench "* ]]; then
  WT=$(git --git-dir="$G" config core.worktree) || die "no core.worktree in $G"
  ( cd "$WT" && find bench -name '*.tsv' -not -path 'bench/figures/*' -exec cp --parents -p {} "$SNAP/" \; ) || die "copy of the tables of $WT/bench failed"
  NT=$(find "$SNAP/bench" -name '*.tsv' | wc -l)
fi
N=$(git --git-dir="$G" --work-tree="$(git --git-dir="$G" config core.worktree)" status --short --untracked-files=no -- bench scripts tests 2> /dev/null | wc -l)
echo "snapshot $SNAP: ${NEED[*]} from Finddel_analyses_scripts ${FULL:0:7}, $NT table(s) of bench/ from the working tree$([ "$N" = 0 ] || echo " (note: $N uncommitted change(s) under bench/ scripts/ tests/ are not in it)")"
