#!/bin/bash
# Freeze the Finddel code of ONE commit for a regression-ladder arm: `git archive <commit>` extracted into
# <LADDER_ROOT>/.code/<tag>/ (never the working tree: other windows edit it while arms run), with the full commit hash
# in <snapshot>/LADDER_COMMIT; bench/ scripts/ tests/ of a commit after 68cba02 from the analysis repository
# (bench/snapshot_analyses.sh, hash in <snapshot>/ANALYSES_COMMIT). bench/run_ladder.sh runs every Finddel stage of the arm from this directory
# (FINDDEL_ROOT=<snapshot>, PYTHONPATH=<snapshot>, cwd=<snapshot>).
# Usage: bench/ladder_snapshot.sh <commit> <tag>
#   An existing snapshot of the SAME commit is kept (exit 0); one of another commit is an error (pick a new tag).
#   The extraction goes to a temporary directory and is renamed into place, under flock, so two arms started at
#   once never see a half-written snapshot.
set -euo pipefail
COMMIT=${1:?commit required}; TAG=${2:?tag required}
# old env var name (mechanism 2 of the rename): another window may still export it; one note line, then the new name
if [ -z "${FINDDEL_REPO:-}" ] && [ -n "${FINDEL_REPO:-}" ]; then echo "note: FINDEL_REPO (the old name of FINDDEL_REPO) is set: used as FINDDEL_REPO" >&2; fi
REPO=${FINDDEL_REPO:-${FINDEL_REPO:-/home/shuaiw/Finddel}}
LADDER_ROOT=${LADDER_ROOT:-/groups/banfield/projects/multienv/findel/ladder}
CODE=$LADDER_ROOT/.code; SNAP=$CODE/$TAG
mkdir -p $CODE
FULL=$(git -C $REPO rev-parse --verify "$COMMIT^{commit}")
exec 9>"$CODE/.lock"
flock -x 9
if [ -e "$SNAP" ]; then
  HAVE=$(cat "$SNAP/LADDER_COMMIT" 2>/dev/null || echo unknown)
  if [ "$HAVE" = "$FULL" ]; then echo "snapshot $SNAP exists (commit $FULL)"; bash "$(dirname "$0")/snapshot_analyses.sh" "$SNAP"; exit 0; fi
  echo "ERROR: $SNAP exists with commit $HAVE, not $FULL; use another tag" >&2; exit 1
fi
TMP=$(mktemp -d "$CODE/.tmp_${TAG}_XXXXXX")
git -C $REPO archive --format=tar "$FULL" | tar -x -C "$TMP"
echo "$FULL" > "$TMP/LADDER_COMMIT"
# mechanism 1: a commit from before the rename has the package under its old name; either is a valid snapshot
PKG=finddel; [ -d "$TMP/finddel" ] || PKG=findel
[ -s "$TMP/$PKG/cli.py" ] || { echo "ERROR: archive of $FULL has no $PKG/cli.py" >&2; rm -rf "$TMP"; exit 1; }
# a commit after 68cba02 holds the software only: bench/ scripts/ tests/ come from the analysis repository
bash "$(dirname "$0")/snapshot_analyses.sh" "$TMP" || { rm -rf "$TMP"; exit 1; }
mv "$TMP" "$SNAP"
echo "created snapshot $SNAP (commit $FULL)"
