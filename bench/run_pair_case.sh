#!/bin/bash
# One case of the isolate-pair benchmark (bench/build_pair_case.py made the case directory). A thin wrapper around
# bench/run_strain_case.sh, whose interface fits unchanged (case dir with reads.fq, ref.fa(.fai), contigs.txt,
# truth.tsv, sources.tsv): it sets NONCOMP=1 (one-genome `finddel map --ref`, genome.fa = contigs.txt of ref.fa, the
# pool from reads.fq) and MI_ANALYSIS=0.98 (analysis identity 0.98; LOW_IDENTITY is a flag, shuai 2026-11-03), then the
# competitors with read names unless SKIP_TOOLS=1. Same case contract: STATUS, TOOLS_STATUS, FINAL_VCF, stage_times.tsv,
# run.log and a log per stage. A case with a TRUTH_PLACEHOLDER marker still RUNS (calls do not need the truth) but
# its README says it cannot be scored; the scorer refuses it.
# Usage: bench/run_pair_case.sh <case_dir> [threads=4]    Env as run_strain_case.sh (SKIP_TOOLS, TOOLS_ONLY, REDO, PLATFORM,
# MAP_PRESET, MI, MI_ANALYSIS, ...): PLATFORM / MAP_PRESET pass through unchanged (unset = hifi, as before).
CD=$(readlink -f "${1:?case dir}")
[ -e "$CD/TRUTH_PLACEHOLDER" ] && echo "NOTE: $CD has only a placeholder truth: calls are made, the case cannot be scored" >&2
export NONCOMP=1 MI=${MI:-0.98} MI_ANALYSIS=${MI_ANALYSIS:-0.98}
exec bash "$(cd "$(dirname "$(readlink -f "$0")")" && pwd)/run_strain_case.sh" "$CD" "${2:-4}"
