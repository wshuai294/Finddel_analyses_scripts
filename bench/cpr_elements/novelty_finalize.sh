#!/bin/bash
# Re-run every parser of the CPR element novelty analysis in dependency order once the SLURM jobs have written their files
# (scripts/run_cpr_novelty_{genes,prodigal,asmsearch,elsewhere,lsr,bakta,hostbase}_slurm.sh). Env finddel (pandas). Login-node safe.
set -euo pipefail
ND=/groups/banfield/projects/multienv/findel/cpr_elements/2026-11-09/novelty
B=/home/shuaiw/Finddel/bench/cpr_elements
PY=/home/shuaiw/miniconda3/envs/finddel/bin/python
$PY $B/novelty_recomb_irve.py $ND   > $ND/work/log_recomb_irve.txt
$PY $B/novelty_lsr_relatives.py $ND > $ND/work/log_lsr_relatives.txt
$PY $B/novelty_outside_cpr.py $ND   > $ND/work/log_outside_cpr.txt
$PY $B/novelty_tool_recognition.py $ND > $ND/work/log_tool_recognition.txt
$PY $B/novelty_dark_matter.py $ND   > $ND/work/log_dark_matter.txt
$PY $B/novelty_verdict.py $ND       > $ND/work/log_verdict.txt
echo done
