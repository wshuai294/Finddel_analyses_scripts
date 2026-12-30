#!/bin/bash
# The regression ladder, one ARM per tag: every mandated benchmark set rerun with ONE frozen code snapshot, Finddel
# stages only, on the EXISTING simulated BAMs / truths / real BAMs (never re-simulated, never re-mapped, competitors
# never re-run). Two arms (two tags) may run at the same time: every file an arm writes lives under
# <LADDER_ROOT>/<tag>/, inputs are read through symlinks or by absolute path, and shared pools are opened read-only
# (--reuse-pool with an up-to-date pool.fa.mmi).
#
# Usage:
#   bench/ladder_snapshot.sh <commit> <tag>                      # freeze the arm's code into <LADDER_ROOT>/.code/<tag>
#   bench/run_ladder.sh <tag> [set ...]                          # run + score (default: `full`)
#   bench/run_ladder.sh --score <tag> [set ...]                  # score only (finished cases)
#   bench/run_ladder.sh --list <tag> [set ...]                   # print the case table, run nothing
# Sets (the tiers of 2026-10-09, shuai: "一个很小型的回归集，大概10分钟可以跑完"; membership tables below, `regression_sets`):
#       quick        tier 1, every code change: 21 cases chosen by history, ~10 min at PAR=5 THREADS=4 (20 CPUs)
#       full         tier 2, once a batch of changes has accumulated: the deduplicated ladder, 212 cases (164 + the
#                    48 strain G2 cases, 2026-10-11)
#       real_panel   tier 3, milestones: the 10 susan contigs (never part of `full`)
#       ont_quick    tier 1 of the Nanopore profile (2026-12-13): 12 simulated cases of sim/ont_quick_v1 (bench/build_ont_quick.sh:
#                    the quick-set architectures that bench/simulate.py alone rebuilds, ontq reads, `finddel map --platform ont`),
#                    every Finddel stage under FINDDEL_PLATFORM=ont; never part of quick / full / all (bench/quick_check.sh --ont)
#       all          every set with every case (the ladder as it was before the dedup, for baselines of old arms)
#       grid_v4_core the `full` subset of grid_v4 by name. A plain set name (stress_cpr, grid_v4, mins, ...) keeps its
#                    complete membership; `isfam`, `fp` and `strain` alone give their `full` membership (ISFAM_ALL=1 /
#                    FP_ALL=1 / STRAIN_ALL=1 for every case, as `all` does)
# Env:  PAR=12 THREADS=16 (simulation cases: xargs -P PAR, THREADS threads each); PAR_REAL=4 (real_panel contigs: a
#       whole-pool index is ~100 GB RSS per process, extend and vcf each load one); the two lanes run concurrently.
#       SMOKE=1      one case per set (smallest sim.bam; real_panel SMOKE_REAL=543_C; sacchari3 id0.995)
#       CASES="a b"  restrict to these case names (or set:case)
#       REDO=1       rerun cases that already finished (default: a case with STATUS DONE is skipped)
#       REUSE_FROM=<tag> REUSE_STAGES="signals big-events"   (0c, 2026-10-09) a stage named in REUSE_STAGES is not run
#                    when the same case of arm <tag> is DONE and holds the stage's outputs: its -o / --bridge-fasta /
#                    --fasta files and its log are copied in and stage_times.tsv records `reused`. Only for stages whose
#                    code the arm did not change (signals 7 % and big-events 16 % of a stress case's wall).
#       REUSE_STAGES=auto   the reusable stages are derived from `git diff --name-only <REUSE_FROM commit>..<arm commit>
#                    -- finddel/` and the module -> stage table STAGE_MODULES below: a stage is reused when none of its
#                    modules changed and every earlier stage is reused too; the derivation is printed by the driver
#                    and into every run.log (a refine-only fix reruns refine + vcf; a vcf_out-only fix reruns vcf).
#       MODE=slurm   (2026-10-12) run the cases as SLURM job arrays instead of local xargs: one array element per case,
#                    `-c THREADS --mem SLURM_MEM_SIM` (default 4 threads / 15G; the cluster gives 4 GB per core and
#                    caps a job at 12 threads), `%PAR` concurrent elements, arrays chunked at SLURM_CHUNK (180: the
#                    standard QOS counts every element against MaxSubmit 200 and runs 10 jobs per user at once, so
#                    PAR > 10 never helps). Real contigs (real_panel) stay on the LOGIN NODE's xargs lane by default
#                    (SLURM_REAL=local): a whole-pool contig peaks at 80-120 GB RSS and the standard QOS caps a job at
#                    cpu=12 while MaxMemPerCPU=4000 turns every --mem above 48G into more cores (a --mem 120G element
#                    sat PENDING on QOSMaxCpuPerJobLimit, 2026-10-12). SLURM_REAL=slurm sends them to SLURM_PART_REAL
#                    (memory) with --mem SLURM_MEM_REAL (46G = 47104 MB, under the cap of 12 x 4000 MB) and `%PAR_REAL`, which fits only with
#                    REAL_LOW_MEM=1 (extend / vcf `--low-mem`: the candidate subpool instead of the whole-pool index,
#                    12-25 GB RSS; DESIGN.md "Low-memory read pool": recruits match the big index, count-based evidence
#                    can undercount, so never compare such an arm with a whole-pool arm). SLURM_TIME_SIM 8:00:00 /
#                    SLURM_TIME_REAL 24:00:00. The driver blocks (`sbatch --wait`) and then POLLS the array id with sacct
#                    until no element is pending / running (`--wait` is no proof of completion: array 4257's returned with
#                    elements 5 and 6 still RUNNING, 2026-10-14), then scores in one more job, so a caller
#                    (quick_check.sh) sees the same contract as the local mode. Job files / stdout under <tag>/.slurm/.
#                    SLURM_EXCLUDE (node-48-256g-18) names nodes no job may use. Per-set resources: a set named in
#                    SLURM_MEM_SET / SLURM_CPUS_SET (strain: --mem 46G, -c 2, the measured safe setting of
#                    docs/PROGRESS.md 2026-10-14; 15G OOM-killed the strain elements, which then had NO STATUS) runs as
#                    its own array; override with SLURM_MEM_SET_<set>= / SLURM_CPUS_SET_<set>=. `__wait_job <id>` runs
#                    the poll alone (a finished job returns at once with its state census).
#       Completion and scoring are checked, not assumed (2026-10-14): after every lane has ended, each case of the
#                    invocation without a terminal STATUS (DONE / FAILED: an element killed by OOM / time limit, or a
#                    chunk sbatch refused) is written FAILED:no_terminal_status / FAILED:not_submitted; run_case writes
#                    STATUS=RUNNING at start. Every scorer runs with the ARM's snapshot importable (PYTHONPATH=$CODE:
#                    bench/strain_hap.py imports finddel) and its exit code is kept; a set whose scorer failed or whose
#                    expected output (bench/ladder_compare.py SCORER_OUTPUT) is missing gets <set>/SCORE_STATUS
#                    FAILED:..., else OK. The driver exits 0 only when every case is DONE and every set scored (1: a case
#                    FAILED or not terminal, 3: scoring failed); MODE=slurm propagates the score job's exit code.
#       LADDER_ROOT  (/groups/banfield/projects/multienv/findel/ladder)
#       SRC_* overrides of the input locations (see `sources` below)
# Outputs per case: <LADDER_ROOT>/<tag>/<set>/<case>/ with run.log (FINDDEL_ROOT, finddel module path, every stage
# command), stage_times.tsv (stage, exit code, wall s, max RSS KB), STATUS (DONE | FAILED:<stages>), FINAL_VCF /
# FINAL_TABLE (names of the case's output VCF and refined table, read by bench/ladder_compare.py). Per set: the
# scorer outputs in <LADDER_ROOT>/<tag>/<set>/ (evaluate.py tables, summarize_* text, ...).
#
# The harness freezes ITSELF at start: bench/run_ladder.sh and every bench/*.py scorer are copied into
# <tag>/.harness/ and the run continues from there (bash reads a script while it runs; another window's edit of the
# live file must not change a running arm). SCORER_DIR=<dir with evaluate.py ...> rescores with another scorer copy
# (use one scorer for both arms of an A/B).
#
# The Finddel stage commands are copied from each set's own wrapper (bench/run_is_family_case.sh, run_sim_case.sh,
# run_fp_case.sh, run_repeat_arena_case.sh arm A, run_sacchari3.sh, run_strain_case.sh, run_contig.sh); the report
# ladder/reports/B1b_harness.md lists them set by set. Deliberate differences: stderr of every stage goes to a log
# (some wrappers discard it), run_contig.sh's `repeats` stage (Red, information only, nothing reads it) and interim
# prelim VCF are not run, and nothing after the Finddel stages (competitors, figures) is run.
set -uo pipefail

# Old env var name (mechanism 2 of the rename): other windows still export it; ignoring it silently would test the wrong code.
# Resolved once, one note line on stderr, exported under the new name so every child and the frozen re-exec stay quiet.
if [ -z "${FINDDEL_REPO:-}" ] && [ -n "${FINDEL_REPO:-}" ]; then echo "note: FINDEL_REPO (the old name of FINDDEL_REPO) is set: used as FINDDEL_REPO" >&2; fi
LIVE=${FINDDEL_REPO:-${FINDEL_REPO:-/home/shuaiw/Finddel}}; export FINDDEL_REPO=$LIVE
LADDER_ROOT=${LADDER_ROOT:-/groups/banfield/projects/multienv/findel/ladder}
DATA=/groups/banfield/projects/multienv/findel
S=$DATA/sim
G=$DATA/results/geneious_example
CONDA_SH=${CONDA_SH:-/shared/software/miniconda3/latest/etc/profile.d/conda.sh}
TIME_BIN=${TIME_BIN:-/usr/bin/time}
# local (xargs under the login node's cgroup) | slurm (job arrays); read once and exported: the driver reuses the
# name MODE for run / score / list / case below, and the frozen harness is re-exec'ed with this environment
MODE_RUN=${MODE_RUN:-${MODE:-local}}; export MODE_RUN
if [ "$MODE_RUN" = slurm ]; then PAR=${PAR:-20}; THREADS=${THREADS:-4}; PAR_REAL=${PAR_REAL:-2}   # 20 running jobs under QOS standard_expand
else PAR=${PAR:-12}; THREADS=${THREADS:-16}; PAR_REAL=${PAR_REAL:-4}; fi
# inside a SLURM array element the thread count is the element's allocation, whatever the driver's THREADS was
[ -n "${SLURM_CPUS_PER_TASK:-}" ] && THREADS=$SLURM_CPUS_PER_TASK
SLURM_PART_SIM=${SLURM_PART_SIM:-standard}; SLURM_MEM_SIM=${SLURM_MEM_SIM:-15G}; SLURM_TIME_SIM=${SLURM_TIME_SIM:-8:00:00}
SLURM_PART_REAL=${SLURM_PART_REAL:-memory}; SLURM_MEM_REAL=${SLURM_MEM_REAL:-46G}; SLURM_TIME_REAL=${SLURM_TIME_REAL:-24:00:00}
SLURM_REAL=${SLURM_REAL:-local}     # local | slurm: where MODE=slurm runs the real contigs (see the header)
REAL_LOW_MEM=${REAL_LOW_MEM:-0}     # 1: the contig kind runs extend / vcf with --low-mem (the only way onto SLURM)
LM=""; [ "$REAL_LOW_MEM" = 1 ] && LM="--low-mem"
SLURM_CHUNK=${SLURM_CHUNK:-180}; SLURM_TIME_SCORE=${SLURM_TIME_SCORE:-4:00:00}; SLURM_MEM_SCORE=${SLURM_MEM_SCORE:-15G}
SLURM_POLL=${SLURM_POLL:-30}        # seconds between two sacct polls of a lane's array
# per-set SLURM resources of MODE=slurm (one array per class; a set absent here runs at -c THREADS --mem SLURM_MEM_SIM):
# the strain G2 cases hold 38-44 GB MaxRSS at 4 threads (array 4257's sacct: big-events abpoa workers) and the 15G
# default OOM-killed 15 of them in the first full tier of 245a789, 4 more at 46G x 4 threads; 46G at 2 threads is the
# measured safe setting (docs/PROGRESS.md 2026-10-14; Finddel output is thread-independent). Overrides per set:
# SLURM_MEM_SET_<set>=64G SLURM_CPUS_SET_<set>=4
declare -A SLURM_MEM_SET=([strain]=46G) SLURM_CPUS_SET=([strain]=2)
set_mem()  { local v=SLURM_MEM_SET_$1;  echo "${!v:-${SLURM_MEM_SET[$1]:-$SLURM_MEM_SIM}}"; }
set_cpus() { local v=SLURM_CPUS_SET_$1; echo "${!v:-${SLURM_CPUS_SET[$1]:-$THREADS}}"; }
# nodes no ladder job may land on: node-48-256g-18 accepts jobs and never runs them (2026-10-12: two array elements and
# a 2-minute test job sat RUNNING at CPU load 0.1 until their time limit; srun into them fails with "Header lengths
# are longer than data received"); SLURM_EXCLUDE= (empty) lifts it
SLURM_EXCLUDE=${SLURM_EXCLUDE-node-48-256g-18}
# every ladder job goes through QOS standard_expand (shuai 2026-11-04: 20 running jobs at once, 24 CPUs per job; the
# default QOS allows 10 and 12); SLURM_QOS= (empty) submits under the default QOS
SLURM_QOS=${SLURM_QOS-standard_expand}
SBX() { [ -n "$SLURM_QOS" ] && echo "--qos $SLURM_QOS"; [ -n "$SLURM_EXCLUDE" ] && echo "--exclude=$SLURM_EXCLUDE"; return 0; }
ALL_SETS="stress_cpr stress_near stress_circle stress_prophage stress_hostblock single mins fp sacchari3 grid_v4 isfam repeat_seed repeat_arena strain real_panel"

# ---------------------------------------------------------------- regression_sets (2026-10-09, shuai's decisions)
# The dedup rests on two measurements (docs/BENCH.md "The regression set after 2026-10-09"): which cases ever changed
# SUBSTANTIVELY over the 32 compare_* dirs of the ladder's history, and which mechanisms each set pins alone
# (docs/FP_CATALOG.md). Every drop and every quick case carries its reason here, so the next mechanism's case is added
# with one.
#
# FULL (tier 2): the five stress sets share the same 70 base events per seed (hostblock's base layout is byte-identical
# to cpr's), so stress_cpr is scored inside hostblock / prophage / circle and stays only in `quick` as the clean
# control (precision 1.000, 0 CIRCULAR). Dropped as never substantive in history AND covered elsewhere: `single` (grid
# AF 1.0 + mins), fp d30_none (d100_none is the same event-free reference, the set that found M141 / M142) and
# d30_strain2pct (cited once, DESIGN.md:70), the isfam f1 arms (the stress simulator at the stress parameters; the f4 /
# d10 / fd0 arms exist nowhere else: M21 / M22). grid_v4: a seed is one layout and a mechanism shows in several AF x
# depth cells of it, so the core keeps every seed at the five cells with the most substantive changes in history (low
# AF / depth = the support rules, AF 1.0 d50 = type and size), the eight long cases, and the cases BENCH / DESIGN name.
# strain (2026-10-11): the strain-mixture set (sim/strain_v1, bench/build_strain_case.py: real HiFi reads of a host
# isolate with seven spiked InDels + real reads of related isolates). The assembly forms: {kpn B3, sau B2, mix} x r 1 x
# {F1 host window, F2 the host window plus every relative's and background isolate assembly, F3 the mixture's
# co-assembly with the truth lifted onto it} x bg{0,1} x seeds 1-2. `full` takes (2026-11-04, Finddel supports only
# non-competitive single-genome mapping): the G2 F1 cases (ref = the host window alone, one genome by construction)
# and the `_nc` siblings of the F2 / F3 cases (G4 rows named <case>_nc, strain_grid.py: the reads mapped to the host
# contigs alone, AF 0.3) = 8 + 8 + 8 = 24 cases; the G2 F2 / F3 cases themselves (mode comp, every contig of the form's
# reference competing for the primaries) are an unsupported configuration and are no longer scored in `full`. F3 is
# the only set whose reference is a multi-contig co-assembly with strain bubbles (FP_CATALOG M163 / M164 and the M150
# walk pair live in F3 alone). G1 (the identity gradient, F1 only), G3 (no relative) and the comp arms stay reachable
# as `strain` with STRAIN_ALL=1 or as `all`.
FULL_SETS="stress_prophage stress_hostblock stress_near stress_circle grid_v4_core isfam repeat_seed repeat_arena mins fp sacchari3 strain"
GRID_CORE_CELLS=" af0.1_d20 af0.2_d10 af0.3_d10 af0.5_d50 af1.0_d50 "
GRID_CORE_NAMED=" main_af1.0_d30_s1 main_af0.5_d30_s1 main_af0.3_d30_s2 main_af1.0_d20_s6 main_af1.0_d10_s5 main_af0.3_d50_s7 main_af0.1_d10_s8 main_af1.0_d30_s8 main_af0.1_d30_s9 main_af0.1_d30_s6 "
ISFAM_FULL_RE='^isfam_f4_'                      # fragments = 4: copies on contigs Finddel does not see (M21, M22)
FP_FULL=" d100_none d30_events d30_chimera1 "   # M141 / M142; the array-deletion price; M01's chimera control
# QUICK (tier 1, ~10 min at PAR=5 THREADS=4): longest cases first so xargs packs them (the wall is the longest case,
# prophage s3 ~450 s). set:case  reason
QUICK_CASES="
stress_prophage:stress_prophage_cells10_d100_s3    8 substantive changes in 24 compares; M147, the att x cn cross
stress_circle:stress_circle_cells10_d100_s1        TP 326221 flipped twice; the CIRCULAR flags; 25 kb DEL placement
stress_hostblock:stress_hostblock_cells10_d100_s1  H5 268306; s3 is the same architectures at 730 s
stress_near:stress_near_cells10_d100_s2            1021641, the 12-read DEL P1 lost; M53 / M54 sites
stress_cpr:stress_cells10_d100_s2                  the clean control: precision 1.000, 0 CIRCULAR expected
grid_v4:long_af1.0_d30_s1                          the 100 kb insertion in the 60 x 60 array (the extend crash, M68)
grid_v4:main_af1.0_d30_s1                          the 60 x 60 array deletions at 740306 (M20, M87)
grid_v4:main_af0.5_d30_s1                          743248 / 740607 (M141's other case)
grid_v4:main_af0.2_d10_s2                          INS 622848 (M134), low support
grid_v4:main_af0.1_d20_s3                          1113111 (M139), AF 0.1 at 20x
grid_v4:main_af1.0_d20_s6                          817895 (M44 / M134), INS 476629 (M45)
fp:d100_none                                       the event-free reference that made BND 1000382 (M141 / M142)
fp:d30_events                                      the seven events beside the arrays (the array-deletion price)
mins:e_5k_8k_af4_1                                 M132; 7 substantive changes in 24 compares
mins:f_40k_45k                                     M48 / M130; 6 of 24
mins:h_8k_8k_div2pct                               M131, two alleles 2 % apart; 6 of 24
sacchari3:id0.995                                  the curated real-data set (its two identities move together)
isfam:isfam_f4_fd0_d30_s1                          M21 (55094)
repeat_seed:single_af0.1_del1_susan_s2             M139's first case (INS 61449)
repeat_arena:af0.4_rel12_s2                        9 substantive changes in 20 compares (A1 / A2 collapsed arrays)
strain:kpn_B3_r1_F3_bg1_s1_nc                      the real bubble case (reads mapped to the host contigs alone): carriers primary on a co-assembly bubble contig, truth lifted
"
# the per-stage module sets (static reachability from cli.py's cmd_* functions, 2026-10-09; cli.py counts for every
# stage): REUSE_STAGES=auto reuses a stage only when none of its modules changed between the two arms' commits
STAGE_ORDER="signals big-events extend refine vcf"
declare -A STAGE_MODULES=(
  [signals]="cli signals pair extend bridge candidates normalize"
  [big-events]="cli signals pair extend bridge candidates normalize haplotype molecules xcontig pool translocation"
  [extend]="cli signals pair extend bridge candidates normalize haplotype pool vcf_out"
  [refine]="cli signals pair extend bridge candidates normalize graph haplotype molecules pool refine tandem translocation vcf_out"
  [vcf]="cli signals bridge candidates normalize circle pool tandem translocation vcf_out xcontig"
)

# ---------------------------------------------------------------- sources (existing inputs; never written)
SRC_STRESS_CPR=${SRC_STRESS_CPR:-$S/stress_cpr};             PFX_stress_cpr=stress_cells10_d100_s
SRC_STRESS_NEAR=${SRC_STRESS_NEAR:-$S/stress_near};          PFX_stress_near=stress_near_cells10_d100_s
SRC_STRESS_CIRCLE=${SRC_STRESS_CIRCLE:-$S/stress_circle};    PFX_stress_circle=stress_circle_cells10_d100_s
SRC_STRESS_PROPHAGE=${SRC_STRESS_PROPHAGE:-$S/stress_prophage};    PFX_stress_prophage=stress_prophage_cells10_d100_s
SRC_STRESS_HOSTBLOCK=${SRC_STRESS_HOSTBLOCK:-$S/stress_hostblock}; PFX_stress_hostblock=stress_hostblock_cells10_d100_s
SRC_SINGLE=${SRC_SINGLE:-$S/round26/single}                  # bench/run_sim_case.sh, seed 7, RHZ ref (round-26 battery)
SRC_MINS=${SRC_MINS:-$S/round26/mins}                        # bench/run_mins_cases.sh, 9 cases
SRC_FP=${SRC_FP:-$S/round26/fp}                              # bench/run_fp_case.sh x5 on fp_repeats_v2
FP_REF=${FP_REF:-$S/fp_repeats_v2/ref_repeats.fa}; FP_REPEATS=${FP_REPEATS:-$S/fp_repeats_v2/repeats.tsv}
SRC_GRID=${SRC_GRID:-$S/grid_v4}                             # manifest.tsv, 208 cases
SRC_ISFAM=${SRC_ISFAM:-$S/round20/isfam}                     # manifest.tsv, 24 cases (inputs from round14b)
SRC_REPEAT_SEED=${SRC_REPEAT_SEED:-$S/round20/repeat_seed}   # manifest.tsv, 40 cases
SRC_ARENA=${SRC_ARENA:-$S/repeat_arena_v1}                   # 18 cases af*_rel*_s*
SRC_ONT_QUICK=${SRC_ONT_QUICK:-$S/ont_quick_v1}              # manifest.tsv, 12 cases (bench/build_ont_quick.sh)
SRC_STRAIN=${SRC_STRAIN:-$S/strain_v1}                       # manifest.tsv (106 cases in mix_<mixture>/<case>/), manifest_<species>.tsv
RHZ_REF=$G/ref.fa
SACCHARI_BAM=${SACCHARI_BAM:-$G/remap.bam}; SACCHARI_POOL=${SACCHARI_POOL:-$G/pool}
MANUAL=${MANUAL:-/home/shuaiw/methylation/findel/examples/sacchari-3-indels.fasta}
SUSAN_P=CoronaMine_BoilerAditFilter_100nm_15_12_2024_PB
SUSAN_REF=${SUSAN_REF:-/home/shuaiw/methylation/curation/data/susan/${SUSAN_P}_scaffold.fa}
SUSAN_BAM=${SUSAN_BAM:-$DATA/results/susan_nc/susan.nc.bam}
SUSAN_POOL=${SUSAN_POOL:-$DATA/results/susan/extend_test/pool}
SUSAN2_P=CoronaMine_BoilerAditFilter_2500nm_15_12_2024_PB
# the 2500nm assembly (the curation/data/susan2 symlink points to the 100nm one: wrong for susan2.nc.bam)
SUSAN2_REF=${SUSAN2_REF:-/groups/banfield/projects/environmental/coronamine/2024/assembly.d/${SUSAN2_P}_HighMem/${SUSAN2_P}_scaffold.fa}
SUSAN2_BAM=${SUSAN2_BAM:-$DATA/results/susan2_nc/susan2.nc.bam}
SUSAN2_POOL=${SUSAN2_POOL:-$DATA/results/susan2_nc/pool}
REAL_PANEL=${REAL_PANEL:-"2678_C 3366_C 3589_C 2256_C 4_C 108_C 1230_C 543_C 21_C 363_C"}
SUSAN2_CONTIGS=" 3366_C "
GOLD=${GOLD:-$DATA/results/susan_nc/reliable/reliable_indels_gold.tsv}
REAL_TARGET=${REAL_TARGET:-300}      # >= 300x subsampled to 300x (scripts/run_susan_circular_slurm.sh)

# input files a simulated case may need (symlinked when present in the source case dir; outputs never are)
INPUTS="sim.bam sim.bam.bai reads.fq ref.fa ref.fa.fai genome.fa genome.fa.fai contig.txt truth.tsv layout.tsv repeats.tsv
hostblock.tsv circles.fa cells.fa donor.fa truth_ins.fa ref_multi.fa ref_multi.fa.fai payloads.fa units.fa simulate.log map.log
contigs.txt sources.tsv truth_lift.tsv carriers.tsv README.tsv"

die() { echo "ERROR: $*" >&2; exit 1; }

# ================================================================= case table
# cases.tsv columns: set case kind src ref a1 a2 a3 a4   (kind = isfam | simcase | fp | arena | sacchari3 | strain | contig)
# empty fields are written as "-" (bash `read` with IFS=tab collapses empty fields) and turned back by unpack()
emit() { local a=("$@") i; while [ ${#a[@]} -lt 9 ]; do a+=(""); done; for i in "${!a[@]}"; do [ -n "${a[$i]}" ] || a[$i]=-; done
  local IFS=$'\t'; echo "${a[*]:0:9}"; }
unpack() { [ "$1" = - ] && echo "" || echo "$1"; }
sim_ready() { [ -s "$1/sim.bam.bai" ] && [ -s "$1/truth.tsv" ] && [ -s "$1/reads.fq" ]; }

list_set() {   # set -> case rows on stdout, notes on stderr
  local set=$1 d m
  case $set in
    stress_cpr|stress_near|stress_circle|stress_prophage|stress_hostblock)
      local var=SRC_$(echo $set | tr a-z A-Z); local src=${!var}; local pv=PFX_$set; local pfx=${!pv}
      for s in 1 2 3; do d=$src/$pfx$s
        if ! sim_ready $d; then echo "note: $set: $d has no sim.bam/truth/reads, skipped" >&2; continue; fi
        # sets built by another process count as ready only once that build wrote its Finddel VCF
        if [[ $set == stress_prophage || $set == stress_hostblock ]] && [ ! -s "$(vcf_of $d/sim)" ]; then
          echo "note: $set: $d not finished building (no sim VCF yet), skipped" >&2; continue; fi
        emit $set $(basename $d) isfam $d ref.fa
      done ;;
    single)
      sim_ready $SRC_SINGLE && emit single $(basename $SRC_SINGLE) simcase $SRC_SINGLE $RHZ_REF "" || echo "note: single: $SRC_SINGLE not ready" >&2 ;;
    mins)
      for d in $SRC_MINS/*/; do d=${d%/}; sim_ready $d && emit mins $(basename $d) simcase $d $RHZ_REF ""; done ;;
    grid_v4)
      tail -n +2 $SRC_GRID/manifest.tsv | while IFS=$'\t' read -r cd gset af dep seed ev ref rep; do
        if sim_ready $cd; then
          ext=""; [ "$gset" = long ] && ext="--max-rounds 100 --max-len 500000"   # bench/run_sim_grid.sh
          emit grid_v4 $(basename $cd) simcase $cd $ref "$ext" "$gset" "$af" "$dep"
        else echo "note: grid_v4: $cd not ready" >&2; fi
      done ;;
    fp)
      for d in $SRC_FP/*/; do d=${d%/}; sim_ready $d && emit fp $(basename $d) fp $d $FP_REF 0.995; done ;;
    isfam|repeat_seed)
      local src=$SRC_ISFAM; [ $set = repeat_seed ] && src=$SRC_REPEAT_SEED
      tail -n +2 $src/manifest.tsv | while IFS=$'\t' read -r cd gset af dep seed ev ref rep frag fd; do
        # bench/run_repeat_seed_grid.sh: the "single" set maps with MAP_GENOME=1, so its --ref is genome.fa
        r=ref.fa; [ $set = repeat_seed ] && [ "$gset" = single ] && r=genome.fa
        sim_ready $cd && emit $set $(basename $cd) isfam $cd $r "$gset" "$af" "$dep" "$seed|$frag|$fd" || echo "note: $set: $cd not ready" >&2
      done ;;
    repeat_arena)
      for d in $SRC_ARENA/af*_rel*_s*/; do d=${d%/}; sim_ready $d && emit repeat_arena $(basename $d) arena $d ref_multi.fa; done ;;
    sacchari3)
      for mi in 0.995 0.98; do emit sacchari3 id$mi sacchari3 $G $RHZ_REF $mi; done ;;
    strain)   # bench/run_strain_grid.sh's manifest: one row per case, case_dir = mix_<mixture>/<case> (--af 0 arms included)
      tail -n +2 $SRC_STRAIN/manifest.tsv | while IFS=$'\t' read -r grp cs sp bin lab r form bg seed mix mixd cd status; do
        if sim_ready $cd && [ -s $cd/contigs.txt ]; then emit strain $cs strain $cd ref.fa "$grp" "$form"
        else echo "note: strain: $cd has no sim.bam/truth/reads/contigs.txt, skipped" >&2; fi
      done ;;
    ont_quick)   # the manifest of bench/build_ont_quick.sh: one row per case (kind simcase: the stage commands of run_sim_case.sh)
      tail -n +2 $SRC_ONT_QUICK/manifest.tsv | while IFS=$'\t' read -r cd gset af dep seed ev ref rep srcc ext; do
        if sim_ready $cd; then emit ont_quick $(basename $cd) simcase $cd $ref "$ext" "$gset" "$af" "$dep"
        else echo "note: ont_quick: $cd not ready" >&2; fi
      done ;;
    real_panel)
      for c in $REAL_PANEL; do
        if [[ "$SUSAN2_CONTIGS" == *" $c "* ]]; then emit real_panel $c contig $SUSAN2_BAM $SUSAN2_REF ${SUSAN2_P}_$c $SUSAN2_POOL
        else emit real_panel $c contig $SUSAN_BAM $SUSAN_REF ${SUSAN_P}_$c $SUSAN_POOL; fi
      done ;;
    *) echo "WARNING: unknown set '$set'" >&2 ;;
  esac
}

grid_core() { awk -F'\t' -v cells="$GRID_CORE_CELLS" -v named="$GRID_CORE_NAMED" '{
    c = $2; sub(/_s[0-9]+$/, "", c); sub(/^main_/, "", c)
    if ($2 ~ /^long_/ || index(cells, " " c " ") || index(named, " " $2 " ")) print }'; }
list_named() {   # quick | full | all | grid_v4_core | <set> -> case rows (the membership tables above)
  local n=$1 s
  case $n in
    quick) echo "$QUICK_CASES" | awk 'NF{print $1}' | while IFS=: read -r s c; do list_set $s | awk -F'\t' -v c="$c" '$2==c'; done ;;
    full) for s in $FULL_SETS; do list_named $s; done ;;
    all) for s in $ALL_SETS; do list_set $s; done ;;
    grid_v4_core) list_set grid_v4 | grid_core ;;
    isfam) list_set isfam | awk -F'\t' -v re="$ISFAM_FULL_RE" -v all="${ISFAM_ALL:-0}" 'all==1 || $2 ~ re' ;;
    fp) list_set fp | awk -F'\t' -v want="$FP_FULL" -v all="${FP_ALL:-0}" 'all==1 || index(want, " " $2 " ")' ;;
    strain) list_set strain | awk -F'\t' -v all="${STRAIN_ALL:-0}" 'all==1 || ($6 ~ /(^|,)G2(,|$)/ && $7=="F1") || $2 ~ /_nc$/' ;;   # $6 group, $7 form (the header comment above FULL_SETS)
    *) list_set $n ;;
  esac
}
score_sets() {   # the names on the command line -> the real set names they hold (for score_set)
  local n out=""
  for n in "$@"; do case $n in
    quick) out="$out $(echo "$QUICK_CASES" | awk -F: 'NF{print $1}' | awk '!s[$1]++' | tr '\n' ' ')" ;;
    full) out="$out $(echo $FULL_SETS | sed 's/grid_v4_core/grid_v4/')" ;;
    all) out="$out $ALL_SETS" ;;
    grid_v4_core) out="$out grid_v4" ;;
    *) out="$out $n" ;;
  esac; done
  echo $out | tr ' ' '\n' | awk '!s[$1]++' | tr '\n' ' '
}
# REUSE_STAGES=auto: the stages whose modules are untouched between the baseline arm's commit and this arm's commit,
# from the first stage on (a stage after a rerun stage is never reused); needs both commits in $LIVE's object store
arm_pkg() { local PKG=finddel; [ -d $1/finddel ] || PKG=findel; echo $PKG; }   # package name of a snapshot dir (mechanism 1)
reuse_pkg_check() { [ "$(arm_pkg $LADDER_ROOT/.code/$REUSE_FROM)" = "$PKG" ]; }   # 0 when the baseline arm's code has the arm's package name
auto_reuse_stages() {   # -> the stage list on stdout, the reasoning on stderr
  local base=$LADDER_ROOT/.code/$REUSE_FROM/LADDER_COMMIT arm=$CODE/LADDER_COMMIT a b changed out="" st m
  [ -s "$base" ] && [ -s "$arm" ] || { echo "auto reuse: no LADDER_COMMIT for $REUSE_FROM or $TAG: nothing reused" >&2; return 0; }
  a=$(cat $base); b=$(cat $arm)
  # mechanism 4: stages are copied between arms only when both snapshots have the same package name (see reuse_pkg_check)
  reuse_pkg_check || { echo "auto reuse: $REUSE_FROM has package $(arm_pkg $LADDER_ROOT/.code/$REUSE_FROM), $TAG has $PKG: nothing reused" >&2; return 0; }
  changed=$(git -C $LIVE diff --name-only "$a" "$b" -- $PKG/ 2>/dev/null | sed 's#.*/##; s/\.py$//' | tr '\n' ' ') \
    || { echo "auto reuse: git diff $a..$b failed: nothing reused" >&2; return 0; }
  echo "auto reuse: $PKG modules changed $REUSE_FROM(${a:0:7}) -> $TAG(${b:0:7}): [${changed% }]" >&2
  for st in $STAGE_ORDER; do
    for m in ${STAGE_MODULES[$st]}; do case " $changed" in *" $m "*) echo "auto reuse: $st reruns ($m changed)" >&2; echo $out; return 0 ;; esac; done
    out="$out $st"
  done
  echo $out
}

filter_cases() {   # stdin case rows -> stdout, applying CASES and SMOKE
  if [ -n "${CASES:-}" ]; then
    awk -F'\t' -v want=" ${CASES} " 'index(want, " " $2 " ") || index(want, " " $1 ":" $2 " ")'
  elif [ "${SMOKE:-0}" = 1 ]; then
    # smallest case per set: sim.bam size; fixed picks for sacchari3 / real_panel
    while IFS=$'\t' read -r set case kind src rest; do
      sz=0
      case $kind in
        sacchari3) [ "$case" = id0.995 ] || continue ;;
        contig) [ "$case" = "${SMOKE_REAL:-543_C}" ] || continue ;;
        *) sz=$(stat -L -c %s $src/sim.bam 2>/dev/null || echo 0) ;;
      esac
      printf "%s\t%s\t%s\t%s\t%s\t%s\n" "$sz" "$set" "$case" "$kind" "$src" "$rest"
    done | sort -t$'\t' -k2,2 -k1,1n | awk -F'\t' '!seen[$2]++' | cut -f2-
  else cat; fi
}

# ================================================================= one case
genome_ref() {   # <ref.fa> <contig list> -> the FASTA of the listed contigs ($CD/ref.genome.fa), the genome under analysis
  # (2026-11-04: Finddel's --ref is the genome, nothing reads the assembly beyond it; a case whose historical reference
  # holds relatives or other genomes, the repeat arena's ref_multi.fa, the strain forms' ref.fa, the susan assembly, is
  # analysed with --ref cut to its contig list). Without a list the reference is the genome already.
  # The output has a name of its own: the case dir's genome.fa is an INPUT (link_inputs points it at the simulation's
  # own file; the repeat-seed "single" set maps against it) and the first version of this function wrote $CD/genome.fa
  # through that link, truncating seven simulations' genome.fa (2026-11-04 evening, rebuilt; PROGRESS). Nothing here
  # writes through a link, and the input is never the output.
  local ref=$1 list=$2 out=$CD/ref.genome.fa
  if [ -s "$list" ]; then
    [ -L "$out" ] && die "genome_ref: $out is a link (an input of the case), refusing to write through it"
    [ "$(readlink -f "$ref")" = "$(readlink -f "$out")" ] && die "genome_ref: the input $ref is the output"
    samtools faidx $ref $(cat $list) > $out && samtools faidx $out || { echo "genome_ref: cannot cut $list from $ref" >&2; echo $ref; return; }
    echo $out
  else echo $ref; fi
}

link_inputs() {   # src -> CD
  local src=$1 f
  for f in $INPUTS; do [ -e $src/$f ] && ln -sfn "$(readlink -f $src/$f)" $CD/$f; done
  # competitors' VCFs are NOT linked: evaluate.py scores only callers present in the case dir (Finddel)
}

reuse_stage() {   # stage name, log file, command ... -> 0 when the stage's outputs were copied from $REUSE_FROM
  local name=$1 log=$2; shift 2
  [ -n "${REUSE_FROM:-}" ] || return 1
  case " ${REUSE_STAGES:-signals} " in *" $name "*) ;; *) return 1 ;; esac
  local SRC=$LADDER_ROOT/$REUSE_FROM/${CD#$OUT/}
  grep -qs '^DONE' $SRC/STATUS || return 1
  local args=("$@") outs=() i f
  for ((i = 0; i < ${#args[@]} - 1; i++)); do
    case "${args[$i]}" in -o|--bridge-fasta|--fasta) f=${args[$((i + 1))]}; [[ "$f" == "$CD/"* ]] && outs+=("${f#$CD/}") ;; esac
  done
  [ ${#outs[@]} -gt 0 ] || return 1
  for f in "${outs[@]}"; do [ -e "$SRC/$f" ] || return 1; done
  # a stage's outputs beside its named ones share the name's stem: extend's <out>.pool/ (the pool the vcf stage
  # reuses: 7 quick cases failed at vcf without it, 2026-10-09), <out>.recruited.fa / .tsv, big-events'
  # <ins.fa>.partner.fa, refine's <out>.ins.fa; everything in the source case dir with that stem is copied
  local stem
  for f in "${outs[@]}"; do
    stem=${f%.tsv}; stem=${stem%.fa}
    cp -a "$SRC/$stem"* "$CD/" 2>/dev/null || cp -p "$SRC/$f" "$CD/$f" || return 1
  done
  [ -e "$SRC/$(basename $log)" ] && cp -p "$SRC/$(basename $log)" "$log"
  echo "[$(date '+%F %T')] stage $name: REUSED from $SRC (${outs[*]})"
  printf "%s\treused\t0\t0\n" "$name" >> $CD/stage_times.tsv
  return 0
}

st() {   # stage name, log file, command ... : timed, logged, never aborts the shell
  local name=$1 log=$2; shift 2
  if reuse_stage "$name" "$log" "$@"; then return 0; fi
  echo "[$(date '+%F %T')] stage $name: $*"
  "$TIME_BIN" -f "%e %M" -o $CD/.time_$name "$@" 2> "$log"
  local rc=$?
  local tl; tl=$(tail -1 $CD/.time_$name 2>/dev/null)
  printf "%s\t%s\t%s\t%s\n" "$name" "$rc" "${tl%% *}" "${tl##* }" >> $CD/stage_times.tsv
  if [ $rc -ne 0 ]; then echo "  stage $name FAILED (exit $rc), tail of $log:"; tail -5 "$log" | sed 's/^/    /'; FAILED="$FAILED $name"; fi
  return $rc
}
seeds() { [ "$SEEDS" = 1 ] && echo "--seeds-fasta $1"; }

run_case() {   # tag set case
  local set=$2 case=$3 row kind src ref a1 a2 a3 a4
  row=$(awk -F'\t' -v s="$set" -v c="$case" '$1==s && $2==c' $OUT/cases.tsv | head -1)
  [ -n "$row" ] || die "no case $set/$case in $OUT/cases.tsv"
  IFS=$'\t' read -r _ _ kind src ref a1 a2 a3 a4 <<< "$row"
  ref=$(unpack "$ref"); a1=$(unpack "$a1"); a2=$(unpack "$a2"); a3=$(unpack "$a3"); a4=$(unpack "$a4")
  CD=$OUT/$set/$case
  [[ -n "$OUT" && "$CD" == "$OUT/"*/* ]] || die "bad case dir $CD"
  if [ "${REDO:-0}" != 1 ] && grep -qs '^DONE' $CD/STATUS; then echo "skip $set/$case (DONE)"; return 0; fi
  rm -rf "$CD"; mkdir -p "$CD"
  # a non-terminal STATUS from the first second: an element killed by OOM / time limit / SIGKILL leaves it behind and
  # the driver / ladder_compare.py see an INCOMPLETE case instead of no case at all (HIGH-2, 2026-10-14)
  echo "RUNNING $(date '+%F %T') host $(hostname) pid $$" > $CD/STATUS
  exec > $CD/run.log 2>&1
  source "$CONDA_SH" && conda activate finddel
  # PKG (set by the driver) = the package name of the snapshot under test; a pre-rename snapshot has no env var to set
  # (its code reads no *_ROOT): the harness itself names every output, so the files below are new-named either way
  export FINDDEL_ROOT=$CODE PYTHONPATH=$CODE
  F="python -m $PKG.cli"
  # the sequencing platform of the case (2026-12-13): ont_quick runs every stage under the Nanopore profile through the
  # environment (every finddel stage reads FINDDEL_PLATFORM, finddel/platform.py; the stage command lines stay those of
  # the plain simulated sets); every other set pins hifi, so an inherited FINDDEL_PLATFORM cannot turn a hifi arm ont
  case $set in ont_quick) export FINDDEL_PLATFORM=ont ;; *) export FINDDEL_PLATFORM=hifi ;; esac
  echo "platform $FINDDEL_PLATFORM"
  # options of the ARM's CLI: extend --seeds-fasta exists only from d8ffa6f (commit 5 of the haplotype-first series)
  SEEDS=0; grep -q -- '"--seeds-fasta"' $CODE/$PKG/cli.py && SEEDS=1
  # big-events --threads (worker processes for the breakend groups) exists only from D5 (2026-10-07)
  BET=""; grep -q -- 'worker processes for the breakend groups' $CODE/$PKG/cli.py && BET="--threads $THREADS"
  cd $CODE
  FAILED=""; local T=$THREADS t0=$(date +%s)
  echo "ladder tag $TAG set $set case $case kind $kind host $(hostname) start $(date '+%F %T')"
  echo "FINDDEL_ROOT=$FINDDEL_ROOT commit $(cat $CODE/LADDER_COMMIT 2>/dev/null || echo unknown)"
  echo "package $PKG module: $(python -c "import $PKG, os; print(os.path.dirname(os.path.abspath($PKG.__file__)))")"
  echo "source $src ref $ref args [$a1] [$a2] [$a3] [$a4] threads $T"
  : > $CD/stage_times.tsv
  case $kind in
  isfam)   # bench/run_is_family_case.sh (stress sets, IS family, repeat seed): MI 0.98, MS 2, R = ref.fa or genome.fa
    link_inputs $src
    local R MI=0.98 MS=2; R=$(genome_ref $CD/$ref $CD/contig.txt)
    st signals $CD/signals.log $F signals $CD/sim.bam --contigs $CD/contig.txt --seq --ref $R --min-identity $MI -o $CD/sim.signals.tsv
    st big-events $CD/bigevents.log $F big-events $BET $CD/sim.signals.tsv --bam $CD/sim.bam --ref $R --min-size 50 --min-support $MS \
      --min-clip 300 --bridge --bridge-fasta $CD/sim.ins.fa --pool-fastq $CD/reads.fq --workdir $CD/sim.pool -o $CD/sim.big1k.tsv
    st extend $CD/extend.log $F extend $CD/sim.big1k.tsv $CD/sim.signals.tsv $(seeds $CD/sim.ins.fa) --bam $CD/sim.bam --ref $R \
      --pool-fastq $CD/reads.fq --workdir $CD/sim.pool --min-support $MS --threads $T --fasta $CD/sim.extended.fa -o $CD/sim.extended.tsv
    st refine $CD/refine.log $F refine $CD/sim.extended.tsv --bam $CD/sim.bam --ref $R --min-identity $MI --threads $T \
      $([ -s $CD/sim.ins.fa ] && echo --ins-fasta $CD/sim.ins.fa) $([ -s $CD/sim.extended.fa ] && echo --ins-fasta $CD/sim.extended.fa) --pool-fastq $CD/reads.fq --workdir $CD/sim.pool -o $CD/sim.refined.tsv
    st vcf $CD/vcf.log $F vcf $CD/sim.refined.tsv --ref $R --bam $CD/sim.bam --ins-fasta $CD/sim.ins.fa --ins-fasta $CD/sim.extended.fa \
      --sample sim --min-support $MS --pool-fastq $CD/reads.fq --workdir $CD/sim.pool --threads $T -o $CD/sim.finddel.vcf
    echo sim.finddel.vcf > $CD/FINAL_VCF; echo sim.refined.tsv > $CD/FINAL_TABLE ;;
  simcase)   # bench/run_sim_case.sh (single, mins, grid_v4): set -e for signals / big-events, fallbacks after
    link_inputs $src
    local REF=$ref EXT=$a1
    if st signals $CD/signals.log $F signals $CD/sim.bam --seq --ref $REF -o $CD/sim.signals.tsv && \
       st big-events $CD/bigevents.log $F big-events $BET $CD/sim.signals.tsv --bam $CD/sim.bam --ref $REF --min-size 50 --min-clip 300 --bridge \
         --bridge-fasta $CD/sim.bridged_ins.fa --pool-fastq $CD/reads.fq --workdir $CD/sim.pool -o $CD/sim.big1k.tsv; then
      st extend $CD/extend.log $F extend $CD/sim.big1k.tsv $CD/sim.signals.tsv $(seeds $CD/sim.bridged_ins.fa) --bam $CD/sim.bam --ref $REF \
        --pool-fastq $CD/reads.fq --workdir $CD/sim.pool --fasta $CD/sim.extended_ins.fa $EXT -o $CD/sim.extended.tsv \
        || { echo "  wrapper fallback: extend failed, big1k copied to extended"; cp $CD/sim.big1k.tsv $CD/sim.extended.tsv; }
      st refine $CD/refine.log $F refine $CD/sim.extended.tsv --bam $CD/sim.bam --ref $REF --threads $T \
        $([ -s $CD/sim.bridged_ins.fa ] && echo --ins-fasta $CD/sim.bridged_ins.fa) $([ -s $CD/sim.extended_ins.fa ] && echo --ins-fasta $CD/sim.extended_ins.fa) \
        --pool-fastq $CD/reads.fq --workdir $CD/sim.pool -o $CD/sim.final.tsv || { echo "  wrapper fallback: refine failed, extended copied to final"; cp $CD/sim.extended.tsv $CD/sim.final.tsv; }
      st vcf $CD/vcf.log $F vcf $CD/sim.final.tsv --ref $REF --bam $CD/sim.bam --ins-fasta $CD/sim.bridged_ins.fa --ins-fasta $CD/sim.extended_ins.fa \
        --sample sim --pool-fastq $CD/reads.fq --workdir $CD/sim.pool --threads $T -o $CD/sim.finddel.vcf
    fi
    echo sim.finddel.vcf > $CD/FINAL_VCF; echo sim.final.tsv > $CD/FINAL_TABLE ;;
  fp)   # bench/run_fp_case.sh after `finddel map` (set -e): vcf before and after refine; the refined VCF is the output
    link_inputs $src
    local REF=$ref MI=$a1
    st signals $CD/signals.log $F signals $CD/sim.bam --seq --ref $REF --min-identity $MI -o $CD/sim.signals.tsv && \
    st big-events $CD/bigevents.log $F big-events $BET $CD/sim.signals.tsv --bam $CD/sim.bam --ref $REF --min-size 50 --min-clip 300 --bridge \
      --bridge-fasta $CD/sim.ins.fa --pool-fastq $CD/reads.fq --workdir $CD/sim.pool -o $CD/sim.big.tsv && \
    st vcf_prerefine $CD/vcf_prerefine.log $F vcf $CD/sim.big.tsv --ref $REF --bam $CD/sim.bam --ins-fasta $CD/sim.ins.fa --sample sim -o $CD/sim.finddel.vcf && \
    st refine $CD/refine.log $F refine $CD/sim.big.tsv --bam $CD/sim.bam --ref $REF --threads $T --min-identity $MI \
      $([ -s $CD/sim.ins.fa ] && echo --ins-fasta $CD/sim.ins.fa) --pool-fastq $CD/reads.fq --workdir $CD/sim.pool -o $CD/sim.refined.tsv && \
    st vcf $CD/vcf.log $F vcf $CD/sim.refined.tsv --ref $REF --bam $CD/sim.bam --ins-fasta $CD/sim.ins.fa --sample sim \
      --pool-fastq $CD/reads.fq --workdir $CD/sim.pool --threads $T -o $CD/sim.finddel.refined.vcf
    echo sim.finddel.refined.vcf > $CD/FINAL_VCF; echo sim.refined.tsv > $CD/FINAL_TABLE ;;
  arena)   # bench/run_repeat_arena_case.sh, arm A only (arms B / C are bench methods, not Finddel)
    link_inputs $src
    rm -f $CD/contig.txt; head -1 $CD/ref.fa | sed 's/^>//; s/ .*//' > $CD/contig.txt
    local R MI=0.98 MS=2; R=$(genome_ref $CD/ref_multi.fa $CD/contig.txt)
    st signals $CD/signals.log $F signals $CD/sim.bam --contigs $CD/contig.txt --seq --ref $R --min-identity $MI -o $CD/sim.signals.tsv
    st big-events $CD/bigevents.log $F big-events $BET $CD/sim.signals.tsv --bam $CD/sim.bam --ref $R --min-size 50 \
      --min-support $MS --min-clip 300 --bridge --bridge-fasta $CD/sim.ins.fa --pool-fastq $CD/reads.fq --workdir $CD/sim.pool -o $CD/sim.big1k.tsv
    st extend $CD/extend.log $F extend $CD/sim.big1k.tsv $CD/sim.signals.tsv $(seeds $CD/sim.ins.fa) --bam $CD/sim.bam --ref $R \
      --pool-fastq $CD/reads.fq --workdir $CD/sim.pool --min-support $MS --threads $T --fasta $CD/sim.extended.fa -o $CD/sim.extended.tsv
    st refine $CD/refine.log $F refine $CD/sim.extended.tsv --bam $CD/sim.bam --ref $R --min-identity $MI \
      $([ -s $CD/sim.ins.fa ] && echo --ins-fasta $CD/sim.ins.fa) $([ -s $CD/sim.extended.fa ] && echo --ins-fasta $CD/sim.extended.fa) \
      --threads $T --pool-fastq $CD/reads.fq --workdir $CD/sim.pool -o $CD/sim.refined.tsv
    st vcf $CD/vcf.log $F vcf $CD/sim.refined.tsv --ref $R --bam $CD/sim.bam --ins-fasta $CD/sim.ins.fa --ins-fasta $CD/sim.extended.fa \
      --sample sim --min-support $MS -o $CD/sim.finddel.vcf
    echo sim.finddel.vcf > $CD/FINAL_VCF; echo sim.refined.tsv > $CD/FINAL_TABLE ;;
  sacchari3)   # bench/run_sacchari3.sh, one identity per case; the shared pool is reused read-only (.mmi present)
    local MI=$a1 N=$CD/rhz.id$a1 BAMI=$SACCHARI_BAM POOL=$SACCHARI_POOL
    echo "inputs: bam $BAMI ref $ref pool $POOL manual $MANUAL" > $CD/inputs.txt
    st signals $N.signals.log $F signals $BAMI --seq --ref $ref --min-identity $MI -o $N.signals.tsv
    st big-events $N.big.log $F big-events $BET $N.signals.tsv --bam $BAMI --ref $ref --min-size 50 --min-support 1 --min-clip 300 --bridge \
      --bridge-fasta $N.ins.fa --reuse-pool $POOL -o $N.big1k.tsv
    st extend $N.extend.log $F extend $N.big1k.tsv $N.signals.tsv $(seeds $N.ins.fa) --bam $BAMI --ref $ref --reuse-pool $POOL \
      --min-support 1 --threads $T --fasta $N.extended.fa -o $N.extended.tsv
    # run_sacchari3.sh passes NO --min-support to refine, so refine's junction graph (graph-line code) defaults to 2
    # while big-events / vcf use 1 and every single-read curated site is dropped graph_unsupported (0ff343e: 5 records,
    # 13 with it). The wrapper's stated intent is min support 1 for the whole pipeline (run_contig.sh passes its MS to
    # refine), so the ladder passes `--min-support 1`; SACCHARI_REFINE_MS= (empty) runs the wrapper literally.
    st refine $N.refine.log $F refine $N.extended.tsv --bam $BAMI --ref $ref --min-identity $MI --threads $T \
      $([ -s $N.ins.fa ] && echo --ins-fasta $N.ins.fa) $([ -s $N.extended.fa ] && echo --ins-fasta $N.extended.fa) \
      $([ -n "${SACCHARI_REFINE_MS-1}" ] && echo --min-support ${SACCHARI_REFINE_MS-1}) --reuse-pool $POOL -o $N.refined.tsv
    st vcf $N.vcf.log $F vcf $N.refined.tsv --ref $ref --bam $BAMI --ins-fasta $N.ins.fa --ins-fasta $N.extended.fa --sample Sacchari-3 \
      --min-support 1 --reuse-pool $POOL --threads $T -o $N.finddel.vcf
    echo rhz.id$MI.finddel.vcf > $CD/FINAL_VCF; echo rhz.id$MI.refined.tsv > $CD/FINAL_TABLE ;;
  strain)   # bench/run_strain_case.sh after its `map` stage (the case's existing sim.bam is the input, never re-mapped):
            # identity 0.98, min support 2, the contigs of contigs.txt (F1 / F2 host_win, F3 the co-assembly contigs
            # receiving the window), --ref = the form's reference (host window, host assembly or co-assembly)
    link_inputs $src
    local R MI=0.98 MS=2 O=$CD/sim; R=$(genome_ref $CD/$ref $CD/contigs.txt)
    if st signals $CD/signals.log $F signals $O.bam --contigs $CD/contigs.txt --seq --ref $R --min-identity $MI -o $O.signals.tsv && \
       st big-events $CD/bigevents.log $F big-events $BET $O.signals.tsv --bam $O.bam --ref $R --min-size 50 --min-support $MS \
         --min-clip 300 --bridge --bridge-fasta $O.bridged_ins.fa --pool-fastq $CD/reads.fq --workdir $O.pool -o $O.big1k.tsv; then
      st extend $CD/extend.log $F extend $O.big1k.tsv $O.signals.tsv $(seeds $O.bridged_ins.fa) --bam $O.bam --ref $R \
        --pool-fastq $CD/reads.fq --workdir $O.pool --min-support $MS --threads $T --partner-fasta $O.bridged_ins.fa.partner.fa \
        --fasta $O.extended_ins.fa -o $O.extended.tsv
      st refine $CD/refine.log $F refine $O.extended.tsv --bam $O.bam --ref $R --min-identity $MI --threads $T \
        $([ -s $O.bridged_ins.fa ] && echo --ins-fasta $O.bridged_ins.fa) $([ -s $O.extended_ins.fa ] && echo --ins-fasta $O.extended_ins.fa) \
        --min-support $MS --pool-fastq $CD/reads.fq --workdir $O.pool -o $O.final.tsv
      st vcf $CD/vcf.log $F vcf $O.final.tsv --ref $R --bam $O.bam --ins-fasta $O.bridged_ins.fa --ins-fasta $O.extended_ins.fa \
        $([ -s $O.bridged_ins.fa.partner.fa ] && echo --ins-fasta $O.bridged_ins.fa.partner.fa) --sample sim --min-support $MS \
        --pool-fastq $CD/reads.fq --workdir $O.pool --threads $T -o $O.finddel.vcf
    fi
    echo sim.finddel.vcf > $CD/FINAL_VCF; echo sim.final.tsv > $CD/FINAL_TABLE ;;
  contig)   # bench/run_contig.sh via scripts/run_susan_circular_slurm.sh: identity 0.98, min support 2, whole-pool reuse
    local BAMI=$src CTG=$a1 POOL=$a2 NAME=$case MI=0.98 MS=2
    echo "inputs: bam $BAMI ref $ref contig $CTG pool $POOL" > $CD/inputs.txt
    local LEN DEPTH; read -r LEN DEPTH <<< "$(samtools coverage -r $CTG $BAMI | awk 'NR==2{printf "%d %.0f", $3-$2+1, $7}')"
    if [ -z "${DEPTH:-}" ]; then echo "contig $CTG not in $BAMI"; FAILED="$FAILED coverage"; DEPTH=0; fi
    if [ "$DEPTH" -gt "$REAL_TARGET" ]; then
      local FRAC; FRAC=$(awk -v t=$REAL_TARGET -v d=$DEPTH 'BEGIN{printf "%.4f", t/d}')
      echo "subsampling $CTG from ${DEPTH}x to ${REAL_TARGET}x (fraction $FRAC; samtools hash on the read name, deterministic)"
      samtools view -@ $T -b -s $FRAC $BAMI $CTG > $CD/$NAME.${REAL_TARGET}x.bam && samtools index $CD/$NAME.${REAL_TARGET}x.bam
      BAMI=$CD/$NAME.${REAL_TARGET}x.bam
    else echo "$CTG mean depth ${DEPTH}x over ${LEN} bp: full BAM"; fi
    printf "contig\tlength\tdepth_full\tsubsampled\n%s\t%s\t%s\t%s\n" $NAME "${LEN:-0}" $DEPTH "$([ "$BAMI" = "$src" ] && echo no || echo yes)" > $CD/depth.tsv
    # NM preflight of run_contig.sh: an M-form CIGAR without NM would pass every identity filter; the ladder refuses
    # (run_contig.sh would write a calmd BAM of the whole input)
    local NONM; NONM=$( (samtools view $BAMI $CTG 2>/dev/null || true) | head -1000 \
      | awk '{nm=0; for(i=12;i<=NF;i++) if($i~/^NM:i:/) nm=1; if(!nm && ($6!~/[=X]/ || $6~/M/)) c++} END{print c+0}')
    [ "${NONM:-0}" -gt 0 ] && { echo "NM preflight: $NONM sampled records lack NM: refusing"; FAILED="$FAILED nm_preflight"; }
    echo "$CTG" > $CD/contig.txt
    local GREF; GREF=$(genome_ref $ref $CD/contig.txt)
    if [ -z "$FAILED" ]; then
      local O=$CD/$NAME
      st signals $CD/signals.log $F signals $BAMI --contigs $CD/contig.txt --seq --ref $GREF --min-identity $MI -o $O.signals.tsv
      st big-events $CD/bigevents.log $F big-events $BET $O.signals.tsv --bam $BAMI --ref $GREF --min-size 50 --min-support $MS --min-clip 300 \
        --bridge --bridge-fasta $O.ins.fa --reuse-pool $POOL $LM -o $O.big1k.tsv
      st extend $CD/extend.log $F extend $O.big1k.tsv $O.signals.tsv $(seeds $O.ins.fa) --bam $BAMI --ref $GREF --reuse-pool $POOL $LM \
        --min-support $MS --threads $T --partner-fasta $O.ins.fa.partner.fa --fasta $O.extended.fa -o $O.extended.tsv
      st refine $CD/refine.log $F refine $O.extended.tsv --bam $BAMI --ref $GREF --min-identity $MI --threads $T \
        $([ -s $O.ins.fa ] && echo --ins-fasta $O.ins.fa) $([ -s $O.extended.fa ] && echo --ins-fasta $O.extended.fa) --min-support $MS --reuse-pool $POOL $LM -o $O.refined.tsv
      st vcf $CD/vcf.log $F vcf $O.refined.tsv --ref $GREF --bam $BAMI --ins-fasta $O.ins.fa --ins-fasta $O.extended.fa \
        $([ -s $O.ins.fa.partner.fa ] && echo --ins-fasta $O.ins.fa.partner.fa) --sample $NAME --min-support $MS --reuse-pool $POOL $LM --threads $T \
        -o $O.finddel.vcf
    fi
    echo $NAME.finddel.vcf > $CD/FINAL_VCF; echo $NAME.refined.tsv > $CD/FINAL_TABLE ;;
  *) FAILED="unknown_kind_$kind" ;;
  esac
  local vcf; vcf=$CD/$(cat $CD/FINAL_VCF 2>/dev/null)
  [ -s "$vcf" ] || FAILED="$FAILED no_vcf"
  local el=$(( $(date +%s) - t0 ))
  if [ -z "$FAILED" ]; then echo "DONE $el s $(grep -vc '^#' $vcf) records" > $CD/STATUS
  else echo "FAILED:${FAILED# } $el s" > $CD/STATUS; fi
  echo "end $(date '+%F %T'): $(cat $CD/STATUS)"
  [ -z "$FAILED" ]
}

# ================================================================= scoring (per set, finished cases only)
# a scorer of the frozen harness, run with the ARM's code snapshot importable: bench/strain_hap.py (through
# summarize_strain.py) and the real-panel guard import finddel, which is not pip-installed, and the score step runs in
# the driver / score job, not in run_case (HIGH-1: summarize_strain died with ModuleNotFoundError in 5 of the 6 arms
# with a strain case and the blank delta was never noticed). A non-zero exit is named in <set>/score_errors.txt and
# SCORE_FAIL, which score_set turns into <set>/SCORE_STATUS.
PYS() { local rc; PYTHONPATH=$CODE python "$SCORER/$1" "${@:2}"; rc=$?
  if [ $rc -ne 0 ]; then echo "scorer $1 exit $rc: ${*:2}" >> "${SCORE_ERR:-/dev/stderr}"; SCORE_FAIL="$SCORE_FAIL $1:$rc"; fi
  return $rc; }
score_output() {   # set -> the scorer output file that proves the set was scored (ONE table, bench/ladder_compare.py)
  PYTHONPATH= python -c "import sys; sys.path.insert(0, '$SCORER'); import ladder_compare as lc; print(lc.scorer_output('$1'))" 2>/dev/null; }
score_status() {   # set: <set>/SCORE_STATUS = OK | FAILED:<scorer:rc ...>[;missing=<file>]; prints the failure
  local set=$1 sd=$OUT/$1 want n_done miss=""
  want=$(score_output $set); n_done=$(cat $sd/*/STATUS 2>/dev/null | grep -c '^DONE')
  [ "$n_done" -gt 0 ] && [ -n "$want" ] && [ ! -s "$sd/$want" ] && miss="missing=$want"
  if [ -z "$SCORE_FAIL" ] && [ -z "$miss" ]; then echo OK > $sd/SCORE_STATUS; return 0; fi
  echo "FAILED:${SCORE_FAIL# }${SCORE_FAIL:+;}$miss" > $sd/SCORE_STATUS
  echo "  SCORING FAILED for $set: $(cat $sd/SCORE_STATUS) (details: $sd/score_errors.txt, the scorer logs in $sd/)"
  return 1; }

write_manifest() {   # set run_set_label -> <set>/manifest.tsv over finished cases, columns evaluate.py reads
  local set=$1 man=$OUT/$1/manifest.tsv
  printf "case_dir\tset\taf\tdepth\tseed\tevents\tref\trepeats\tfragments\tforeign_depth\n" > $man
  awk -F'\t' -v s=$set '$1==s' $OUT/cases.tsv | while IFS=$'\t' read -r _ case kind src ref a1 a2 a3 a4; do
    ref=$(unpack "$ref"); a1=$(unpack "$a1"); a2=$(unpack "$a2"); a3=$(unpack "$a3"); a4=$(unpack "$a4")
    local cd=$OUT/$set/$case
    grep -qs '^DONE' $cd/STATUS || { echo "  score $set: $case not DONE, left out" >&2; continue; }
    case $set in
      stress_*)    printf "%s\tstress_cpr\tcells\t100\t%s\t50_IS_20_ordinary\t%s\t%s\t1\t20\n" $cd ${case##*_s} $cd/ref.fa $cd/repeats.tsv ;;
      grid_v4)     local rep; rep=$(awk -F'\t' -v c=$src '$1==c{print $8}' $SRC_GRID/manifest.tsv)
                   printf "%s\t%s\t%s\t%s\t%s\tgrid\t%s\t%s\t\t\n" $cd "$a2" "$a3" "$a4" "$(echo $case | sed 's/.*_s//')" $ref $rep ;;
      isfam|repeat_seed) IFS='|' read -r sd fr fd <<< "$a4"
                   printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" $cd "$a1" "$a2" "$a3" $sd $([ $set = isfam ] && echo IS_polymorphic_copies || echo repeat_seed) $cd/ref.fa $cd/repeats.tsv $fr $fd ;;
      ont_quick)   # the build's own manifest rows of the finished cases, case_dir pointing at this arm's case
                   awk -F'\t' -v c=$src 'BEGIN{OFS="\t"} NR>1 && $1==c {print $1,"ont_quick",$3,$4,$5,"sim",$7,$8,1,0}' $SRC_ONT_QUICK/manifest.tsv | sed "s#^$src#$cd#" ;;
      single|mins) # seeds of bench/run_sim_case.sh (single: 7) and bench/run_mins_cases.sh (a..i = 11..19); every column filled
                   local sd=7; [ $set = mins ] && sd=$(( $(printf '%d' "'${case:0:1}") - 86 ))
                   printf "%s\t%s\t1.0\t30\t%s\tsim\t%s\tnone\t1\t0\n" $cd $set $sd $ref ;;
    esac
  done >> $man
}

score_set() {
  local set=$1 sd=$OUT/$1
  [ -d $sd ] || return 0
  echo "== score $set ($(date '+%T'))"
  SCORE_FAIL=""; SCORE_ERR=$sd/score_errors.txt; rm -f $SCORE_ERR $sd/SCORE_STATUS
  case $set in
    stress_*)
      write_manifest $set
      PYS evaluate.py --manifest $sd/manifest.tsv --out-dir $sd --run stress_cpr > $sd/evaluate.log 2>&1
      PYS summarize_stress_cpr.py $sd > $sd/summary_by_class.txt 2>&1
      case $set in
        stress_near) PYS summarize_stress_near.py $sd > $sd/summary_near.txt 2>&1 ;;
        stress_circle) PYS summarize_stress_circle.py $sd > $sd/summary_circle.txt 2>&1 ;;
        stress_prophage) PYS summarize_stress_prophage.py $sd > $sd/summary_prophage.txt 2>&1 ;;
        stress_hostblock) PYS summarize_stress_hostblock.py $sd > $sd/summary_hostblock.txt 2>&1 ;;
      esac ;;
    grid_v4|isfam|repeat_seed|single|mins|ont_quick)
      write_manifest $set
      local run=$set; [ $set = isfam ] && run=is_family
      PYS evaluate.py --manifest $sd/manifest.tsv --out-dir $sd --run $run > $sd/evaluate.log 2>&1
      if [ $set = single ] || [ $set = mins ]; then   # the wrappers' own per-case table (bench/eval_truth.py on the refined TSV)
        for cd in $sd/*/; do cd=${cd%/}; [ -s $cd/sim.final.tsv ] || continue
          PYS eval_truth.py --csv $cd/eval.csv --truth $cd/truth.tsv --finddel $cd/sim.final.tsv --min-support 2 > $cd/eval.txt 2>&1
        done
      fi ;;
    fp)
      for cd in $sd/*/; do cd=${cd%/}; grep -qs '^DONE' $cd/STATUS || continue
        PYS eval_fp.py --truth $cd/truth.tsv --repeats $FP_REPEATS --vcf finddel=$(vcf_of $cd/sim) --vcf finddel_refined=$cd/$(cat $cd/FINAL_VCF) \
          --csv $cd/fp_calls.csv > $cd/eval_fp.txt 2>&1
      done
      { printf "case\tcaller\tcalls\tfalse_positives\tfp_ge1kb\tmatching_truth\n"
        for cd in $sd/*/; do cd=${cd%/}; [ -s $cd/eval_fp.txt ] || continue
          sed -n 's/^== \([a-z_]*\): \([0-9]*\) calls >= 50 bp, \([0-9]*\) false positives (\([0-9]*\) >= 1 kb), \([0-9]*\) matching truth/\1\t\2\t\3\t\4\t\5/p' $cd/eval_fp.txt \
            | sed "s/^/$(basename $cd)\t/"
        done; } > $sd/fp_summary.tsv ;;
    sacchari3)
      { for cd in $sd/*/; do cd=${cd%/}; grep -qs '^DONE' $cd/STATUS || continue
          local mi=$(basename $cd); mi=${mi#id}; local N=$cd/rhz.id$mi
          cat $N.ins.fa $N.extended.fa > $N.all_ins.fa 2>/dev/null
          PYS compare_manual_seqs.py $MANUAL $RHZ_REF $(vcf_of $N) $N.all_ins.fa -o $N.manual_vs_finddel.tsv > $N.compare.log 2>&1
          python - "$N" "$mi" "$(vcf_of $N)" <<'PY' || { echo "sacchari3 summary of $N exit $?" >> $SCORE_ERR; SCORE_FAIL="$SCORE_FAIL sacchari3_summary"; }
import sys, re
n, mi, vcf_path = sys.argv[1], sys.argv[2], sys.argv[3]
rows = [l.rstrip("\n").split("\t") for l in open(n + ".manual_vs_finddel.tsv")][1:]
full = [r for r in rows if int(r[3]) >= 0.99 * int(r[1])]
def site(r):
    m = re.search(r"(\d{3})\s*kb", r[0].replace("-", " "))
    return m.group(1) if m else r[0]
vcf = [l for l in open(vcf_path) if not l.startswith("#")]
types = {}
for l in vcf:
    t = re.search(r"SVTYPE=(\w+)", l).group(1); types[t] = types.get(t, 0) + 1
print(f"Sacchari-3 identity {mi}: {len(full)}/{len(rows)} curated sequences reported verbatim (>= 99 % of their length), "
      f"{len({site(r) for r in full})}/{len({site(r) for r in rows})} sites; VCF {len(vcf)} records {dict(sorted(types.items()))}")
for r in rows:
    if int(r[3]) < 0.99 * int(r[1]):
        print(f"    missing: {r[0]} ({r[1]} bp) best {r[3]} bp in {r[2][:70]}")
PY
        done; } > $sd/sacchari3_summary.txt 2>&1 ;;
    repeat_arena)
      for cd in $sd/*/; do cd=${cd%/}; grep -qs '^DONE' $cd/STATUS || continue
        PYS arena_report.py --sim-dir $cd --vcf $(vcf_of $cd/sim) --fasta $cd/sim.ins.fa --fasta $cd/sim.extended.fa \
          --case "$(basename $cd)" --label "$(basename $cd) arm A" --out $cd/arena.tsv > $cd/arena_report.txt 2>&1
      done
      PYS summarize_arena.py --root $sd --out-prefix $sd/arena > $sd/summarize_arena.log 2>&1 ;;
    strain)
      # bench/summarize_strain.py reads <outroot>/manifest.tsv (the build's 13 columns) and <outroot>/manifest_<species>.tsv:
      # the source manifest's rows of the finished cases with case_dir pointing at this arm's case. mixture_dir stays the
      # source mixture (rel_diff / lift / co-assembly origin tables, cached there by the grid's own scoring; the scorer
      # writes a cache only when it is missing). evaluate.py runs twice (strict, --keep-filter LOW_IDENTITY) into
      # <set>/eval/; <set>/strain_metrics.tsv is the strict run's table under the name ladder_compare.py reads.
      { head -1 $SRC_STRAIN/manifest.tsv
        awk -F'\t' '$1=="strain"{print $2}' $OUT/cases.tsv | while read -r case; do
          local cd=$OUT/strain/$case
          grep -qs '^DONE' $cd/STATUS || { echo "  score strain: $case not DONE, left out" >&2; continue; }
          awk -F'\t' -v c="$case" -v cd="$cd" 'BEGIN{OFS="\t"} NR>1 && $2==c {$12=cd; $13="DONE"; print}' $SRC_STRAIN/manifest.tsv
        done; } > $sd/manifest.tsv
      for f in $SRC_STRAIN/manifest_*.tsv; do ln -sfn $f $sd/$(basename $f); done
      PYS summarize_strain.py $sd > $sd/summary_strain.txt 2>&1
      ln -sfn eval/strict_metrics.tsv $sd/strain_metrics.tsv; ln -sfn eval/lowid_metrics.tsv $sd/strain_lowid_metrics.tsv ;;
    real_panel)
      python - "$sd" "$GOLD" "$CODE" "$SCORER" > $sd/real_panel_summary.txt 2>&1 <<'PY' || { echo "real_panel summary exit $?: $sd/real_panel_summary.txt" >> $SCORE_ERR; SCORE_FAIL="$SCORE_FAIL real_panel_summary"; }
import sys, os, re, csv, collections
sd, gold, code, scorer = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4]
sys.path.insert(0, code)
sys.path.insert(0, scorer)
import _naming as naming
naming.alias_legacy_package()   # an arm from before the rename: `finddel.bridge` still imports
import edlib, pysam
from finddel.bridge import error_budget
FLANK = 2000
gold_sites = os.path.join(os.path.dirname(gold), "sites")
def haplotype(fa, contig, pos, ref, alt, window):
    """The record's haplotype over a FIXED reference window (w0, w1) (VCF 4.2: POS = the anchor base, REF = anchor +
    replaced bases, ALT = anchor + inserted bases; symbolic ALTs have no sequence and give None). Two records of one
    event written at different placements give the same string over the same window, which the comparison needs."""
    if not alt or alt.startswith("<") or not re.fullmatch("[ACGTNacgtn]+", alt):
        return None
    a = pos - 1; w0, w1 = window
    if a < w0 or a + len(ref) > w1:
        return None
    return fa.fetch(contig, w0, a) + alt + fa.fetch(contig, a + len(ref), w1)
def gold_haplotypes(contig):
    """Every gold record of the contig as (id, haplotype) from the reliable set's own VCF + contig FASTA."""
    d = os.path.join(gold_sites, contig)
    vcf, fasta = os.path.join(d, contig + ".reliable.vcf"), os.path.join(d, contig + ".fa")
    out = {}
    if not (os.path.exists(vcf) and os.path.exists(fasta)):
        return out, None
    fa = pysam.FastaFile(fasta)
    for l in open(vcf):
        if l.startswith("#"):
            continue
        f = l.rstrip("\n").split("\t")
        out[f[2]] = (f[0], int(f[1]), f[3], f[4])
    return out, fa
census = open(os.path.join(sd, "real_panel_census.tsv"), "w")
census.write("contig\tsvtype\tfilter\trecords\n")
guard = open(os.path.join(sd, "real_panel_gold_guard.tsv"), "w")
guard.write("contig\tgold_id\tgold_pos\tgold_type\tgold_size\tfound\tmatch\tedits\tbudget\tpos_delta\n")
gold_rows = list(csv.DictReader(open(gold), delimiter="\t")) if os.path.exists(gold) else []
tot = collections.Counter()
for c in sorted(os.listdir(sd)):
    cd = os.path.join(sd, c)
    if not os.path.isfile(os.path.join(cd, "FINAL_VCF")) or "DONE" not in open(os.path.join(cd, "STATUS")).read():
        continue
    recs = []
    for l in open(os.path.join(cd, open(os.path.join(cd, "FINAL_VCF")).read().strip())):
        if l.startswith("#"):
            continue
        f = l.rstrip("\n").split("\t")
        info = dict(kv.split("=", 1) if "=" in kv else (kv, "1") for kv in f[7].split(";"))
        recs.append((int(f[1]), info.get("SVTYPE", "?"), f[6], abs(int(info["SVLEN"])) if info.get("SVLEN", "").lstrip("-").isdigit() else None, f[2], f[0], f[3], f[4]))
    cnt = collections.Counter((r[1], r[2]) for r in recs)
    for (t, flt), n in sorted(cnt.items()):
        census.write(f"{c}\t{t}\t{flt}\t{n}\n")
    n_g = n_f = 0
    ghaps, gfa = gold_haplotypes(c)
    for g in gold_rows:
        if not g["contig"] == c or g.get("tier", "gold") != "gold":
            continue
        gp, gt, gs = int(g["pos"]), g["SVTYPE"], abs(float(g["size"]))
        # a gold record is kept when a complete record of the same type within reach describes the SAME haplotype:
        # haplotypes with FLANK bases each side within the gold reads' own error budget (not a position / size test,
        # so an ALT written at another placement or with the wrong bases is seen: 2026-10-09, 4_C 1441422 / 108_C INS_233)
        gid = g["id"]; grec = ghaps.get(gid)
        cands = [r for r in recs if r[1] == gt and abs(r[0] - gp) <= FLANK and "LOWER_BOUND" not in r[2]]
        best = None
        gh = None
        if grec is not None and gfa is not None:
            spans = [(gp - 1, gp - 1 + len(grec[2]))] + [(r[0] - 1, r[0] - 1 + len(r[6])) for r in cands]
            window = (max(0, min(s for s, _ in spans) - FLANK), max(e for _, e in spans) + FLANK)
            gh = haplotype(gfa, grec[0], gp, grec[2], grec[3], window)
        if gh is not None:
            # the gold ID_MIN is measured with the event gap excluded, so it says nothing about the insert bases and can
            # be 1.0; the reads' own HiFi rate (0.45 errors / kb measured on 543_C, results/mac_readmodel) bounds it
            budget = error_budget(len(gh), min(float(g.get("ID_MIN") or 0.99), 0.999), reads=2)
            for r in cands:
                rh = haplotype(gfa, r[5], r[0], r[6], r[7], window)
                if rh is None:
                    continue
                e = edlib.align(gh, rh, mode="NW", k=int(budget) + 1000)["editDistance"]
                if e < 0:
                    e = 10 ** 6
                if best is None or e < best[0]:
                    best = (e, r)
            found = best is not None and best[0] <= budget
        else:  # no gold VCF / FASTA for the contig: the old position + size rule
            budget = -1
            hit = [r for r in cands if abs(r[0] - gp) <= 50 and r[3] and min(r[3], gs) / max(r[3], gs) >= 0.9]
            best = (-1, hit[0]) if hit else None
            found = bool(hit)
        n_g += 1; n_f += bool(found)
        guard.write(f"{c}\t{gid}\t{gp}\t{gt}\t{int(gs)}\t{int(bool(found))}\t{best[1][4] if best else ''}\t"
                    f"{best[0] if best else ''}\t{budget:.0f}\t{best[1][0] - gp if best else ''}\n")
    print(f"{c}: {len(recs)} records {dict(sorted(collections.Counter(r[1] for r in recs).items()))}; gold kept {n_f}/{n_g}")
PY
      ;;
  esac
  score_status $set
}

# ================================================================= SLURM lanes (MODE=slurm)
slurm_job_states() {   # job id -> "<element>|<state>" per array element (sacct; the batch / extern steps left out)
  sacct -j "$1" -X -n -o JobID,State -P 2>/dev/null | sed 's/ by .*//'; }
slurm_job_busy() {   # 0 while any element of the job is still pending / running; sacct lag is covered by squeue
  local st; st=$(slurm_job_states "$1")
  if [ -z "$st" ]; then squeue -j "$1" -h -o %T 2>/dev/null | grep -q .; return $?; fi
  echo "$st" | cut -d'|' -f2 | grep -qE '^(PENDING|RUNNING|REQUEUED|SUSPENDED|COMPLETING|CONFIGURING|RESIZING|STAGE_OUT|SIGNALING)'; }
slurm_census() { slurm_job_states "$1" | cut -d'|' -f2 | sort | uniq -c | awk '{printf "%s %s ", $1, $2}'; }
slurm_wait_job() {   # job id [label]: return only when no element is pending / running (sbatch --wait is not that proof:
                     # array 4257's returned with elements 5 and 6 RUNNING for another 25 min, 2026-10-14)
  local id=$1 lab=${2:-job $1} n=0
  while slurm_job_busy "$id"; do
    n=$(( n + 1 )); [ $(( n % 20 )) -eq 1 ] && echo "  waiting for $lab (job $id): $(slurm_census "$id")($(date '+%T'))"
    sleep $SLURM_POLL
  done
  echo "  $lab (job $id) ended: $(slurm_census "$id")($(date '+%F %T'))"; }
mark_not_run() {   # set case reason: the terminal STATUS of a case no element finished (nothing else would write one)
  mkdir -p $OUT/$1/$2; echo "FAILED:$3 0 s" > $OUT/$1/$2/STATUS; echo "  FAILED $1/$2: $3"; }

slurm_lane() {   # name rows-file(set<TAB>case) concurrency cpus mem partition time -> returns when every chunk's array has
                 # no pending / running element; non-zero when a chunk was refused (its cases FAILED:not_submitted)
  local name=$1 rows=$2 lim=$3 cpus=$4 mem=$5 part=$6 tl=$7
  local n; n=$(wc -l < $rows); [ "$n" -gt 0 ] || return 0
  local sd=$OUT/.slurm ts start=1 end m k=0 jf id rc=0 bad=0
  mkdir -p $sd; ts=$(date +%Y%m%d_%H%M%S)
  while [ $start -le $n ]; do
    end=$(( start + SLURM_CHUNK - 1 )); [ $end -gt $n ] && end=$n
    k=$(( k + 1 )); m=$(( end - start + 1 )); jf=$sd/${name}_${ts}_$k.jobs
    sed -n "${start},${end}p" $rows | tr '\t' ' ' > $jf
    echo "  sbatch lane $name chunk $k: $m cases, array 1-$m%$lim, -c $cpus --mem $mem -p $part -t $tl $(SBX) ($(date '+%F %T'))"
    # --wait blocks until the whole array has ended; --parsable prints the array id first (logged live through tee).
    # THREADS=$cpus reaches run_case through the environment; LADDER_FROZEN=1 keeps the element from re-freezing.
    sbatch --wait --parsable -p $part -c $cpus --mem $mem -t $tl $(SBX) -J "ladder_${TAG}_$name" --array=1-$m%$lim \
      -o $sd/${name}_${ts}_${k}_%a.out --export=ALL,LADDER_FROZEN=1,THREADS=$cpus \
      --wrap "set -- \$(sed -n \"\${SLURM_ARRAY_TASK_ID}p\" $jf); exec bash $H __case $TAG \$1 \$2" 2>&1 | tee $sd/${name}_${ts}_$k.jobid
    rc=${PIPESTATUS[0]}
    id=$(head -1 $sd/${name}_${ts}_$k.jobid | cut -d';' -f1)
    if ! [[ "$id" =~ ^[0-9]+$ ]]; then   # refused (QOS submit limit, bad option ...): the output is the error text, not an id
      echo "  lane $name chunk $k: sbatch REFUSED (exit $rc): $(head -2 $sd/${name}_${ts}_$k.jobid | tr '\n' ' ')"
      echo "$(date '+%F %T') lane $name chunk $k not submitted (sbatch exit $rc): $(head -1 $sd/${name}_${ts}_$k.jobid)" >> $sd/lane_errors
      while read -r set case; do mark_not_run "$set" "$case" "not_submitted"; done < $jf
      bad=1; start=$(( end + 1 )); continue
    fi
    echo "  lane $name chunk $k (job $id): sbatch --wait returned (exit $rc) ($(date '+%F %T')); polling sacct until no element is pending / running"
    slurm_wait_job "$id" "lane $name chunk $k"
    sacct -j "$id" -o JobID,State,Elapsed,MaxRSS,ExitCode -P 2>/dev/null | grep -v '\.extern' > $sd/${name}_${ts}_$k.sacct
    start=$(( end + 1 ))
  done
  return $bad
}

# ================================================================= driver
MODE=run
case "${1:-}" in
  --score) MODE=score; shift ;;
  --list) MODE=list; shift ;;
  __case) MODE=case; shift ;;
  __wait_job) shift; slurm_wait_job "${1:?job id}" "job ${1}"; exit 0 ;;
  -h|--help|"") sed -n '2,45p' "$0"; exit 0 ;;
esac
TAG=${1:?tag}; shift
OUT=$LADDER_ROOT/$TAG
CODE=${CODE:-$LADDER_ROOT/.code/$TAG}
SCORER=${SCORER_DIR:-$OUT/.harness/bench}
# mechanism 1: the harness is frozen from the live tree but runs snapshots of ANY commit, also those of branches that still
# have the package under the old name; detected once per snapshot
PKG=$(arm_pkg $CODE)   # finddel, or the pre-rename package name for a snapshot of a branch from before the rename
[ -s $CODE/$PKG/cli.py ] || die "no snapshot $CODE (run bench/ladder_snapshot.sh <commit> $TAG first)"
# one place that knows how the VCF of a case is named (finddel/naming.py, frozen beside the scorers; the live copy for a
# SCORER_DIR without it): `vcf_of <stem>` -> <stem>.finddel.vcf, or <stem>.findel.vcf when only that exists (arms from before the rename)
NAMING_PY=$SCORER/naming_frozen.py; [ -s $NAMING_PY ] || NAMING_PY=$LIVE/finddel/naming.py
vcf_of() { python $NAMING_PY vcf "$1"; }

if [ $MODE = case ]; then run_case "$TAG" "$1" "$2"; exit $?; fi

SETS=${*:-full}
mkdir -p $OUT
# freeze the harness (once per invocation; a running arm never re-reads the live file)
if [ "${LADDER_FROZEN:-0}" != 1 ] && [ $MODE != list ]; then
  # each file is copied to a temporary name and renamed: a second invocation of the same tag never rewrites the
  # inode a running driver / case is reading
  mkdir -p $OUT/.harness/bench
  for f in $LIVE/bench/run_ladder.sh $LIVE/bench/*.py; do
    # plain cp: `cp -p` fails on this filesystem ("preserving permissions: Operation not supported") and the `&& mv`
    # then never ran, so a re-freeze of an existing tag silently kept the harness of its FIRST run (2026-10-14: the
    # rescoring of full_245a789 ran the 2026-10-12 copy); a copy that fails is fatal, never silent
    cp $f $OUT/.harness/bench/.$(basename $f).$$ && mv -f $OUT/.harness/bench/.$(basename $f).$$ $OUT/.harness/bench/$(basename $f) \
      || die "harness freeze failed for $f"
  done
  # the one module that knows the old name travels with the scorers (a snapshot from before the rename has none):
  # bench/_naming.py loads it as naming_frozen.py, and the shell below asks it for VCF names (`python naming_frozen.py vcf <stem>`)
  cp $LIVE/finddel/naming.py $OUT/.harness/bench/.naming_frozen.py.$$ && mv -f $OUT/.harness/bench/.naming_frozen.py.$$ $OUT/.harness/bench/naming_frozen.py \
    || die "harness freeze failed for finddel/naming.py"
  { echo "harness frozen $(date '+%F %T') from $LIVE (HEAD $(git -C $LIVE rev-parse HEAD 2>/dev/null))"
    git -C $LIVE status --short bench/ 2>/dev/null | sed 's/^/  dirty: /'; } >> $OUT/.harness/HARNESS_VERSION
  LADDER_FROZEN=1 exec bash $OUT/.harness/bench/run_ladder.sh $([ $MODE = score ] && echo --score) $TAG $SETS
fi
source "$CONDA_SH" && conda activate finddel

if [ $MODE = run ] || [ $MODE = list ]; then
  TMPC=$(mktemp); for s in $SETS; do list_named $s; done | awk -F'\t' '!seen[$1"\t"$2]++' | filter_cases > $TMPC
  if [ $MODE = list ]; then cat $TMPC; rm -f $TMPC; exit 0; fi
  # cases.tsv accumulates over invocations of one tag (a later subset run must not forget earlier sets)
  touch $OUT/cases.tsv
  awk -F'\t' 'NR==FNR{k[$1"\t"$2]=1; next} !(($1"\t"$2) in k)' $TMPC $OUT/cases.tsv > $OUT/cases.tsv.tmp
  cat $TMPC >> $OUT/cases.tsv.tmp; mv $OUT/cases.tsv.tmp $OUT/cases.tsv
  N_SIM=$(awk -F'\t' '$3!="contig"' $TMPC | wc -l); N_REAL=$(awk -F'\t' '$3=="contig"' $TMPC | wc -l)
  echo "ladder $TAG: code $CODE ($(cat $CODE/LADDER_COMMIT 2>/dev/null)), sets: $SETS"
  if [ -n "${REUSE_FROM:-}" ]; then
    # mechanism 4: an EXPLICIT stage list from a baseline arm of the other package name cannot be honoured (the files of
    # the two arms differ in names and in code lineage): fail loudly instead of copying stages silently
    if [ "${REUSE_STAGES:-signals}" != auto ] && [ "${REUSE_STAGES:-}" != none ] && ! reuse_pkg_check; then
      die "REUSE_FROM=$REUSE_FROM has package $(arm_pkg $LADDER_ROOT/.code/$REUSE_FROM), arm $TAG has $PKG: stage reuse across the rename is refused (REUSE_STAGES=none, or auto, which then reuses nothing)"; fi
    [ "${REUSE_STAGES:-signals}" = auto ] && REUSE_STAGES=$(auto_reuse_stages 2> >(tee -a $OUT/reuse.log >&2))
    REUSE_STAGES=${REUSE_STAGES:-none}   # an empty auto result must not fall back to reuse_stage's default
    export REUSE_FROM REUSE_STAGES
    echo "  stage reuse from arm $REUSE_FROM: [${REUSE_STAGES:-}]" | tee -a $OUT/reuse.log
  fi
  echo "  $N_SIM simulation cases ($PAR x $THREADS threads), $N_REAL real contigs ($PAR_REAL x $THREADS threads); mode $MODE_RUN; start $(date '+%F %T')"
  H=$OUT/.harness/bench/run_ladder.sh
  if [ "$MODE_RUN" = slurm ]; then
    # cases already DONE are left out of the arrays (run_case would skip them, but an array element is a job slot)
    TODO=$(mktemp)
    if [ "${REDO:-0}" = 1 ]; then cp $TMPC $TODO
    else : > $TODO; while IFS=$'\t' read -r set case rest; do
        if grep -qs '^DONE' $OUT/$set/$case/STATUS; then echo "skip $set/$case (DONE)"; else printf "%s\t%s\t%s\n" "$set" "$case" "$rest" >> $TODO; fi
      done < $TMPC; fi
    awk -F'\t' '$3!="contig"{print $1 "\t" $2}' $TODO > $TODO.sim
    awk -F'\t' '$3=="contig"{print $1 "\t" $2}' $TODO > $TODO.real
    # one array per resource class (set_cpus / set_mem): the strain set's -c 2 --mem 46G beside the default -c THREADS
    # --mem SLURM_MEM_SIM; every lane runs %PAR, the QOS's 10 running jobs per user bound the sum
    : > $TODO.classes
    while IFS=$'\t' read -r set case; do cls="$(set_cpus $set)c_$(set_mem $set)"
      printf "%s\t%s\n" "$set" "$case" >> $TODO.sim.$cls; echo "$cls" >> $TODO.classes; done < $TODO.sim
    echo "  SLURM: $(wc -l < $TODO.sim) simulation cases to run ($SLURM_PART_SIM, %$PAR): $(sort $TODO.classes | uniq -c | awk '{printf "%s at -c %s --mem %s; ", $1, substr($2, 1, index($2, "c_") - 1), substr($2, index($2, "c_") + 2)}')$(wc -l < $TODO.real) real contigs: $([ "$SLURM_REAL" = slurm ] && echo "SLURM (--mem $SLURM_MEM_REAL, $SLURM_PART_REAL, %$PAR_REAL, low-mem $REAL_LOW_MEM)" || echo "the login node's xargs lane (PAR_REAL $PAR_REAL x $THREADS threads; SLURM_REAL=slurm REAL_LOW_MEM=1 for the cluster)")"
    PIDS=""
    for cls in $(sort -u $TODO.classes); do
      slurm_lane sim_$cls $TODO.sim.$cls $PAR "${cls%%c_*}" "${cls#*c_}" $SLURM_PART_SIM $SLURM_TIME_SIM & PIDS="$PIDS $!"
    done
    if [ "$SLURM_REAL" = slurm ]; then slurm_lane real $TODO.real $PAR_REAL $THREADS $SLURM_MEM_REAL $SLURM_PART_REAL $SLURM_TIME_REAL &
    else awk -F'\t' '{print $1, $2}' $TODO.real | xargs -r -P $PAR_REAL -L 1 bash $H __case $TAG & fi
    P2=$!
    wait $PIDS $P2
    rm -f $TODO $TODO.sim $TODO.sim.* $TODO.real $TODO.classes
  else
    awk -F'\t' '$3!="contig"{print $1, $2}' $TMPC | xargs -r -P $PAR -L 1 bash $H __case $TAG &
    P1=$!
    awk -F'\t' '$3=="contig"{print $1, $2}' $TMPC | xargs -r -P $PAR_REAL -L 1 bash $H __case $TAG &
    P2=$!
    wait $P1 $P2
  fi
  # every lane has ended (arrays polled to no pending / running element, xargs waited for): a case of this invocation
  # without a terminal STATUS was killed (OOM / time limit / SIGKILL: its STATUS still says RUNNING) or never ran (no
  # STATUS at all); it is written FAILED now, so no scorer, compare or verdict can mistake it for a case that was not
  # part of the run (HIGH-2: array 4257's two unfinished elements were invisible to a clean verdict)
  N_NOSTAT=0
  while IFS=$'\t' read -r set case rest; do
    st=$(head -1 $OUT/$set/$case/STATUS 2>/dev/null)
    case "$st" in DONE*|FAILED*) ;; *) mark_not_run "$set" "$case" "no_terminal_status(${st%% *})"; N_NOSTAT=$(( N_NOSTAT + 1 )) ;; esac
  done < $TMPC
  [ $N_NOSTAT -eq 0 ] || echo "  $N_NOSTAT case(s) ended without DONE / FAILED: written FAILED:no_terminal_status (killed, OOM, time limit or never submitted; see <case>/run.log, <tag>/.slurm/*.out and .slurm/lane_errors)"
  rm -f $TMPC
  echo "cases done $(date '+%F %T')"
fi
SCORE=$(score_sets $SETS)
if [ "$MODE_RUN" = slurm ] && [ "${LADDER_SCORE_LOCAL:-0}" != 1 ]; then
  # the scorers walk every case's tables (evaluate.py, the real panel's edlib gold guard): one job, waited for, its
  # output copied into this log; LADDER_SCORE_LOCAL=1 scores here (the element and the score job set it)
  mkdir -p $OUT/.slurm; SO=$OUT/.slurm/score_$(date +%Y%m%d_%H%M%S).out
  echo "== scoring as a SLURM job (-c 4, --mem $SLURM_MEM_SCORE, $SLURM_TIME_SCORE) ($(date '+%F %T'))"
  sbatch --wait --parsable -p $SLURM_PART_SIM -c 4 --mem $SLURM_MEM_SCORE -t $SLURM_TIME_SCORE $(SBX) -J "ladder_${TAG}_score" -o $SO \
    --export=ALL,LADDER_FROZEN=1,LADDER_SCORE_LOCAL=1,MODE=slurm \
    --wrap "exec bash $H --score $TAG $SETS" > $SO.jobid 2>&1
  RC=$?   # sbatch --wait exits with the job's exit code = the score driver's (0 only when every case DONE and every set scored)
  SID=$(head -1 $SO.jobid | cut -d';' -f1)
  if [[ "$SID" =~ ^[0-9]+$ ]]; then slurm_wait_job "$SID" "score job"; else echo "  score job REFUSED (sbatch exit $RC): $(head -1 $SO.jobid)"; RC=3; fi
  cat $SO 2>/dev/null
  echo "ladder $TAG finished $(date '+%F %T'), exit $RC; compare with: python bench/ladder_compare.py <tagA> $TAG"
  exit $RC
fi
for s in $SCORE; do score_set $s; done
echo "== status (exit 0 = every case DONE and every set scored; 1 = a case FAILED or without a terminal STATUS; 3 = a set's scoring failed)"
RC=0
for s in $SCORE; do [ -d $OUT/$s ] || continue
  ND=$(cat $OUT/$s/*/STATUS 2>/dev/null | grep -c '^DONE'); NF=$(cat $OUT/$s/*/STATUS 2>/dev/null | grep -c '^FAILED')
  NO=$(( $(ls $OUT/$s/*/STATUS 2>/dev/null | wc -l) - ND - NF )); SC=$(cat $OUT/$s/SCORE_STATUS 2>/dev/null || echo none)
  printf "%-16s DONE %3d  FAILED %3d  not terminal %2d  scoring %s\n" $s "$ND" "$NF" "$NO" "$SC"
  [ "$NF" -eq 0 ] && [ "$NO" -eq 0 ] || RC=1
  [ "$SC" = OK ] || RC=3
done
echo "ladder $TAG finished $(date '+%F %T'), exit $RC; compare with: python bench/ladder_compare.py <tagA> $TAG"
exit $RC
