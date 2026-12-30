#!/bin/bash
# One case of the strain-diversity set (strain_v1; bench/build_strain_case.py made the case directory): the mixture's
# reads mapped NON-competitively against the form's reference (`finddel map --min-identity 0.98`, as susan / run2 and
# bench/run_sim_multistrain_case.sh), then the Finddel stage block of bench/run_spikein_case.sh on the contigs of
# contigs.txt (F1 / F2: host_win; F3: every co-assembly contig receiving >= 100 kb of the window), identity 0.98,
# min support 2, then sniffles2 x2 / cuteSV / SVIM unless SKIP_TOOLS=1 (each with its read-name option: sniffles
# --output-rnames = INFO RNAMES, cuteSV --report_readid = INFO RNAMES, svim --read_names = INFO READS, so
# bench/summarize_strain.py can class a competitor's record by the prefixes of its reads like a Finddel record).
# The tool stages write TOOLS_STATUS (DONE | FAILED:<tools> | SKIPPED) and never touch STATUS: STATUS is what Finddel
# earned (before 2026-10-12 a failed cuteSV rewrote STATUS to FAILED and dropped the case's Finddel results from scoring).
# TOOLS_ONLY=1 runs the tool stages alone on a finished case: the Finddel stages are skipped whatever their markers say,
# STATUS is not rewritten (not even to RUNNING) and the exit code is TOOLS_STATUS's.
#
# Usage: bench/run_strain_case.sh <case_dir> [threads=4]
# The case dir holds (symlinks) reads.fq, ref.fa(.fai), contigs.txt, truth.tsv, sources.tsv.
# Writes the ladder's case contract: STATUS (RUNNING -> DONE <s> <n> records | FAILED:<stages> <s>), FINAL_VCF,
# FINAL_TABLE, stage_times.tsv (stage, exit code, wall s, max RSS KB: /usr/bin/time -f "%e %M", the columns
# bench/run_ladder.sh writes and bench/ladder_compare.py reads), run.log, one <stage>.log per stage.
# Resumable by stage: a stage whose .done_<stage> marker exists is skipped (REDO=1 clears every marker).
# Env: MI (0.98, the BAM cutoff of finddel map), MS (2), CONDA_SH, FINDDEL_ROOT (the code under test; default this
#      script's repo), TIME_BIN, SKIP_TOOLS=1, TOOLS_ONLY=1, SVIM_EXTRA (default --skip_consensus).
#      NONCOMP=1: the one-genome mapping (DESIGN "One-genome non-competitive mapping", 2026-11-04; before, the NONCOMP
#      mode of 2026-10-12): `finddel map --ref genome.fa` maps the reads to the analysis contigs alone (genome.fa cut
#      from ref.fa by contigs.txt); MI_ANALYSIS (default MI): the analysis identity of signals / refine (0.995 in the
#      mode; the BAM cutoff stays MI). Both unset = the competitive mapping against the form's whole ref.fa (the
#      behaviour before 2026-10-12, an unsupported configuration since 2026-11-04).
#      PLATFORM (unset = hifi: the command lines are exactly those of before the variable existed): `ont` adds
#      `--platform ont` to EVERY finddel stage (map signals big-events extend refine vcf) and switches cuteSV to its
#      documented Nanopore set (--max_cluster_bias_INS 100 --diff_ratio_merging_INS 0.3 --max_cluster_bias_DEL 100
#      --diff_ratio_merging_DEL 0.3; the HiFi values are a hand-picked HiFi set); sniffles2 and SVIM have no platform
#      option. MAP_PRESET (unset = the platform profile's): `finddel map --preset $MAP_PRESET`. MI / MI_ANALYSIS = 0
#      switch the BAM cut / the analysis cut off (every identity >= 0). The extend identity (recruit, 0.99) is not
#      set by this script. PLATFORM, MI, MI_ANALYSIS, MAP_PRESET go to run.log and to <case>/RUN_PARAMS.tsv.
set -uo pipefail
CD=$(readlink -f $1); T=${2:-4}
MI=${MI:-0.98}; MS=${MS:-2}; MI_ANALYSIS=${MI_ANALYSIS:-$MI}
CONDA=${CONDA_SH:-/shared/software/miniconda3/latest/etc/profile.d/conda.sh}
TIME_BIN=${TIME_BIN:-/usr/bin/time}
PLATFORM=${PLATFORM:-hifi}
case $PLATFORM in
  hifi) PA="" ; CUTE_SET="--max_cluster_bias_INS 1000 --diff_ratio_merging_INS 0.9 --max_cluster_bias_DEL 1000 --diff_ratio_merging_DEL 0.5" ;;
  ont)  PA=" --platform ont"; CUTE_SET="--max_cluster_bias_INS 100 --diff_ratio_merging_INS 0.3 --max_cluster_bias_DEL 100 --diff_ratio_merging_DEL 0.3" ;;
  *) echo "PLATFORM=$PLATFORM: hifi or ont"; exit 2 ;;
esac
MAPP=""; [ -n "${MAP_PRESET:-}" ] && MAPP=" --preset $MAP_PRESET"
export FINDDEL_PLATFORM=$PLATFORM   # an inherited FINDDEL_PLATFORM must not turn a hifi arm into an ont one
ROOT=${FINDDEL_ROOT:-$(cd $(dirname $(readlink -f $0))/.. && pwd)}
for f in reads.fq ref.fa ref.fa.fai contigs.txt; do [ -e $CD/$f ] || { echo "missing $CD/$f"; exit 2; }; done
[ "${REDO:-0}" = 1 ] && rm -f $CD/.done_* $CD/stage_times.tsv
exec >> $CD/run.log 2>&1
[ "${TOOLS_ONLY:-0}" = 1 ] || echo "RUNNING $(date '+%F %T') host $(hostname)" > $CD/STATUS
echo "== $(date '+%F %T') case $CD threads $T code $ROOT ($(git -C $ROOT rev-parse --short HEAD 2>/dev/null))"
echo "== params PLATFORM=$PLATFORM MI=$MI MI_ANALYSIS=$MI_ANALYSIS MAP_PRESET=${MAP_PRESET:-(profile)} MS=$MS NONCOMP=${NONCOMP:-}"
rm -f $CD/RUN_PARAMS.tsv   # never written through a link (case trees link the baseline's files)
printf "PLATFORM\t%s\nMI\t%s\nMI_ANALYSIS\t%s\nMAP_PRESET\t%s\nMS\t%s\nCUTESV_SET\t%s\n" "$PLATFORM" "$MI" "$MI_ANALYSIS" "${MAP_PRESET:-(profile)}" "$MS" "$CUTE_SET" > $CD/RUN_PARAMS.tsv
source $CONDA && conda activate finddel
export PYTHONPATH=$ROOT
cd $ROOT
touch $CD/stage_times.tsv
FAILED=""; t0=$(date +%s)
st() {   # stage name, command ...: timed, logged to <stage>.log, skipped when done, never aborts the shell
  local name=$1; shift
  if [ -e $CD/.done_$name ]; then echo "skip stage $name (done)"; return 0; fi
  if [ "${TOOLS_ONLY:-0}" = 1 ] && [[ " map signals big-events extend refine vcf " == *" $name "* ]]; then echo "skip stage $name (TOOLS_ONLY)"; return 0; fi
  echo "[$(date '+%F %T')] stage $name: $*"
  "$TIME_BIN" -f "%e %M" -o $CD/.time_$name bash -c "$*" 2> $CD/$name.log
  local rc=$?
  local tl; tl=$(tail -1 $CD/.time_$name 2>/dev/null)
  printf "%s\t%s\t%s\t%s\n" "$name" "$rc" "${tl%% *}" "${tl##* }" >> $CD/stage_times.tsv
  if [ $rc -ne 0 ]; then echo "  stage $name FAILED (exit $rc):"; tail -5 $CD/$name.log | sed 's/^/    /'; FAILED="$FAILED $name"
  else touch $CD/.done_$name; fi
  return $rc
}
F="python -m finddel.cli"
R=$CD/ref.fa; O=$CD/sim
if [ -n "${NONCOMP:-}" ]; then
  [ -L $CD/genome.fa ] && { echo "NONCOMP: $CD/genome.fa is a link, refusing to write through it"; exit 1; }   # 2026-11-04: never write an output through an input link
  samtools faidx $R $(cat $CD/contigs.txt) > $CD/genome.fa && samtools faidx $CD/genome.fa || { echo "NONCOMP: cannot cut contigs.txt from $R"; exit 1; }
fi
MAPREF=$R; [ -n "${NONCOMP:-}" ] && MAPREF=$CD/genome.fa   # (2026-11-05: ${NONCOMP:+x}${NONCOMP:-y} gave genome.fa1 for NONCOMP=1)
st map "$F map${PA}${MAPP} --ref $MAPREF --reads $CD/reads.fq -o $O.bam --threads $T --min-identity $MI"
[ -n "${NONCOMP:-}" ] && R=$CD/genome.fa      # 2026-11-04: --ref is the genome at every stage
if [ -z "$FAILED" ]; then
  st signals "$F signals${PA} $O.bam --contigs $CD/contigs.txt --seq --ref $R --min-identity $MI_ANALYSIS -o $O.signals.tsv" && \
  st big-events "$F big-events${PA} --threads $T $O.signals.tsv --bam $O.bam --ref $R --min-size 50 --min-support $MS --min-clip 300 --bridge --bridge-fasta $O.bridged_ins.fa --pool-fastq $CD/reads.fq --workdir $O.pool -o $O.big1k.tsv"
  if [ -z "$FAILED" ]; then
    st extend "$F extend${PA} $O.big1k.tsv $O.signals.tsv --seeds-fasta $O.bridged_ins.fa --bam $O.bam --ref $R --pool-fastq $CD/reads.fq --workdir $O.pool --min-support $MS --threads $T --partner-fasta $O.bridged_ins.fa.partner.fa --fasta $O.extended_ins.fa -o $O.extended.tsv"
    st refine "$F refine${PA} $O.extended.tsv --bam $O.bam --ref $R --min-identity $MI_ANALYSIS --threads $T $([ -s $O.bridged_ins.fa ] && echo --ins-fasta $O.bridged_ins.fa) \$([ -s $O.extended_ins.fa ] && echo --ins-fasta $O.extended_ins.fa) --min-support $MS --pool-fastq $CD/reads.fq --workdir $O.pool -o $O.final.tsv"
    st vcf "$F vcf${PA} $O.final.tsv --ref $R --bam $O.bam --ins-fasta $O.bridged_ins.fa --ins-fasta $O.extended_ins.fa \$([ -s $O.bridged_ins.fa.partner.fa ] && echo --ins-fasta $O.bridged_ins.fa.partner.fa) --sample sim --min-support $MS \--pool-fastq $CD/reads.fq --workdir $O.pool --threads $T -o $O.finddel.vcf"
  fi
fi
echo sim.finddel.vcf > $CD/FINAL_VCF; echo sim.final.tsv > $CD/FINAL_TABLE
# --- the competitors: their failures go to TOOLS_STATUS, never to STATUS (the case's Finddel result stands on its own)
FINDDEL_FAILED="$FAILED"
if [ -n "${SKIP_TOOLS:-}" ]; then echo "SKIPPED $(date '+%F %T')" > $CD/TOOLS_STATUS
elif [ -z "$FINDDEL_FAILED" ] || [ "${TOOLS_ONLY:-0}" = 1 ]; then
  conda activate sv_bench
  mkdir -p $CD/tools/sniffles $CD/tools/cutesv/work $CD/tools/svim
  st sniffles2 "sniffles --input $O.bam --vcf $CD/tools/sniffles/sniffles_default.vcf --reference $R --minsupport 2 --minsvlen 50 --threads $T --output-rnames --allow-overwrite"
  st sniffles2_besteffort "sniffles --input $O.bam --vcf $CD/tools/sniffles/sniffles_besteffort.vcf --reference $R --minsupport 2 --minsvlen 50 --threads $T --mosaic --mosaic-include-germline --max-svlen-mosaic 1000000 --output-rnames --allow-overwrite"
  st cutesv "rm -rf $CD/tools/cutesv/work/*; cuteSV $O.bam $R $CD/tools/cutesv/cutesv.vcf $CD/tools/cutesv/work $CUTE_SET --min_support 2 --min_size 50 --genotype --report_readid --threads $T"
  st svim "rm -rf $CD/tools/svim/*; svim alignment $CD/tools/svim $O.bam $R --min_sv_size 50 --minimum_depth 2 --min_mapq 20 --read_names ${SVIM_EXTRA:---skip_consensus}"
  TF="${FAILED#"$FINDDEL_FAILED"}"; TF="${TF# }"
  if [ -z "$TF" ]; then echo "DONE $(date '+%F %T')" > $CD/TOOLS_STATUS; else echo "FAILED:${TF// /,} $(date '+%F %T')" > $CD/TOOLS_STATUS; fi
  FAILED="$FINDDEL_FAILED"
fi
el=$(( $(date +%s) - t0 ))
if [ "${TOOLS_ONLY:-0}" = 1 ]; then
  echo "== end $(date '+%F %T') (TOOLS_ONLY, $el s): STATUS kept '$(cat $CD/STATUS 2>/dev/null)', TOOLS_STATUS $(cat $CD/TOOLS_STATUS)"
  grep -q '^DONE' $CD/TOOLS_STATUS; exit $?
fi
if [ -z "$FAILED" ] && [ -s $O.finddel.vcf ]; then echo "DONE $el s $(grep -vc '^#' $O.finddel.vcf) records" > $CD/STATUS
else echo "FAILED:${FAILED# }$([ -s $O.finddel.vcf ] || echo ' no_vcf') $el s" > $CD/STATUS; fi
echo "== end $(date '+%F %T'): $(cat $CD/STATUS); tools $(cat $CD/TOOLS_STATUS 2>/dev/null)"
grep -q '^DONE' $CD/STATUS
