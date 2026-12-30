#!/bin/bash
#SBATCH -p standard
#SBATCH -c 24
#SBATCH --mem 200G
#SBATCH -J findel_pubasm
#SBATCH -t 5-00:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/public/assemble_%x_%j.out
# Assembly, CheckM2 and GTDB-Tk of ONE public HiFi sample, the commands of MODIFI's assembly_pipe (assembly.smk
# rules assemble_hifiasm / gfa_to_fasta, annotation.smk rules checkM / GTDB) so the folder reads like a run2 sample:
#   hifiasm_meta --no-binning  ->  <s>.hifiasm.p_ctg.gfa
#   awk GFA -> FASTA + Rohan's gg_rename_assembly.py  ->  <s>.hifiasm.p_ctg.rename.fa (names <s>_<n>_C / _L)
#   MODIFI's split_ctgs.py -> bins/<contig>.fasta ; checkm2 predict -> checkM2/quality_report.tsv
#   gtdbtk classify_wf on bins/ -> GTDB/ (+ gtdbtk.all.summary.tsv)
# Differences from run2, both forced: GTDB-Tk is 2.7.2 with r232 (run2: 2.4.0 / r220) and has no
# --skip_ani_screen flag; the hifiasm *.bin restart files are deleted after a successful assembly (disk).
# Every stage is skipped when its output exists.
# Usage: sbatch -J asm_<sample> [--mem N] scripts/run_public_assemble_slurm.sh <sample>
set -uo pipefail
export PATH=/shared/software/bin:$PATH
export GTDBTK_DATA_PATH=/shared/db/gtdbtk/latest
CODE=${CODE:-/home/shuaiw/Finddel}
SAMPLES=$CODE/bench/public_hifi/samples.tsv
ROOT=${ROOT:-/groups/banfield/projects/multienv/findel/public}
MODIFI=/home/shuaiw/MODIFI/assembly_pipe
BIOPY=/home/shuaiw/miniconda3/envs/methy3/bin/python      # biopython, for the two MODIFI / Rohan helper scripts
S=${1:?sample name of bench/public_hifi/samples.tsv}
T=${SLURM_CPUS_ON_NODE:-8}
row=$(awk -F'\t' -v s=$S '$1==s' $SAMPLES); [ -n "$row" ] || { echo "no sample $S in $SAMPLES"; exit 1; }
ENV=$(echo "$row" | cut -f2)
W=$ROOT/$ENV/$S; P=$W/$S
echo "start $(date) host $(hostname) cpus $T sample $S"
[ -e $W/dehost.done ] || { echo "host removal not done ($W/dehost.done missing)"; exit 1; }

# rule assemble_hifiasm
if [ ! -s $P.hifiasm.p_ctg.gfa ] || [ ! -e $W/assembly.done ]; then
  # hifiasm_meta 0.3.2 (the version MODIFI runs, kept) has a data race in its FIRST k-mer counting pass: the reader
  # thread grows the per-read arrays of R_INF (ha_insert_read_len, Process_Read.cpp: realloc of mask_readnorm at
  # every doubling of the read count) while the 24 counting threads read that array
  # (worker_count_step2sub_worker, htab.cpp:614; gdb backtrace public/_debug/probe/gdb.3.out). glibc serves an
  # array above its mmap threshold (128 kB at start) from its own mapping and realloc moves it with mremap, which
  # UNMAPS the old address at once: a counting thread still holding it dies with SIGSEGV (hotspring_1, saltern_1,
  # seawater_1, pig_1 once; mealworm_1 four starts in a row). strace of that pass on mealworm_1's reads: 2,342
  # mremap calls, 1,332 moves, 29 of them arrays of 0.5 to 40 MB. With the two malloc tunables below (mmap
  # threshold at its 32 MB maximum, no trimming of the heap top) the same pass makes 0 mremap calls: the arrays
  # live in the heap, a moved array's old block stays mapped with its old content, and the late reader reads the
  # value it would have read. Binary, version, arguments and result are unchanged. The in-job restart of 001efc4
  # is gone with its cause; a segfault in this pass now would be another mechanism and must fail the job.
  rm -f $P.hifiasm.*          # restart files of a killed or earlier run: hifiasm would reuse *.bin made from other reads
  GLIBC_TUNABLES=glibc.malloc.mmap_threshold=33554432:glibc.malloc.trim_threshold=1099511627776 \
    hifiasm_meta --no-binning -o $P.hifiasm -t $T $P.hifi.qc.HR.fq.gz > $P.hifiasm.log 2> $P.hifiasm.err
  rc=$?
  tail -5 $P.hifiasm.err
  [ $rc -eq 0 ] && [ -s $P.hifiasm.p_ctg.gfa ] || { echo "hifiasm_meta FAILED (exit $rc)"; exit 1; }
  { echo "# hifiasm_meta --no-binning -o $P.hifiasm -t $T $P.hifi.qc.HR.fq.gz"; grep -E "version|Real time" $P.hifiasm.err | sed 's/^\[M::main\] /# /'; } > $P.hifiasm.cmd
  rm -f $P.hifiasm.*.bin
  touch $W/assembly.done
fi

# rule gfa_to_fasta
if [ ! -s $P.hifiasm.p_ctg.rename.fa ]; then
  awk '$1=="S" {printf ">%s\n%s\n", $2, $3}' $P.hifiasm.p_ctg.gfa > $P.p_ctg.fa
  $BIOPY /home/rohan/dev/pipeline/workflow/scripts/gg_rename_assembly.py -i $P.p_ctg.fa -o $P.hifiasm.p_ctg.rename.fa.tmp -s $S \
    && mv $P.hifiasm.p_ctg.rename.fa.tmp $P.hifiasm.p_ctg.rename.fa || { echo "rename FAILED"; exit 1; }
  rm -f $P.p_ctg.fa
  samtools faidx $P.hifiasm.p_ctg.rename.fa
fi
awk '{n++; s+=$2; if($1 ~ /_C$/){c++; if($2>=500000) cb++}} END{printf "assembly: %d contigs, %d bp, %d circular, %d circular >= 500 kb\n", n, s, c, cb}' $P.hifiasm.p_ctg.rename.fa.fai

# rule checkM
if [ ! -s $W/checkM2/quality_report.tsv ]; then
  rm -rf $W/bins
  $BIOPY $MODIFI/split_ctgs.py $P.hifiasm.p_ctg.rename.fa $W/bins/ | tail -1
  checkm2 predict --input $W/bins/ --output-directory $W/checkM2 --force -x .fasta --threads $T \
    || { echo "checkm2 FAILED"; exit 1; }
  touch $P.checkm.finish
fi

# rule GTDB
if [ ! -e $W/GTDB/gtdbtk.done ]; then
  gtdbtk classify_wf --genome_dir $W/bins/ --out_dir $W/GTDB --cpus $T --pplacer_cpus 1 -x fasta
  rc=$?
  { head -1 $W/GTDB/gtdbtk.bac120.summary.tsv 2>/dev/null || head -1 $W/GTDB/gtdbtk.ar53.summary.tsv 2>/dev/null
    for f in $W/GTDB/gtdbtk.bac120.summary.tsv $W/GTDB/gtdbtk.ar53.summary.tsv; do [ -s "$f" ] && tail -n +2 "$f"; done; } > $W/GTDB/gtdbtk.all.summary.tsv
  [ $rc -eq 0 ] && [ -s $W/GTDB/gtdbtk.all.summary.tsv ] || { echo "gtdbtk FAILED (exit $rc)"; exit 1; }
  touch $W/GTDB/gtdbtk.done
fi
echo "checkM2 rows $(tail -n +2 $W/checkM2/quality_report.tsv | wc -l), GTDB classified $(tail -n +2 $W/GTDB/gtdbtk.all.summary.tsv | wc -l)"
touch $W/annotation.done
echo "done $(date)"
