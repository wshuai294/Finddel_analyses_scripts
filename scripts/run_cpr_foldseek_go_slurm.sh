#!/bin/bash
#SBATCH -p standard
#SBATCH -c 12
#SBATCH --mem 48G
#SBATCH -t 24:00:00
#SBATCH -J cpr_foldseek
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/cpr_foldseek_%A_%a.out
# Structure-based GO for the protein families of an enrichment run (shuai 2026-11-13: "尝试 foldseek 匹配到的 AlphaFold /
# Swiss-Prot 条目自带 GO，可以转移过来做 GO 富集，而且用 foldseek 的 ProstT5 模式"). One array task = one chunk of the
# family representatives (<out dir>/work/foldseek/chunk_<i>.faa, written by `split` below):
#   1. foldseek createdb --prostt5-model: the 3Di structure alphabet of every representative, predicted from the sequence
#      by ProstT5 (no 3D model is built). On CPU: the installed foldseek (/shared/software, 12_29_2025) has no CUDA
#      ("No GPU devices found" on the gpu partition, job 98766); measured 29 core-seconds per protein (100 proteins).
#   2. foldseek search (3Di + amino acids, e <= 1e-3) against the AlphaFold models of Swiss-Prot
#      (/shared/db/foldseek/latest/db/alphafold_swissprot). No TM-score / prob columns: the queries have no coordinates.
# `go` (login node, after the array): the GO terms of the Swiss-Prot entries that are hits, from UniProt
# idmapping_selected.tab (release 2025_01) -> swissprot_go.tsv. bench/infant_enrich_test.py reads swissprot_*.m8 and
# swissprot_go.tsv.
# Usage: bash  <out dir>/code/run_cpr_foldseek_go_slurm.sh split <out dir> <n chunks>
#        sbatch --array=0-<n-1>%8 --qos standard <out dir>/code/run_cpr_foldseek_go_slurm.sh search <out dir>
#        bash  <out dir>/code/run_cpr_foldseek_go_slurm.sh go <out dir>
#        `search <out dir> <work dir>` reads chunk_<i>.faa from another folder than <out dir>/work/foldseek (a rerun of
#        some chunks in smaller pieces; an argument, not --export=ALL,VAR=..: see below).
# The 3Di step runs in a PRIVATE IPC namespace (`singularity exec --ipc`; foldseek is a static binary, the image only
# supplies the namespace). Mechanism of the failures of 98776_0 / 98776_7 ("msgsnd failed for index N", 2026-11-14):
# foldseek's ProstT5 fork runner hands the work to its children through a SysV message queue (ProstT5ForkRunner.h,
# msgget IPC_PRIVATE). A queue belongs to the user on the node, not to the job. An sbatch with a variable list
# (--export=ALL,VAR=..) makes slurmd fetch the login environment with `su - user`; that is a logind session
# (pam_systemd), and when it closes while the user has no other session on the node, logind (RemoveIPC=yes, the
# default) deletes every SysV IPC object of the user about 10 s later. Both tasks died within a second of that, each
# at the first such job that started on its node (journal of node-64-768g-1 / -13). The node configuration is not
# ours to change; inside its own IPC namespace the queue is invisible to logind.
set -euo pipefail
STEP=$1 OUT=$2
W=$OUT/work/foldseek
[ "$STEP" = search ] && W=${3:-$W}
IPCNS="/usr/local/bin/singularity exec --ipc /shared/software/genomad/1.11.0/container/genomad.sif"   # any image: only the namespace is used
FS=/shared/software/bin/foldseek
WEIGHTS=/shared/db/foldseek/latest/weights/05_12_2026
DB=/shared/db/foldseek/latest/db/alphafold_swissprot
IDMAP=/shared/db/uniprot/2025_01/fasta/idmapping_selected.tab
mkdir -p $W
if [ "$STEP" = split ]; then
    NCH=$3
    awk -v n=$NCH -v w=$W '/^>/{f=sprintf("%s/chunk_%d.faa", w, k++ % n)} {print > f}' $OUT/work/reps.faa
    grep -c ">" $W/chunk_*.faa
elif [ "$STEP" = search ]; then
    N=${SLURM_CPUS_ON_NODE:-8}; T=${SLURM_ARRAY_TASK_ID:?array task}
    echo "start $(date) $(hostname) cpus=$N chunk=$T; foldseek $($FS version)"
    if [ ! -s $W/swissprot_$T.m8 ]; then
        TMP=$(mktemp -d -p "${TMPDIR:-/tmp}" fs_XXXXXX)
        $IPCNS $FS createdb $W/chunk_$T.faa $TMP/q --prostt5-model $WEIGHTS --threads $N -v 2
        echo "3Di done $(date): $(wc -l < $TMP/q_ss.index) of $(grep -c '>' $W/chunk_$T.faa) proteins"
        $FS search $TMP/q $DB $TMP/res $TMP/tmp -e 1e-3 --threads $N -v 2
        $FS convertalis $TMP/q $DB $TMP/res $W/swissprot_$T.m8.tmp --threads $N -v 2 \
            --format-output "query,target,fident,alnlen,qstart,qend,qlen,tstart,tend,tlen,evalue,bits,qcov,tcov,theader"
        cp $TMP/q_ss $W/chunk_${T}_3di; cp $TMP/q_ss.index $W/chunk_${T}_3di.index      # the predicted 3Di sequences are kept
        mv $W/swissprot_$T.m8.tmp $W/swissprot_$T.m8
        rm -rf $TMP
    fi
    echo "done $(date): $(wc -l < $W/swissprot_$T.m8) hits, $(cut -f1 $W/swissprot_$T.m8 | sort -u | wc -l) families with a hit"
elif [ "$STEP" = go ]; then
    cat $W/swissprot_*.m8 | cut -f2 | sed 's/^AF-//; s/-F[0-9]*-model_v[0-9]*$//' | sort -u > $W/hit_accessions.txt
    awk -F'\t' 'NR==FNR{a[$1]=1; next} ($1 in a){print $1"\t"$2"\t"$7}' $W/hit_accessions.txt $IDMAP > $W/swissprot_go.tsv.tmp
    mv $W/swissprot_go.tsv.tmp $W/swissprot_go.tsv
    echo "$(wc -l < $W/hit_accessions.txt) Swiss-Prot entries hit, $(awk -F'\t' '$3!=""' $W/swissprot_go.tsv | wc -l) with a GO term"
else
    echo "unknown step $STEP"; exit 1
fi
