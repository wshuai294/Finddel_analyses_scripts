#!/bin/bash
#SBATCH -J element_bgc
#SBATCH -c 12
#SBATCH --mem 80G
#SBATCH -p standard
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/element_bgc_%j.out
# antiSMASH on every element of a release with its flanks (context.fna of bench/release_ie_context.py: 5 kb of host
# flank on each side, so a cluster that only starts in the element is seen whole and a cluster of the flank is not
# taken for cargo). Three detection passes: loose with KnownClusterBlast (the full run), relaxed and strict with
# --minimal (detection only), so that every protocluster gets the strictest tier that still calls it.
# Parsed by bench/element_bgc_stats.py.
# usage: sbatch scripts/run_element_bgc_slurm.sh <context.fna> <out dir> [<n chunks>]
set -euo pipefail
FNA=$1
OUT=$2
NCHUNK=${3:-48}
THREADS=${SLURM_CPUS_ON_NODE:-1}
ANTISMASH=/shared/software/bin/antismash   # 7.1.0 (singularity image, databases inside)
# The meme of the image is an OpenMPI build: inside a SLURM allocation MPI_Init reads the job variables below, tries the
# SLURM launcher and aborts, and antiSMASH stops at its start-up version check ("unexpected output from meme", job
# 115045). antiSMASH is no MPI job, so it runs without them (meme then starts as a singleton, as on the login node).
NO_MPI_ENV="env -u SLURM_JOBID -u SLURM_JOB_ID -u SLURM_NODELIST -u SLURM_TASKS_PER_NODE"

mkdir -p "$OUT/chunks"
if [ ! -s "$OUT/chunks/chunk_000.fna" ]; then
    awk -v n="$NCHUNK" -v d="$OUT/chunks" '/^>/{f=sprintf("%s/chunk_%03d.fna", d, i++ % n)} {print > f}' "$FNA"
fi
"$ANTISMASH" --version > "$OUT/antismash_version.txt"
rm -f "$OUT/failed.txt"

run_one() {
    chunk=$1; out=$2; antismash=$3; shift 3
    b=$(basename "$chunk" .fna)
    for tier in loose relaxed strict; do
        d=$out/$tier/$b
        [ -s "$d/$b.json" ] && continue
        rm -rf "$d"
        mkdir -p "$out/$tier"   # antiSMASH creates its output folder with os.mkdir: the parent must exist
        extra="--minimal"
        [ "$tier" = loose ] && extra="--cb-knownclusters"
        "$@" "$antismash" --cpus 1 --genefinding-tool prodigal-m --hmmdetection-strictness "$tier" $extra \
            --skip-zip-file --output-dir "$d" --output-basename "$b" "$chunk" > "$out/chunks/$b.$tier.log" 2>&1 \
            || echo "FAILED $b $tier" >> "$out/failed.txt"
    done
}
export -f run_one
ls "$OUT"/chunks/chunk_*.fna | xargs -P "$THREADS" -I{} bash -c 'run_one "$@"' _ {} "$OUT" "$ANTISMASH" $NO_MPI_ENV
n=$(ls "$OUT"/loose/*/chunk_*.json 2>/dev/null | wc -l)
echo "done: $n of $NCHUNK loose chunks; failures: $( [ -s "$OUT/failed.txt" ] && wc -l < "$OUT/failed.txt" || echo 0 )"
