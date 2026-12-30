#!/bin/bash
#SBATCH -p standard
#SBATCH -c 24
#SBATCH --mem 64G
#SBATCH -t 12:00:00
#SBATCH -J prophage_foldseek
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/prophage_foldseek_%j.out
# foldseek (ProstT5 mode) on a protein FASTA against AlphaFold Swiss-Prot, BFVD (viral protein structures) and PDB
# (shuai 2026-11-23: "run foldseek on the prophages and put them in the same folder"). The method of
# scripts/run_cpr_foldseek_go_slurm.sh: 3Di predicted from sequence by ProstT5 (no 3D model), inside a private IPC
# namespace (`singularity exec --ipc`, see that script for the logind RemoveIPC mechanism), search -e 1e-3 per database.
# Arguments are positional (never --export=ALL,VAR=.., which opens the logind session that deletes the IPC queue).
# Usage: sbatch --qos standard_expand scripts/run_prophage_foldseek_slurm.sh <proteins.faa> <out dir>
# Writes <out dir>/foldseek_<db>.m8 (query,target,fident,alnlen,qstart,qend,qlen,tstart,tend,tlen,evalue,bits,qcov,tcov,theader)
# and <out dir>/query_3di(.index) (the predicted 3Di sequences).
set -euo pipefail
FAA=${1:?proteins.faa}; OUT=${2:?out dir}
IPCNS="/usr/local/bin/singularity exec --ipc /shared/software/genomad/1.11.0/container/genomad.sif"
FS=/shared/software/bin/foldseek
WEIGHTS=/shared/db/foldseek/latest/weights/05_12_2026
D=/shared/db/foldseek/latest/db
N=${SLURM_CPUS_ON_NODE:-8}
mkdir -p $OUT
echo "start $(date) $(hostname) cpus=$N; foldseek $($FS version); $(grep -c '>' $FAA) proteins"
TMP=$(mktemp -d -p "${TMPDIR:-/tmp}" fs_XXXXXX)
$IPCNS $FS createdb $FAA $TMP/q --prostt5-model $WEIGHTS --threads $N -v 2
echo "3Di done $(date): $(wc -l < $TMP/q_ss.index) proteins"
cp $TMP/q_ss $OUT/query_3di; cp $TMP/q_ss.index $OUT/query_3di.index
for db in alphafold_swissprot bfvd pdb; do
    $FS search $TMP/q $D/$db $TMP/res_$db $TMP/tmp_$db -e 1e-3 --threads $N -v 2
    $FS convertalis $TMP/q $D/$db $TMP/res_$db $OUT/foldseek_$db.m8 --threads $N -v 2 \
        --format-output "query,target,fident,alnlen,qstart,qend,qlen,tstart,tend,tlen,evalue,bits,qcov,tcov,theader"
    echo "$db done $(date): $(wc -l < $OUT/foldseek_$db.m8) hits"
done
rm -rf $TMP
echo "done $(date)"
