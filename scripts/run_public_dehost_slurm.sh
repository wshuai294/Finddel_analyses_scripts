#!/bin/bash
#SBATCH -p standard
#SBATCH -c 24
#SBATCH --mem 96G
#SBATCH -J findel_pubdehost
#SBATCH -t 3-00:00:00
#SBATCH -o /groups/banfield/projects/multienv/findel/logs/public/dehost_%x_%j.out
# QC and host-read removal of ONE public HiFi sample, the commands of MODIFI's assembly.smk (rules trim_reads_bbduk
# and remove_host), with its names-file bug fixed (see below): bbduk minavgquality=20 qtrim=rl trimq=20, minimap2 -ax map-hifi against the host
# FASTA, every mapped read (-F 4) removed with filterbyname. The only difference from MODIFI is the target: the
# sample's own host set of the rebuilt library (human + its hosts, host_refs/sets/<set>.fa built by
# run_host_refs_slurm.sh) instead of the five-species all_hosts.fa. Output <sample>.hifi.qc.HR.fq.gz, the removed
# read names, and dehost.tsv (reads before / after QC / removed, and removed reads per host key).
# Idempotent on dehost.done.  Usage: sbatch -J dehost_<sample> scripts/run_public_dehost_slurm.sh <sample>
set -uo pipefail
export PATH=/shared/software/bin:$PATH
CODE=${CODE:-/home/shuaiw/Finddel}
SAMPLES=$CODE/bench/public_hifi/samples.tsv
ROOT=${ROOT:-/groups/banfield/projects/multienv/findel/public}
HOSTREFS=${HOSTREFS:-/groups/banfield/projects/multienv/findel/host_refs}
S=${1:?sample name of bench/public_hifi/samples.tsv}
T=${SLURM_CPUS_ON_NODE:-8}
row=$(awk -F'\t' -v s=$S '$1==s' $SAMPLES); [ -n "$row" ] || { echo "no sample $S in $SAMPLES"; exit 1; }
ENV=$(echo "$row" | cut -f2); H=$(echo "$row" | cut -f4)
if [ "$H" = "-" ] || [ -z "$H" ]; then SET=human; else SET=human+$(echo "$H" | tr ';' '+'); fi
REF=$HOSTREFS/sets/$SET.fa
W=$ROOT/$ENV/$S; P=$W/$S
echo "start $(date) host $(hostname) cpus $T sample $S host set $SET"
[ -e $W/dehost.done ] && { echo "already done"; exit 0; }
[ -e $W/fetch.done ] || { echo "reads not fetched ($W/fetch.done missing)"; exit 1; }
[ -s $REF.fai ] || { echo "host set missing: $REF"; exit 1; }

# subsample_gb of samples.tsv (shuai 2026-11-11, the two deepest samples): a random fraction of the raw reads
# (seqkit sample -p, seed 11) so that about SUB Gb remain; the full file stays as <s>.hifi.full.fastq.gz.
SUB=$(echo "$row" | cut -f7)
if [ -n "$SUB" ] && [ "$SUB" != "-" ] && [ ! -e $W/subsample.done ]; then
  [ -s $P.hifi.full.fastq.gz ] || mv $P.hifi.fastq.gz $P.hifi.full.fastq.gz
  FRAC=$(awk -F'\t' -v g=$SUB 'NR==2{f=g*1e9/$5; if(f>1) f=1; printf "%.6f", f}' $P.hifi.stats.tsv)
  seqkit sample -p $FRAC -s 11 -j $T $P.hifi.full.fastq.gz -o $P.hifi.fastq.gz || { echo "subsample FAILED"; exit 1; }
  mv $P.hifi.stats.tsv $P.hifi.full.stats.tsv
  seqkit stats -T -j $T $P.hifi.fastq.gz > $P.hifi.stats.tsv
  echo "subsampled to fraction $FRAC: $(awk -F'\t' 'NR==2{printf "%d reads, %.1f Gb", $4, $5/1e9}' $P.hifi.stats.tsv) of $(awk -F'\t' 'NR==2{printf "%d reads, %.1f Gb", $4, $5/1e9}' $P.hifi.full.stats.tsv)"
  touch $W/subsample.done
fi

# rule trim_reads_bbduk
/shared/software/bbmap/39.01/bbduk.sh in=$P.hifi.fastq.gz out=$P.hifi.qc.fq.gz minavgquality=20 qtrim=rl trimq=20 \
  threads=$T overwrite=t || { echo "bbduk FAILED"; exit 1; }

# rule remove_host
minimap2 -t $T -ax map-hifi $REF $P.hifi.qc.fq.gz | samtools view -b -T $REF -F 4 | sambam > $P.minimap2.human.sort.bam
[ "${PIPESTATUS[0]}" -eq 0 ] && [ -s $P.minimap2.human.sort.bam ] || { echo "minimap2 / samtools FAILED"; exit 1; }
# The one departure from MODIFI's remove_host, and it is a bug fix (found 2026-11-11): MODIFI writes the list of
# host-mapped read names to <prefix>-human-mapped-reads.fastq, and filterbyname.sh parses a names file with a .fastq
# extension as FASTQ, finds no names in a plain list and removes NOTHING (same list as names.txt: 3 of 10,000 reads
# removed; as names.fastq: 0). Every run2 <s>.hifi.qc.HR.fq.gz is byte-for-byte the size of its <s>.hifi.qc.fq.gz.
# The list is a .txt here, and the number of reads removed is checked against the list.
NAMES=$P.host-mapped-reads.txt
samtools view $P.minimap2.human.sort.bam | cut -f 1 | sort | uniq > $NAMES
filterbyname.sh in=$P.hifi.qc.fq.gz out=$P.hifi.qc.HR.fq.gz names=$NAMES include=f overwrite=t \
  || { echo "filterbyname FAILED"; exit 1; }

# bookkeeping: reads and bases at each step, removed reads per host key (primary alignments, name prefix <key>|)
seqkit stats -T -j $T $P.hifi.fastq.gz $P.hifi.qc.fq.gz $P.hifi.qc.HR.fq.gz > $P.dehost.stats.tsv
{ printf "sample\thost_set\tstep\treads\tbases\n"
  awk -F'\t' -v s=$S -v h=$SET 'NR>1{n=split($1,a,"/"); f=a[n]; step=(f ~ /qc\.HR/)?"host_removed":(f ~ /\.qc\./)?"qc":"raw"; print s"\t"h"\t"step"\t"$4"\t"$5}' $P.dehost.stats.tsv
  samtools view -F 0x900 $P.minimap2.human.sort.bam | awk -F'\t' -v s=$S -v h=$SET '{split($3,a,"|"); n[a[1]]++; b[a[1]]+=length($10)} END{for(k in n) print s"\t"h"\tremoved:"k"\t"n[k]"\t"b[k]}'
} > $W/dehost.tsv
cat $W/dehost.tsv
QCN=$(awk -F'\t' '$3=="qc"{print $4}' $W/dehost.tsv); HRN=$(awk -F'\t' '$3=="host_removed"{print $4}' $W/dehost.tsv); NN=$(wc -l < $NAMES)
[ $((QCN - HRN)) -eq $NN ] || { echo "HOST REMOVAL INCOMPLETE: $NN host-mapped names, $((QCN - HRN)) reads removed"; exit 1; }
echo "host reads removed: $NN of $QCN"
rm -f $P.minimap2.human.sort.bam $P.hifi.qc.fq.gz     # the BAM is temp() in MODIFI; the qc file is implied by raw + HR
touch $W/dehost.done
echo "done $(date)"
