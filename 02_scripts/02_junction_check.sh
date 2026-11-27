#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."

for X in A B C; do
  D=03_analysis/02_seed/$X; mkdir -p $D
  echo "##### isolate $X"
  seqkit seq -m 1800 -M 2300 01_data/isolate_$X.fastq > $D/${X}_cand.fastq
  ID=$(seqkit fx2tab -n -l -q $D/${X}_cand.fastq | sort -k3,3nr | head -1 | cut -f1)
  echo "seed: $ID"
  seqkit grep -p "$ID" $D/${X}_cand.fastq | seqkit fq2fa > $D/${X}_seed.fa
  seqkit stats $D/${X}_seed.fa
  minimap2 -ax map-ont $D/${X}_seed.fa 01_data/isolate_$X.fastq 2>/dev/null \
    | samtools sort -o $D/${X}_vs_seed.bam
  samtools index $D/${X}_vs_seed.bam
  samtools flagstat $D/${X}_vs_seed.bam | grep -E "supplementary|primary mapped"
  samtools view -F 2308 $D/${X}_vs_seed.bam | awk '
  { strand=(and($2,16))?"rev":"fwd"; cigar=$6; len=0
    while (match(cigar,/[0-9]+[MIDNSHP=X]/)) {
      n=substr(cigar,RSTART,RLENGTH-1); op=substr(cigar,RSTART+RLENGTH-1,1)
      if (op ~ /[MDN=X]/) len+=n; cigar=substr(cigar,RSTART+RLENGTH) }
    s[strand" start "int($4/250)*250]++; e[strand" end   "int(($4+len-1)/250)*250]++ }
  END { for (k in s) print k, s[k]; for (k in e) print k, e[k] }' | sort -k1,1 -k2,2 -k3,3n
done

