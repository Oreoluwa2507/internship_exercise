#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
for X in A B C; do
  echo "##### isolate $X: reads >=1900 bp in 20-bp bins"
  seqkit fx2tab -n -l 01_data/isolate_$X.fastq 2>/dev/null \
    | awk '$2>=1900 {b=int($2/20)*20; c[b]++} END {for (b in c) print b, c[b]}' | sort -n
  echo "--- 10 longest reads"
  seqkit fx2tab -n -l 01_data/isolate_$X.fastq 2>/dev/null | sort -k2,2nr | awk "NR<=10"
done

