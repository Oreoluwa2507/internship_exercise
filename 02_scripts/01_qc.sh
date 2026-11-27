#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."

mkdir -p 03_analysis/01_qc 99_logs
for t in seqkit minimap2 samtools; do
  echo "$t: $($t --version 2>&1 | head -1)" >> 99_logs/tool_versions.txt
done

seqkit stats -a -T 01_data/isolate_*.fastq > 03_analysis/01_qc/read_stats.tsv

for f in 01_data/isolate_*.fastq; do
  echo "== $f"
  seqkit fx2tab -n -l "$f" | awk '{b=int($2/250)*250; c[b]++} END {for (b in c) print b, c[b]}' | sort -n
done > 03_analysis/01_qc/length_histograms.txt

