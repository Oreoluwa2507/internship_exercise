#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
X=${1:?usage: $0 ISOLATE_LETTER BACKBONE_READ_ID}
ID=${2:?usage: $0 ISOLATE_LETTER BACKBONE_READ_ID}
D=03_analysis/03_backbone/$X/$ID; mkdir -p "$D"
READS=01_data/isolate_$X.fastq

seqkit grep -p "$ID" "$READS" | seqkit fq2fa | seqkit replace -p "^" -r "backbone_" > "$D/round0.fa"
echo "round 0 length: $(seqkit stats -T "$D/round0.fa" | awk 'NR==2{print $5}')"

for r in 1 2 3; do
  prev="$D/round$((r-1)).fa"
  minimap2 -ax map-ont "$prev" "$READS" 2>/dev/null > "$D/r$r.sam"
  racon -t 4 "$READS" "$D/r$r.sam" "$prev" > "$D/round$r.fa" 2> "$D/racon$r.log"
  echo "round $r length: $(seqkit stats -T "$D/round$r.fa" | awk 'NR==2{print $5}')"
done
