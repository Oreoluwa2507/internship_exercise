#!/usr/bin/env bash
cd "$(dirname "$0")/.."
mkdir -p 03_analysis/05_blast
# A: the 299 aa ORF (+ strand) and the 204 aa ORF (- strand, crosses junction)
seqkit seq -m 290 -M 310 03_analysis/04_orfs/A_final.faa > 03_analysis/05_blast/A_orfA.faa
seqkit grep -r -p '\|204aa' 03_analysis/04_orfs/A_final.faa > 03_analysis/05_blast/A_orfB.faa
for q in A_orfA A_orfB; do
  blastp -query 03_analysis/05_blast/$q.faa -db nr -remote -max_target_seqs 10 \
    -outfmt "6 sacc pident length evalue stitle" > 03_analysis/05_blast/$q.tsv 2> 03_analysis/05_blast/$q.err
  echo "$q done $(date -Is)"
done
