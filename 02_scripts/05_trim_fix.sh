#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
X=${1:?isolate letter}; ID=${2:?backbone read id}; S=${3:?start}; E=${4:?end}
d=03_analysis/03_backbone/$X/$ID
rm -f $d/${X}_draft1.fa* $d/${X}_draft2.fa* 
seqkit subseq -r $S:$E $d/round3.fa 2>/dev/null | seqkit replace -p ".*" -r "${X}_draft1" > $d/${X}_draft1.fa
minimap2 -ax map-ont $d/${X}_draft1.fa 01_data/isolate_$X.fastq 2>/dev/null | samtools sort -o $d/draft1.bam
samtools index $d/draft1.bam
bcftools mpileup -f $d/${X}_draft1.fa -Q 0 -B -d 100000 -L 100000 -Ou $d/draft1.bam 2>/dev/null \
  | bcftools call -mv --ploidy 1 -Ov -o $d/draft1.calls.vcf 2>/dev/null
bcftools view -i 'INDEL=1 && IMF>0.8' -Oz -o $d/draft1.fix.vcf.gz $d/draft1.calls.vcf
bcftools index -f $d/draft1.fix.vcf.gz
bcftools consensus -f $d/${X}_draft1.fa $d/draft1.fix.vcf.gz 2> $d/consensus.log | seqkit replace -p ".*" -r "${X}_draft2" > $d/${X}_draft2.fa
samtools faidx $d/${X}_draft2.fa
echo "draft1: $(seqkit stats -T $d/${X}_draft1.fa | awk 'NR==2{print $5}')  draft2: $(seqkit stats -T $d/${X}_draft2.fa | awk 'NR==2{print $5}')"
grep -v '^#' $d/draft1.calls.vcf | cut -f1-5 | head
minimap2 -ax map-ont $d/${X}_draft2.fa 01_data/isolate_$X.fastq 2>/dev/null | samtools sort -o $d/draft2.bam
samtools index $d/draft2.bam
echo "disagreement positions (empty = good):"
samtools mpileup -aa -f $d/${X}_draft2.fa -Q 0 -d 100000 $d/draft2.bam 2>/dev/null \
  | awk '{b=$5; gsub(/\^.|\$/,"",b); m=gsub(/[.,]/,"",b); n=$4; if(n>50 && m/n<0.5) print $2,$3,n,m/n}' | head
