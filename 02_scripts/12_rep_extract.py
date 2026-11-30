#!/usr/bin/env python3
"""Join Rep exons (minus strand, doubled genome), translate. Usage: 12_rep_extract.py ISO e2_start e2_end e1_start e1_end"""
import sys
b="TCAG"; aa="FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
code={x+y+z:aa[i] for i,(x,y,z) in enumerate((x,y,z) for x in b for y in b for z in b)}
iso=sys.argv[1]; a,b2,c,d=map(int,sys.argv[2:6])
s="".join(l.strip() for l in open(f"03_analysis/08_rep/{iso}_x2.fa") if not l.startswith(">")).upper()
cds=s[a-1:b2]+s[c-1:d]                      # exon 2 then exon 1 in genome order
cds=cds.translate(str.maketrans("ACGT","TGCA"))[::-1]
p="".join(code.get(cds[i:i+3],"X") for i in range(0,len(cds)-2,3))
print(f">{iso}_Rep|{len(cds)}nt|{p.count('*')}stops\n{p}")
