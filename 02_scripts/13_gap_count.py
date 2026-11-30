#!/usr/bin/env python3
"""Distance between end-anchor and start-anchor in raw reads. Usage: 13_gap_count.py ISO"""
import sys, collections
iso = sys.argv[1]
A = "".join(l.strip() for l in open("04_results/A_genome.fa") if not l.startswith(">")).upper()
e, s = A[2130:2142], A[20:32]
rc = lambda x: x[::-1].translate(str.maketrans("ACGT", "TGCA"))
c = collections.Counter(); lines = open(f"01_data/isolate_{iso}.fastq").read().split("\n")
for seq in lines[1::4]:
    for q in (seq, rc(seq)):
        i, j = q.find(e), q.find(s)
        if i >= 0 and j > i and j - (i + 12) < 80: c[j - (i + 12)] += 1
print(iso, "reads with both anchors:", sum(c.values()), "| gap sizes:", sorted(c.items()))
