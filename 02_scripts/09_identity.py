#!/usr/bin/env python3
"""Pairwise identity from an alignment. Usage: python3 09_identity.py aln.fa"""
import sys, itertools
names, seqs = [], []
for l in open(sys.argv[1]):
    l = l.strip()
    if l.startswith(">"): names.append(l[1:].split()[0]); seqs.append([])
    elif l: seqs[-1].append(l.upper())
seqs = ["".join(s) for s in seqs]
print("pair\taligned_cols\tid_over_aligned_%\tid_over_alnlen_%")
for (i, a), (j, b) in itertools.combinations(enumerate(seqs), 2):
    m = n = 0
    for x, y in zip(a, b):
        if x == "-" or y == "-": continue
        n += 1; m += (x == y)
    print(f"{names[i]}-{names[j]}\t{n}\t{100*m/n:.1f}\t{100*m/len(a):.1f}")
