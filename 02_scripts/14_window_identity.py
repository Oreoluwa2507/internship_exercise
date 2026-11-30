#!/usr/bin/env python3
"""Sliding-window identity of two aligned sequences. Usage: 14_window_identity.py aln.fa NAME1 NAME2 [win] [step]"""
import sys
d, n = {}, None
for l in open(sys.argv[1]):
    l = l.strip()
    if l.startswith(">"): n = l[1:].split()[0]; d[n] = []
    elif l: d[n].append(l.upper())
a, b = "".join(d[sys.argv[2]]), "".join(d[sys.argv[3]])
w = int(sys.argv[4]) if len(sys.argv) > 4 else 100
st = int(sys.argv[5]) if len(sys.argv) > 5 else 100
pos, p = [], 0                     # coordinate in sequence 1 for each column
for x in a:
    if x != "-": p += 1
    pos.append(p)
print("seq1_pos\tidentity_%\tcompared_cols")
for i in range(0, len(a) - w + 1, st):
    m = c = 0
    for x, y in zip(a[i:i+w], b[i:i+w]):
        if x == "-" or y == "-": continue
        c += 1; m += (x == y)
    if c: print(f"{pos[i]}\t{100*m/c:.0f}\t{c}")
