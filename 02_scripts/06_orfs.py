#!/usr/bin/env python3
"""Circular ORF scan. Usage: python3 06_orfs.py MIN_AA genome.fa > orfs.faa"""
import sys
b = "TCAG"
aa = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
code = {x+y+z: aa[i] for i, (x, y, z) in enumerate((x, y, z) for x in b for y in b for z in b)}
comp = str.maketrans("ACGT", "TGCA")

def read_fasta(path):
    name, seq = None, []
    for line in open(path):
        if line.startswith(">"):
            if name: break
            name = line[1:].split()[0]
        else:
            seq.append(line.strip().upper())
    return name, "".join(seq)

def find_orfs(s, min_aa):
    L = len(s); t = s * 3; res = []      # tripled so ORFs can cross the seam
    for f in range(3):
        start = None
        for i in range(f, len(t) - 2, 3):
            c = code.get(t[i:i+3], "X")
            if c == "*":
                if start is not None and L <= start < 2*L and (i - start)//3 >= min_aa:
                    res.append((start - L, i + 3 - L))
                start = None
            elif c == "M" and start is None:
                start = i
    return res

min_aa = int(sys.argv[1]); name, s = read_fasta(sys.argv[2]); L = len(s)
for strand, seq in (("+", s), ("-", s.translate(comp)[::-1])):
    t = seq * 3
    for a, e in find_orfs(seq, min_aa):
        nt = t[L+a : L+e]
        prot = "".join(code.get(nt[i:i+3], "X") for i in range(0, len(nt), 3))[:-1]
        st, en = (a + 1, (e - 1) % L + 1) if strand == "+" else (L - a, L - (e - 1) % L)
        print(f">{name}|{strand}|{st}-{en}|{len(prot)}aa\n{prot}")
