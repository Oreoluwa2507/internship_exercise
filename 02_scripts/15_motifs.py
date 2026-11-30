#!/usr/bin/env python3
import re
def rd(p): return "".join(l.strip() for l in open(p) if not l.startswith(">")).rstrip("*")
seqs = {"A": rd("03_analysis/08_rep/A_Rep.faa"), "C": rd("03_analysis/08_rep/C_Rep.faa")}
for r in open("03_analysis/08_rep/ref_proteins.faa").read().split(">")[1:]:
    h, *s = r.split("\n")
    if "replication" in h: seqs["ref"] = "".join(s)
pats = {"I (LTY)": r"L[TL]Y", "II (HxH)": r"H.H", "III (YxxK)": r"Y..K", "WalkerA (GxxxxGK[ST])": r"G....GK[ST]"}
for n, s in seqs.items():
    print(n, len(s))
    for k, p in pats.items():
        print("  ", k, [(m.start()+1, m.group()) for m in re.finditer(p, s)])
