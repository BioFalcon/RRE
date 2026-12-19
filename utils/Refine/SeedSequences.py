#!/usr/bin/env python3
"""Refinement (AncientMode). SeedSequences.py <seed.stk> <out.fa>: the sequences of a seed alignment (its rows without
the gaps, upper case), the starting set of the repeat's model. Rows without residues are left out."""
import sys
rows, order = {}, []
for l in open(sys.argv[1]):
    if l.strip() and not l.startswith(("#", "//")):
        k, s = l.split()[:2]
        if k not in rows: rows[k] = []; order.append(k)
        rows[k].append(s)
with open(sys.argv[2], "w") as o:
    for k in order:
        s = "".join(rows[k]).replace(".", "").replace("-", "").upper()
        if s: o.write(">" + k + "\n" + s + "\n")
