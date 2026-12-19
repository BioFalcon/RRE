#!/usr/bin/env python3
"""Refinement (AncientMode). PrepColumns.py <hmmalign Pfam stockholm> <rows.fa> <colmap.txt>
The alignment of the sequences of a set to the ladder model (hmmalign --trim), as HandRF.py reads it: rows in upper
case, every gap as '-', columns without a residue dropped, rows without a residue dropped. colmap.txt: for every column
left, the ladder position it is (1-based match column of the ladder model) or 0 for an insert column.
Prints the number of rows written."""
import sys, operator
stk, rows_fa, colmap = sys.argv[1:4]
rows, order, rf = {}, [], ""
for l in open(stk):
    if l.startswith("#=GC RF"): rf += l.split()[2]
    elif l.strip() and not l.startswith(("#", "//")):
        k, s = l.split()[:2]
        if k not in rows: rows[k] = []; order.append(k)
        rows[k].append(s)
sel = [(k, "".join(rows[k]).upper().replace(".", "-")) for k in order]
sel = [(k, s) for k, s in sel if s.strip("-")]
if not sel or len(rf) != len(sel[0][1]): sys.exit("no alignment, or it does not match its #=GC RF line")
W = len(rf)
pos, lad = 0, []
for j in range(W):
    if rf[j] != ".": pos += 1
    lad.append(pos if rf[j] != "." else 0)
tab = bytearray([1]) * 256; tab[ord("-")] = 0; acc = 0          # columns with a base in any row
for _, s in sel: acc |= int.from_bytes(s.encode().translate(bytes(tab)), "big")
has = acc.to_bytes(W, "big")
cols = [j for j in range(W) if has[j]]
pick = (lambda s: s) if len(cols) == W else (lambda s: s[cols[0]]) if len(cols) == 1 else (lambda s, g=operator.itemgetter(*cols): "".join(g(s)))
with open(rows_fa, "w") as o:
    for k, s in sel: o.write(">" + k + "\n" + pick(s) + "\n")
open(colmap, "w").write(" ".join(str(lad[j]) for j in cols) + "\n")
print(len(sel))
