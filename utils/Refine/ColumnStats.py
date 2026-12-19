#!/usr/bin/env python3
"""Refinement (AncientMode). ColumnStats.py <name> <round> <rows.fa> <colmap.txt> <HandRF prefix> <ladder length>
                                           <sequences in the set> <consensus.fa> <names.tsv>
Where the match columns of the new model lie on the ladder, and the alignment files of the model. HandRF.py writes a
contiguous slice of the input columns; the slice is found by matching its rows to the input rows.
Rewrites <prefix>.aln.fa and <prefix>.stk with the names of the sequences (names.tsv: row name, sequence name), writes
<prefix>.RFclean.aln.fa (match columns only) and prints one line:
  model, round, sequences_in_set, sequences_aligned, sequences_in_model, model_columns, ladder_columns, ladder_covered,
  share_covered, first_ladder_position, last_ladder_position, columns_not_in_ladder, covered_runs,
  depth (mean bases per match column in 50 bins of the ladder), ladder_positions (of every match column, 0: an insert
  column of the ladder; runs as from-to), consensus (one base per match column)"""
import sys
name, rnd, rows_fa, colmap, pre, L, nset, cons_fa, names_tsv = sys.argv[1:10]; L = int(L)
def fasta(p):
    d, k = {}, None
    for l in open(p):
        l = l.rstrip("\n")
        if l.startswith(">"): k = l[1:].split()[0]; d[k] = ""
        elif l: d[k] += l
    return d
inp, out = fasta(rows_fa), fasta(pre + ".aln.fa")
lad = [int(x) for x in open(colmap).read().split()]
rf = ""
for l in open(pre + ".stk"):
    if l.startswith("#=GC RF"): rf += l.split()[-1]
W = len(rf)
k0 = max(out, key=lambda k: len(out[k].strip("-")))
cands = []; i = inp[k0].find(out[k0])
while i >= 0: cands.append(i); i = inp[k0].find(out[k0], i + 1)
off = [c for c in cands if all(inp[k][c:c + W] == s for k, s in out.items())]
if len(off) != 1: sys.exit(f"{name}: the slice of the alignment could not be placed ({len(off)} positions fit)")
c0 = off[0]
match = [j for j in range(W) if rf[j] not in ".-_~"]
pos = [lad[c0 + j] for j in match]
cov = sorted({p for p in pos if p > 0}); runs = []
for p in cov:
    if runs and p == runs[-1][1] + 1: runs[-1][1] = p
    else: runs.append([p, p])
sup = [l.split("\t") for l in open(pre + ".support.tsv")][1:]
tot, cnt = [0] * 50, [0] * 50
for j in match:
    if lad[c0 + j] > 0:
        b = min(49, (lad[c0 + j] - 1) * 50 // L); tot[b] += int(sup[j][3]); cnt[b] += 1
depth = ",".join(str(round(t / c)) if c else "0" for t, c in zip(tot, cnt))
# ladder positions of the match columns, compact: runs of consecutive positions as from-to, runs of insert columns as 0xN
comp = []; j = 0
while j < len(pos):
    k = j
    if pos[j] == 0:
        while k + 1 < len(pos) and pos[k + 1] == 0: k += 1
        comp.append("0" if k == j else f"0x{k - j + 1}")
    else:
        while k + 1 < len(pos) and pos[k + 1] == pos[k] + 1: k += 1
        comp.append(str(pos[j]) if k == j else f"{pos[j]}-{pos[k]}")
    j = k + 1
cons = "".join(l.strip() for l in open(cons_fa) if not l.startswith(">")).upper()
# the alignment files with the names of the sequences
real = dict(l.rstrip("\n").split("\t")[:2] for l in open(names_tsv))
inmodel = 0
with open(pre + ".aln.fa", "w") as o, open(pre + ".RFclean.aln.fa", "w") as m:
    for k, s in out.items():
        o.write(">" + real.get(k, k) + "\n" + s + "\n")
        row = "".join(s[j] for j in match)
        if row.strip("-"): inmodel += 1; m.write(">" + real.get(k, k) + "\n" + row + "\n")
width = max(len(real.get(k, k)) for k in out) + 1; width = max(width, 8)
with open(pre + ".stk", "w") as o:
    o.write("# STOCKHOLM 1.0\n#=GF ID " + name + "\n\n")
    for k, s in out.items(): o.write(real.get(k, k).ljust(width) + s + "\n")
    o.write("#=GC RF".ljust(width) + rf + "\n//\n")
print("\t".join(map(str, [name, rnd, nset, len(inp), inmodel, len(pos), L, len(cov), f"{len(cov) / L:.4f}", cov[0] if cov else 0, cov[-1] if cov else 0,
                          sum(1 for p in pos if p == 0), ",".join(f"{a}-{b}" for a, b in runs), depth, ",".join(comp), cons])))
