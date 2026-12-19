#!/usr/bin/env python3
"""Refinement (AncientMode). JoinSequences.py <pieces.fa> <set.bed> <copies.fa>: the sequence of every sequence of a set. pieces.fa: the pieces of the
sequences as they are in the genome (plus strand), named q<line of the set>_<piece>, in genome order. The pieces of
a sequence are joined in genome order; a sequence on the minus strand is then reverse complemented as a whole."""
import sys
pf, bed, out = sys.argv[1:4]
strand = [l.rstrip("\n").split("\t")[5] for l in open(bed)]
comp = str.maketrans("ACGTUNacgtunRYKMSWBDHVrykmswbdhv", "TGCAANtgcaanYRMKSWVHDByrmkswvhdb")
seqs, k = {}, None
for l in open(pf):
    if l[0] == ">": k = int(l[1:].split()[0][1:].split("_")[0]); seqs.setdefault(k, [])
    elif l.strip(): seqs[k].append(l.strip())
with open(out, "w") as o:
    for i in sorted(seqs):
        s = "".join(seqs[i])
        if strand[i - 1] == "-": s = s.translate(comp)[::-1]
        o.write(f">q{i}\n{s}\n")
