#!/usr/bin/env python3
"""Refinement (AncientMode): the genome in parts, for the searches of long models (search.nf).

Whole sequences only: a hit that crosses the border of a cut sequence would be lost or change. The sequences go to the
parts longest first, each to the part with the fewest bases so far, and keep the order of the genome inside a part.
Writes <out>/genome.part_<k>of<n>.fa (n is lower than --parts if the genome has fewer sequences) and <out>/genome.Mb,
the size of the whole genome in Mb: the searches of the parts are given it (nhmmer -Z), so that their E-values are
those of a search of the whole genome.

Usage: SplitGenome.py --genome <fasta> --fai <its index> --parts <n> --out <dir>
"""
import argparse, os, sys

ap = argparse.ArgumentParser()
ap.add_argument("--genome", required=True); ap.add_argument("--fai", required=True)
ap.add_argument("--parts", type=int, required=True); ap.add_argument("--out", required=True)
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)

size = {}
for l in open(a.fai):
    x = l.split("\t"); size[x[0]] = int(x[1])
if not size: sys.exit("SplitGenome.py: no sequence in " + a.fai)
n = max(1, min(a.parts, len(size)))
load, part = [0] * n, {}
for name in sorted(size, key=lambda s: -size[s]):
    k = load.index(min(load)); part[name] = k; load[k] += size[name]

out = [open(os.path.join(a.out, f"genome.part_{k + 1}of{n}.fa"), "wb") for k in range(n)]
o, seen = None, 0
with open(a.genome, "rb") as fh:
    for line in fh:
        if line[:1] == b">":
            name = line[1:].split()[0].decode(); seen += 1
            if name not in part: sys.exit(f"SplitGenome.py: sequence {name} is not in {a.fai}")
            o = out[part[name]]
        if o: o.write(line)
for f in out: f.close()
if seen != len(size): sys.exit(f"SplitGenome.py: {seen} sequences in the genome, {len(size)} in its index")
with open(os.path.join(a.out, "genome.Mb"), "w") as o:
    o.write(f"{sum(size.values()) / 1e6:.6f}\n")
print(f"{len(size)} sequences, {sum(load)} bases in {n} parts of {min(load)} to {max(load)} bases")
