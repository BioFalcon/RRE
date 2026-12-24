#!/usr/bin/env python3
"""Refinement (AncientMode): one hit table per model, from searches of the whole genome and of its parts.

--tables: <model>.tbl.gz (a search of the whole genome; linked as it is) and <model>.part_<k>of<n>.tbl.gz (one search
per part of the genome, search.nf). The hits of the parts are merged by E-value and score, as nhmmer sorts them; hits on
one contig, which all come from one part, keep their order. Stops if a part of a model is missing.
Writes <out>/<model>.tbl.gz.

Usage: MergeParts.py --tables <dir> --out <dir>
"""
import argparse, gzip, heapq, os, re, sys

ap = argparse.ArgumentParser()
ap.add_argument("--tables", required=True); ap.add_argument("--out", required=True)
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)

parts = {}
for f in sorted(os.listdir(a.tables)):
    m = re.match(r"(.+)\.part_(\d+)of(\d+)\.tbl\.gz$", f)
    if m: parts.setdefault(m.group(1), {})[int(m.group(2))] = (f, int(m.group(3)))
    elif f.endswith(".tbl.gz"): os.symlink(os.path.realpath(os.path.join(a.tables, f)), os.path.join(a.out, f))

def hits(path):
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line[0] != "#" and line.strip(): yield line

def rank(line):
    x = line.split()
    return float(x[12]), -float(x[13])

for model, P in parts.items():
    n = next(iter(P.values()))[1]
    if sorted(P) != list(range(1, n + 1)) or any(v[1] != n for v in P.values()) or os.path.lexists(os.path.join(a.out, model + ".tbl.gz")):
        sys.exit(f"MergeParts.py: the searches of {model} are not one per part of the genome: " + ", ".join(v[0] for v in P.values()))
    with gzip.open(os.path.join(a.tables, P[1][0]), "rt") as fh:
        head = [l for _, l in zip(range(2), fh) if l[0] == "#"]          # the two header lines of nhmmer
    with gzip.open(os.path.join(a.out, model + ".tbl.gz"), "wt") as o:
        o.writelines(head)
        o.writelines(heapq.merge(*(hits(os.path.join(a.tables, P[k][0])) for k in sorted(P)), key=rank))
