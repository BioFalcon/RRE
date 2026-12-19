#!/usr/bin/env python3
"""Refinement (AncientMode), competition, first part: the hits of every model that go into the competition.

A model can only win sequences its ladder model found (its joined sequences, JoinHits.py): of the genome hits of its
model of this round (<model>.tbl.gz in --tables; E-value <= --maxE, >= --minLen bp) only those with at least --inside
of their bases inside its own joined sequences (same strand) go into the competition.
Writes <out>/<model>.tbl.gz (the lines kept, for AssignHits.py; an empty table for a model without hits or without a
model in this round) and <out>.tsv (model, hits, eligible_hits, joined_sequences_hit).

Usage: EligibleHits.py --tables <dir> --joined <dir> --out <dir> [--inside 0.5] [--maxE 1e-5] [--minLen 50]
"""
import argparse, gzip, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from JoinLib import read_hits, load_joined, overlaps, models_of

ap = argparse.ArgumentParser()
ap.add_argument("--tables", required=True); ap.add_argument("--joined", required=True); ap.add_argument("--out", required=True)
ap.add_argument("--inside", type=float, default=0.5)
ap.add_argument("--maxE", type=float, default=1e-5); ap.add_argument("--minLen", type=int, default=50)
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
with open(a.out.rstrip("/") + ".tsv", "w") as t:
    t.write("model\thits\teligible_hits\tjoined_sequences_hit\n")
    for n in models_of(a.joined, ".bed"):
        joined, idx, starts = load_joined(os.path.join(a.joined, n + ".bed"))
        tot = el = 0; hit = set()
        with gzip.open(os.path.join(a.out, n + ".tbl.gz"), "wt") as o:
            for line, c, st, s, e, *_ in read_hits(os.path.join(a.tables, n + ".tbl.gz"), a.maxE, a.minLen):
                tot += 1
                ov = overlaps(idx, starts, c, st, s, e)
                if ov and sum(ov.values()) >= a.inside * (e - s):
                    el += 1; hit.add(max(ov, key=ov.get)); o.write(line)
        t.write(f"{n}\t{tot}\t{el}\t{len(hit)}\n")
