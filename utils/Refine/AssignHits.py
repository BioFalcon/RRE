#!/usr/bin/env python3
"""Refinement (AncientMode), competition (RepeatFalcon's assignHits.py). Competition for genome copies, one round: every genome hit goes to the model that scores best at its locus.

Every model has been searched genome-wide on its own (nhmmer --tblout; <family>.tbl.gz in --tables). Hits: E <=
--max-e, >= --min-len bp; a locus (contig, start, end) counts once per model, with its best score (as bestHits.py).
A model loses a hit when at least --contain of the hit lies inside a hit of another model that scores higher (strand
ignored); the rule of annotateLoci.py, with its own threshold. Hits with the same score both stay, and hits are never
clipped. A model that wins fewer than --min-hits hits is dropped.

The score compared between two hits (--score):
  perModelPosition   the bit score divided by the model positions the alignment spans, |hmm to - hmm from| + 1
                     (default). A long model has no advantage over a short one that fits the copy as well.
  perHitBase         the bit score divided by the length of the hit on the genome (its envelope)
  bits               the bit score itself: a longer hit of a longer model scores more
Only the comparison changes; the filters and the score written to the files are in bits.

Writes:
  hits/<family>.hits.bed       for every model kept: the hits it won, best score first (contig, start, end,
                               contig:start-end, score, strand). The model is rebuilt from all of them (loopFamily.sh)
  competition_r<round>.tsv     per model: family, round, genome_hits (all its hits), hits_won, bits_won (the sum of
                               the bit scores of the hits it won), min_hits, status (kept; dropped: too few hits =
                               fewer than --min-hits of its own; dropped: outcompeted = enough of its own, fewer than
                               --min-hits won), main_winner and lost_to_main_winner (the model that took most of the
                               hits it lost, and how many)
  debug.competition.r<round>.tsv   one line per model dropped (step, family, event, details)
Usage: assignHits.py --tables <dir> --round <n> [--max-e 1e-5] [--min-len 50] [--contain 0.5] [--min-hits 10]
                     [--score perModelPosition|perHitBase|bits]
"""
import argparse, gzip, os, sys
from collections import defaultdict, Counter

ap = argparse.ArgumentParser()
ap.add_argument("--tables", required=True); ap.add_argument("--round", type=int, required=True)
ap.add_argument("--max-e", type=float, default=1e-5); ap.add_argument("--min-len", type=int, default=50)
ap.add_argument("--contain", type=float, default=0.5); ap.add_argument("--min-hits", type=int, default=10)
ap.add_argument("--score", default="perModelPosition", choices=["perModelPosition", "perHitBase", "bits"])
a = ap.parse_args()

def natural(n):
    return [int(p) if p.isdigit() else p for p in n.replace(".", "_").split("_")]
models = sorted((f[:-len(".tbl.gz")] for f in os.listdir(a.tables) if f.endswith(".tbl.gz")), key=natural)
if not models: sys.exit("assignHits.py: no <family>.tbl.gz in " + a.tables)

hits = defaultdict(dict)                     # contig -> {(start, end, model index): (score compared, strand, bit score)}
for fi, fam in enumerate(models):
    with gzip.open(os.path.join(a.tables, fam + ".tbl.gz"), "rt") as fh:
        for line in fh:
            if line[0] == "#" or not line.strip(): continue
            x = line.split()
            if float(x[12]) > a.max_e: continue
            p1, p2 = int(x[8]), int(x[9]); s, t = min(p1, p2) - 1, max(p1, p2)
            if t - s < a.min_len: continue
            d = hits[sys.intern(x[0])]; k = (s, t, fi); bits = float(x[13])
            sc = bits / (abs(int(x[5]) - int(x[4])) + 1) if a.score == "perModelPosition" else \
                 bits / (t - s) if a.score == "perHitBase" else bits
            if k not in d or sc > d[k][0]: d[k] = (sc, x[11], bits)

own, won, lost = Counter(), Counter(), Counter()
wbits = defaultdict(float)                   # model index -> sum of the bit scores of the hits it won
per = defaultdict(list)                      # model index -> the hits it won
for c in sorted(hits):
    H = sorted(((s, t, f, v[0], v[1], v[2]) for (s, t, f), v in hits[c].items()), key=lambda h: (h[0], -h[1]))
    hits[c] = None
    best = [None] * len(H)                   # (score, model) of the best other model's hit holding >= contain of the hit
    active = []                              # indices of the hits that may still overlap the next ones
    for y, (ys, ye, yf, ysc, _, _) in enumerate(H):
        active = [x for x in active if H[x][1] > ys]
        yt = a.contain * (ye - ys)
        for x in active:
            xs, xe, xf, xsc, _, _ = H[x]
            if xf == yf: continue
            ov = min(xe, ye) - ys
            if ov >= yt and (best[y] is None or xsc > best[y][0]): best[y] = (xsc, xf)
            if ov >= a.contain * (xe - xs) and (best[x] is None or ysc > best[x][0]): best[x] = (ysc, yf)
        active.append(y)
    for y, (s, t, f, sc, st, bits) in enumerate(H):
        own[f] += 1
        if best[y] is not None and best[y][0] > sc: lost[(f, best[y][1])] += 1
        else: won[f] += 1; wbits[f] += bits; per[f].append((bits, c, s, t, st))

taken = defaultdict(list)                    # model index -> [(hits lost, to which model)]
for (f, w), n in lost.items(): taken[f].append((n, w))
os.makedirs("hits", exist_ok=True)
kept = 0
with open(f"competition_r{a.round}.tsv", "w") as o, open(f"debug.competition.r{a.round}.tsv", "w") as dbg:
    o.write("family\tround\tgenome_hits\thits_won\tbits_won\tmin_hits\tstatus\tmain_winner\tlost_to_main_winner\n")
    dbg.write("step\tfamily\tevent\tdetails\n")
    for fi, fam in enumerate(models):
        status = "kept" if won[fi] >= a.min_hits else "dropped: too few hits" if own[fi] < a.min_hits else "dropped: outcompeted"
        mw = max(taken[fi], key=lambda t: (t[0], -t[1])) if taken[fi] else None
        winner, n = (models[mw[1]], mw[0]) if mw else ("", 0)
        o.write(f"{fam}\t{a.round}\t{own[fi]}\t{won[fi]}\t{wbits[fi]:.1f}\t{a.min_hits}\t{status}\t{winner}\t{n}\n")
        if status == "kept":
            kept += 1
            with open(os.path.join("hits", fam + ".hits.bed"), "w") as b:
                for sc, c, s, t, strand in sorted(per[fi], key=lambda h: (-h[0], h[1], h[2])):
                    b.write(f"{c}\t{s}\t{t}\t{c}:{s}-{t}\t{sc:.1f}\t{strand}\n")
        else:
            event = "dropped_too_few_genome_hits" if status.endswith("too few hits") else "dropped_outcompeted"
            dbg.write(f"competition\t{fam}\t{event}\tround={a.round}; genome_hits={own[fi]}; hits_won={won[fi]}; "
                      f"min_hits={a.min_hits}; contain={a.contain}; score={a.score}; main_winner={winner or 'NA'}; lost_to_main_winner={n}\n")
print(f"competition round {a.round} (score compared: {a.score}): {len(models)} models, {sum(own.values())} hits, {sum(won.values())} won; "
      f"{kept} models kept, {len(models) - kept} dropped")
