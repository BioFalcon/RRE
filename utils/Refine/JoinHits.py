#!/usr/bin/env python3
"""Refinement (AncientMode), joined sequences: the genome copies of every ladder model, each as one sequence.

The genome was searched with the ladder model of every repeat (the model of its seed and extension rounds merged;
<model>.tbl.gz in --tables; hits with E-value <= --maxE and >= --minLen bp; coordinates = envelope). A copy of a
long or old repeat is usually found as several hits. Hits of ONE model on the same contig and strand are joined into
one sequence when
  - the next hit starts within --gap bp of the end of the hits so far, and
  - it continues along the ladder after the hit before it: its first ladder position is not more than --slack
    positions before the last ladder position of that hit (for hits on the minus strand the other way round).
A hit that does not continue along the ladder starts a new joined sequence, so joined sequences of one model can
overlap. The sequence of a joined sequence is its hits in genome order without the bases between them (overlapping
hits count once), reverse complemented for the minus strand (done when the sequence is extracted, BuildModel.sh).
Safety limit: hits whose joined length would be over --maxLength x the ladder length (0: no limit) are not joined;
each of them (overlapping hits together) stays a sequence of its own.

Writes <out>/<model>.bed: contig, start, end, name (contig:start-end and strand), hits, strand, pieces (start-end,
comma separated, genome order), bit score sum, first and last ladder position hit, colinear (1: the hits follow each
other along the ladder as along the genome), joined length, from hits over the length limit (0/1).
And <out>.tsv, one line per model.

Usage: JoinHits.py --tables <dir> --ladders <dir with <model>.hmm> --out <dir> [--gap 1000] [--slack 20]
                   [--maxLength 3] [--maxE 1e-5] [--minLen 50]
"""
import argparse, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from JoinLib import read_hits, models_of

ap = argparse.ArgumentParser()
ap.add_argument("--tables", required=True); ap.add_argument("--ladders", required=True); ap.add_argument("--out", required=True)
ap.add_argument("--gap", type=int, default=1000); ap.add_argument("--slack", type=int, default=20)
ap.add_argument("--maxLength", type=float, default=3)
ap.add_argument("--maxE", type=float, default=1e-5); ap.add_argument("--minLen", type=int, default=50)
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)

def med(v):
    v = sorted(v); return v[len(v) // 2] if v else 0

def emit(o, c, st, hits, split):
    """one joined sequence from its hits (start, end, bits, model from, model to), sorted by start"""
    pieces = []
    for s, e, *_ in hits:
        if pieces and s <= pieces[-1][1]: pieces[-1][1] = max(pieces[-1][1], e)
        else: pieces.append([s, e])
    order = hits if st == "+" else hits[::-1]
    col = int(all(y[3] > x[3] - a.slack and y[4] > x[4] - a.slack for x, y in zip(order, order[1:])))
    ln = sum(e - s for s, e in pieces); s0, e0 = pieces[0][0], pieces[-1][1]
    o.write(f"{c}\t{s0}\t{e0}\t{c}:{s0}-{e0}{st}\t{len(hits)}\t{st}\t{','.join(f'{s}-{e}' for s, e in pieces)}\t{sum(h[2] for h in hits):.1f}\t"
            f"{min(h[3] for h in hits)}\t{max(h[4] for h in hits)}\t{col}\t{ln}\t{split}\n")
    return len(hits), ln, col

with open(a.out.rstrip("/") + ".tsv", "w") as t:
    t.write("model\tladder_columns\tladder_hits\tjoined_sequences\tof_one_hit\tof_several_hits\tmost_hits_in_one\tmedian_length\tlongest\t"
            "longer_than_1.2x_ladder\tnot_colinear\tover_the_length_limit\tsequences_from_those\tbases\n")
    for n in models_of(a.ladders, ".hmm"):
        L = next(int(l.split()[1]) for l in open(os.path.join(a.ladders, n + ".hmm")) if l.startswith("LENG"))
        hits = {}
        for _, c, st, s, e, bits, hf, ht in read_hits(os.path.join(a.tables, n + ".tbl.gz"), a.maxE, a.minLen):
            k = (c, st, s, e)
            if k not in hits or bits > hits[k][0]: hits[k] = (bits, hf, ht)
        H = sorted((c, st, s, e, v[0], v[1], v[2]) for (c, st, s, e), v in hits.items())
        groups = []                           # [contig, strand, end of the hits so far, hits]
        for c, st, s, e, bits, hf, ht in H:
            g = groups[-1] if groups else None
            ok = bool(g) and g[0] == c and g[1] == st and s - g[2] <= a.gap
            if ok:                            # along the ladder, x comes before y when the two hits are parts of one copy
                x, y = ((g[3][-1][3], g[3][-1][4]), (hf, ht)) if st == "+" else ((hf, ht), (g[3][-1][3], g[3][-1][4]))
                ok = y[0] >= x[1] - a.slack
            if ok: g[3].append((s, e, bits, hf, ht)); g[2] = max(g[2], e)
            else: groups.append([c, st, e, [(s, e, bits, hf, ht)]])
        res = []; over = fromover = 0
        with open(os.path.join(a.out, n + ".bed"), "w") as o:
            for c, st, _, hh in groups:
                pieces = []                   # hits that overlap each other stay together
                for h in hh:
                    if pieces and h[0] <= pieces[-1][0]: pieces[-1][1].append(h); pieces[-1][0] = max(pieces[-1][0], h[1])
                    else: pieces.append([h[1], [h]])
                ln = sum(max(x[1] for x in p[1]) - min(x[0] for x in p[1]) for p in pieces)
                if a.maxLength and len(pieces) > 1 and ln > a.maxLength * L:
                    over += 1; fromover += len(pieces)
                    for p in pieces: res.append(emit(o, c, st, p[1], 1))
                else: res.append(emit(o, c, st, hh, 0))
        t.write(f"{n}\t{L}\t{len(H)}\t{len(res)}\t{sum(1 for r in res if r[0] == 1)}\t{sum(1 for r in res if r[0] > 1)}\t{max((r[0] for r in res), default=0)}\t"
                f"{med([r[1] for r in res])}\t{max((r[1] for r in res), default=0)}\t{sum(1 for r in res if r[1] > 1.2 * L)}\t{sum(1 for r in res if not r[2])}\t"
                f"{over}\t{fromover}\t{sum(r[1] for r in res)}\n")
