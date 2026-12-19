#!/usr/bin/env python3
"""Refinement (AncientMode), competition, last part: the sequences every model is built from in the next round.

A hit the model won in the competition (--hits/<model>.hits.bed, AssignHits.py) lies in one of its joined sequences
(--joined/<model>.bed); that whole joined sequence is won. The set of the next round is the joined sequences won in
THIS round and nothing else: no seed sequences, and nothing carried over from earlier rounds. A model that won fewer
than --minWon joined sequences goes back to its own seed sequences (--seeds/<model>.fa).
Writes <out>/<model>.bed (contig, start, end, name, source, strand, pieces) or, for a model back on its seeds,
<out>/<model>.fa (a copy of its seed sequences), and --table, one line per model:
  sequences_in_set, set_was_seeds   the set its model of this round was built from
  genome_hits, eligible_hits        hits of that model, and those inside its own joined sequences (EligibleHits.py)
  hits_won, bits_won                of the eligible hits, in the competition
  joined_sequences, joined_sequences_hit, joined_sequences_won
  won_with_hits_lost_too            joined sequences won in which another model won some hit as well
  won_and_in_set, in_set_not_won, won_not_in_set   against the set of this round (joined sequences only)
  bases_won, back_to_seeds, main_winner, lost_to_main_winner

Usage: NextSets.py --round <n> --joined <dir> --hits <dir> --eligible <dir> --before <dir> --seeds <dir>
                   --competition <competition_r<n>.tsv> --minWon 10 --out <dir> --table <file>
"""
import argparse, os, shutil, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from JoinLib import won_joined, table, models_of

ap = argparse.ArgumentParser()
ap.add_argument("--round", type=int, required=True)
for o in ("joined", "hits", "eligible", "before", "seeds", "competition", "out", "table"):
    ap.add_argument("--" + o, required=True)
ap.add_argument("--minWon", type=int, default=10)
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
comp = table(a.competition); elig = table(a.eligible.rstrip("/") + ".tsv")
with open(a.table, "w") as t:
    t.write("model\tround\tsequences_in_set\tset_was_seeds\tgenome_hits\teligible_hits\thits_won\tbits_won\tjoined_sequences\tjoined_sequences_hit\t"
            "joined_sequences_won\twon_with_hits_lost_too\twon_and_in_set\tin_set_not_won\twon_not_in_set\tbases_won\tback_to_seeds\tmain_winner\tlost_to_main_winner\n")
    for n in models_of(a.joined, ".bed"):
        joined, won, hit = won_joined(os.path.join(a.joined, n + ".bed"), os.path.join(a.hits, n + ".hits.bed"),
                                      os.path.join(a.eligible, n + ".tbl.gz"))
        byname = {c[3]: i for i, c in enumerate(joined)}
        old_bed = os.path.join(a.before, n + ".bed"); old_fa = os.path.join(a.before, n + ".fa")
        if os.path.exists(old_bed):
            names = [l.split("\t")[3] for l in open(old_bed) if l.strip()]
            held = {byname[x] for x in names if x in byname}; nold = len(names); was_seeds = 0
        else:
            held = set(); was_seeds = 1
            nold = sum(1 for l in open(old_fa) if l[0] == ">") if os.path.exists(old_fa) else 0
        back = len(won) < a.minWon
        if back:
            if os.path.exists(os.path.join(a.seeds, n + ".fa")):
                shutil.copyfile(os.path.join(a.seeds, n + ".fa"), os.path.join(a.out, n + ".fa"))
        else:
            with open(os.path.join(a.out, n + ".bed"), "w") as o:
                for k in sorted(won):
                    c = joined[k]
                    o.write(f"{c[0]}\t{c[1]}\t{c[2]}\t{c[3]}\tjoined_r{a.round}\t{c[5]}\t{c[6]}\n")
        k = comp.get(n, {}); g = elig.get(n, {})
        t.write("\t".join(map(str, [n, a.round, nold, was_seeds, g.get("hits", 0), g.get("eligible_hits", 0), k.get("hits_won", 0),
                                    k.get("bits_won", 0), len(joined), len(hit), len(won), sum(1 for c, w in won.items() if hit.get(c, 0) > w),
                                    len(set(won) & held), len(held - set(won)), len(set(won) - held), sum(int(joined[c][11]) for c in won),
                                    1 if back else 0, k.get("main_winner", ""), k.get("lost_to_main_winner", 0)])) + "\n")
