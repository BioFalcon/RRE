#!/usr/bin/env python3
"""Refinement (AncientMode), final competition: which models are kept.

After the last round the genome is searched once more with the model of every repeat (--tables). Eligible hits as in
every round (EligibleHits.py, written to ./eligible). The competition (AssignHits.py) is run on the models still in; a
model that won fewer than --minWon joined sequences is dropped, and the competition is repeated without the dropped
models (their copies go to the models left) until no model drops. No set is changed and no model is built.
Every pass has its own folder ./pass<k>. Writes final.tsv (every model: the numbers of its last pass, its status and
that pass), final_kept.txt, final_passes.tsv (pass, models, dropped) and final_won.tsv (the joined sequences every
kept model won in the last pass, with their place in the genome: the copies of the final models).

Usage: FinalCompetition.py --tables <dir> --joined <dir> --round <n> [--minWon 10] [--inside 0.5] [--contain 0.5]
                           [--maxE 1e-5] [--minLen 50]
"""
import argparse, os, subprocess, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)
from JoinLib import won_joined, write_won, table, models_of

ap = argparse.ArgumentParser()
ap.add_argument("--tables", required=True); ap.add_argument("--joined", required=True); ap.add_argument("--round", type=int, required=True)
ap.add_argument("--minWon", type=int, default=10); ap.add_argument("--inside", type=float, default=0.5)
ap.add_argument("--contain", type=float, default=0.5)
ap.add_argument("--maxE", type=float, default=1e-5); ap.add_argument("--minLen", type=int, default=50)
a = ap.parse_args()
top = os.getcwd()
subprocess.run([sys.executable, os.path.join(here, "EligibleHits.py"), "--tables", a.tables, "--joined", a.joined, "--out", "eligible",
                "--inside", str(a.inside), "--maxE", str(a.maxE), "--minLen", str(a.minLen)], check=True)
elig = table("eligible.tsv")
models = models_of(a.joined, ".bed"); alive = list(models); last = {}; k = 0; held = {}
head = ("model\tgenome_hits\teligible_hits\thits_won\tbits_won\tjoined_sequences\tjoined_sequences_hit\tjoined_sequences_won\t"
        "won_with_hits_lost_too\tbases_won\tmain_winner\tlost_to_main_winner\tstatus\tpass")
with open("final_passes.tsv", "w") as fp:
    fp.write("pass\tmodels\tdropped\n")
    while alive:
        k += 1; D = os.path.join(top, f"pass{k}"); os.makedirs(os.path.join(D, "tables"), exist_ok=True)
        for n in alive:
            os.symlink(os.path.join(top, "eligible", n + ".tbl.gz"), os.path.join(D, "tables", n + ".tbl.gz"))
        with open(os.path.join(D, "assign.log"), "w") as log:
            subprocess.run([sys.executable, os.path.join(here, "AssignHits.py"), "--tables", "tables", "--round", str(a.round),
                            "--max-e", str(a.maxE), "--min-len", str(a.minLen), "--contain", str(a.contain), "--min-hits", "1",
                            "--score", "perModelPosition"], check=True, cwd=D, stdout=log)
        comp = table(os.path.join(D, f"competition_r{a.round}.tsv")); keep = []
        for n in alive:
            pieces = {}
            joined, won, hit = won_joined(os.path.join(a.joined, n + ".bed"), os.path.join(D, "hits", n + ".hits.bed"),
                                          os.path.join(D, "tables", n + ".tbl.gz"), pieces)
            c = comp.get(n, {}); g = elig.get(n, {}); ok = len(won) >= a.minWon; held[n] = (joined, won, pieces)
            if ok: keep.append(n)
            last[n] = "\t".join(map(str, [n, g.get("hits", 0), g.get("eligible_hits", 0), c.get("hits_won", 0), c.get("bits_won", 0), len(joined),
                                          len(hit), len(won), sum(1 for j, w in won.items() if hit.get(j, 0) > w),
                                          sum(int(joined[j][11]) for j in won), c.get("main_winner", ""), c.get("lost_to_main_winner", 0),
                                          "kept" if ok else "dropped", k]))
        fp.write(f"{k}\t{len(alive)}\t{len(alive) - len(keep)}\n")
        print(f"final competition, pass {k}: {len(alive)} models, {len(alive) - len(keep)} dropped (fewer than {a.minWon} joined sequences won)")
        if len(keep) == len(alive): break
        alive = keep
with open("final.tsv", "w") as o:
    o.write(head + "\n")
    for n in models: o.write(last[n] + "\n")
open("final_kept.txt", "w").write("".join(n + "\n" for n in alive))
nwon = write_won("final_won.tsv", {n: held[n] for n in alive})          # held: of the last pass a model was in
print(f"final: {len(alive)} of {len(models)} models kept after {k} passes; {nwon} joined sequences won")
