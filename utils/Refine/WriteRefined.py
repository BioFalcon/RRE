#!/usr/bin/env python3
"""Refinement (AncientMode), last step: the tables of the refinement and the refined model of every repeat.

Usage: WriteRefined.py --rounds <n> --models <dir> --cols <dir> --tables <dir> --hits <dir> --outDir <RRE output dir>
  --models   the model of the last round of every repeat: <Repeat>/<Repeat>.hmm, .Consensus.fa, .stk, .aln.fa,
             .RFclean.aln.fa, .support.tsv (BuildModel.sh)
  --cols     <Repeat>.r<round>.cols.tsv of every model built, all rounds (BuildModel.sh)
  --tables   ladders.tsv, merge.tsv, merge_pairs.tsv, merge_blocked.tsv, rejoin.tsv (LadderRejoin.py), joined.tsv, sets_r<round>.tsv (NextSets.py, the
             competition of each round), final.tsv, final_passes.tsv and final_won.tsv (FinalCompetition.py)
  --hits     <Repeat>.tbl.gz, the final genome search of every model (nhmmer --tblout)

Writes <outDir>/Refinement/:
  the tables above, rejoined/<Repeat>.rejoined.stk and .hmm (the ladder models that were re-joined, in their new order), and
  rounds.tsv         one line per repeat in the loop and round (0 .. <n>; the last one is the final search): the set
                     and the model of the round, the competition of the round (for the last round the final
                     competition), and the change against the round before: consensus_change (share of the ladder
                     positions both models have whose consensus base differs), ladder positions gained and lost
  round_summary.tsv  one line per round, to judge whether the loop settled
  repeats.tsv        one line per repeat of the run: refined, merged into another, dropped, or without a model
  Refined.hmm, Refined.consensus.fa   the refined models of the run
  hits/<Repeat>.tbl.gz                the final genome search of every refined model (all its hits, nhmmer --tblout)
and for every repeat, in <outDir>/WorkDir/<Repeat>/:
  RefinedModel/<Repeat>.hmm, .Consensus.fa, .stk, .aln.fa, .RFclean.aln.fa, .support.tsv, .rounds.tsv
      (repeats kept in the final competition); RefinedModel/Iterations/Iter<n>.match.aln.fa for the curation report
  FinalModel/NOT_REFINED.txt   why a repeat has no refined model (every other repeat)
and last of all <outDir>/Refinement/DONE (repeats of the run, repeats refined, rounds): the results are complete only
when it is there. It is removed first, so a run that stops halfway leaves none.
"""
import argparse, glob, os, re, shutil, statistics, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from JoinLib import table, natural

ap = argparse.ArgumentParser()
ap.add_argument("--rounds", type=int, required=True)
for o in ("models", "cols", "tables", "hits", "outDir"): ap.add_argument("--" + o, required=True)
a = ap.parse_args()
N = a.rounds
R = os.path.join(a.outDir, "Refinement"); os.makedirs(R, exist_ok=True)
DONE = os.path.join(R, "DONE")
if os.path.exists(DONE): os.remove(DONE)
for f in ("ladders.tsv", "ladders.consensus.fa", "merge.tsv", "merge_pairs.tsv", "merge_blocked.tsv", "rejoin.tsv", "joined.tsv", "final.tsv", "final_passes.tsv", "final_won.tsv"):
    if os.path.exists(os.path.join(a.tables, f)): shutil.copyfile(os.path.join(a.tables, f), os.path.join(R, f))
ladders = table(os.path.join(a.tables, "ladders.tsv")); merge = table(os.path.join(a.tables, "merge.tsv"))
# ladder models re-joined before the rounds (LadderRejoin.py): their alignments and models, and their new length
rejoined = {m: r for m, r in (table(os.path.join(a.tables, "rejoin.tsv")) if os.path.exists(os.path.join(a.tables, "rejoin.tsv")) else {}).items()
            if r.get("status") == "ladder re-joined"}
for f in glob.glob(os.path.join(a.tables, "*.rejoined.*")):
    os.makedirs(os.path.join(R, "rejoined"), exist_ok=True); shutil.copyfile(f, os.path.join(R, "rejoined", os.path.basename(f)))
final = table(os.path.join(a.tables, "final.tsv"))
loop = sorted((m for m, v in merge.items() if v["status"] == "kept"), key=natural)

COLS = ["model", "round", "sequences_in_set", "sequences_aligned", "sequences_in_model", "model_columns", "ladder_columns", "ladder_covered",
        "share_covered", "first_ladder_position", "last_ladder_position", "columns_not_in_ladder", "covered_runs", "depth", "ladder_positions",
        "consensus", "build"]
cols = {}                                   # (model, round) -> the line of its build
for f in glob.glob(os.path.join(a.cols, "*.cols.tsv")):
    x = open(f).readline().rstrip("\n").split("\t")
    if len(x) == len(COLS): cols[(x[0], int(x[1]))] = dict(zip(COLS, x))
sets = {r: table(os.path.join(a.tables, f"sets_r{r}.tsv")) for r in range(N)}

def by_ladder(c):
    """{ladder position: consensus base} of a model (insert columns of the ladder left out)"""
    pos = []
    for p in c["ladder_positions"].split(","):
        if not p: continue
        if p.startswith("0x"): pos += [0] * int(p[2:])
        elif "-" in p: lo, hi = p.split("-"); pos += list(range(int(lo), int(hi) + 1))
        else: pos.append(int(p))
    return {p: b for p, b in zip(pos, c["consensus"]) if p > 0}

COMP = ["genome_hits", "eligible_hits", "hits_won", "bits_won", "joined_sequences", "joined_sequences_hit", "joined_sequences_won",
        "won_with_hits_lost_too", "bases_won", "main_winner", "lost_to_main_winner"]
SETC = ["set_was_seeds", "won_and_in_set", "in_set_not_won", "won_not_in_set", "back_to_seeds"]
head = (["model", "round", "set", "sequences_in_set", "sequences_aligned", "sequences_in_model", "model_columns", "ladder_columns", "ladder_covered",
         "share_covered", "first_ladder_position", "last_ladder_position", "columns_not_in_ladder", "build"] + COMP +
        ["won_and_in_set", "in_set_not_won", "won_not_in_set", "share_of_won_in_set", "back_to_seeds_next_round",
         "positions_shared_with_round_before", "consensus_change", "ladder_positions_gained", "ladder_positions_lost", "final_status"])
rows = {}                                   # (model, round) -> dict
for m in loop:
    prev = None
    for r in range(N + 1):
        c = cols.get((m, r)); d = {"model": m, "round": r}
        s = sets[r].get(m, {}) if r < N else final.get(m, {})
        if r == 0: d["set"] = "seeds"
        else:
            b = sets[r - 1].get(m, {}).get("back_to_seeds")
            d["set"] = "seeds" if b == "1" else "joined sequences won in round %d" % (r - 1) if b == "0" else "NA"
        if c:
            for k in head[3:14]: d[k] = c[k]
            cur = by_ladder(c)
            if prev is not None:
                sh = [p for p in cur if p in prev]
                d["positions_shared_with_round_before"] = len(sh)
                d["consensus_change"] = "%.4f" % (sum(1 for p in sh if cur[p] != prev[p]) / len(sh)) if sh else "NA"
                d["ladder_positions_gained"] = sum(1 for p in cur if p not in prev)
                d["ladder_positions_lost"] = sum(1 for p in prev if p not in cur)
            prev = cur
        else:
            d["build"] = "no model"; prev = None
        for k in COMP: d[k] = s.get(k, "NA")
        if r < N:
            for k in ("won_and_in_set", "in_set_not_won", "won_not_in_set"): d[k] = s.get(k, "NA")
            d["back_to_seeds_next_round"] = s.get("back_to_seeds", "NA")
            w = int(s.get("joined_sequences_won", 0) or 0)
            if s.get("set_was_seeds") == "0" and w: d["share_of_won_in_set"] = "%.4f" % (int(s["won_and_in_set"]) / w)
        else:
            d["final_status"] = s.get("status", "NA")
        rows[(m, r)] = d
with open(os.path.join(R, "rounds.tsv"), "w") as o:
    o.write("\t".join(head) + "\n")
    for m in loop:
        for r in range(N + 1): o.write("\t".join(str(rows[(m, r)].get(k, "NA")) for k in head) + "\n")

def num(v):
    try: return float(v)
    except (TypeError, ValueError): return None
def med(v):
    v = [x for x in v if x is not None]; return "%.4f" % statistics.median(v) if v else "NA"
with open(os.path.join(R, "round_summary.tsv"), "w") as o:
    o.write("round\tmodels_in_the_loop\tmodels_built\tmodels_on_seeds\tmodel_columns\tgenome_hits\teligible_hits\thits_won\tjoined_sequences_won\t"
            "models_under_the_minimum\tmedian_share_of_won_in_set\tmedian_consensus_change\tmodels_with_consensus_change_over_0.01\t"
            "median_change_of_model_columns\n")
    for r in range(N + 1):
        D = [rows[(m, r)] for m in loop]
        tot = lambda k: sum(int(num(d.get(k)) or 0) for d in D)
        under = sum(1 for d in D if d.get("back_to_seeds_next_round") == "1") if r < N else sum(1 for d in D if d.get("final_status") == "dropped")
        dl = [abs(num(rows[(m, r)].get("model_columns")) - num(rows[(m, r - 1)].get("model_columns"))) for m in loop
              if r > 0 and num(rows[(m, r)].get("model_columns")) is not None and num(rows[(m, r - 1)].get("model_columns")) is not None]
        cc = [num(d.get("consensus_change")) for d in D]
        o.write("\t".join(map(str, [r, len(loop), sum(1 for d in D if d.get("build") != "no model"), sum(1 for d in D if d["set"] == "seeds"),
                                    tot("model_columns"), tot("genome_hits"), tot("eligible_hits"), tot("hits_won"), tot("joined_sequences_won"), under,
                                    med([num(d.get("share_of_won_in_set")) for d in D]), med(cc), sum(1 for x in cc if x is not None and x > 0.01),
                                    med(dl) if dl else "NA"])) + "\n")

# every repeat of the run
kept = [m for m in loop if final.get(m, {}).get("status") == "kept" and os.path.exists(os.path.join(a.models, m, m + ".hmm"))]
why = {}
for m in sorted(ladders, key=natural):
    g = merge.get(m, {})
    if m in kept: continue
    if g.get("status") == "merged":
        why[m] = "Merged into %s before the refinement (%s%% identity over %s of this model and %s of %s)" % (g["final_model"] if g["final_model"] == g["merged_into"] else
                 g["merged_into"] + ", which went on into " + g["final_model"], g["identity"], g["covered_self"], g["covered_other"], g["merged_into"])
    elif not os.path.exists(os.path.join(a.models, m, m + ".hmm")): why[m] = "No model could be built in the refinement"
    else: why[m] = "Dropped in the final competition of the refinement: %s joined sequences won" % final.get(m, {}).get("joined_sequences_won", 0)
for m in kept:                              # refined, but the last build failed on its data: say so
    b = cols.get((m, N), {}).get("build", "built")
    if b != "built": why[m] = "The model of the last round could not be built: " + b
with open(os.path.join(R, "repeats.tsv"), "w") as o:
    o.write("repeat\tstatus\tladder_columns\trefined_columns\tjoined_sequences_won\thits_won\tnote\n")
    for m in sorted(ladders, key=natural):
        f = final.get(m, {}); c = cols.get((m, N), {})
        st = "refined" if m in kept else "merged" if merge.get(m, {}).get("status") == "merged" else "dropped" if m in final and c else "no model"
        o.write("\t".join(map(str, [m, st, rejoined[m]["new_columns"] if m in rejoined else ladders[m].get("match_columns_after", "NA"), c.get("model_columns", "NA") if st in ("refined", "dropped") else "NA",
                                    f.get("joined_sequences_won", "NA"), f.get("hits_won", "NA"), why.get(m, "")])) + "\n")
with open(os.path.join(R, "Refined.hmm"), "w") as h, open(os.path.join(R, "Refined.consensus.fa"), "w") as c:
    for m in kept:
        h.write(open(os.path.join(a.models, m, m + ".hmm")).read()); c.write(open(os.path.join(a.models, m, m + ".Consensus.fa")).read())
H = os.path.join(R, "hits")
if os.path.isdir(H): shutil.rmtree(H)
os.makedirs(H)
for m in kept:
    if os.path.exists(os.path.join(a.hits, m + ".tbl.gz")): shutil.copyfile(os.path.join(a.hits, m + ".tbl.gz"), os.path.join(H, m + ".tbl.gz"))

for m in sorted(ladders, key=natural):
    W = os.path.join(a.outDir, "WorkDir", m)
    if not os.path.isdir(os.path.join(W, "FinalModel")): continue
    D = os.path.join(W, "RefinedModel"); note = os.path.join(W, "FinalModel", "NOT_REFINED.txt")
    if os.path.isdir(D): shutil.rmtree(D)
    if os.path.exists(note): os.remove(note)
    if m in kept:
        os.makedirs(os.path.join(D, "Iterations"))
        for f in glob.glob(os.path.join(a.models, m, m + ".*")):
            if not f.endswith(".cols.tsv"): shutil.copyfile(f, os.path.join(D, os.path.basename(f)))
        os.symlink(os.path.join("..", m + ".RFclean.aln.fa"), os.path.join(D, "Iterations", "Iter%02d.match.aln.fa" % max(N, 1)))
        with open(os.path.join(D, m + ".rounds.tsv"), "w") as o:
            o.write("\t".join(head) + "\n")
            for r in range(N + 1): o.write("\t".join(str(rows[(m, r)].get(k, "NA")) for k in head) + "\n")
    else:
        open(note, "w").write(why[m] + "; the final model is not refined\n")
# the marker of a complete result, written last: every refined repeat must have its model and its final search
missing = [m for m in kept if not os.path.exists(os.path.join(a.outDir, "WorkDir", m, "RefinedModel", m + ".hmm"))
           or not os.path.exists(os.path.join(H, m + ".tbl.gz"))]
if missing: sys.exit("ERROR: no refined model or final search written for " + ", ".join(missing[:10]))
with open(DONE + ".tmp", "w") as o:
    o.write("repeats\t%d\nrefined\t%d\nrounds\t%d\n" % (len(ladders), len(kept), N))
os.replace(DONE + ".tmp", DONE)
print(f"{len(kept)} of {len(ladders)} repeats have a refined model ({len(loop)} went into the loop, {len(ladders) - len(loop)} were merged into another)")
