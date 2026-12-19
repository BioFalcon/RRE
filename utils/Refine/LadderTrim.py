#!/usr/bin/env python3
"""Refinement (AncientMode), edge trim of a ladder model: removes the noisy match columns at both ends of its alignment.
(RepeatFalcon's trimEdges.py.)

Usage: LadderTrim.py --stk <model.stk> --out <prefix> [--threshold 0.5] [--maxFraction 0.5] [--minLength 50]

Reads the model alignment (Stockholm with #=GC RF) and scores every match column:
  information  2 - entropy of its bases (bits), minus the small-sample correction 3 / (2 ln2 n) for n bases
  weight       min(1, bases / (0.5 x the median bases per match column)): columns that few copies reach count less
  score        information x weight
From each end, the prefix whose summed (score - t) is most negative is removed, with t = threshold x the median
information of the model's match columns (so the cut adapts to old, diverged families). A prefix is therefore cut only
if, as a whole, it is below t per column: a few conserved columns inside a noisy stretch do not stop the cut, and a
conserved block reached by only a few copies counts as weak (it is how alignments of copies into their flanks look).
The alignment keeps the columns from the first to the last kept match column; copies left without residues are dropped.
The trim is skipped (the model is written unchanged) when it would remove more than maxFraction of the match columns
or leave fewer than minLength.

Writes <prefix>.stk, <prefix>.aln.fa (all kept columns) and <prefix>.match.aln.fa (match columns only), and prints one
tab-separated line: match_columns, left_trimmed, right_trimmed, match_columns_after, copies, copies_after, status.
"""
import argparse, collections, sys
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("--stk", required=True)
ap.add_argument("--out", required=True)
ap.add_argument("--threshold", type=float, default=0.5, help="cut threshold, x the median information per match column")
ap.add_argument("--maxFraction", type=float, default=0.5, help="skip the trim if it would remove more than this share")
ap.add_argument("--minLength", type=int, default=50, help="skip the trim if it would leave fewer match columns")
ap.add_argument("--debug", help="append a line here whenever a safeguard stops a trim")
ap.add_argument("--step", default="edge_trim", help="step name in the debug lines (edge_trim, seed_trim)")
a = ap.parse_args()

header, seqs, rf, name = [], collections.OrderedDict(), "", None
for line in open(a.stk):
    if line.startswith("#=GC RF"):
        rf += line.split()[-1]
    elif line.startswith("#=GF ID"):
        name = line.split(None, 2)[2].strip()
    elif line.strip() and not line.startswith(("#", "//")):
        n, s = line.split()[:2]
        seqs[n] = seqs.get(n, "") + s
if not seqs or not rf:
    sys.exit(f"ERROR: no sequences or no #=GC RF line in {a.stk}")
names = list(seqs)
Aln = np.array([list(s) for s in seqs.values()])
if Aln.shape[1] != len(rf):
    sys.exit(f"ERROR: the #=GC RF line of {a.stk} does not match the alignment width")
RF = np.array([c not in ".-_~" for c in rf])
Mcol = np.where(RF)[0]
L = len(Mcol)

Up = np.char.upper(Aln[:, RF])
Counts = np.stack([(Up == b).sum(axis=0) for b in "ACGT"])
NBase = Counts.sum(axis=0)
P = Counts / np.maximum(NBase, 1)
Entropy = -(np.where(P > 0, P * np.log2(np.where(P > 0, P, 1)), 0)).sum(axis=0)
Info = np.where(NBase > 0, np.maximum(2 - Entropy - 3 / (2 * np.log(2) * np.maximum(NBase, 1)), 0), 0)
Weight = np.minimum(1, NBase / max(0.5 * np.median(NBase), 1))
Score = Info * Weight - a.threshold * np.median(Info)

def cut(score):
    # length of the end prefix with the most negative sum (0 when no prefix sums below zero)
    c = np.cumsum(score)
    k = int(np.argmin(c))
    return k + 1 if c[k] < 0 else 0

Left, Right = cut(Score), cut(Score[::-1])
Status = "trimmed" if Left + Right > 0 else "unchanged"
Guards = [g for g, hit in (("max_fraction", Left + Right > a.maxFraction * L), ("min_length", L - Left - Right < a.minLength)) if hit]
if Guards:
    Status = f"skipped: would remove {Left}+{Right} of {L} match columns"
    if a.debug:
        def part(lo, hi):
            # mean information and bases per match column, and the share of columns above the cut threshold
            if hi <= lo: return "NA", "NA", "NA"
            return (f"{Info[lo:hi].mean():.3f}", f"{NBase[lo:hi].mean():.1f}",
                    f"{(Info[lo:hi] * Weight[lo:hi] >= a.threshold * np.median(Info)).mean():.2f}")
        li, lb, lp = part(0, Left); ri, rb, rp = part(L - Right, L); ki, kb, kp = part(Left, L - Right)
        Details = [("safeguard", "+".join(Guards)), ("match_columns", L), ("would_trim_left", Left), ("would_trim_right", Right),
                   ("would_remove_fraction", f"{(Left + Right) / L:.3f}"), ("max_fraction", a.maxFraction),
                   ("would_remain", L - Left - Right), ("min_length", a.minLength),
                   ("threshold_bits", f"{a.threshold * np.median(Info):.3f}"), ("threshold_x_median", a.threshold),
                   ("median_info", f"{np.median(Info):.3f}"), ("median_bases", f"{np.median(NBase):.0f}"), ("copies", len(names)),
                   ("left_cut_mean_info", li), ("left_cut_mean_bases", lb), ("left_cut_share_above_threshold", lp),
                   ("right_cut_mean_info", ri), ("right_cut_mean_bases", rb), ("right_cut_share_above_threshold", rp),
                   ("kept_mean_info", ki), ("kept_mean_bases", kb), ("kept_share_above_threshold", kp),
                   ("stk", a.stk)]
        with open(a.debug, "a") as fh:
            fh.write("\t".join([a.step, name or a.out, "safeguard_skipped_trim",
                                "; ".join(f"{k}={v}" for k, v in Details)]) + "\n")
    Left = Right = 0
Keep = np.arange(Mcol[Left], Mcol[L - 1 - Right] + 1) if L else np.arange(Aln.shape[1])
Rows = [i for i in range(len(names)) if any(c not in ".-" for c in Aln[i, Keep])]

Width = max([len(names[i]) for i in Rows] + [len("#=GC RF")]) + 1
with open(a.out + ".stk", "w") as fh:
    fh.write("# STOCKHOLM 1.0\n")
    fh.write("#=GF ID " + (name or a.out) + "\n\n")
    for i in Rows:
        fh.write(names[i].ljust(Width) + "".join(Aln[i, Keep]) + "\n")
    fh.write("#=GC RF".ljust(Width) + rf[Keep[0]:Keep[-1] + 1] + "\n//\n")
with open(a.out + ".aln.fa", "w") as fh:
    for i in Rows:
        fh.write(">" + names[i] + "\n" + "".join(Aln[i, Keep]).replace(".", "-") + "\n")
KeptRF = RF[Keep]
with open(a.out + ".match.aln.fa", "w") as fh:
    for i in Rows:
        s = "".join(Aln[i, Keep][KeptRF]).replace(".", "-")
        if s.strip("-"):
            fh.write(">" + names[i] + "\n" + s + "\n")
print("\t".join(map(str, [L, Left, Right, L - Left - Right, len(names), len(Rows), Status])))
