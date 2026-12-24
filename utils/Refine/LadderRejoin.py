#!/usr/bin/env python3
"""Refinement (AncientMode): a ladder model that went around a circular element is re-joined.

The case: the seed is the LTR of an LTR element. Left of an LTR copy lies the END of the internal region (3' LTRs),
right of it its START (5' LTRs), so the left arm and the right arm of the ladder are the two ends of the same internal
region. With enough extension rounds they meet and overlap: the ladder is  A - y - LTR - x - A  (A twice), not the
element  LTR - x - A - y.

  1. Trigger, from the genome hits of the ladder model: a hit that covers the right arm (and not the left one) is
     directly followed in the genome by a hit that covers the left arm (and not the right one): the genome has the arms
     the other way round. Needs --minPairs such pairs and --minShare of the hits of the rarer arm.
  2. Joint, from the self-alignment of the ladder consensus (rmblastn, as the ladder merge): the best same-strand
     match between the two arms, left copy x1..x2 = right copy y1..y2. The element is the circle x1..y1-1.
  3. Agreement of the two: a pair of hits goes back along the ladder by the circle length minus what the copy skips
     where its two hits meet. So the longest pairs (95th percentile) must come within --tolerance over and --maxShort
     under the circle length, and at most --maxLonger of the pairs may go back by more than the circle.
  4. Terminal repeat or circle: where the hits start most, on the circle. Within --repeatNear of the repeated ends:
     the ends are the abundant unit (an LTR at both ends, the model is already in element order) and the ladder is left
     as it is. Elsewhere: the ladder alignment is re-ordered to start there: columns o..y1-1, then x1..o-1. Rows that
     span the new start are split in two (|a and |b before the round tag of their name), rows that lie only in the
     second copy of the repeated part are dropped.

A re-joined ladder has no copy that was aligned across its joint: the model there is rebuilt by the refinement rounds,
from the joined sequences of the genome search with the new ladder (which the caller has to run, Rejoin.sh).

Usage: LadderRejoin.py --stk <ladder.stk> --hmm <ladder.hmm> --hits <ladder.tbl.gz> --name <Repeat> --out <prefix>
       LadderRejoin.py --header
Prints one tab-separated line (the columns of --header); writes <prefix>.stk only if the ladder is re-joined.
"""
import argparse, collections, gzip, os, subprocess, sys

COLS = ("model", "ladder_columns", "seed_from", "seed_to", "hits", "right_arm_hits", "left_arm_hits", "pairs", "share_of_arm_hits",
        "triggered", "left_copy", "right_copy", "identity", "circle_length", "pairs_p95_back", "pairs_back_by_more", "agreement",
        "hits_start_at", "distance_to_repeat", "new_columns", "joint_after", "rows_split", "rows_dropped", "status")
ap = argparse.ArgumentParser()
ap.add_argument("--header", action="store_true")
for o in ("stk", "hmm", "hits", "name", "out"): ap.add_argument("--" + o)
ap.add_argument("--near", type=int, default=20, help="the second hit starts within this many bp of the end of the first, or overlaps it")
ap.add_argument("--arm", type=int, default=100, help="a hit covers an arm with at least this many ladder positions of it")
ap.add_argument("--minShare", type=float, default=0.10); ap.add_argument("--minPairs", type=int, default=20)
ap.add_argument("--minIdentity", type=float, default=90); ap.add_argument("--minLength", type=int, default=100)
ap.add_argument("--tolerance", type=int, default=50); ap.add_argument("--maxShort", type=int, default=300)
ap.add_argument("--maxLonger", type=float, default=0.10); ap.add_argument("--repeatNear", type=int, default=150)
ap.add_argument("--maxE", type=float, default=1e-5); ap.add_argument("--minLen", type=int, default=50)
a = ap.parse_args()
if a.header: print("\t".join(COLS)); sys.exit(0)
row = dict.fromkeys(COLS, "NA"); row["model"] = a.name; row["triggered"] = "no"
def done(status):
    row["status"] = status; print("\t".join(str(row[c]) for c in COLS)); sys.exit(0)

# --- the ladder alignment: its match columns and where its seed rows lie -------------------------------------------------
def read_stk(keep):
    rows, order, rf = {}, [], []
    for l in open(a.stk):
        if l.startswith("#=GC RF"): rf.append(l.split()[2])
        elif l.strip() and not l.startswith(("#", "//")):
            k, s = l.split()[:2]
            if not keep(k): continue
            if k not in rows: rows[k] = []; order.append(k)
            rows[k].append(s)
    return {k: "".join(v) for k, v in rows.items()}, order, "".join(rf)

central, corder, rf = read_stk(lambda k: k.endswith("___Central"))
mcol = [j for j, ch in enumerate(rf) if ch != "."]          # alignment column of every match column (ladder position - 1)
L = len(mcol); row["ladder_columns"] = L
if not central: done("not tested: no seed rows in the ladder alignment")
half = 0.5 * len(central)
seedcols = [i + 1 for i, j in enumerate(mcol) if sum(s[j] not in "-." for s in central.values()) >= half]
if not seedcols: done("not tested: the seed rows share no ladder column")
s0, s1 = seedcols[0], seedcols[-1]; row["seed_from"], row["seed_to"] = s0, s1
if s0 - 1 < a.arm or L - s1 < a.arm: done("ladder kept: no arm on one side of the seed")

# --- the hits of the ladder model, as JoinHits.py reads them; coordinates that grow along the model on both strands -------
best = {}
if os.path.exists(a.hits):
    for line in gzip.open(a.hits, "rt"):
        if line[0] == "#" or not line.strip(): continue
        x = line.split()
        if float(x[12]) > a.maxE: continue
        p1, p2 = int(x[8]), int(x[9]); s, e = min(p1, p2) - 1, max(p1, p2)
        if e - s < a.minLen: continue
        q1, q2 = int(x[6]), int(x[7]); hf, ht = sorted((int(x[4]), int(x[5]))); k = (x[0], x[11], s, e); b = float(x[13])
        if k not in best or b > best[k][0]: best[k] = (b, hf, ht, min(q1, q2) - 1, max(q1, q2))
per = collections.defaultdict(list)
for (c, st, s, e), (b, hf, ht, qs, qe) in best.items():
    per[(c, st)].append((s, e, hf, ht, qs, qe) if st == "+" else (-e, -s, hf, ht, -qe, -qs))
right = left = 0; dist = []
for v in per.values():
    v.sort()
    for h in v:
        if h[3] >= s1 + a.arm and h[2] >= s0 - 30: right += 1
        if h[2] <= s0 - a.arm and h[3] <= s1 + 30: left += 1
    for x, y in zip(v, v[1:]):
        if y[0] - x[1] > a.near or y[1] <= x[1]: continue
        if x[3] >= s1 + a.arm and x[2] >= s0 - 30 and y[2] <= s0 - a.arm and y[3] <= s1 + 30:
            dist.append(x[3] - y[2] + 1 + (y[4] - x[5]))        # ladder positions back, for the same genome base
share = len(dist) / max(1, min(right, left))
row.update(hits=len(best), right_arm_hits=right, left_arm_hits=left, pairs=len(dist), share_of_arm_hits=f"{share:.3f}")
if share < a.minShare or len(dist) < a.minPairs: done("ladder kept: not triggered")
row["triggered"] = "yes"

# --- the joint: self-alignment of the ladder consensus ----------------------------------------------------------------------
cons = "".join(l.strip() for l in subprocess.run(["hmmemit", "-c", a.hmm], capture_output=True, text=True, check=True).stdout.splitlines()
               if not l.startswith(">")).upper()
if len(cons) != L: sys.exit(f"{a.name}: the consensus of the ladder model ({len(cons)}) does not match its alignment ({L} match columns)")
fa = a.out + ".consensus.fa"; open(fa, "w").write(f">{a.name}\n{cons}\n")
mat = os.environ.get("BLASTMAT", "/opt/RepeatMasker/Matrices/ncbi/nt")
out = subprocess.run(["rmblastn", "-query", fa, "-subject", fa, "-matrix", "25p41g.matrix", "-gapopen", "21", "-gapextend", "6", "-word_size", "6",
                      "-xdrop_ungap", "360", "-xdrop_gap", "90", "-xdrop_gap_final", "180", "-min_raw_gapped_score", "180", "-complexity_adjust",
                      "-dust", "no", "-mask_level", "101", "-outfmt", "6 qstart qend sstart send pident length score"],
                     env=dict(os.environ, BLASTMAT=mat), capture_output=True, text=True, check=True).stdout
os.remove(fa)
cand = []
for l in out.splitlines():
    qs, qe, ss, se, pid, ln, sc = l.split(); qs, qe, ss, se, ln = int(qs), int(qe), int(ss), int(se), int(ln); pid, sc = float(pid), float(sc)
    if ss < se and qs < ss and pid >= a.minIdentity and ln >= a.minLength and qe < s1 and ss > s0: cand.append((sc, qs, qe, ss, se, pid))
if not cand: done("ladder kept: triggered, but no same-strand match between the two arms")
sc, x1, x2, y1, y2, pid = max(cand)
C = y1 - x1
row.update(left_copy=f"{x1}-{x2}", right_copy=f"{y1}-{y2}", identity=pid, circle_length=C)

# --- agreement of the hit pairs with the joint --------------------------------------------------------------------------------
ds = sorted(dist); p95 = ds[min(len(ds) - 1, int(0.95 * len(ds)))]; longer = sum(d > C + a.tolerance for d in dist)
agree = -a.maxShort <= p95 - C <= a.tolerance and longer <= a.maxLonger * len(dist)
row.update(pairs_p95_back=p95, pairs_back_by_more=longer, agreement="yes" if agree else "no")
if not agree: done("ladder kept: triggered, but the hit pairs and the self-alignment do not agree on the joint")

# --- where the hits start most, on the circle -------------------------------------------------------------------------------------
st = [0] * C
for b, hf, ht, qs, qe in best.values():
    p = hf - C if hf >= y1 else hf
    if x1 <= p < y1: st[p - x1] += 1
pre = [0]
for v in st + st[:10]: pre.append(pre[-1] + v)                 # hits starting in the 11 positions from i on, around the circle
pk = (max(range(C), key=lambda i: pre[i + 11] - pre[i]) + 5) % C
o = max(((pk + d) % C for d in range(-10, 11)), key=lambda i: st[i]) + x1
dr = 0 if x1 <= o <= x2 else min(o - x2, y1 - o)
row.update(hits_start_at=o, distance_to_repeat=dr)
if dr <= a.repeatNear: done("ladder kept: terminal repeat (the copies start in the repeated ends)")

# --- re-join: columns o..y1-1, then x1..o-1 ------------------------------------------------------------------------------------------
rows, order, rf = read_stk(lambda k: True)
A = (mcol[o - 1], mcol[y1 - 1]); B = (mcol[x1 - 1], mcol[o - 1])
rfA, rfB = rf[A[0]:A[1]], rf[B[0]:B[1]]
padA = "".join("." if ch == "." else "-" for ch in rfA); padB = "".join("." if ch == "." else "-" for ch in rfB)
split = dropped = 0
def part(k, p):
    i = k.rfind("___"); return k + "|" + p if i < 0 else k[:i] + "|" + p + k[i:]
with open(a.out + ".stk", "w") as f:
    f.write(f"# STOCKHOLM 1.0\n#=GF ID {a.name}\n\n")
    for k in order:
        s = rows[k]; sa, sb = s[A[0]:A[1]], s[B[0]:B[1]]; ha, hb = bool(sa.strip("-.")), bool(sb.strip("-."))
        if ha and hb: f.write(f"{part(k, 'a')} {sa}{padB}\n{part(k, 'b')} {padA}{sb}\n"); split += 1
        elif ha: f.write(f"{k} {sa}{padB}\n")
        elif hb: f.write(f"{k} {padA}{sb}\n")
        else: dropped += 1
    f.write(f"#=GC RF {rfA}{rfB}\n//\n")
row.update(new_columns=C, joint_after=y1 - o, rows_split=split, rows_dropped=dropped)
done("ladder re-joined")
