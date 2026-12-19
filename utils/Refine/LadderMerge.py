#!/usr/bin/env python3
"""Refinement (AncientMode), merge of the ladder models: near-identical models of one run become one.

LadderMerge.py <models.fa> <blast.tsv> <out dir> [identity 95] [coverage 0.95] [window 200] [window identity 90]

models.fa: the consensus of every ladder model. blast.tsv: rmblastn all against all (qseqid sseqid qstart qend sstart
send pident length score qlen slen qseq sseq). For a pair, one orientation and one search direction, the alignments are
taken together: coverage of each consensus (union of its aligned positions / its length) and identity (mean, weighted
by the alignment lengths). A pair passes when one such candidate has identity >= <identity> and covers >= <coverage>
of BOTH consensi.
With <window> > 0 a passing pair is merged only if no window of <window> positions of the shorter consensus is under
<window identity>: along the shorter consensus, from its first to its last aligned position, a position counts as
identical when it is aligned to the same base; a mismatch, a position aligned to a gap and a position inside that span
that no alignment covers count as different, and bases of the other consensus that are aligned to a gap of the shorter
one add to the length of the window. Where alignments overlap, the better-scoring one is used. Identity of a window =
identical positions / (window + those extra bases). A span shorter than the window is one window. Pairs that pass
identity and coverage but not the window: merge_blocked.tsv.
Of a passing pair, the model whose aligned part is the larger share of its own length is kept (tie: the longer one,
then the first by name). Rounds: in a round the passing pairs of the models left are taken from the highest identity
down; a pair is decided only if neither model was part of a decision in this round. Rounds go on until none drops.
(The alignment of two models does not depend on the other models, so the rounds use the one all-against-all table.)
The kept model goes on with its own seed sequences only; nothing of the merged models is added to it.
Writes merge.tsv (every model), merge_pairs.tsv (every passing pair), merge_blocked.tsv and kept.txt."""
import sys, collections
fa, blast, out = sys.argv[1:4]
ID = float(sys.argv[4]) if len(sys.argv) > 4 else 95.0
COV = float(sys.argv[5]) if len(sys.argv) > 5 else 0.95
WIN = int(sys.argv[6]) if len(sys.argv) > 6 else 200
WMIN = float(sys.argv[7]) if len(sys.argv) > 7 else 90.0
MUTUAL = True
def natural(n): return [int(p) if p.isdigit() else p for p in n.replace(".", "_").split("_")]
def span(iv):
    iv = sorted(iv); t = 0; s0, e0 = iv[0]
    for s1, e1 in iv[1:]:
        if s1 > e0: t += e0 - s0 + 1; s0, e0 = s1, e1
        else: e0 = max(e0, e1)
    return t + e0 - s0 + 1
length = {}; n = None
for l in open(fa):
    if l[0] == ">": n = l[1:].split()[0]; length[n] = 0
    else: length[n] += len(l.strip())
aln = collections.defaultdict(list)
for l in open(blast):
    x = l.rstrip("\n").split("\t"); q, s, qs, qe, ss, se, pid, ln = x[:8]
    if q == s: continue
    aln[(q, s, int(ss) <= int(se))].append((int(qs), int(qe), min(int(ss), int(se)), max(int(ss), int(se)), float(pid), int(ln),
                                            float(x[8]), int(ss), x[11] if len(x) > 12 else None, x[12] if len(x) > 12 else None))
def min_window(v, ref_is_query, same):
    """lowest identity of a window of WIN positions of the reference (shorter) consensus, and where it starts"""
    m, ins = {}, {}
    for qs, qe, _, _, _, _, _, sstart, qseq, sseq in sorted(v, key=lambda h: -h[6]):
        qp, sp, step, last = qs, sstart, 1 if same else -1, None
        for a, b in zip(qseq.upper(), sseq.upper()):
            rc, oc, rp = (a, b, qp) if ref_is_query else (b, a, sp)
            if rc == "-":
                if last is not None: ins[last] = ins.get(last, 0) + 1
            elif rp not in m: m[rp] = 1 if rc == oc else 0; last = rp
            else: last = None
            if a != "-": qp += 1
            if b != "-": sp += step
    lo, hi = min(m), max(m); M = [0]; E = [0]
    for p in range(lo, hi + 1): M.append(M[-1] + m.get(p, 0)); E.append(E[-1] + ins.get(p, 0))
    n = hi - lo + 1; w = min(WIN, n); best = (101.0, lo)
    for i in range(0, n - w + 1):
        idn = 100.0 * (M[i + w] - M[i]) / (w + E[i + w] - E[i])
        if idn < best[0]: best = (idn, lo + i)
    return best
blocked = {}
best = {}        # (a, b) sorted by name -> (pid, cov_a, cov_b, strand) of the best passing candidate
for (q, s, same), v in aln.items():
    cq = span([(x[0], x[1]) for x in v]) / length[q]; cs = span([(x[2], x[3]) for x in v]) / length[s]
    pid = sum(x[4] * x[5] for x in v) / sum(x[5] for x in v)
    a, b, ca, cb = (q, s, cq, cs) if natural(q) < natural(s) else (s, q, cs, cq)
    csh = min(ca, cb) if MUTUAL else ca if (length[a], natural(a)) <= (length[b], natural(b)) else cb
    if pid >= ID and csh >= COV:
        wmin, wpos = (None, None)
        if WIN > 0:
            short = a if (length[a], natural(a)) <= (length[b], natural(b)) else b
            wmin, wpos = min_window(v, q == short, same)
        c = (csh, pid, ca, cb, "+" if same else "-", wmin, wpos)
        if WIN > 0 and wmin < WMIN:
            if (a, b) not in blocked or wmin > blocked[(a, b)][5]: blocked[(a, b)] = c
        elif (a, b) not in best or c[:5] > best[(a, b)][:5]: best[(a, b)] = c
blocked = {k: c for k, c in blocked.items() if k not in best}
alive = set(length); info = {}; rnd = 0
while True:
    rnd += 1; locked = set(); drops = 0
    for (a, b), (csh, pid, ca, cb, st, _, _) in sorted(best.items(), key=lambda kv: (-kv[1][1], -kv[1][0], natural(kv[0][0]), natural(kv[0][1]))):
        if a not in alive or b not in alive or a in locked or b in locked: continue
        ra, rb = round(ca, 3), round(cb, 3)
        if ra != rb: win, lose = (a, b) if ra > rb else (b, a)
        elif length[a] != length[b]: win, lose = (a, b) if length[a] > length[b] else (b, a)
        else: win, lose = a, b
        info[lose] = (rnd, win, pid, cb if lose == b else ca, ca if lose == b else cb, st)
        locked.update((a, b)); drops += 1
    alive -= set(info)
    print(f"merge round {rnd}: {drops} models dropped, {len(alive)} left")
    if not drops: break
def rep(m):
    while m in info: m = info[m][1]
    return m
names = sorted(length, key=natural)
with open(f"{out}/merge.tsv", "w") as o:
    o.write("model\tlength\tstatus\tmerge_round\tmerged_into\tfinal_model\tidentity\tcovered_self\tcovered_other\tlength_other\tstrand\n")
    for m in names:
        if m in info:
            r, w, pid, cs, co, st = info[m]
            o.write(f"{m}\t{length[m]}\tmerged\t{r}\t{w}\t{rep(m)}\t{pid:.1f}\t{cs:.3f}\t{co:.3f}\t{length[w]}\t{st}\n")
        else: o.write(f"{m}\t{length[m]}\tkept\t\t\t{m}\t\t\t\t\t\n")
with open(f"{out}/merge_pairs.tsv", "w") as o:
    o.write("model_a\tmodel_b\tlength_a\tlength_b\tidentity\tcovered_a\tcovered_b\tstrand\tlowest_window_identity\twindow_start_on_shorter\n")
    for (a, b), (csh, pid, ca, cb, st, wm, wp) in sorted(best.items(), key=lambda kv: (natural(kv[0][0]), natural(kv[0][1]))):
        o.write(f"{a}\t{b}\t{length[a]}\t{length[b]}\t{pid:.1f}\t{ca:.3f}\t{cb:.3f}\t{st}\t{'' if wm is None else f'{wm:.1f}'}\t{'' if wp is None else wp}\n")
with open(f"{out}/merge_blocked.tsv", "w") as o:
    o.write("model_a\tmodel_b\tlength_a\tlength_b\tidentity\tcovered_a\tcovered_b\tstrand\tlowest_window_identity\twindow_start_on_shorter\n")
    for (a, b), (csh, pid, ca, cb, st, wm, wp) in sorted(blocked.items(), key=lambda kv: (natural(kv[0][0]), natural(kv[0][1]))):
        o.write(f"{a}\t{b}\t{length[a]}\t{length[b]}\t{pid:.1f}\t{ca:.3f}\t{cb:.3f}\t{st}\t{wm:.1f}\t{wp}\n")
open(f"{out}/kept.txt", "w").write("".join(m + "\n" for m in names if m not in info))
shorter_kept = sum(1 for m, (r, w, *_) in info.items() if length[w] < length[m])
print(f"rule: identity >= {ID}, coverage of {'both models' if MUTUAL else 'the shorter'} >= {COV}" + (f", no window of {WIN} positions under {WMIN}% ({len(blocked)} pairs blocked by it)" if WIN else ""))
print(f"{len(best)} passing pairs; {len(info)} of {len(length)} models merged into another, {len(alive)} kept; "
      f"in {shorter_kept} of {len(info)} merges the kept model is the shorter one")
