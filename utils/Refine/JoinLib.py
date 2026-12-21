"""Shared by the refinement scripts (AncientMode): the nhmmer hit tables, the joined sequences of a model (JoinHits.py)
and the overlap of a genome interval with them."""
import os, gzip, bisect

BACK = 8      # pieces before the interval that are looked at too: pieces of two joined sequences of a model can overlap

def natural(n):
    return [int(p) if p.isdigit() else p for p in n.replace(".", "_").split("_")]

def read_hits(path, max_e, min_len):
    """Lines of an nhmmer --tblout (gzip) with E-value <= max_e and >= min_len bp on the genome (envelope):
    yields (line, contig, strand, start, end, bit score, model from, model to); start is 0-based."""
    if not os.path.exists(path):
        return
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line[0] == "#" or not line.strip():
                continue
            x = line.split()
            if float(x[12]) > max_e:
                continue
            p1, p2 = int(x[8]), int(x[9]); s, e = min(p1, p2) - 1, max(p1, p2)
            if e - s < min_len:
                continue
            hf, ht = sorted((int(x[4]), int(x[5])))
            yield line, x[0], x[11], s, e, float(x[13]), hf, ht

def load_joined(path):
    """joined: the lines of <model>.bed as lists. idx: (contig, strand) -> pieces (start, end, index of the joined
    sequence), sorted. starts: the piece starts, for bisect."""
    joined, idx = [], {}
    if os.path.exists(path):
        for l in open(path):
            x = l.rstrip("\n").split("\t")
            if len(x) < 7:
                continue
            for q in x[6].split(","):
                s, e = q.split("-"); idx.setdefault((x[0], x[5]), []).append((int(s), int(e), len(joined)))
            joined.append(x)
    for k in idx:
        idx[k].sort()
    return joined, idx, {k: [p[0] for p in v] for k, v in idx.items()}

def overlaps(idx, starts, c, st, s, t):
    """{index of the joined sequence: bases of the interval s..t (contig c, strand st) inside its pieces}"""
    v = idx.get((c, st)); out = {}
    if not v:
        return out
    i = max(0, bisect.bisect_right(starts[(c, st)], s) - 1 - BACK)
    while i < len(v) and v[i][0] < t:
        o = min(v[i][1], t) - max(v[i][0], s)
        if o > 0:
            out[v[i][2]] = out.get(v[i][2], 0) + o
        i += 1
    return out

WON_HEAD = "contig\tstart\tend\tmodel\tstrand\thits_won\thits\tbases\tpieces\tpieces_won\tbits_won"

def write_won(path, per_model):
    """The joined sequences every model won ({model: (joined, won, pieces)} of won_joined), sorted by position: contig,
    start, end, model, strand, hits_won (its hits the model won), hits (the hits joined), bases (its length without
    the bases between the hits), pieces (start-end of the hits joined, comma separated, genome order), pieces_won
    (start-end of the hits the model won in it, genome order) and bits_won (their bit scores, same order)."""
    rows = []
    for n, (joined, won, pieces) in per_model.items():
        for j, w in won.items():
            x = joined[j]; pw = sorted(pieces.get(j, []))
            rows.append((x[0], int(x[1]), int(x[2]), n, x[5], w, x[4], x[11], x[6], ",".join(f"{s}-{e}" for s, e, b in pw),
                         ",".join(f"{b:g}" for s, e, b in pw)))
    rows.sort(key=lambda r: (natural(r[0]), r[1], r[2], natural(r[3])))
    with open(path, "w") as o:
        o.write(WON_HEAD + "\n")
        for r in rows: o.write("\t".join(map(str, r)) + "\n")
    return len(rows)

def won_joined(joined_bed, hits_bed, tbl, pieces=None):
    """joined (lines of the model's joined sequences), won {index: hits won in it} from the hits the model won
    (hits_bed, AssignHits.py), hit {index: hits that went into the competition} from its eligible hits (tbl).
    pieces: a dict to fill with {index: [(start, end, bit score) of the hits won in it]}."""
    joined, idx, starts = load_joined(joined_bed)
    won, hit = {}, {}
    if os.path.exists(hits_bed):
        for l in open(hits_bed):
            x = l.rstrip("\n").split("\t"); ov = overlaps(idx, starts, x[0], x[5], int(x[1]), int(x[2]))
            if ov:
                k = max(ov, key=ov.get); won[k] = won.get(k, 0) + 1
                if pieces is not None: pieces.setdefault(k, []).append((int(x[1]), int(x[2]), float(x[4])))
    if os.path.exists(tbl):
        seen = set()
        with gzip.open(tbl, "rt") as fh:
            for line in fh:
                if line[0] == "#" or not line.strip():
                    continue
                x = line.split(); p1, p2 = int(x[8]), int(x[9]); s, e = min(p1, p2) - 1, max(p1, p2)
                if (x[0], s, e) in seen:
                    continue
                seen.add((x[0], s, e)); ov = overlaps(idx, starts, x[0], x[11], s, e)
                if ov:
                    k = max(ov, key=ov.get); hit[k] = hit.get(k, 0) + 1
    return joined, won, hit

def table(path):
    """A tab-separated table with a header line as {first column: {column: value}}"""
    d, h = {}, None
    if os.path.exists(path):
        for l in open(path):
            x = l.rstrip("\n").split("\t")
            if h is None:
                h = x; continue
            d[x[0]] = dict(zip(h, x))
    return d

def models_of(folder, suffix):
    """Names of the files <name><suffix> in a folder, in natural order"""
    return sorted((f[:-len(suffix)] for f in os.listdir(folder) if f.endswith(suffix)), key=natural)
