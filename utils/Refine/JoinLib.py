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

def won_joined(joined_bed, hits_bed, tbl):
    """joined (lines of the model's joined sequences), won {index: hits won in it} from the hits the model won
    (hits_bed, AssignHits.py), hit {index: hits that went into the competition} from its eligible hits (tbl)."""
    joined, idx, starts = load_joined(joined_bed)
    won, hit = {}, {}
    if os.path.exists(hits_bed):
        for l in open(hits_bed):
            x = l.rstrip("\n").split("\t"); ov = overlaps(idx, starts, x[0], x[5], int(x[1]), int(x[2]))
            if ov:
                k = max(ov, key=ov.get); won[k] = won.get(k, 0) + 1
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
