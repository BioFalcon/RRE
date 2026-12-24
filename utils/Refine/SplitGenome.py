#!/usr/bin/env python3
"""Refinement (AncientMode): the genome in parts, for the searches of long models (search.nf).

The parts are searched one by one and must give the hits of a search of the whole genome:
  - They hold whole sequences: a hit that crosses the border of a cut sequence would be lost or change.
  - Threaded nhmmer (--cpu 1 or more; HMMER 3.4) reads its target in blocks of 262,144 bases (and at most 1,000
    sequences) that run on from one sequence to the next. Where it cuts a sequence into windows depends on the
    sequences before it, and so do the ends and scores of some hits. The parts are therefore runs of consecutive
    sequences in the order of the genome, and each part after the first starts with sequences of Ns ("padding_<i>")
    that fill the first block as far as it is filled at that point of the whole genome. Ns give no hits.
The borders are set so that the largest part is as small as whole consecutive sequences allow.
Writes <out>/genome.part_<k>of<n>.fa (n is lower than --parts if fewer parts are as good) and <out>/genome.Mb, the
size of the whole genome in Mb: the searches of the parts are given it (nhmmer -Z), so that their E-values are those of
a search of the whole genome.

Usage: SplitGenome.py --genome <fasta> --fai <its index> --parts <n> --out <dir>
"""
import argparse, os, sys

BLOCK = 262144                  #bases nhmmer reads at a time (NHMMER_MAX_RESIDUE_COUNT)
SEQS = 1000                     #sequences in a block at most (BLOCK_SIZE)
FIRST = int(BLOCK * 0.05)       #at least this many bases of a sequence are read together, also into a nearly full block

def fill(used, count, length):
    """Bases and sequences in the current block after a sequence of <length> bases, with <used> and <count> before"""
    n = min(max(BLOCK - used, FIRST), length)
    length -= n; used += n; count += 1
    while used >= BLOCK:
        if length == 0: return 0, 0
        used = min(BLOCK, length); length -= used; count = 1
    return (0, 0) if count >= SEQS else (used, count)

def padding(used, count):
    """Sequences of Ns that fill a block with <used> bases in <count> sequences"""
    short = min(count - 1, used - 1)
    for i, length in enumerate([used - short] + [1] * short):
        yield b">padding_%d\n" % (i + 1)
        for j in range(0, length, 80): yield b"N" * min(80, length - j) + b"\n"

def borders(size, most):
    """First sequence of each part, if no part may have more than <most> bases"""
    first, load = [0], 0
    for i, s in enumerate(size):
        if load and load + s > most: first.append(i); load = 0
        load += s
    return first

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--genome", required=True); ap.add_argument("--fai", required=True)
    ap.add_argument("--parts", type=int, required=True); ap.add_argument("--out", required=True)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    names, size = [], []
    for l in open(a.fai):
        x = l.split("\t"); names.append(x[0]); size.append(int(x[1]))
    if not size: sys.exit("SplitGenome.py: no sequence in " + a.fai)

    lo, hi = max(size), sum(size)
    while lo < hi:
        mid = (lo + hi) // 2
        if len(borders(size, mid)) <= max(1, a.parts): hi = mid
        else: lo = mid + 1
    first = borders(size, lo); n = len(first)
    start = {i: k for k, i in enumerate(first)}

    out, seen, used, count, load = None, 0, 0, 0, [0] * n
    with open(a.genome, "rb") as fh:
        for line in fh:
            if line[:1] == b">":
                name = line[1:].split()[0].decode()
                if seen >= len(names) or name != names[seen]:
                    sys.exit(f"SplitGenome.py: sequence {name} is not number {seen + 1} in {a.fai}")
                if seen in start:
                    if out: out.close()
                    k = start[seen]
                    out = open(os.path.join(a.out, f"genome.part_{k + 1}of{n}.fa"), "wb")
                    if used: out.writelines(padding(used, count))
                used, count = fill(used, count, size[seen]); load[k] += size[seen]; seen += 1
            if out: out.write(line)
    if out: out.close()
    if seen != len(size): sys.exit(f"SplitGenome.py: {seen} sequences in the genome, {len(size)} in its index")
    with open(os.path.join(a.out, "genome.Mb"), "w") as o:
        o.write(f"{sum(size) / 1e6:.6f}\n")
    print(f"{len(size)} sequences, {sum(size)} bases in {n} parts of {min(load)} to {max(load)} bases")

if __name__ == "__main__": main()
