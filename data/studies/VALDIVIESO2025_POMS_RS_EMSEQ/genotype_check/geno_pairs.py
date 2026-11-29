"""Pairwise allele-sharing from a multi-sample samtools mpileup of Bismark BAMs.

Only conversion-proof allele pairs are used:
  --mode CT (original-top-strand reads): reference A or G sites, counting A vs G
  --mode GA (original-bottom-strand reads): reference C or T sites, counting C vs T
A site is a candidate SNP when the minor allele has >= 3 reads in >= 2
libraries and total depth is <= --max-depth (repeats). For each library
with >= 1 read, p = alt-allele read fraction; for each pair of covered
libraries the expected allele mismatch of one random read from each,
p_i(1-p_j) + p_j(1-p_i), is summed. Same-animal pairs should mismatch least.
"""
import argparse
import sys

import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("--mode", choices=["CT", "GA"], required=True)
ap.add_argument("--n-samples", type=int, required=True)
ap.add_argument("--max-depth", type=int, default=200)
ap.add_argument("--out", required=True)
a = ap.parse_args()

PAIR = {"CT": {"A": "G", "G": "A"}, "GA": {"C": "T", "T": "C"}}[a.mode]
n = a.n_samples
mism = np.zeros((n, n))
cnt = np.zeros((n, n), dtype=np.int64)
n_sites = 0
n_lines = 0


def count(bases, ref, alt):
    r = x = 0
    i, L = 0, len(bases)
    while i < L:
        c = bases[i]
        if c == "^":
            i += 2
            continue
        if c in "+-":
            j = i + 1
            while j < L and bases[j].isdigit():
                j += 1
            i = j + int(bases[i + 1:j])
            continue
        if c in ".,":
            r += 1
        else:
            u = c.upper()
            if u == alt:
                x += 1
        i += 1
    return r, x


for line in sys.stdin:
    n_lines += 1
    f = line.rstrip("\n").split("\t")
    ref = f[2].upper()
    alt = PAIR.get(ref)
    if alt is None:
        continue
    cols = f[4::3]
    if not any(alt in c or alt.lower() in c for c in cols):
        continue
    rc = np.zeros(n)
    ac = np.zeros(n)
    for k, b in enumerate(cols):
        if b and b != "*":
            rc[k], ac[k] = count(b, ref, alt)
    d = rc + ac
    tot = d.sum()
    if tot == 0 or tot > a.max_depth:
        continue
    minor = ac if ac.sum() <= rc.sum() else rc
    if minor.sum() < 3 or (minor > 0).sum() < 2:
        continue
    idx = np.nonzero(d)[0]
    if len(idx) < 2:
        continue
    p = ac[idx] / d[idx]
    m = np.outer(p, 1 - p)
    m = m + m.T
    mism[np.ix_(idx, idx)] += m
    cnt[np.ix_(idx, idx)] += 1
    n_sites += 1

np.savez(a.out, mismatch=mism, count=cnt, n_sites=n_sites, n_lines=n_lines)
print(f"{n_lines} pileup lines, {n_sites} candidate SNP sites", file=sys.stderr)
