"""Merge per-chromosome pair sums and summarize allele mismatch by relationship.

Writes pairwise_mismatch.tsv (one row per library pair) and prints, per
relationship class, the range of mismatch rates. Relationship of a pair:
  same_label   same population, code and phenotype class (labelled same animal)
  code21_RS    the GT4 code-21 R animal vs the GT4 code-21 S animal
  same_pop     same population, different labelled animal
  diff_pop     different populations
Then, for every library, its closest other library and whether that one
carries the same animal label.
"""
import csv
import glob
import itertools
import sys

import numpy as np

d = sys.argv[1]
with open(f"{d}/samples.tsv") as fh:
    samples = list(csv.DictReader(fh, delimiter="\t"))
n = len(samples)
mism = np.zeros((n, n))
cnt = np.zeros((n, n))
sites = 0
files = sorted(glob.glob(f"{d}/pairs/*.npz"))
for f in files:
    z = np.load(f)
    mism += z["mismatch"]
    cnt += z["count"]
    sites += int(z["n_sites"])
rate = np.where(cnt > 0, mism / np.maximum(cnt, 1), np.nan)
animal = [(s["population"], s["code"], s["phenotype_class"]) for s in samples]


def rel(i, j):
    a, b = animal[i], animal[j]
    if a == b:
        return "same_label"
    if a[0] == b[0] == "GT4" and a[1] == b[1] == "21":
        return "code21_RS"
    return "same_pop" if a[0] == b[0] else "diff_pop"


rows = []
for i, j in itertools.combinations(range(n), 2):
    rows.append((samples[i]["sample_id"], samples[j]["sample_id"], rel(i, j), int(cnt[i, j]), rate[i, j]))
with open(f"{d}/pairwise_mismatch.tsv", "w") as fh:
    fh.write("library_a\tlibrary_b\trelationship\tn_shared_snp_sites\tmismatch_rate\n")
    for r in rows:
        fh.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]}\t{r[4]:.4f}\n")

print(f"{len(files)} chromosome x strand files, {sites} candidate SNP sites")
print(f"{'relationship':<12} {'pairs':>5} {'min':>7} {'median':>7} {'max':>7}  shared sites (median)")
for k in ("same_label", "code21_RS", "same_pop", "diff_pop"):
    v = np.array([r[4] for r in rows if r[2] == k])
    c = [r[3] for r in rows if r[2] == k]
    if len(v):
        print(f"{k:<12} {len(v):>5} {v.min():7.4f} {np.median(v):7.4f} {v.max():7.4f}  {int(np.median(c))}")
print("\nlibrary -> nearest other library (rate); same animal label?")
bad = 0
for i in range(n):
    r = rate[i].copy()
    r[i] = np.inf
    order = np.argsort(r)
    near3 = list(order[:3])
    ok = all(animal[j] == animal[i] for j in near3)
    bad += not ok
    print(f"{samples[i]['sample_id']:<16} " + "  ".join(f"{samples[j]['sample_id']}({r[j]:.3f})" for j in near3) + ("" if ok else "   <-- check"))
print(f"\n{n - bad} of {n} libraries have their 3 nearest libraries all carrying their own animal label")
