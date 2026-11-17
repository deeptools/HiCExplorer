"""Independent computation of the expected values of test_porec_matrix.cpp and
hicBuildMatrixPoreC_cli.sh from synthetic_porec.csv (written by make_fixture.py).

The semantics follow the documentation of hicBuildMatrixPoreC: fragments with
MapQual >= 20 in read order, fragments on chromosomes outside the sizes file
dropped (the neighbours become adjacent), a molecule with at least two
fragments is used; the fragment belongs to the bin of its midpoint.
Usage: python3 oracle.py RESOLUTION
"""
import csv
import sys
from collections import defaultdict

res = int(sys.argv[1])
sizes = {"chrA": 100000, "chrB": 60000}
order = ["chrA", "chrB"]
first_bin = {}
n = 0
for c in order:
    first_bin[c] = n
    n += -(-sizes[c] // res)

mols = defaultdict(list)
with open("synthetic_porec.csv") as f:
    for r in csv.DictReader(f):
        if int(r["MapQual"]) < 20:
            continue
        mols[r["read_name"]].append(r)

pix = defaultdict(lambda: [0, 0, 0.0, set()])  # all, adjacent, weighted, molecules
bins_of = {}
for name, frs in mols.items():
    frs = [r for r in frs if r["chrom"] in sizes]
    if len(frs) < 2:
        continue
    bins = [first_bin[r["chrom"]] + ((int(r["start"]) + int(r["end"])) // 2) // res for r in frs]
    bins_of[name] = bins
    k = len(bins)
    for i in range(k):
        for j in range(i + 1, k):
            key = (min(bins[i], bins[j]), max(bins[i], bins[j]))
            p = pix[key]
            p[0] += 1
            p[1] += 1 if j == i + 1 else 0
            p[2] += 1.0 / (k - 1)
            p[3].add(name)
print("n_bins", n)
print("pixels", len(pix))
for key in sorted(pix):
    p = pix[key]
    print("pixel", key[0], key[1], p[0], p[1], "%.6f" % p[2], len(p[3]))
print("molecules", " ".join(sorted(bins_of)))
for name in sorted(bins_of):
    print("bins", name, " ".join(map(str, bins_of[name])))
rev = defaultdict(set)
names = sorted(bins_of)
for m, name in enumerate(names):
    for b in bins_of[name]:
        rev[b].add(m)
for b in range(n):
    print("bin", b, " ".join(map(str, sorted(rev[b]))))

# distinct bin triples per molecule (bin1 <= bin2 <= bin3), summed over molecules
from itertools import combinations
tri = defaultdict(int)
for name in sorted(bins_of):
    seen = set()
    for a, b, c in combinations(bins_of[name], 3):
        seen.add(tuple(sorted((a, b, c))))
    for t in seen:
        tri[t] += 1
for t in sorted(tri):
    print("triplet", *t, tri[t])
