"""Writes synthetic_porec.csv and synthetic_porec.sizes.

A synthetic HiPore-C table: chrA 100000 bp, chrB 60000 bp, chrZ 30000 bp (the
sizes file lists chrA and chrB only). Every fragment is 1000 bp; the read position
follows the previous fragment (gap 0) unless a gap is given. LvdF/RvdF_pdist 1
makes the edge to the neighbours a ligation, 100 makes it genomic.

  m01  two fragments                    m07  as m01 (n_molecules 2 of its pixel)
  m02  three fragments, one trans       m08  read gap, trans
  m03  five fragments, trans fragment   m09  a fragment below the mapping quality
  m04  fold-back, then a ligation       m10  a fragment on chrZ (outside the sizes)
  m05  one fragment (unused)            m11  genomic edge, trans
  m06  two fragments in one bin
"""
cols = "read_name,read_length,read_start,read_end,strand,chrom,chrom_length,start,end,MapQual,LvdF_pdist,RvdF_pdist".split(",")
L = {"chrA": 100000, "chrB": 60000, "chrZ": 30000}
mols = [
    ("m01", [("chrA", 5000, "+", 60, 1, 0), ("chrA", 45000, "+", 60, 1, 0)]),
    ("m02", [("chrA", 5000, "+", 60, 1, 0), ("chrA", 25000, "-", 60, 1, 0), ("chrB", 5000, "+", 60, 1, 0)]),
    ("m03", [("chrA", 5000, "+", 60, 1, 0), ("chrA", 25000, "+", 60, 1, 0), ("chrA", 45000, "-", 60, 1, 0),
             ("chrB", 25000, "+", 60, 1, 0), ("chrA", 65000, "+", 60, 1, 0)]),
    ("m04", [("chrA", 5000, "+", 60, 1, 0), ("chrA", 5500, "-", 60, 1, 0), ("chrA", 45000, "+", 60, 1, 0)]),
    ("m05", [("chrB", 45000, "+", 60, 1, 0)]),
    ("m06", [("chrA", 5000, "+", 60, 1, 0), ("chrA", 7000, "+", 60, 1, 0)]),
    ("m07", [("chrA", 5000, "+", 60, 1, 0), ("chrA", 45000, "+", 60, 1, 0)]),
    ("m08", [("chrA", 25000, "+", 60, 1, 0), ("chrB", 45000, "+", 60, 1, 100)]),
    ("m09", [("chrA", 85000, "+", 60, 1, 0), ("chrB", 5000, "+", 5, 1, 0), ("chrB", 25000, "-", 60, 1, 0)]),
    ("m10", [("chrA", 5000, "+", 60, 1, 0), ("chrZ", 1000, "+", 60, 1, 0), ("chrA", 45000, "+", 60, 1, 0)]),
    ("m11", [("chrA", 25000, "+", 60, 100, 0), ("chrB", 25000, "+", 60, 100, 0)]),
]
rows = []
for name, frs in mols:
    pos = 0
    total = sum(1000 + f[5] for f in frs)
    for c, s, st, q, pd, gap in frs:
        pos += gap
        rows.append([name, total, pos, pos + 1000, st, c, L[c], s, s + 1000, q, pd, pd])
        pos += 1000
with open("synthetic_porec.csv", "w") as f:
    f.write(",".join(cols) + "\n")
    for r in rows:
        f.write(",".join(map(str, r)) + "\n")
with open("synthetic_porec.sizes", "w") as f:
    f.write("chrA\t100000\nchrB\t60000\n")
