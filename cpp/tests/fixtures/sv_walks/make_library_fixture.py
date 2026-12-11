#!/usr/bin/env python3
"""Writes the synthetic Hi-C pairs of the library tests of hicMoleculeWalks (lib_m1.bam, lib_m2.bam,
lib_vector.fa, lib_ref.fa). No oracle: the expected walks of the CLI test were checked by hand.

Molecules (read 1 / read 2):
  v0..v2  A piece, vector piece / B piece        read 1 = 60 bp of chrA + 50 bp of the vector (soft clipped)
  m0..m2  mate 2 unmapped, entirely vector       read 1 = 100 bp of chrA
  g0..g2  A, vector, B in one read               read 1 = 40 + 40 + 40 (SA tag for the B piece) / chrA
  j0..j1  A=B junction (genomic edge)            read 1 = 50 chrA + 50 chrB (SA) / chrB   (support 2)
  c0..c1  control, two plain pieces              100M on chrA / 100M on chrB
"""
import random
import sys

import pysam

out = sys.argv[1] if len(sys.argv) > 1 else "."
rng = random.Random(7)


def dna(n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def revcomp(s):
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))


ref = {"chrA": dna(20000), "chrB": dna(20000)}
vector = dna(500)
with open(f"{out}/lib_ref.fa", "w") as f:
    for name, seq in ref.items():
        f.write(f">{name}\n{seq}\n")
with open(f"{out}/lib_vector.fa", "w") as f:
    f.write(f">vecX class=vector source=synthetic\n{vector}\n")
pysam.faidx(f"{out}/lib_ref.fa")

header = {"HD": {"VN": "1.6"}, "SQ": [{"SN": n, "LN": len(s)} for n, s in ref.items()]}


def record(bam, name, flag, chrom, pos, cigar, seq, mapq=60, sa=None, unmapped=False):
    r = pysam.AlignedSegment(bam.header)
    r.query_name = name
    r.flag = flag
    r.query_sequence = seq
    r.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
    if unmapped:
        r.reference_id = -1
        r.reference_start = -1
    else:
        r.reference_id = bam.header.get_tid(chrom)
        r.reference_start = pos
        r.mapping_quality = mapq
        r.cigarstring = cigar
    if sa:
        r.set_tag("SA", sa)
    return r


m1 = pysam.AlignmentFile(f"{out}/lib_m1.bam", "wb", header=header)
m2 = pysam.AlignmentFile(f"{out}/lib_m2.bam", "wb", header=header)
A, B = ref["chrA"], ref["chrB"]
for i in range(3):
    # v: read 1 chrA 60 + vector 50
    pa = 1000 + 7 * i
    r1 = A[pa:pa + 60] + vector[100 + i:150 + i]
    m1.write(record(m1, f"v{i}", 65, "chrA", pa, "60M50S", r1))
    pb = 5000 + 3 * i
    m2.write(record(m2, f"v{i}", 129, "chrB", pb, "100M", B[pb:pb + 100]))
for i in range(3):
    # m: read 2 unmapped, a vector piece (reverse strand of the vector)
    pa = 2000 + 5 * i
    m1.write(record(m1, f"m{i}", 73, "chrA", pa, "100M", A[pa:pa + 100]))
    m2.write(record(m2, f"m{i}", 133, None, 0, None, revcomp(vector[200 + 3 * i:300 + 3 * i]), unmapped=True))
for i in range(3):
    # g: A, vector, B in one read
    pa = 3000 + 11 * i
    pb = 7000 + 13 * i
    seq = A[pa:pa + 40] + vector[300 + i:340 + i] + B[pb:pb + 40]
    sa = f"chrB,{pb + 1},+,80S40M,60,0;"
    m1.write(record(m1, f"g{i}", 65, "chrA", pa, "40M80S", seq, sa=sa))
    pc = 9000 + 17 * i
    m2.write(record(m2, f"g{i}", 129, "chrA", pc, "100M", A[pc:pc + 100]))
for i in range(2):
    # j: junction chrA:4000 -> chrB:11000 in one read
    seq = A[3950:4000] + B[11000:11050]
    sa = "chrB,11001,+,50S50M,60,0;"
    m1.write(record(m1, f"j{i}", 65, "chrA", 3950, "50M50S", seq, sa=sa))
    pb = 11100 + 9 * i
    m2.write(record(m2, f"j{i}", 129, "chrB", pb, "100M", B[pb:pb + 100]))
for i in range(2):
    pa = 15000 + 30 * i
    pb = 16000 + 30 * i
    m1.write(record(m1, f"c{i}", 65, "chrA", pa, "100M", A[pa:pa + 100]))
    m2.write(record(m2, f"c{i}", 129, "chrB", pb, "100M", B[pb:pb + 100]))
m1.close()
m2.close()
