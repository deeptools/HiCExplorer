#!/usr/bin/env python3
"""Writes longdup.fa and longdup.bam: a 500 bp tandem duplication (chrL:1000-1500)
that is longer than the 300 bp window around the event start that
hicFindSmallVariants searched for the junction k-mers.

6 alternative molecules (50M500I50M, the insertion is the duplicated segment) lie at
the event start. 4 reference molecules cross the junction at 1500, which is 500 bp
from the event start. Expected allele fraction: 6 / (6 + 4) = 0.6 (0.0 with
the old window, where the reference molecules were not seen: 6 / 6 = 1.0).

    python3 make_fixture.py <output directory>   (needs pysam)
"""
import random
import sys

import pysam

out = sys.argv[1]
random.seed(7)
ref = "".join(random.choice("ACGT") for _ in range(3000))
with open(f"{out}/longdup.fa", "w") as f:
    f.write(">chrL\n")
    for i in range(0, len(ref), 60):
        f.write(ref[i:i + 60] + "\n")
pysam.faidx(f"{out}/longdup.fa")

header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chrL", "LN": len(ref)}]}
reads = []
start, length = 1000, 500
for i in range(6):
    left = 40 + 4 * i
    seq = ref[start - left:start] + ref[start:start + length] + ref[start:start + 50]
    reads.append((f"alt{i}/1", start - left, f"{left}M{length}I50M", seq, 16 if i % 2 else 0))
for i in range(4):
    pos = 1430 + 5 * i
    reads.append((f"ref{i}/1", pos, "100M", ref[pos:pos + 100], 16 if i % 2 else 0))
reads.sort(key=lambda r: r[1])
with pysam.AlignmentFile(f"{out}/longdup.bam", "wb", header=header) as bam:
    for name, pos, cigar, seq, flag in reads:
        a = pysam.AlignedSegment()
        a.query_name, a.flag, a.reference_id, a.reference_start = name, flag, 0, pos
        a.mapping_quality, a.cigarstring, a.query_sequence = 60, cigar, seq
        a.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
        bam.write(a)
pysam.index(f"{out}/longdup.bam")
