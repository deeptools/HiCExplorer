#!/usr/bin/env python3
"""Writes longdup.fa and longdup.bam: two tandem duplications of chrL, 500 bp (1000-1500)
and 40 bp (2100-2140). Each has 6 alternative molecules (soft clip, then a match at the
event start; the clip is the end of the duplicated segment) and 10 molecules across the
junction at start + length: 4 of the reference allele and 6 of the duplicated allele (the
end of its second copy has the reference sequence). Expected for both: ref_reads
10 - 6 = 4 and allele fraction 6 / (6 + 4) = 0.6.

The 500 bp duplication is longer than the 300 bp window around the event start, and
no read of that window reaches its junction, so the molecules at the junction are only
found when the window around the junction is searched (release: ref_reads 0, af 1.0).
The 40 bp duplication is inside the window (release: the duplicated allele counted as
reference, ref_reads 10, af 0.375).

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
# (start, length, alternative read: clip, M length, first reference read at the junction)
for start, length, mlen, first in ((1000, 500, 60, 1430), (2100, 40, 25, 2050)):
    for i in range(6):
        clip = 40 + 2 * i
        seq = ref[start + length - clip:start + length] + ref[start:start + mlen]
        reads.append((f"alt{start}_{i}/1", start, f"{clip}S{mlen}M", seq, 16 if i % 2 else 0))
    for i in range(10):
        pos = first + 3 * i
        reads.append((f"ref{start}_{i}/1", pos, "100M", ref[pos:pos + 100], 16 if i % 2 else 0))
reads.sort(key=lambda r: r[1])
with pysam.AlignmentFile(f"{out}/longdup.bam", "wb", header=header) as bam:
    for name, pos, cigar, seq, flag in reads:
        a = pysam.AlignedSegment()
        a.query_name, a.flag, a.reference_id, a.reference_start = name, flag, 0, pos
        a.mapping_quality, a.cigarstring, a.query_sequence = 60, cigar, seq
        a.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
        bam.write(a)
pysam.index(f"{out}/longdup.bam")
