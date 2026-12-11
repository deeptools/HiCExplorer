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


# Support columns of the 500 bp duplication (window [950, 1550], flanks [500, 1000) and [1500, 2000)).
# Pairs are two alignments with the name before '/' in common; mate length 50.
def mate(name, pos, reverse, mapq=60):
    return (name, pos, "50M", ref[pos:pos + 50], 16 if reverse else 0, mapq)


extra = []
for i in range(3):  # outward pairs: left mate reverse, right mate forward, both inside the window
    extra += [mate(f"op{i}/1", 1010 + 7 * i, True), mate(f"op{i}/2", 1400 + 5 * i, False)]
extra += [mate("opdup/1", 1010, True), mate("opdup/2", 1400, False)]       # same outer positions as op0
extra += [mate("fwdrev/1", 1100, False), mate("fwdrev/2", 1300, True)]     # inward: not counted
extra += [mate("lowq/1", 1030, True, 10), mate("lowq/2", 1420, False, 10)]  # MAPQ 10: not counted
extra += [mate("far/1", 1020, True), mate("far/2", 1700, False)]           # right mate outside the window
for i in range(5):  # flank reads, no pair
    extra += [mate(f"fl{i}", 600 + 60 * i, i % 2 == 1), mate(f"fr{i}", 1600 + 60 * i, i % 2 == 0)]
for name, pos, cigar, seq, flag, mapq in extra:
    reads.append((name, pos, cigar, seq, flag, mapq))
reads = [r if len(r) == 6 else r + (60,) for r in reads]
reads.sort(key=lambda r: r[1])
with pysam.AlignmentFile(f"{out}/longdup.bam", "wb", header=header) as bam:
    for name, pos, cigar, seq, flag, mapq in reads:
        a = pysam.AlignedSegment()
        a.query_name, a.flag, a.reference_id, a.reference_start = name, flag, 0, pos
        a.mapping_quality, a.cigarstring, a.query_sequence = mapq, cigar, seq
        a.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
        bam.write(a)
pysam.index(f"{out}/longdup.bam")


# Independent count of the support columns of the 500 bp duplication (pysam, same definitions).
def support(by_name):
    s0, length = 1000, 500
    e0 = s0 + length
    ins, lf, rt, mates = set(), set(), set(), {}
    with pysam.AlignmentFile(f"{out}/longdup.bam") as bam:
        for r in bam.fetch("chrL", s0 - length, e0 + length):
            if r.mapping_quality < 20:
                continue
            nm = r.query_name.split("/")[0]
            key = (nm if by_name else "", r.reference_start, r.reference_end, r.is_reverse)
            mid = (r.reference_start + r.reference_end) // 2
            (ins if s0 <= mid < e0 else lf if s0 - length <= mid < s0 else rt if e0 <= mid < e0 + length else set()).add(key)
            if r.reference_start >= s0 - 50 and r.reference_end <= e0 + 50:
                mates.setdefault(nm, []).append((r.reference_start, r.reference_end, r.is_reverse))
    pairs = set()
    for nm, v in mates.items():
        if len(v) == 2:
            (lp, le, lr), (rp, re_, rr) = sorted(v)
            if lp < rp and lr and not rr:
                pairs.add((nm if by_name else "", lp, re_))
    return len(pairs), round(len(ins) / ((len(lf) + len(rt)) / 2), 3)


print("expected (outward_pairs, copy_ratio), --countMolecules pair:", support(True))
print("expected (outward_pairs, copy_ratio), --countMolecules outerEnds:", support(False))
