#!/usr/bin/env python3
"""Writes the synthetic library of the hicMoleculeWalks --outWalks test.

Output (current directory or argv[1]): synthetic.fa(+.fai), walks_m1.bam,
walks_m2.bam (Hi-C mates in the same read order) and walks_long.bam (long
reads). Reads are cut from the reference (random, free of GATC), pieces are
joined as given; SA and XA tags are written like bwa mem does (supplementary
records hard clipped).
"""
import random
import sys
import os
import pysam

out = sys.argv[1] if len(sys.argv) > 1 else "."
rng = random.Random(7)
CH = {"chr1": 60000, "chr2": 60000}
ref = {}
for name, n in CH.items():
    s = []
    while len("".join(s)) < n:
        s.append(rng.choice("ACGT"))
    t = "".join(s)
    while "GATC" in t:
        i = t.index("GATC")
        t = t[:i + 1] + "C" + t[i + 2:]
    ref[name] = t
with open(os.path.join(out, "synthetic.fa"), "w") as f:
    for name, t in ref.items():
        f.write(">%s\n%s\n" % (name, t))
pysam.faidx(os.path.join(out, "synthetic.fa"))

COMP = str.maketrans("ACGT", "TGCA")


def rc(s):
    return s.translate(COMP)[::-1]


def rand(n):
    return "".join(rng.choice("ACGT") for _ in range(n)).replace("GATC", "GTTC")


class P:
    """A piece of a read in read orientation: aligned to chrom:start-end (0-based) on strand."""

    def __init__(self, chrom, start, end, strand="+", mapq=60, xa=None):
        self.chrom, self.start, self.end, self.strand, self.mapq, self.xa = chrom, start, end, strand, mapq, xa

    def seq(self):
        s = ref[self.chrom][self.start:self.end]
        return s if self.strand == "+" else rc(s)

    @property
    def n(self):
        return self.end - self.start


def Gap(seq):
    return seq  # unaligned bases between pieces


def build(name, parts, header, primary=0, flag_extra=0, unmapped=False):
    """parts: list of P or str (unaligned bases), in read order. Returns SAM records (pysam AlignedSegment)."""
    seq = "".join(p if isinstance(p, str) else p.seq() for p in parts)
    L = len(seq)
    if unmapped:
        a = pysam.AlignedSegment(header)
        a.query_name, a.query_sequence, a.flag = name, seq, 4 | flag_extra
        a.query_qualities = pysam.qualitystring_to_array("I" * L)
        return [a]
    pieces = []  # (P, qs, qe)
    pos = 0
    for p in parts:
        if isinstance(p, str):
            pos += len(p)
        else:
            pieces.append((p, pos, pos + p.n))
            pos += p.n

    def cigar_of(p, qs, qe, hard):
        # strand '-' mirrors the query coordinates
        if p.strand == "-":
            qs, qe = L - qe, L - qs
        op = 5 if hard else 4
        c = []
        if qs:
            c.append((op, qs))
        c.append((0, qe - qs))
        if L - qe:
            c.append((op, L - qe))
        return c

    def text(c):
        return "".join("%d%s" % (n, "MIDNSHP=X"[o]) for o, n in c)

    recs = []
    for k, (p, qs, qe) in enumerate(pieces):
        a = pysam.AlignedSegment(header)
        hard = k != primary
        c = cigar_of(p, qs, qe, hard)
        s = seq if p.strand == "+" else rc(seq)
        if hard:
            # supplementary: SEQ without the hard clipped bases
            lead = c[0][1] if c[0][0] == 5 else 0
            tail = c[-1][1] if c[-1][0] == 5 else 0
            s = s[lead:L - tail]
        a.query_name = name
        a.query_sequence = s
        a.flag = (16 if p.strand == "-" else 0) | (0x800 if hard else 0) | flag_extra
        a.reference_id = header.get_tid(p.chrom)
        a.reference_start = p.start
        a.mapping_quality = p.mapq
        a.cigar = c
        a.query_qualities = pysam.qualitystring_to_array("I" * len(s))
        sa = []
        for j, (q, qqs, qqe) in enumerate(pieces):
            if j != k:
                sa.append("%s,%d,%s,%s,%d,0;" % (q.chrom, q.start + 1, q.strand, text(cigar_of(q, qqs, qqe, j != primary)), q.mapq))
        if sa:
            a.set_tag("SA", "".join(sa))
        if p.xa:
            a.set_tag("XA", p.xa)
        recs.append(a)
    recs = [recs[primary]] + [r for i, r in enumerate(recs) if i != primary]
    return recs


hdr = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6"}, "SQ": [{"SN": n, "LN": l} for n, l in CH.items()]})
# Hi-C molecules: (name, mate1 parts, mate2 parts, options)
LIG = "GATCGATC"
hic = [
    ("two_junctions_m1", [P("chr1", 1000, 1050), P("chr2", 5000, 5050), P("chr1", 20000, 20050)], [P("chr1", 20300, 20450, "-")]),
    ("two_junctions_m1_dup", [P("chr1", 1010, 1060), P("chr2", 5000, 5040), P("chr1", 20000, 20060)], [P("chr1", 20500, 20650, "-")]),
    ("junctions_both_mates", [P("chr1", 3000, 3050), P("chr2", 8000, 8050)], [P("chr1", 30000, 30050), P("chr2", 40000, 40050)]),
    ("same_junction_both_mates", [P("chr1", 3000, 3050), P("chr2", 8000, 8050)], [P("chr2", 8000, 8040, "-"), P("chr1", 3010, 3050, "-")]),
    ("multi_3prime", [P("chr1", 12000, 12060), P("chr2", 15000, 15060, "+", 0, "chr2,+15001,60M,0;chr1,-44001,60M,1;chr2,+33001,60M,2;")],
     [P("chr1", 12300, 12400, "-")]),
    ("fold_back", [P("chr1", 18000, 18080), P("chr1", 18040, 18120, "-")], [P("chr1", 18400, 18500, "-")]),
    ("unplaced_in_mate", [P("chr1", 25000, 25040), rand(60), P("chr2", 25000, 25040)], [P("chr2", 25300, 25400, "-")]),
    ("ligation", [P("chr1", 5000, 5050), LIG, P("chr2", 30000, 30050)], [P("chr2", 30300, 30400, "-")]),
    ("unmapped_mate2", [P("chr1", 9000, 9100)], None),
    ("overlapping_mates", [P("chr1", 35000, 35100)], [P("chr1", 35050, 35150, "-")]),
    ("plain_pair", [P("chr1", 50000, 50100)], [P("chr1", 50400, 50500, "-")]),
]
m1 = pysam.AlignmentFile(os.path.join(out, "walks_m1.bam"), "wb", header=hdr)
m2 = pysam.AlignmentFile(os.path.join(out, "walks_m2.bam"), "wb", header=hdr)
for name, a, b in hic:
    for rec in build(name, a, hdr):
        m1.write(rec)
    if b is None:
        for rec in build(name, [rand(100)], hdr, unmapped=True):
            m2.write(rec)
    else:
        for rec in build(name, b, hdr):
            m2.write(rec)
m1.close()
m2.close()

long_reads = [
    # unique - 300 bp unplaced insertion - unique, the pieces continue each other in the reference
    ("insertion_300", [P("chr1", 40000, 40500), rand(300), P("chr1", 40500, 41000)]),
    # inverted duplicate chimera
    ("long_fold_back", [P("chr1", 45000, 45600), P("chr1", 45300, 45900, "-")]),
    # unique piece followed by a multimapping 3' piece
    ("long_multi_3prime", [P("chr1", 52000, 52600), P("chr2", 52000, 52400, "+", 0, "chr2,+52001,400M,0;chr1,+2001,398M,2;")]),
    # translocation junction, two pieces and a 200 bp unplaced tail
    ("long_translocation", [P("chr1", 10000, 10500), P("chr2", 20000, 20500), rand(200)]),
]
lb = pysam.AlignmentFile(os.path.join(out, "walks_long.bam"), "wb", header=hdr)
for name, parts in long_reads:
    for rec in build(name, parts, hdr):
        lb.write(rec)
lb.close()
