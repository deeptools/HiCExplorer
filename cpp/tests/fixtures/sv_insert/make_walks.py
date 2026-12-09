#!/usr/bin/env python3
"""Writes the molecule walk tables of the hicFindInsertions --walks test.

Format hicexplorer-walks version 1 (WALKS_FORMAT.md of the producer). Fixed seed, no input
besides ref.fa and library.fa of this directory:
  walks_insert.walks.tsv   chrS:24000 lentiCRISPRv2 segment, 5 bp target site duplication, 8
                           full span molecules (two on the reverse strand, different read
                           lengths); chrS:12000 AluY ends, 7 partial molecules (five left junction, two right junction);
                           chrS:30000 flanks 3 kb apart with an unplaced stretch between read gaps (no insertion);
                           chrS:34000 unplaced stretch after a read gap (ligation partner, no
                           insertion),
  walks_control.walks.tsv  the same molecules without the unplaced stretches that make events.
"""
import gzip
import os
import random
import sys

here = os.path.dirname(os.path.abspath(__file__))


def fasta(path):
    out, name = {}, None
    for line in open(path):
        line = line.rstrip("\n")
        if line.startswith(">"):
            name = line[1:].split()[0]
            out[name] = []
        else:
            out[name].append(line)
    return {k: "".join(v).upper() for k, v in out.items()}


COMP = str.maketrans("ACGTN", "TGCAN")


def rc(s):
    return s.translate(COMP)[::-1]


ref = fasta(os.path.join(here, "ref.fa"))["chrS"]
lib = fasta(os.path.join(here, "library.fa"))
vector = lib["lentiCRISPRv2"]
alu = lib["AluY"]
HEADER = "#format=hicexplorer-walks version=1 source=bam enzyme=arima minMapq=30\n"
COLUMNS = ("#molecule_id\tread_name\tseg_index\tpart\tstatus\tchrom\tstart\tend\tstrand\tquery_start\tquery_end\t"
           "mapq\talt\tedge_next\tjunction_next\tseq\n")


class Writer:
    def __init__(self):
        self.rows, self.mol = [], 0

    def molecule(self, segments):
        """segments in walk order: ('u', start, end, strand, edge) or ('p', seq, edge); edge is the
        edge to the next segment, '-' is written for the last one."""
        q = 0
        for i, seg in enumerate(segments):
            kind, edge = seg[0], seg[-1]
            last = i == len(segments) - 1
            e = "-" if last else edge
            if kind == "u":
                _, start, end, strand, _ = seg
                length = end - start
                self.rows.append((self.mol, f"read{self.mol}", i, "read", "unique", "chrS", start, end, strand, q,
                                  q + length, 60, ".", e, ".", "."))
            else:
                _, seq, _ = seg
                length = len(seq)
                self.rows.append((self.mol, f"read{self.mol}", i, "read", "unplaced", ".", -1, -1, ".", q, q + length,
                                  -1, ".", e, ".", seq))
            q += length
        self.mol += 1

    def write(self, path):
        with open(path, "w") as f:
            f.write(HEADER + COLUMNS)
            for r in self.rows:
                f.write("\t".join(str(x) for x in r) + "\n")


def build(with_insertions):
    rng = random.Random(7)
    w = Writer()
    # full span vector insertion, tsd 5: left flank ends at 24000, right flank starts at 23995
    for k in range(8):
        seq = vector[3000:4200]  # the unplaced stretch of a full span molecule is the whole insertion
        if k in (1, 5):  # one sequencing error
            i = 100 + 150 * k
            seq = seq[:i] + ("A" if seq[i] != "A" else "C") + seq[i + 1:]
        a, b = 50 + 3 * k, 90 - 3 * k  # distinct outer ends: no duplicates
        if not with_insertions:
            seq = ""
        if k in (3, 6):
            segs = [("u", 23995, 23995 + b, "-", "="), ("p", rc(seq), "="), ("u", 24000 - a, 24000, "-", "=")]
        else:
            segs = [("u", 24000 - a, 24000, "+", "="), ("p", seq, "="), ("u", 23995, 23995 + b, "+", "=")]
        if not with_insertions:
            segs = [s for s in segs if s[0] != "p"]
        w.molecule(segs)
    # partial insertions at chrS:12000 (tsd 0): the 5' end of AluY follows the left flank, the 3' end
    # precedes the right flank (read from the reverse strand, so the walk lists it in walk orientation)
    for k in range(7):
        a = rng.randint(50, 90)
        n = rng.randint(120, 200)
        if k in (2, 5):
            segs = [("u", 12000, 12000 + a, "-", "="), ("p", rc(alu[-n:]), "=")]
        else:
            segs = [("u", 12000 - a, 12000, "+", "="), ("p", alu[:n], "=")]
        if not with_insertions:
            segs = segs[:1]
        w.molecule(segs)
    # flanks 3 kb apart: not the same locus
    for k in range(6):
        seq = vector[100 + 10 * k: 400 + 10 * k]
        segs = [("u", 29940, 30000, "+", "."), ("p", seq, "."), ("u", 33000, 33060, "+", "=")]
        if not with_insertions:
            segs = [segs[0], ("u", 33000, 33060, "+", ".")]
        w.molecule(segs)
    # unplaced stretch after a read gap: a ligation partner, no junction
    for k in range(6):
        seq = vector[2000 + 10 * k: 2300 + 10 * k]
        segs = [("u", 33940, 34000, "+", "."), ("p", seq, ".")]
        if not with_insertions:
            segs = segs[:1]
        w.molecule(segs)
    return w


build(True).write(os.path.join(here, "walks_insert.walks.tsv"))
build(False).write(os.path.join(here, "walks_control.walks.tsv"))
