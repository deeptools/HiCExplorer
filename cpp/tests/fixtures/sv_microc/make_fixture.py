#!/usr/bin/env python3
"""Synthetic Micro-C library for the --assay microc tests (writes synthetic.fa and microc.sam).

Run:  python3 -I make_fixture.py OUTDIR   then   samtools faidx; samtools sort/index (see run line in the CLI tests).

Contents (all reads 100 bp, mapped with MAPQ 60, mates carry the same read name, flags 0/16):
  * J1 (genomic deletion chrA:10000 L -> chrA:20000 R): 5 molecules, different outer ends and mate loci.
  * J2 (genomic translocation chrA:12000 L -> chrB:5000 R): 3 molecules; one of them has BOTH mates
    reading the junction (it counts once in --assay microc and twice in the other assay).
  * 400 scattered ligations: chrA 30000-40000 to chrB 30000-40000 (trans) and chrA 30000-40000 to
    chrA +1500..+9000 (cis); every position pair is different.
  * POLYG: 4 molecules whose second piece is poly-G (chrA:55000 to chrB:20000), removed by --polyGMask.
  * J3 (genomic small deletion of 150 bp at chrA:50000, seen as soft clips): 4 molecules, one of them with
    both mates over the deletion (counts once by read pair).
  * 700 short range ligation clips: a soft clip at a random position of chrA 52000-55000 whose
    bases continue 60-400 bp further (these look like small deletions in a single read).
"""
import random
import sys

random.seed(20261117)
out = sys.argv[1]
L = 100
comp = {"A": "T", "C": "G", "G": "C", "T": "A"}
ref = {name: "".join(random.choice("ACGT") for _ in range(60000)) for name in ("chrA", "chrB")}
with open(out + "/synthetic.fa", "w") as fh:
    for name, seq in ref.items():
        fh.write(">%s\n" % name)
        for i in range(0, len(seq), 60):
            fh.write(seq[i:i + 60] + "\n")

records = []  # (chrom, pos1, line)
qual = "I" * L


def sam(name, flag, chrom, pos1, cigar, seq, sa=None):
    fields = [name, str(flag), chrom, str(pos1), "60", cigar, "*", "0", "0", seq, qual[:len(seq)]]
    if sa:
        fields.append("SA:Z:" + sa)
    records.append((chrom, pos1, "\t".join(fields)))


def mate(name, chrom=None, pos0=None):
    chrom = chrom or random.choice(("chrA", "chrB"))
    pos0 = pos0 if pos0 is not None else random.randint(100, 59000)
    sam(name, 16, chrom, pos0 + 1, "%dM" % L, ref[chrom][pos0:pos0 + L])


def split(name, c1, last0, c2, first0, n1, mate_too=True):
    """Read: n1 bases ending at last0 (0-based, inclusive) of c1 followed by L-n1 bases from first0 of c2."""
    s1 = ref[c1][last0 - n1 + 1:last0 + 1]
    s2 = ref[c2][first0:first0 + L - n1]
    seq = s1 + s2
    start1 = last0 - n1 + 2
    sa = "%s,%d,+,%dS%dM,60,0;" % (c2, first0 + 1, n1, L - n1)
    sam(name, 0, c1, start1, "%dM%dS" % (n1, L - n1), seq, sa)
    sam(name, 2048, c2, first0 + 1, "%dS%dM" % (n1, L - n1), seq, "%s,%d,+,%dM%dS,60,0;" % (c1, start1, n1, L - n1))
    if mate_too:
        mate(name)


# J1: deletion
for i, n1 in enumerate((30, 42, 55, 61, 73)):
    split("J1_%d" % i, "chrA", 9999, "chrA", 20000, n1)
# J2: translocation; molecule 0 has both mates over the junction
split("J2_0", "chrA", 11999, "chrB", 5000, 45, mate_too=False)
split("J2_0", "chrA", 11999, "chrB", 5000, 66, mate_too=False)  # second mate, same name, other outer end
split("J2_1", "chrA", 11999, "chrB", 5000, 38)
split("J2_2", "chrA", 11999, "chrB", 5000, 57)
# scattered ligations
for i in range(400):
    n1 = random.randint(25, 75)
    p1 = random.randint(30000, 39999)
    if i % 2 == 0:
        split("LIG_%d" % i, "chrA", p1, "chrB", random.randint(30000, 39999), n1)
    else:
        split("LIG_%d" % i, "chrA", p1, "chrA", p1 + random.randint(1500, 9000), n1)
# small deletion seen as clips: 60 aligned bases then the sequence 150 bp further
# J3: all four reads clip after the same aligned end (50000), with different starts
for i, n1 in enumerate((40, 50, 60, 70)):
    pos0 = 50000 - n1
    seq = ref["chrA"][pos0:50000] + ref["chrA"][50150:50150 + L - n1]
    sam("J3_%d" % i, 0, "chrA", pos0 + 1, "%dM%dS" % (n1, L - n1), seq)
    if i == 0:
        # both mates of this pair carry the deletion (second mate, other outer end): one molecule
        n2 = 55
        pos2 = 50000 - n2
        seq2 = ref["chrA"][pos2:50000] + ref["chrA"][50150:50150 + L - n2]
        sam("J3_0", 0, "chrA", pos2 + 1, "%dM%dS" % (n2, L - n2), seq2)
    else:
        mate("J3_%d" % i)
for i in range(700):
    n1 = random.randint(30, 70)
    end0 = random.randint(52000, 54999)
    gap = random.randint(60, 400)
    pos0 = end0 - n1
    seq = ref["chrA"][pos0:end0] + ref["chrA"][end0 + gap:end0 + gap + L - n1]
    sam("SHORT_%d" % i, 0, "chrA", pos0 + 1, "%dM%dS" % (n1, L - n1), seq)
    mate("SHORT_%d" % i)

# poly-G tails: a piece of G bases (a dark cycle of a two-colour sequencer) placed at chrB:20000, 4 molecules
for i, n1 in enumerate((40, 50, 60, 70)):
    last0 = 55000
    seq = ref["chrA"][last0 - n1 + 1:last0 + 1] + "G" * (L - n1)
    start1 = last0 - n1 + 2
    sam("POLYG_%d" % i, 0, "chrA", start1, "%dM%dS" % (n1, L - n1), seq,
        "chrB,20001,+,%dS%dM,60,0;" % (n1, L - n1))
    sam("POLYG_%d" % i, 2048, "chrB", 20001, "%dS%dM" % (n1, L - n1), seq, "chrA,%d,+,%dM%dS,60,0;" % (start1, n1, L - n1))
    mate("POLYG_%d" % i)

records.sort(key=lambda r: (r[0], r[1]))
with open(out + "/microc.sam", "w") as fh:
    fh.write("@HD\tVN:1.6\tSO:coordinate\n")
    for name, seq in ref.items():
        fh.write("@SQ\tSN:%s\tLN:%d\n" % (name, len(seq)))
    for _, _, line in records:
        fh.write(line + "\n")
