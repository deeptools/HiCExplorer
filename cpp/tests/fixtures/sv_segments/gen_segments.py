#!/usr/bin/env python3
"""Generator of the fixture of the --segments test of hicAllocateMultimappers (not part of the tool).

Reference: chrA 8 Mb, chrB 6 Mb. Segment SEG = chrA:1,000,000-1,200,000 (200 kb) with the copies
  C1: chrA:4,000,000 forward, C2: chrB:2,000,000 reverse, C3: chrA:6,500,000 forward (a decoy: no pair comes from it).
Truth of the read pairs: original 50 %, C1 30 %, C2 20 %. One mate lies in the segment at a uniform position, the
other mate at a distance drawn from a 1/d decay on the derivative chromosome, so the position of the partner
follows from the copy. A part of the pairs of C1 and C2 has a mate that crosses the junction (split read with SA).
The read name carries the truth: p<index>_c<copy>[_a].
"""
import math
import random
import sys

rnd = random.Random(7)
CH = {"chrA": 8_000_000, "chrB": 6_000_000}
S, E = 1_000_000, 1_200_000
L = E - S
COPIES = [None, ("chrA", 4_000_000, "+"), ("chrB", 2_000_000, "-"), ("chrA", 6_500_000, "+"), ("chrA", 100_000, "+")]
TRUTH_P = [0.5, 0.3, 0.2, 0.0, 0.0]
N = 2500
READ = 30


def to_reference(host, d):
    """derivative coordinate -> reference coordinate of the host chromosome (copies C1 on chrA, C2 on chrB); None inside a copy"""
    for k in (1, 2):
        ch, cut, _ = COPIES[k]
        if ch == host:
            if cut <= d < cut + L:
                return None
            if d >= cut + L:
                return d - L
    return d


def draw_distance():
    # 1/d between 5 kb and 1.5 Mb
    lo, hi = math.log(5_000), math.log(1_500_000)
    return int(math.exp(rnd.uniform(lo, hi)))


def seq_line(name, flag, chrom, pos, mapq, cigar, extra=""):
    return "\t".join([name, str(flag), chrom, str(pos + 1), str(mapq), cigar, "*", "0", "0", "A" * READ, "I" * READ]) + extra


pairs = []
for i in range(N):
    c = rnd.choices(range(5), TRUTH_P)[0]
    a = rnd.randrange(S, E - READ)
    for _ in range(100):
        if c == 0:
            host, d_a = "chrA", a
        else:
            host, cut, orient = COPIES[c]
            d_a = cut + ((a - S) if orient == "+" else (E - READ - a))
        d_y = d_a + rnd.choice((-1, 1)) * draw_distance()
        y = to_reference(host, d_y)
        if y is None or not (0 <= y < CH[host] - READ):
            continue
        if host == "chrA" and S - READ <= y < E:
            continue
        break
    else:
        continue
    pairs.append((c, a, host, y))

m1, m2 = [], []
head = ["@HD\tVN:1.6\tSO:unsorted"] + ["@SQ\tSN:%s\tLN:%d" % kv for kv in CH.items()]
idx = 0
for c, a, host, y in pairs:
    idx += 1
    name = "p%d_c%d" % (idx, c)
    anchored = c in (1, 2) and rnd.random() < 0.08
    extra = ""
    if anchored:
        name += "_a"
        if c == 1:
            a = S  # forward copy: the left flank joins the start of the segment
            sa = "chrA,%d,+,30M,60,0;" % (COPIES[1][1] - READ + 1)
        else:
            a = E - READ  # reverse copy: the left flank joins the end of the segment
            sa = "chrB,%d,+,30M,60,0;" % (COPIES[2][1] - READ + 1)
        extra = "\tSA:Z:" + sa
        # the partner follows the copy: keep y, it was drawn for another position, it stays near the site
    strand1 = rnd.choice((0, 16))
    strand2 = rnd.choice((0, 16))
    if rnd.random() < 0.5:
        m1.append(seq_line(name, 0x41 + strand1, "chrA", a, 60, "%dM" % READ, extra))
        m2.append(seq_line(name, 0x81 + strand2, host, y, 60, "%dM" % READ))
    else:
        m1.append(seq_line(name, 0x41 + strand1, host, y, 60, "%dM" % READ))
        m2.append(seq_line(name, 0x81 + strand2, "chrA", a, 60, "%dM" % READ, extra))
# pairs with both mates in the segment (name w<index>_d<distance>)
for j in range(150):
    idx += 1
    a = rnd.randrange(S, E - READ - 30_000)
    b = a + rnd.randrange(25_000, 150_000)
    b = min(b, E - READ)
    m1.append(seq_line("w%d_d%d" % (idx, b - a), 0x41, "chrA", a, 60, "%dM" % READ))
    m2.append(seq_line("w%d_d%d" % (idx, b - a), 0x81 + 16, "chrA", b, 60, "%dM" % READ))
# background unique pairs without a mate in the segment
for j in range(400):
    idx += 1
    ch = rnd.choice(("chrA", "chrB"))
    p = rnd.randrange(2_000_000, CH[ch] - 3_000_000)
    q = p + draw_distance() + 20_000
    m1.append(seq_line("p%d_bg" % idx, 0x41, ch, p, 60, "%dM" % READ))
    m2.append(seq_line("p%d_bg" % idx, 0x81 + 16, ch, q, 60, "%dM" % READ))

out = sys.argv[1] if len(sys.argv) > 1 else "."
open(out + "/seg.mate1.sam", "w").write("\n".join(head + m1) + "\n")
open(out + "/seg.mate2.sam", "w").write("\n".join(head + m2) + "\n")
with open(out + "/seg.prior.tsv", "w") as f:
    d = 20_000.0
    while d < 30_000_000:
        f.write("%d\t%.15f\n" % (int(d), min(1.0, 2e-3 * 20_000 / d)))
        d *= 1.08
with open(out + "/seg.segments.tsv", "w") as f:
    f.write("segment\tchrom\tstart\tend\tsiteChrom\tsitePos\torientation\tlabel\n")
    for k, name in ((1, "C1"), (2, "C2"), (3, "C3"), (4, "C4")):
        ch, cut, o = COPIES[k]
        f.write("SEG\tchrA\t%d\t%d\t%s\t%d\t%s\t%s\n" % (S, E, ch, cut, o, name))
print("pairs", len(pairs))
