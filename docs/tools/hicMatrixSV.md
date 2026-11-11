# hicMatrixSV

Contact matrix evidence for structural variants. New in version 4.2; there is no counterpart in version 3.

```text
usage: hicMatrixSV --matrix MATRIX [MATRIX ...] --outFileName OUTFILENAME
                   [--resolutions RESOLUTIONS [RESOLUTIONS ...]]
                   [--junctions FILE] [--junctionFormat {hicexplorer,bedpe}]
                   [--minSupport N] [--noDetect] [--minCisDistance BP]
                   [--quadrantBins N] [--minObsExp X] [--minRatio X] [--minZ X]
                   [--detectMinZ X] [--matchTolerance BINS] [--weightColumn NAME]
                   [--outBedpe FILE] [--threads INT] [--help] [--version]
```

`hicMatrixSV` scores junctions from read-level calling against the balanced contact matrix and detects structural
variants that only the matrix shows. The matrices need balancing weights (`hicCorrectMatrix`, or `cooler balance`).
The output does not depend on `--threads`.

## Arguments

| Flag | Meaning |
|---|---|
| `--matrix MATRIX [MATRIX ...], -m` | mcool files, cool files or cool URIs. The resolutions of all of them are used. |
| `--outFileName OUTFILENAME, -o` | Output table (tab separated). |
| `--resolutions RESOLUTIONS [...], -r` | Resolutions to use. Default: 10000 and 100000 when present, else the two closest. |
| `--junctions FILE, -j` | Junctions to score. |
| `--junctionFormat {hicexplorer,bedpe}` | Format of `--junctions` (default: hicexplorer). |
| `--minSupport N` | Read junctions with a lower `support_dedup` are not scored (default: 1). |
| `--noDetect` | Do not search for matrix-only candidates. |
| `--minCisDistance BP` | Smallest distance of a detected cis candidate (default: 2000000). |
| `--quadrantBins N` | Bins per quadrant side. Default: 5 at the coarsest resolution, 10 at the others. |
| `--minObsExp X`, `--minRatio X`, `--minZ X` | Thresholds of a supported junction (defaults 2.0, 1.5, 5). |
| `--detectMinZ X` | Smallest z of a detected candidate (default: 8). |
| `--matchTolerance BINS` | Distance in coarse bins within which a candidate and a read junction are one event (default: 2). |
| `--weightColumn NAME` | Bin column with the balancing weights (default: weight). |
| `--outBedpe FILE` | Also write the events as BEDPE (strand + for side L, - for side R). |
| `--threads INT, -p` | Number of threads (default: 4). |

## Junction input

Tab separated, lines starting with `#` are comments, the header starts with `chrom1`. Columns: `chrom1 pos1 side1
chrom2 pos2 side2 type support_dedup support_reads gap partners1 partners2` and optional further columns, which are
passed through to the output. Positions are 0-based breakends. Side `L` at a position keeps the sequence left of
it (<= pos), side `R` the sequence right of it (>= pos); `A(L) - B(R)` with A < B on one chromosome joins as a
deletion.

BEDPE (`chrom1 start1 end1 chrom2 start2 end2 name score strand1 strand2`): strand `+` is side L with the position
end - 1, strand `-` is side R with the position start; the score is the support and the name is passed through. A
one-base interval gives the same position for both sides.

## Method

Per resolution the expected values come from the balanced matrix: in cis one genome-wide expected value per diagonal
offset (the sum of the balanced contacts over all chromosomes divided by the number of pixel positions of that
offset with both bins valid), in trans one mean per chromosome pair (sum divided by valid bins of A times valid bins
of B). Bins with a missing weight are masked.

A junction at bins iA, iB has four quadrants of n x n bins around the corner: the predicted one (side L holds the bins
iA-n+1..iA, side R the bins iA..iA+n-1, likewise for B), the two adjacent ones (one side flipped) and the opposite one.
For each quadrant O is the sum of the balanced values and E the sum of the expected values over the valid pixels,
and oe = O / E. The z statistic uses raw counts: z = (Oraw - Eraw) / sqrt(Eraw) with Eraw the sum of the expected
values divided by the weights of both bins. The raw counts come from the cool layer together with the balanced
values (`for_each_balanced_raw_pixel_chunk`). rho is the Spearman correlation of obs/exp with the distance
|i - iA| + |j - iB| from the corner inside the predicted quadrant; a true junction decays away from its corner
(rho < 0). Status per resolution:

- `below_resolution`: a cis junction closer than 2n bins (the quadrants touch the diagonal);
- `masked`: less than half of the pixels of the predicted quadrant are valid;
- `supported`: oe_pred >= minObsExp, oe_pred >= minRatio x the larger adjacent oe, and z >= minZ;
- `not_supported` otherwise.

The adjacent and not all other quadrants are the reference because a reciprocal translocation enriches both (L,R)
and (R,L); the adjacent quadrants share one side with the prediction and stay at background.

### Matrix-only candidates

At the coarsest resolution, for every chromosome pair (trans) and every chromosome (cis, distance at least
`--minCisDistance`), every bin boundary and each of the four orientations is a corner. Quadrants of n bins on each
side of the boundary (the sides share no bin) are summed with 2-D prefix sums of O, E, Oraw and Eraw. A corner is a
candidate when z >= `--detectMinZ`, oe >= `--minObsExp`, oe >= `--minRatio` x the larger adjacent oe, at least half of
the pixels are valid and rho of the predicted quadrant is negative. Candidates are ranked by z, weighted with the
step to the adjacent quadrants, 1 - (oe_adj - 1) / (oe_pred - 1), and with -rho. A candidate is dropped when a
better one has the same orientation within n bins, or when the predicted quadrants overlap in two or more rows (columns)
and lie within n bins of each other in the columns (rows). The two quadrants of a reciprocal translocation share one row and
one column only and are both kept. Each surviving candidate is refined at the finest resolution: among the corners
within one coarse bin the one with the highest rank is taken; the position is the base before (side L) or after
(side R) the bin boundary. A candidate is reported only when it is `supported` at the finest resolution.

A dense block per chromosome pair is held in memory for the detection (at most 8e7 pixels; at 100 kb the largest pair
is about 6e6), so the coarse resolution should be 100 kb or coarser for a human genome.

Sources of false positives: the plaid pattern of compartments is symmetric and is removed by the ratio test; loops and
stripes are closer than `--minCisDistance`; centromere and satellite edges are masked bins; the flanks of very strong
events can give weak calls that the finest-resolution test removes.

### Merge

A matrix candidate and a read junction are one event when they lie on the same chromosome pair (either order), both
breakends are within `--matchTolerance` coarse bins and the sides are equal. The output has one row per event. Read
junctions with support >= `--minSupport` have layer `both` when any resolution is `supported`, else `read_only`.
Unmatched matrix candidates have layer `matrix_only`, the refined positions, and `NA` in the read columns. A matching
read junction below `--minSupport` is named in `nearest_read_junction` (`chrom:pos:side-chrom:pos:side:support`).

## Output

A header line and `#` comment lines (version, matrices, resolutions, thresholds). Columns: `id`, `chrom1`, `pos1`,
`side1`, `chrom2`, `pos2`, `side2`, `type`, `size` (NA in trans), `support_dedup`, `partners1`, `partners2`, `layer`,
`position_precision` (`bp` or the bin size), then per resolution `oe_pred_R`, `oe_adj_max_R`, `oe_opp_R`, `z_R`,
`rho_R`, `status_R`, then `nearest_read_junction` and the pass-through columns of the input. The rows are sorted by
the chromosome order of the matrix and the position. The type of a matrix-only event is `interchromosomal`,
`deletion_like` (L-R with A < B), `duplication_like` (R-L) or `inversion_like` (L-L, R-R).

```bash
$ hicMatrixSV --matrix sample.mcool --junctions junctions.tsv --outFileName sv.tsv --threads 8
```
