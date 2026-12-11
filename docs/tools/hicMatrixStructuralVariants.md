# hicMatrixStructuralVariants

Contact matrix evidence for structural variants. New in version 4.1; there is no counterpart in version 3.

```text
usage: hicMatrixStructuralVariants --matrix MATRIX [MATRIX ...] --outFileName OUTFILENAME
                   [--resolutions RESOLUTIONS [RESOLUTIONS ...]]
                   [--junctions FILE] [--junctionFormat {hicexplorer,bedpe}]
                   [--minSupport N] [--noDetect] [--minCisDistance BP]
                   [--quadrantBins N] [--minObsExp X] [--minRatio X] [--scoreFDR Q]
                   [--detectFDR Q] [--matchTolerance BINS] [--weightColumn NAME]
                   [--outBedpe FILE] [--outRanked FILE] [--minSpread X]
                   [--excludeJunctions BEDPE] [--excludeCornerBp BP]
                   [--minEndDistance BP] [--secondaryWindow BP]
                   [--proposalZ Z] [--bandMaxDistance BP] [--bandProposalZ Z]
                   [--discoveryResolutions N [N ...]] [--discoveryProposalZ Z]
                   [--cnv] [--cnvResolution BP] [--cnvPenalty X] [--cnvMinStep X] [--cnvMinBins N]
                   [--cnvMinZ Z] [--cnvGainLog2 X] [--cnvRescueCoverage X] [--cnvAnchored]
                   [--outCopyRatio FILE]
                   [--regionMinSupport N] [--problemMode {add,replace}] [--dropProblemRegions]
                   [--regionsFile REGIONSFILE [REGIONSFILE ...]]
                   [--resources RESOURCES [RESOURCES ...]]
                   [--problemFile PROBLEMFILE [PROBLEMFILE ...]]
                   [--resourceDir RESOURCEDIR] [--regionsMode {restrict,relax}]
                   [--species SPECIES]
                   [--threads INT] [--help] [--version]
```

`hicMatrixStructuralVariants` scores junctions from read-level calling against the balanced contact matrix and detects structural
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
| `--minObsExp X`, `--minRatio X` | Smallest obs/exp of the predicted quadrant and smallest ratio to the larger adjacent one (defaults 2.0, 1.5). |
| `--scoreFDR Q` | A scored junction is `supported` when its Benjamini-Hochberg q is at most Q (default: 0.05). |
| `--detectFDR Q` | A matrix-only candidate needs a q of at most Q over all tested corners of the genome (default: 0.01). |
| `--matchTolerance BINS` | Distance in coarse bins within which a candidate and a read junction are one event (default: 2). |
| `--weightColumn NAME` | Bin column with the balancing weights (default: weight). |
| `--outBedpe FILE` | Also write the events as BEDPE (strand + for side L, - for side R). |
| `--outRanked FILE` | Also write the `matrix_only` rows sorted by `score` (same ids as the main file, which stays in coordinate order). |
| `--excludeJunctions BEDPE` | Panel of normals or blacklist. An event whose two breakends are both within `--matchTolerance` coarse bins of an entry gets `artefact_blacklist` = `yes`, status `blacklisted` and is never `supported`. |
| `--excludeCornerBp BP` | The pixels within about BP of the corner are left out of the quadrant statistics (default: 20000; 0 keeps them). |
| `--minEndDistance BP` | A matrix-only candidate with both breakends within BP of a chromosome end gets layer `matrix_subtelomeric` (telomere clustering is a 3D feature). Read junctions are not affected (default: 2000000). |
| `--secondaryWindow BP` | The derivative block of an event is its predicted quadrant up to BP from the corner. A weaker matrix-only candidate of the same chromosome pair whose corner and predicted quadrant lie inside the block of a stronger event gets layer `matrix_secondary` and `secondary_of` (default: 10000000; 0 switches it off). |
| `--proposalZ Z` | A cis corner of the coarse scan whose statistic is above Z in the null of its distance band is proposed although the genome-wide calibration rejects it. The coarse bins smear a corner, and the calibration of a band is dominated by the structure of the compartments. A proposal is kept only when it is `supported` at the finest resolution and shows the step, the decay and the q of a candidate at the coarsest resolution as well (default: 3; 0 switches proposals off). |
| `--bandMaxDistance BP` | Also scans the cis corners between `--minCisDistance` and BP at the finest resolution, in windows of rows (default: 0, off). On the three test matrices it found further events and many more calls (see Detection of cis events). |
| `--bandProposalZ Z` | As `--proposalZ` for the band scan (default: 0). |
| `--minSpread X` | A detected candidate needs this fraction of the rows and of the columns of its predicted quadrant above obs/exp 1.5 (default: 0.5). |
| `--discoveryResolutions N [N ...]` | Extra resolutions of the cis discovery (default: 25000 50000; resolutions that the matrix lacks are left out; 0: none). They are not scored, so they add no columns. |
| `--discoveryProposalZ Z` | As `--proposalZ` for the scans of the extra resolutions (default: 4; 0: calibrated corners only). |
| `--cnv` | Switch the copy-number layer on (off by default; on heavily rearranged genomes it proposes many false corners). |
| `--cnvResolution BP` | Resolution of the coverage segmentation, the closest available (default: 50000). |
| `--cnvPenalty X`, `--cnvMinStep X`, `--cnvMinBins N` | Penalty of a segment in units of sigma^2 ln(n), smallest step between neighbouring segments (log2) and shortest segment in bins (defaults 6, 0.5, 5). |
| `--cnvMinZ Z` | Smallest Poisson z of the raw counts of the predicted quadrant of a pair of boundaries (default: 8). |
| `--cnvGainLog2 X` | A segment is a local gain when it is at least this log2 above the genome and above the median level of its chromosome (default: 0.3). |
| `--cnvRescueCoverage X` | Bins that the balancing masked are used by the copy-number layer when their coverage is at least this fraction of the median (default: 0.15). |
| `--cnvAnchored` | Also test the corners with one boundary and the other breakend anywhere on the chromosome (cis). Off by default (see Copy-number layer). |
| `--outCopyRatio FILE` | Write the copy-number segments as BEDGRAPH (copy ratio relative to the genome median). |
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
- `supported`: oe_pred >= minObsExp, oe_pred >= minRatio x the larger adjacent oe, rho < 0, spread >= `--minSpread`, and q <= `--scoreFDR`
  (see Calibration);
- `blacklisted`: the event matches an entry of `--excludeJunctions`;
- `not_supported` otherwise.

z is reported but not used for the status: it assumes Poisson counts, and real contact counts are overdispersed
(compartments, chromosome territories, copy number), so a z cut passes thousands of corners that are not
junctions.

The adjacent and not all other quadrants are the reference because a reciprocal translocation enriches both (L,R)
and (R,L); the adjacent quadrants share one side with the prediction and stay at background.

### Corner exclusion

The read pairs that make a junction are contacts of the corner pixel itself, so a junction from chimeric or artefact
reads enriches its own corner. The k x k pixels of every quadrant that are closest to the corner (k = the
`--excludeCornerBp` span in bins, at least 1 and at most half of the quadrant side: 2 bins at 10 kb, 1 bin at
100 kb) are therefore left out. O, E, the raw counts, the valid-pixel count, the spread and rho are computed on
the remaining pixels; the quadrant is "at least half valid" relative to its n x n - k x k pixels. The discovery
leaves out the same pixels.

### Calibration

The tested statistic of a corner is s = log(oe_pred), floored at 0.1: the magnitude of the enrichment of the
predicted quadrant. The step to the neighbouring quadrants is not part of s; it is a separate required filter
(ratio = oe_pred / larger adjacent oe >= `--minRatio`, reported as `ratio_R`), together with rho < 0. The null of s
is estimated from the data (Efron's empirical null): per class the bulk of s is taken as a normal distribution with
the median as centre and 1.4826 x MAD as scale. The classes are one per chromosome pair in trans (each pair has its
own coverage and copy-number structure, which a single trans null does not capture) and distance bands of the
corner in cis, one per doubling of the distance in bins. A class with too few corners uses the pooled null of cis
or trans. The p-value is the upper tail of the normal distribution at (s - centre) / scale, and q is the
Benjamini-Hochberg adjusted p-value.

- Scoring: per resolution the null comes from random corners (300 for every chromosome pair that has a scored
  row, 8000 in trans pooled, 1500 per distance band in cis, with random orientations, at least half of the
  predicted quadrant valid), scored exactly like the junctions. q is adjusted over all scored rows of that
  resolution.
- Discovery: s of every testable corner and orientation of the genome (all four quadrants at least half valid and
  with an expectation) enters a histogram per class; the null is fitted to the histogram and q is adjusted over all
  tested corners of all classes.

`spread_R` is the smaller of the fraction of the rows and the fraction of the columns of the predicted quadrant
whose obs/exp is above 1.5. An isolated hot pixel fills one row and one column, a narrow stripe one of them.

`score` is one number to rank the rows: the -log10 p of s (capped at 1e5) at the finest resolution where the row
is `supported`; `NA` when it is supported nowhere. Its scale depends on the null of the class, so scores of cis
and trans rows are comparable only roughly.

### Matrix-only candidates

At the coarsest resolution, for every chromosome pair (trans) and every chromosome (cis, distance at least
`--minCisDistance`), every bin boundary and each of the four orientations is a corner. Quadrants of n bins on each
side of the boundary (the sides share no bin) are summed with 2-D prefix sums of O and E. The coarse resolution is
read twice: the first pass fills the histograms, the second collects the corners with q <= `--detectFDR`,
oe_pred >= `--minObsExp`, ratio >= `--minRatio`, a negative rho and a spread >= `--minSpread` of the predicted
quadrant. Candidates are ranked by t x step x -rho with t = (s - centre) / scale and step = 1 - (oe_adj - 1) /
(oe_pred - 1) clamped to [0, 1]; the ranking only decides which of several overlapping candidates is kept. A
candidate is dropped when a better one has the same orientation within n bins, or when the predicted quadrants
overlap in two or more rows (columns) and lie within n bins of each other in the columns (rows). The two quadrants
of a reciprocal translocation share one row and one column only and are both kept. Each surviving candidate is
refined at the finest resolution: among the corners within one coarse bin the one with the largest
log(oe_pred / oe_adj) x -rho is taken; the position is the base before (side L) or after (side R) the bin
boundary. A candidate is reported only when it is `supported` at the finest resolution and the spread of its predicted quadrant there is at least `--minSpread`.

The pixel rows are read once per chromosome (discovery) or once per chromosome and block of rows (scoring); the
windows of the junctions are cut out of the rows in memory.

A dense block per chromosome pair is held in memory for the detection (at most 8e7 pixels; at 100 kb the largest pair
is about 6e6), so the coarse resolution should be 100 kb or coarser for a human genome.

Sources of false positives: the plaid pattern of compartments is symmetric and is removed by the ratio test; loops and
stripes are closer than `--minCisDistance` or narrow (spread); centromere and satellite edges are masked bins; copy
number changes shift the trans expectation of whole chromosomes, which the per-class null absorbs only in part.

### Extra resolutions of the cis discovery

Besides the coarse scan, a windowed scan of every corner of each chromosome runs at 25 kb and 50 kb (`--discoveryResolutions`).
It is the band scan of `--bandMaxDistance` with the distance limit lifted, at resolutions where a corner has more
contacts than at 10 kb and is sharper than at 100 kb. Quadrants are about 250 kb wide (10 bins at 25 kb, 5 at 50 kb),
so that the events of a cluster stay apart. The calibration is that of the coarse scan, per resolution and class of
distance. A corner below the calibration whose null z is above `--discoveryProposalZ` is passed on; its candidates are
refined at the finest resolution exactly as those of the coarse scan, and the finest resolution decides. Trans
corners are not searched at these resolutions: the dense block of a chromosome pair would need more than 8e7 pixels
at 25 kb. The resolution that proposed a row is in `discovery_resolution`.

### Copy-number layer

A copy loss, which the balancing masks, takes the quadrant of its junction with it; a gain gives the flat
blocks in which the decay of a junction is lost. The layer reads the copy number from the matrix itself and proposes
breakends from it.

1. Coverage. The raw row sums of the matrix at `--cnvResolution`, including the bins that the balancing masked,
   read from the raw pixels of the cool layer. Bins with less than 0.2 of the median coverage (gaps, centromeres)
   are left out of the series, and a boundary within three bins of such a bin is dropped (it is the edge of
   unmappable sequence).
2. Segmentation. log2 of the coverage relative to the genome median, per chromosome, by penalised least squares
   (optimal partitioning; segments of at least `--cnvMinBins` valid bins; the penalty of a segment is
   `--cnvPenalty` x sigma^2 x ln n with sigma from the median absolute deviation of the differences of neighbouring
   bins, which steps do not affect). Neighbouring segments whose means differ by less than `--cnvMinStep` are merged,
   smallest difference first. The level of a segment is the median of its bins; the zero of the scale is the median
   of the segment levels weighted by their bins, which assumes that most of the genome is at the ploidy of the
   sample. The ratios are relative to that level and are not absolute copy numbers. `--outCopyRatio` writes
   the segments (chromosome, start, end, copy ratio). The coverage carries the biases of Hi-C (restriction site
   density, GC, mappability) at the scale of a few bins. The layer does not correct for them, because the
   matrix holds no sequence; the step threshold and the minimal length keep them from becoming boundaries, at the price
   of events with a small step. A boundary is a candidate, not a call.
3. Rescue of masked bins. The balancing masks the bins of a copy loss. For the corners of this layer a masked bin
   with at least `--cnvRescueCoverage` of the median coverage is taken back with the multiplier alpha / coverage, with
   alpha the median of multiplier x coverage over the bins of the balancing, and its pixels are read raw. The expected
   values are those of the balanced bins, and z is computed on the raw counts. Rows that the layer proposed are also
   scored with the rescued bins, at every resolution. Other rows are scored as before.
4. Corners. Every pair of boundaries is tested: two boundaries of one chromosome at least `--minCisDistance` apart,
   and boundaries of two chromosomes. The corners within two bins of both boundaries are evaluated at the resolution
   of the segmentation, in the four orientations, with n = 10 bins per quadrant side at 50 kb. A corner is kept
   when obs/exp, the ratio to the adjacent quadrants and the decay are those of a candidate and the Poisson z of the
   raw counts of the predicted quadrant is at least `--cnvMinZ`. The candidates are refined within three bins at the
   finest resolution (with the rescued bins) and merged with those of the other scans. They need the same support
   at the finest resolution (q, ratio, spread, decay) as every matrix candidate, but not the step at the coarsest
   resolution, which smears them. With `--cnvAnchored` the corners with one boundary and the other breakend anywhere on the
   chromosome are tested as well; on U-937 this found no further validated event and lowered the precision.
5. Flat blocks. When the segment kept at each of the two breakends is a local gain (at least `--cnvGainLog2` above the
   genome and above the median level of its chromosome) the decay of the quadrant is not asked: two amplified
   segments joined at a junction give a block of uniform enrichment whose edge is the corner (rho near 0). This applies
   to every row, read junctions included, and to the choice of the refined corner (the sharpest step of the block).
   A chromosome that is gained as a whole is not a local gain, so that +8 or +13 does not relax the test.

Every row reports the copy number at its breakends: `cn_ratio1` and `cn_ratio2` are the copy ratios of the segment on
the kept side of the breakend (two bins away from it, so that a breakend a bin off the boundary is not missed), and
`cn_step1`, `cn_step2` the log2 of that segment relative to the segment on the lost side. A deletion has a
positive step at both breakends, a duplication a negative one at both.

### Layers of the matrix-only candidates

- `matrix_only`: the primary candidates.
- `matrix_cnv`: a primary candidate that only the copy-number layer proposed (no scan of the matrix found it).
  Counted and ranked with `matrix_only` (`--outRanked`).
- `matrix_secondary`: a weaker candidate inside the derivative block of a stronger `both` or `matrix_only` event.
  An inserted segment contacts the whole receiving chromosome arm with distance decay, so many bin boundaries of the
  enriched block look like corners. The events are ordered by `score`, then `read support`, then position, so the
  result is deterministic; `secondary_of` is the id of the primary. Not counted as `matrix_only`.
- `matrix_subtelomeric`: both breakends within `--minEndDistance` of a chromosome end. `end_distance` (every row) is
  the distance of the nearer breakend to its chromosome end.

`hicPlotStructuralVariants` ignores rows of these two layers.

### Merge

A matrix candidate and a read junction are one event when they lie on the same chromosome pair (either order), both
breakends are within `--matchTolerance` coarse bins and the sides are equal. The output has one row per event. Read
junctions with support >= `--minSupport` have layer `both` when any resolution is `supported`, else `read_only`.
Unmatched matrix candidates have layer `matrix_only`, the refined positions, and `NA` in the read columns. A matching
read junction below `--minSupport` is named in `nearest_read_junction` (`chrom:pos:side-chrom:pos:side:support`).

## Output

A header line and `#` comment lines (version, matrices, resolutions, thresholds). Columns: `id`, `chrom1`, `pos1`,
`side1`, `chrom2`, `pos2`, `side2`, `type`, `size` (NA in trans), `support_dedup`, `partners1`, `partners2`, `layer`,
`position_precision` (`bp` or the bin size), then per resolution `oe_pred_R`, `oe_adj_max_R`, `oe_opp_R`, `ratio_R`, `spread_R`, `z_R`, `p_R`, `q_R` (of s), `rho_R`, `status_R`, then `nearest_read_junction`,
`nearby_junctions` (the number of other rows within two coarse bins at both breakends, to explain a neighbour that
enriches an adjacent quadrant), `score`, `artefact_blacklist`, `end_distance`, `secondary_of`, `discovery_resolution`
(the resolution of the scan that proposed a matrix candidate; NA for read junctions), `cn_ratio1`, `cn_ratio2`,
`cn_step1`, `cn_step2` (NA without the layer) and the pass-through columns of the input. The rows are sorted by
the chromosome order of the matrix and the position. The type of a matrix-only event is `interchromosomal`,
`deletion_like` (L-R with A < B), `duplication_like` (R-L) or `inversion_like` (L-L, R-R).

```bash
$ hicMatrixStructuralVariants --matrix sample.mcool --junctions junctions.tsv --outFileName sv.tsv --threads 8
```

## Detection of cis events

The coarse scan evaluates every bin boundary as a corner with the log of the observed over expected value of its
four quadrants, calibrated per distance band. A large deletion, duplication or inversion is a corner at a long
distance, where a 100 kb bin holds few contacts, and it lies in a hot region (a rearranged block or an amplicon)
in which the coarse bins give several orientations similar statistics. Three things decide the result.

- Proposals (`--proposalZ`): a corner below the calibration is passed on to the finest resolution, which decides.
- Suppression: in cis a corner suppresses only corners of its own orientation within half a quadrant, so that events
  that share a breakend stay apart. After the refinement (window of one quadrant in cis, one coarse bin in trans) the
  corners of one hot region are merged: the corner with the largest step times decay at the finest resolution stays,
  and a corner of the other orientation whose predicted quadrant overlaps it is a flank.
- Band scan (`--bandMaxDistance`): off by default, because its calls are not specific enough.


## Copy-number layer and extra resolutions: measured

U-937 (hg19, Arima, nanopore reads as truth, calls scored by reads that span both breakends, padding 100 kb):
without the layers 7 of 20 `matrix_only` calls are supported and the combined `both` + `matrix_only` calls recover
23 of 46 validated junctions; with the defaults 8 of 22 `matrix_only` and 4 of 9 `matrix_cnv` calls are supported
and the combined calls recover 27 of 48. At the default proposal threshold of 4 the 25 kb and 50 kb scans add no validated
junction to the copy-number layer (27 of 47 without them). At 3 an earlier configuration reached 31 of 49, with twice
as many `matrix_only` calls (65 instead of 31). The junction chr1:88.85 Mb -
chr5:132.50 Mb, which the 10 kb decay test rejected, is called by the layer at chr1:88.85 Mb and chr5:132.51 Mb. On a
simple karyotype (MOLM-13) the layer reports the gain of chromosome 8 (copy ratio 2.2) and of chromosome 13
(1.2 with a loss of the short arm), and the calls that touch these chromosomes are unchanged. On the heavily
rearranged K562 genome the layer proposes several hundred boundary pairs and none of them matches the truth list:
the coverage of such a genome has many steps, and the corner test at 10 kb does not separate them. The layer is
therefore off by default and switched on with `--cnv`; the numbers above for U-937 and MOLM-13 are with `--cnv`. The layers do not recover the chr15 cluster of U-937, whose breakends are not
steps of the coverage.

## Search modes and resources

The default scores every read junction and scans the whole genome. With the options of this section (specification: `docs/sv_resources_spec.md`) known regions restrict the search, or known problem regions are excluded. With none of them the output is byte-identical to the one without them: no column, no comment line and no counter is added.

| Option | Meaning |
|---|---|
| `--regionsFile BED [BED ...]` | Intervals (0-based, half open). The chromosome names and lengths are checked against the first matrix; a wrong naming or genome build is an error. |
| `--resources [BUILD:]NAME[,NAME ...]` | Region resources of the manifest of the resource folder (for example `hg38:fusion_breakpoints`), used as `--regionsFile`; resources of the role `problem` are problem regions. `--resourceDir` or the environment variable `HICX_SV_RESOURCES` select the folder. The checksum of every file is verified. |
| `--regionsMode {restrict,relax}` | `restrict` (default with intervals): only read junctions and matrix-only candidates with a breakend in an interval are scored and reported. `relax`: all of them, the intervals only set the column `in_region` and `--regionMinSupport`. |
| `--regionMinSupport N` | A read junction with a breakend in an interval needs the smaller of `--minSupport` and N (default 0: the same threshold inside and outside). |
| `--problemFile BED [BED ...]` | Problem regions (low mappability, segmental duplications, blacklists). The events with a breakend in them are artefacts like the entries of `--excludeJunctions`: `artefact_blacklist` = `yes`, status `blacklisted`, never `supported`; a matrix-only candidate in them is dropped. |
| `--problemMode {add,replace}` | `add` (default): problem regions and `--excludeJunctions` act together. `replace`: the problem regions are used instead of `--excludeJunctions`. |
| `--dropProblemRegions` | Remove the events in problem regions instead of marking them. |

A breakend is in a region when its bin of the finest resolution overlaps it. Intervals add the column `in_region` and problem regions the column `in_problem_region` (1 or 0), after `cn_step2`, only when the option is given; a line `# regions:` records the mode and the counts. In restrict mode the scans of the matrix are not restricted, because the null of the detection is calibrated over all corners of the genome: the matrix-only candidates are the subset of the unrestricted ones with a breakend in an interval. The scored junctions are only the ones in an interval, so the Benjamini-Hochberg q of a row is taken over fewer rows. The output does not depend on the number of threads.
