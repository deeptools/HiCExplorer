# hicFindJunctions

Finds genomic junctions, the candidate breakpoints of structural variants, in the split reads of a Hi-C library. New in HiCExplorer 4.1.

```text
usage: hicFindJunctions --bam BAM --reference REFERENCE --outFileName OUTFILENAME
                        [--enzyme {arima,arima4,mboi,dpnii,nlaiii,hindiii,none}]
                        [--regions REGIONS [REGIONS ...]]
                        [--clipWindow CLIPWINDOW]
                        [--clusterDistance CLUSTERDISTANCE]
                        [--minSupport MINSUPPORT] [--chunkSize CHUNKSIZE]
                        [--threads THREADS]
                        [--help] [--version]
```

A Hi-C read that spans a rearrangement is aligned in pieces, the primary alignment and the hits listed in its `SA` tag. Every two consecutive pieces of a read give a junction. Most junctions of a Hi-C library are not rearrangements but ligations of two restriction fragments. The tool removes them with two tests and reports what remains, clustered and with the number of independent molecules that support it. The method is that of the read level junction caller of the Hi-C discarded reads work; `hicFindJunctions` gives the same calls as that prototype.

## Method

**Pieces.** For a primary read with mapping quality of at least 20 and an `SA` tag, the pieces are ordered along the read. Query coordinates are taken in the orientation of the `SEQ` field of the primary record, so a piece on the other strand has its coordinates mirrored. A junction between two pieces needs both pieces to span at least 20 bases of the read and to have mapping quality of at least 20.

**Breakends.** A junction joins two reference positions. A breakend is a chromosome, a 0-based position and a side. Side `L` means that the retained piece of the read lies to the left of the position, so that the junction follows the position. Side `R` means that it lies to the right, so that the junction precedes the position. For a piece on the strand of the primary record the left piece ends at its last reference base (`L`) and the right piece starts at its first reference base (`R`); a piece on the other strand has the sides exchanged.

**Ligation tests.** A junction is a Hi-C ligation and is dropped when a ligation motif of the enzyme lies within 10 bases of the split point in the read, or when the reference has a restriction site within 4 bases of both breakends (the motif was clipped or mismatched in the read). The motifs per enzyme are:

| Enzyme | Ligation motif in the read | Restriction site in the reference |
|---|---|---|
| `arima` | GATCGATC, GANTGATC, GANTANTC, GATCANTC | GATC, GANTC |
| `mboi`, `dpnii` | GATCGATC | GATC |
| `nlaiii` | CATGCATG | CATG |
| `hindiii` | AAGCTAGCTT | AAGCTT |
| `none` | no test (Micro-C, Omni-C) | no test |

**Clip realignment.** With `--clipWindow N`, soft clips of at least 20 bases of reads with mapping quality of at least 20 are realigned when the clipped part has no confident `SA` piece. Short clips are often not placed by the aligner genome-wide, but they are found within a short distance of the clip point in the case of a deletion, a tandem duplication or an inversion. The clip is searched ungapped on both strands within N bases of the clip point, starting from exact seeds. Up to two mismatches are allowed for clips of up to 40 bases and 5% of the clip length above. The best placement must be unique, with at least two mismatches fewer than the second best, and a seed with more than 64 occurrences in the window (a repeat) abandons the clip. The ligation tests apply to these junctions as well.

**Clustering and support.** Junctions with the same chromosomes and sides whose two positions lie within `--clusterDistance` bases of the first one are one call. PCR duplicates are collapsed: reads with the same outer mapped ends and the same junction count as one molecule. A read pair is one molecule: when both mates read the same junction (overlapping mates), it counts once (`--countMolecules pair`, the default; the first version of the tool counted the two mates as two molecules, `--countMolecules outerEnds`). Only the `support_dedup` column and the order and filtering that follow from it change; `support_reads`, positions and all other columns are the same. The reported position is the most frequent one of the cluster. Calls with fewer than `--minSupport` molecules are dropped and the others are listed by decreasing support.

## Output

The first line starts with `#` and lists how many pieces and reads each filter removed (`reads_with_SA`, `junction_low_quality`, `junction_ligation_motif`, `junction_ref_site`, `junction_trivial`, `junction_genomic`, and with `--clipWindow` `clip_realigned`, `clip_ref_site`, `clip_trivial`, `junction_clip`). Then one line per call:

| Column | Meaning |
|---|---|
| `chrom1`, `pos1`, `side1`, `chrom2`, `pos2`, `side2` | The two breakends, the first one the smaller by chromosome name, position and side. |
| `type` | `deletion-like` (sides L, R), `duplication-like` (R, L), `inversion-like` (equal sides) or `interchromosomal`. |
| `support_dedup` | Number of distinct molecules. |
| `support_reads` | Number of reads. |
| `gap` | The most frequent distance between the two pieces on the read: positive for inserted bases, negative for microhomology. |
| `partners1`, `partners2` | Number of clusters that have a breakend in the same 50 base bin, counted before the support filter. A genomic breakend has one or two, ligation and repeat hubs many. |

The output does not depend on `--threads` or `--chunkSize`.

## Micro-C and Omni-C (`--assay microc`)

Restriction enzyme Hi-C separates ligations from genomic junctions by the filled-in ligation motif at the split point and by restriction sites at both breakends. Micro-C and Omni-C fragment the chromatin with MNase or DNase, so there is no motif and no site: a ligation and a genomic junction look identical in a single read (the read stops mapping and continues elsewhere). With `--enzyme none` every split is a candidate and the read layer floods; short ligations below 1 kb dominate.

`--assay microc` uses the signal across molecules. A genomic junction is part of the DNA sequence, so every independent molecule splits at the identical base pair on both breakends, usually with different outer ends and different ligation partners. A ligation joins two random MNase ends, so independent molecules rarely share both exact positions.

**Candidates and molecules.** Every split of consecutive pieces is a candidate (no motif or site test, `--enzyme` is ignored). A microhomology at the split is left-normalised: the cut is moved over every base that agrees with both reference placements, and of the two extreme placements the one with the smaller breakend pair is used, so reads of the same junction agree in either read orientation. A molecule is a read pair, identified by the read name (a suffix after `/` is ignored). A junction read by both overlapping mates counts once, and reads with identical outer ends are PCR duplicates of one molecule. (`--assay hic` counts a read pair as one molecule as well, with the PCR duplicate rule of the outer ends only.)

**Recurrence.** Junctions are clustered as usual (`--clusterDistance`). For each cluster the modal position of both breakends is the pair (`pos1`, `pos2`) with the most molecules, and `exact_molecules` is their number.

**The null.** Let `n` be the number of molecules whose breakends lie in the windows of `--nullWindow` bases around the two breakends of the call. If all of them were ligations, the number of other molecules that share both exact positions with a given molecule would be Poisson with mean `ligation_expected = (n - 1) rho`. `rho`, the chance that two independent ligation molecules of the two windows share both exact positions, is measured from the library:

- Beyond the window size (and for trans pairs) the two ends of a ligation are independent, so `rho` is the product of the frequencies with which the two breakend positions are hit by the splits of any partner in their windows. The molecules of the call are left out of both frequencies, and a window is counted as at least as many positions as it is wide, so that an empty window does not make the call insignificant.
- Below the window size the two ends are not independent (the two ends of one nucleosomal fragment), and `rho` is the collision rate of the library: of all pairs of molecules that share a cell of `--nullWindow` bases on both axes, the fraction that share both exact positions, per cis distance bin (two bins per octave). Bins with fewer than 5000 pairs borrow from the neighbouring bins. With `--nullCalibration heldout` the chromosomes of one index parity use the rate of the other parity, so that a call does not enter its own null.

`--nullCurve` writes, per distance bin, the pairs and collisions of the two halves and of all chromosomes, `rho_all` and `rho_independent` (the collisions that independence of the ends would predict for the same pairs). Where `rho_all` far exceeds `rho_independent` (large distances, sparse cells) the observed collisions are real junctions and duplicates, which is why the independence model is used there.

**Test and classes.** `p_recurrence` is the Poisson upper tail of at least `exact_molecules - 1` other molecules, times the number of distinct exact positions in the two windows (any of them could have been the anchor). `q_recurrence` is the Benjamini-Hochberg value over all clusters with at least two exact molecules. `assay_class` is `genomic` (at least `--minExactMolecules` molecules and q at most `--assayFDR`), `uncertain` (two or more exact molecules, not genomic) or `ligation` (one exact molecule). By default the genomic and uncertain calls with at least `--minSupport` molecules are written; `--keepLigation` adds the ligation clusters.

**More columns.** `position_spread` (the larger median absolute deviation of the two breakend positions in the cluster, bp), `partner_loci` (distinct 10 kb loci of the mates and other pieces of the molecules of the call), `multi_joint_molecules` (molecules of the call with two or more joints over both mates), `cluster_molecules` (molecules of the whole cluster). Partner loci and joints of the mates come from a second pass over the whole BAM, which looks the records of the called molecules up by name. `partner_loci` and `multi_joint_molecules` are reported only and do not enter the classification. The summary (`--assaySummary`) gives the library's multi-joint rate: the fraction of read pairs with a split that have two or more joints over both mates, in all pairs and outside the pairs of genomic calls. A ligation molecule with two visible joints is a multi-way ligation, so the rate measures how often a second joint is expected beside a ligation.

The columns appear after the columns of the other options. The first line lists the usual counters and, additionally, `records_primary`, `assay_clusters`, `assay_points`, `assay_tested`, `assay_genomic`, `assay_uncertain`, `split_pairs` and `multi_joint_pairs`. The output does not depend on `--threads` or `--chunkSize`.

## Required arguments

| Flag | Meaning |
|---|---|
| `--bam BAM, -b BAM` | Coordinate sorted and indexed BAM file with all mates of the Hi-C library, aligned with `SA` tags. |
| `--reference REFERENCE, -r REFERENCE` | Indexed reference FASTA the reads were aligned to. A missing `.fai` is created next to the file. |
| `--outFileName OUTFILENAME, -o OUTFILENAME` | Output table. |

## Optional arguments

| Flag | Meaning |
|---|---|
| `--enzyme` | `arima`, `mboi`, `dpnii`, `nlaiii`, `hindiii` or `none`. (Default: arima). |
| `--assay {hic,microc}` | Library type. `hic` (default): restriction enzyme Hi-C, nothing changes. `microc`: Micro-C and Omni-C (MNase or DNase fragmentation, no restriction motif); see [Micro-C and Omni-C](#micro-c-and-omni-c-assay-microc). `--enzyme` is ignored. |
| `--minExactMolecules N` | (`microc`) Molecules at the modal position needed for a genomic call. (Default: 3). |
| `--assayFDR FDR` | (`microc`) Largest q-value of a genomic call. (Default: 0.01). |
| `--nullWindow BP` | (`microc`) Width of the window around each breakend and cell size of the empirical null. (Default: 1000). |
| `--nullCalibration {heldout,all}` | (`microc`) The empirical short-range null of the chromosomes of one index parity is estimated from the other parity (`heldout`, default) or from all. |
| `--matrix COOL` | (`microc`) Contact matrix of the same library (cool, or `file.mcool::/resolutions/N`, fixed bin size). The number of molecules that join the two windows of a call by chance is the larger of the observed number and the number expected from the contact count of the pixel (the library's split observations per contact times the pixel count, scaled to the window area), so that a window with few observed splits in a dense pixel does not look quiet. |
| `--keepLigation` | (`microc`) Also write the clusters classified as ligation. |
| `--nullCurve FILE` | (`microc`) Write the null model per distance bin. |
| `--assaySummary FILE` | (`microc`) Write the library summary (also printed on standard error). |
| `--countMolecules {pair,outerEnds}` | (`hic`) `pair` (default): a read pair is one molecule. `outerEnds`: the outer ends of each mate alone, as in the first version of the tool. |
| `--polyGMask {auto,on,off}` | Drop junctions with a piece of at least 20 bases of which 80 percent or more are G, or C (the poly-G tail of a two-colour sequencer read, seen on the other strand as poly-C). Such pieces map to G-rich loci and give junctions that recur in unrelated molecules. The count is `junction_polyg` in the first line. `auto` (default): on for `--assay microc`, off for `--assay hic` (so that the hic output is otherwise unchanged). |
| `--regions REGIONS [REGIONS ...]` | Only reads that overlap these regions (`chr` or `chr:start-end`, 1-based). Default: all reference sequences of the BAM header. |
| `--clipWindow CLIPWINDOW` | Realign soft clips within this many bases of the clip point; 0 switches the realignment off. (Default: 0). |
| `--clusterDistance CLUSTERDISTANCE` | Distance in bases within which junctions form one call. (Default: 10). |
| `--minSupport MINSUPPORT` | Minimum number of distinct molecules of a call. (Default: 2). |
| `--chunkSize CHUNKSIZE` | Length in bases of the reference pieces that are processed as one task. The output does not depend on it. (Default: 8000000). |
| `--threads THREADS, -t THREADS` | Number of threads. (Default: 4). |
| `--regionsFile BED [BED ...]`, `--resources`, `--resourceDir`, `--regionsMode {restrict,relax}`, `--species`, `--problemFile BED [BED ...]` | Search modes, see below. |
| `--library FASTA [FASTA ...]`, `--classify`, `--kmer`, `--minKmerHits` | Sequence mode, see below. |
| `--regionMinSupport N`, `--dropProblemRegions` | Threshold inside intervals, removal of calls in problem regions, see below. |

## Search modes

With none of the options below the output is unchanged (`docs/sv_resources_spec.md`). `--regionsFile BED` and the region resources of `--resources` (`--resourceDir`) give intervals (0-based, half open; names and lengths are checked against the BAM header). `--regionsMode restrict` (default with intervals) reads only the intervals, a read that overlaps two intervals once, and keeps a call when one of its two breakends lies in an interval. The molecules of such a call are those whose own alignment lies in the intervals, so a trans junction that is read mostly from the other chromosome has a lower support than in the genome-wide search; `partners1` and `partners2` count only the calls seen in the intervals. With `--regionsMode relax` the search is genome-wide (or limited by `--regions`) and the intervals only lower thresholds. `--regionMinSupport N` replaces `--minSupport` and `--rescueSupport` (and with `--assay microc` `--minExactMolecules`) of a call with a breakend in an interval by the smaller of the value and N. The last columns are `in_region` (1 when a breakend lies in an interval; one column for the pair) and, with `--problemFile` or resources of the role `problem`, `in_problem_region` (1 when a breakend lies in a problem region); `--dropProblemRegions` removes these calls. `--repeatBed` and `--panelOfNormals` are independent of this.

## Sequence mode

`--library FASTA [FASTA ...]` (records may carry `class=`, `use=START-END`, `species=` and `source=` fields in the header, as for `hicFindInsertions`), the sequence resources of `--resources` and `--classify` (the same, named like the resources) form a library. The read piece retained at each breakend of a call (a piece of a split read, the soft clip of a realigned clip) is matched against it (`--kmer`, default 25; `--minKmerHits`, default 1; both strands). The columns `partner_class1`, `partner_element1`, `partner_reads1` and `partner_class2`, `partner_element2`, `partner_reads2` (appended before `in_region`) give the class and record that most reads of the call have at the breakend (`.` and 0: none) and how many. A false translocation at a non-reference transposon insertion has one side made of transposon sequence; with the transposon records of the sample species (`--species`, default from the genome build) that side is labelled `transposon`, and a transposon of another species `transposon_other_species`. A record of the species transposon wins a tie against a vector that contains the same sequence. Not available with `--assay microc`. Without these options the table is unchanged.

## Example

```bash
hicFindJunctions -b allmates.sorted.bam -r hg19.fa -o junctions.tsv \
    --enzyme arima --clipWindow 20000 --minSupport 2 --threads 16
```
