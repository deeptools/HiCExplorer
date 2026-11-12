# hicFindJunctions

Finds genomic junctions, the candidate breakpoints of structural variants, in the split reads of a Hi-C library. New in HiCExplorer 4.2.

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

**Clustering and support.** Junctions with the same chromosomes and sides whose two positions lie within `--clusterDistance` bases of the first one are one call. PCR duplicates are collapsed: reads with the same outer mapped ends and the same junction count as one molecule. The reported position is the most frequent one of the cluster. Calls with fewer than `--minSupport` molecules are dropped and the others are listed by decreasing support.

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
| `--regions REGIONS [REGIONS ...]` | Only reads that overlap these regions (`chr` or `chr:start-end`, 1-based). Default: all reference sequences of the BAM header. |
| `--clipWindow CLIPWINDOW` | Realign soft clips within this many bases of the clip point; 0 switches the realignment off. (Default: 0). |
| `--clusterDistance CLUSTERDISTANCE` | Distance in bases within which junctions form one call. (Default: 10). |
| `--minSupport MINSUPPORT` | Minimum number of distinct molecules of a call. (Default: 2). |
| `--chunkSize CHUNKSIZE` | Length in bases of the reference pieces that are processed as one task. The output does not depend on it. (Default: 8000000). |
| `--threads THREADS, -t THREADS` | Number of threads. (Default: 4). |

## Example

```bash
hicFindJunctions -b allmates.sorted.bam -r hg19.fa -o junctions.tsv \
    --enzyme arima --clipWindow 20000 --minSupport 2 --threads 16
```
