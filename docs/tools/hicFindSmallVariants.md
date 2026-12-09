# hicFindSmallVariants

Finds small insertions, deletions and tandem duplications (ITDs) of about 3 bp to 1 kb in Hi-C reads. New in HiCExplorer 4.1.

```text
usage: hicFindSmallVariants --bam BAM --reference REFERENCE --outFileName OUTFILENAME
                            [--enzyme {arima,arima4,mboi,dpnii,nlaiii,hindiii,none}]
                            [--regions REGIONS [REGIONS ...]]
                            [--minLength MINLENGTH] [--minSupport MINSUPPORT]
                            [--chunkSize CHUNKSIZE] [--threads THREADS]
                            [--help] [--version]
```

Below the size at which the aligner splits a read (`SA` tag), an event is visible as an insertion or deletion inside one alignment, or as a soft clip at the event boundary. Hi-C libraries are sequenced deeply at loci of interest only in the sense that every read is an unbiased genomic read, so the tool treats the library like whole genome sequencing, with the Hi-C ligation junctions removed. The method is that of the small indel caller of the Hi-C discarded reads work; `hicFindSmallVariants` gives the same table as that prototype.

## Method

**Events.** Reads with mapping quality of at least 20 that are neither unmapped, secondary nor supplementary are used. An event is one of:

- a CIGAR deletion of at least `--minLength` bases (type `DEL`),
- a CIGAR insertion of at least `--minLength` bases. When the inserted bases occur in the 2n bases around the insertion point of the reference, or are a rotation of the n bases that follow it, the insertion is a tandem duplication (type `DUP`, start at the closest copy), otherwise an insertion with known sequence (type `INS`),
- a soft clip of at least 10 bases. The 12 clipped bases next to the clip point are searched within 1 kb of the clip point in the reference. A match after the clip point means a deletion of the gap (the closest match is used), a match before it a tandem duplication of the distance (type `DUP`). A clip that matches nothing is an insertion of unknown sequence (type `INS?`, length of the clip).

Soft clips with a ligation motif of the enzyme within 10 bases of the clip point in the read are skipped. With `--enzyme none` (Micro-C, Omni-C) no clip is skipped.

**Support.** Events are keyed by type, 0-based start and length (and the inserted sequence for `INS`). The supporting molecules are collapsed by the mapped read ends, the strand and the length of the read sequence, so PCR duplicates count once. A read pair is one molecule: when both mates carry the event, it counts once (`--countMolecules pair`, the default; the first version of the tool counted the two mates separately, `--countMolecules outerEnds`). Only the `support` column and the filtering by `--minSupport` and the order that follow from it change. Events with fewer than `--minSupport` molecules are dropped.

**Allele fraction.** For each event the 20-mer across the event (10 bases on each side of the junction, `mutant`) and the 20-mer of the reference at the same point (`reference`) are taken from the reference. The reads in 300 bp around the start of the event (all except secondary and supplementary records; for a tandem duplication whose junction, where the reference k-mer lies, no read of that window reaches, also the reads in 300 bp around the junction at start + length) are searched for either k-mer on both strands. The molecules, identified by read name before a `/`, start and strand, that contain the mutant k-mer and those that contain the reference k-mer are counted; `af` is the first number divided by the sum of both (`INS?` has no k-mer and gets 0). For a tandem duplication `ref_reads` is the number of molecules with the reference k-mer minus the number with the mutant k-mer (not below 0), because the duplicated allele has the reference k-mer too, at the end of its second copy, and every molecule that covers the junction has it once; the molecules of the reference allele are the rest. The other events have `ref_reads` as the second number. Before 4.2 a duplication counted all molecules with the reference k-mer, so its `af` was too low (about `m / (w + 2m)` for `m` duplicated and `w` reference molecules).

**Fill-in flag.** A 4 bp `INS` or `DUP` that is a rotation of the fill-in of a restriction site end (GATC, GANTC) is flagged `ligation_fillin?`. It can be a ligation product, or a true insertion next to a restriction site such as the NPM1 type A mutation.

## Micro-C and Omni-C (`--assay microc`)

Without a restriction motif, the short range ligations that dominate Micro-C (below 1 kb) look like deletions and duplications in the soft clips of a single read: the read stops mapping and continues a few hundred bases further. With `--assay microc` (`--enzyme` is ignored) the evidence of a soft clip counts only when independent molecules clip at the identical pair of positions more often than the ligations of the library predict. The test is that of `hicFindJunctions --assay microc`: the clip events of the library (type, start and length, from the 12 base search) are the observations, molecules are read pairs (read names; PCR duplicates collapsed by the outer ends), the null below the window size is the collision rate of molecule pairs per distance bin of the library itself, and the call needs `--minExactMolecules` molecules with q at most `--assayFDR`. Insertions and deletions inside one alignment (CIGAR `I`, `D`) are not affected. `INS?` events (a clip that matches nothing nearby) are not reported, because in this assay every ligation partner produces one.

`support` is the number of molecules of the CIGAR evidence plus the clip molecules when the clip evidence is genomic. The table has the extra columns `clip_molecules` (exact molecules of the clip evidence), `ligation_expected`, `p_recurrence`, `q_recurrence` and `assay_class` (`genomic`, `uncertain`, `ligation`, or `cigar` for an event without clip evidence). Events whose support falls below `--minSupport` are not written. `--assay hic` (the default) leaves the table unchanged.

## Output

One tab separated line per event after a header line, by decreasing support:

| Column | Meaning |
|---|---|
| `chrom`, `start0`, `type`, `length` | the event, `type` is `DEL`, `DUP`, `INS` or `INS?` |
| `ins_seq` | inserted sequence (`INS` only) |
| `support` | distinct molecules |
| `cigar_reads`, `clip_reads` | reads that gave the event through a CIGAR operation, through a soft clip |
| `ref_reads` | molecules with the reference 20-mer |
| `af` | allele fraction |
| `flag` | `ligation_fillin?` or empty |
| `outward_pairs` | `DUP` only (empty for the other types): molecules, read pairs whose two mates lie inside `[start - 50, end + 50]` and face outward (left mate on the reverse, right mate on the forward strand), with `end = start + length`. In a tandem duplication such a pair joins the end of one copy to the start of the next, so the value is evidence of the duplication that does not use a k-mer or a clip. The mates are separate alignments, paired by the read name up to `/`; primary alignments with MAPQ 20 or more. A molecule is the read name with the outer positions of the pair (`--countMolecules pair`, default) or the outer positions alone (`outerEnds`) |
| `copy_ratio` | `DUP` only: the reads whose midpoint lies inside `[start, end)` divided by the mean of the reads of the two flanks `[start - length, start)` and `[end, end + length)` of the same length (3 decimals, `NA` without reads in the flanks). The same read filters; reads collapsed like the support molecules. About 1 without a copy number change, above 1 when the duplicated segment has more copies |

`outward_pairs` and `copy_ratio` are support columns: no call is filtered on them. They are the last two columns, after the columns of `--assay microc`, `in_region` and `in_problem_region`, and are computed from one extra fetch of `[start - max(length, 50), end + max(length, 50))` per `DUP` event; all other columns are unchanged.

## Search modes

With none of the options below the output is unchanged (`docs/sv_resources_spec.md`). `--regionsFile BED` and the region resources of `--resources` (for example the hot spots of small variants of the resource folder; `--resourceDir`) give intervals (0-based, half open; names and lengths are checked against the BAM header). `--regionsMode restrict` (default with intervals) reads only the intervals, a read that overlaps two intervals once, and reports the events that start in an interval, with the counts of the genome-wide search. With `--regionsMode relax` the search is genome-wide (or limited by `--regions`) and the intervals only lower the threshold: `--regionMinSupport N` replaces `--minSupport` of an event that starts in an interval by the smaller of the two (`--minLength` is not changed). The columns after `flag` are `in_region` (1 when the event starts in an interval) and, with `--problemFile` or resources of the role `problem`, `in_problem_region`; `--dropProblemRegions` removes these events. `outward_pairs` and `copy_ratio` follow them.

## Parallelism

The BAM must be coordinate sorted and indexed. The regions are cut into tasks of `--chunkSize` bases that are processed by `--threads` threads and merged in position order, so the output is byte-identical for every thread count and every chunk size.

## Differences to the prototype

The tool accepts the enzymes `dpnii` and `nlaiii` in addition to those of the prototype, `--regions` is optional (default: every reference of the header), and the number of events is written to the standard error stream instead of the standard output. The prototype stops with an error for an event within 10 bases of the start of a chromosome (negative k-mer coordinate) and for a read without sequence that carries an insertion or a clip; the tool clamps the coordinate to 0 and ignores the insertions and clips of a read without sequence.
