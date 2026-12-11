# hicPrepareVariantBam

Pairs, fixes, sorts and duplicate-marks the per-mate BAM files of a Hi-C library for variant calling. New in HiCExplorer 4.1.

```text
usage: hicPrepareVariantBam --mate1 MATE1 --mate2 MATE2 --outFileName OUTFILENAME
                            [--mask MASK] [--duplicateWindow DUPLICATEWINDOW]
                            [--metrics METRICS] [--tmpDir TMPDIR] [--sortMemory SORTMEMORY]
                            [--noIndex] [--threads THREADS]
                            [--help] [--version]
```

Hi-C reads are genomic reads, so a Hi-C library can be used like a whole genome sequencing library to call small variants. Two properties of Hi-C reads need handling first. The mates are mapped separately and their pairs are never proper pairs, so the pairing and the duplicate removal of a sequencing pipeline do not apply. The bases next to a ligation junction are unreliable. `hicPrepareVariantBam` prepares the BAM file for a caller such as bcftools. The calling itself, and phasing, stay with the callers. The steps are those of the Hi-C as WGS pipeline of the Hi-C discarded reads work, and the records are those of that pipeline (samtools 1.21).

## Method

**Pairing.** The two BAM files hold the same reads in the same order. The tool walks both together and writes, for each read name, the records of mate 1 followed by those of mate 2. The flags are set to paired (0x1) and first or second in pair (0x40 or 0x80), and the flags proper pair, mate unmapped and mate reverse (0x2, 0x8, 0x20) are cleared before the mate information is filled in. Duplicates are therefore found by the 5' ends of both mates, also for contacts between chromosomes. Files that are out of step (different read names at the same position) are an error.

**Masking.** The aligner may extend a few bases across the ligation junction, and the fill-in of a restriction site duplicates bases at it. Every aligned base within `--mask` bases of a soft clip gets base quality 2, so that callers with a base quality threshold (such as `bcftools mpileup -Q 20`) ignore it. Hard clips and records without qualities are not masked.

**Mate information.** For the two primary records of a read, the mate reference and position, the mate flags (reverse, unmapped), the insert size, the mapping quality of the mate (`MQ`), the CIGAR of the mate (`MC`) and the mate score (`ms`, the sum of the base qualities of at least 15) are filled in, as `samtools fixmate -m` does. Records are sanitised as in that command: alignments that run past the end of a reference become soft clips, unmapped records lose their CIGAR, mapping quality and `NM`, `MD`, `CG`, `SM` tags, and an unmapped mate takes the position of its mapped mate.

**Sorting and duplicates.** The records are sorted by reference, position and strand (stable, unmapped records last) and duplicates are marked as `samtools markdup` does in its default mode. Pairs with the same unclipped 5' positions and orientation of both mates are duplicates, and the pair with the highest score (own and mate score) is kept; ties are decided by the read name. A read whose mate is unmapped is compared with single reads and with the first mates of pairs. Reads further apart than `--duplicateWindow` are not compared. Secondary, supplementary, unmapped and QC fail records are written unchanged.

## Output

A coordinate sorted BAM file with an index (`.bai`, or `.csi` for very long references), with `@HD SO:coordinate` and an `@PG` line of the tool. With `--metrics` the statistics of `samtools markdup -s` (reads examined, pairs, duplicates, estimated library size) are written to a file. The BAM file does not depend on `--threads`, `--sortMemory` or `--tmpDir`.

## Search modes

`--regionsFile BED` and the region resources of `--resources` (`--resourceDir`; 0-based, half open, names and lengths checked against the header) write the subset of a hot spot. With `--regionsMode restrict` (default with intervals) only the read pairs of which a mapped record overlaps an interval, and the pairs without any mapped record (the unplaced tail), are written. The mates that lie outside the intervals stay in the file by name, so every pair is whole; the duplicate statistics are those of this subset, and `--regionsMode relax` writes every pair (the tool has no threshold that intervals could lower). `--problemFile BED` and resources of the role `problem` (low mappability, segmental duplications, blacklists) are the mask of regions: the aligned bases inside them get base quality 2, like the bases next to a soft clip, so that callers with a base quality threshold ignore them (the mate score tag `ms` follows the qualities). The options given are part of the `@PG` line; without them the file is unchanged.

## Memory

Records are held in memory until `--sortMemory` megabytes are reached. Then they are sorted and written to a temporary run in `--tmpDir`, and the runs are merged. The duplicate search holds the records of a window of `--duplicateWindow` bases.

## Differences to the prototype pipeline

A single tool replaces the four commands and the pipes between them. The tool checks that both files have the same reference sequences. The proper pair check of `samtools fixmate` is not needed, because the flag is cleared beforehand. The options of samtools that the pipeline does not use are not available (supplementary and optical duplicate handling, barcodes, read groups, removing duplicates).
