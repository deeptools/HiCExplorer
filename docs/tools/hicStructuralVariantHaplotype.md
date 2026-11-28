# hicStructuralVariantHaplotype

Assigns structural variants and small variants to a haplotype with Hi-C read pairs. New in HiCExplorer 4.2.

```text
usage: hicStructuralVariantHaplotype --bam BAM --phasedVcf PHASEDVCF --outFileName OUTFILENAME
                      [--junctions JUNCTIONS] [--eventsVcf EVENTSVCF]
                      [--minSupport MINSUPPORT] [--top TOP]
                      [--minBaseQuality MINBASEQUALITY] [--minVotes MINVOTES]
                      [--farOnly] [--holdout]
                      [--regionMinSupport REGIONMINSUPPORT]
                      [--regionsFile REGIONSFILE [REGIONSFILE ...]]
                      [--resources RESOURCES [RESOURCES ...]]
                      [--problemFile PROBLEMFILE [PROBLEMFILE ...]]
                      [--resourceDir RESOURCEDIR] [--regionsMode {restrict,relax}]
                      [--species SPECIES]
                      [--threads THREADS] [--help] [--version]
```

The haplotype that carries a variant is found from the alleles at phased heterozygous SNVs that are linked to the variant by read pairs. Whole genome reads link a variant to SNVs within the insert size (about 500 bp) and long reads within their length (10 to 100 kb). A Hi-C mate is a ligation partner and can lie megabases away, so a Hi-C read pair links a variant to phased SNVs far beyond the variant. The phasing itself comes from outside (HapCUT2 with `--hic 1`, or WhatsHap) and is not part of this tool. The method is that of the event haplotype caller of the Hi-C discarded reads work; `hicStructuralVariantHaplotype` gives the same table as that prototype.

## Input

- `--bam`: coordinate sorted, indexed BAM of paired Hi-C reads with mate fields and duplicates flagged, as written by [hicPrepareVariantBam](hicPrepareVariantBam.md).
- `--phasedVcf`: phased SNVs of the first sample (`GT` `a|b` with `a` different from `b`, and `PS`). Records with an unphased, homozygous or missing genotype, without `PS`, or that are not single-base substitutions are ignored. Haplotype 1 is the allele of the first `GT` field. A later record at the same position replaces an earlier one.
- `--junctions`: the table of [hicFindJunctions](hicFindJunctions.md). Both breakends of each call are events. Calls with fewer than `--minSupport` deduplicated reads are dropped, `--top` keeps the first calls only. Positions of the table are 0-based.
- `--eventsVcf`: indels, ITDs, MNVs or SNVs, one event per record (first ALT).

## Method

**Reads of an event.** Reads with mapping quality of at least 20 that are neither unmapped, secondary, supplementary, duplicates nor QC failures are collected within 300 bp of the event, once per read name. A breakend read of side L has its alignment end within 3 bp of the position and a right soft clip of at least 10 bases; side R has its start within 3 bp and a left soft clip of at least 10 bases. A read that spans the position by 10 bp on both sides without an indel or clip there is a reference read. An indel read has an insertion or deletion of the event length within 3 bp of the position; for insertions of at least 15 bp, a soft clip of at least 10 bases inside the event span counts as well (ITDs are often clipped). An SNV read carries the alternative base at the position, a reference read any other base.

**Votes.** Each such read votes for the haplotype whose alleles it carries at phased SNVs (base quality of at least `--minBaseQuality`), together with its mate. Votes are counted per phase block of each chromosome: the majority haplotype of the pair in the block is the vote of the pair; a pair with equal numbers is not counted. `--farOnly` uses only SNVs at least 10 kb from the event.

**Contact votes.** For a junction between chromosomes or more than 1 Mb apart, the read pairs that join the retained windows (50 kb) of the two breakends come from the derivative chromosome. The alleles on the reads of one side name the homolog that carries the junction. Hundreds of such pairs exist where only a few split reads do.

**Assignment.** The event is assigned in the phase block of the event chromosome that spans the position (else any block with votes), choosing the block with the most alt and contact votes (ties: the lowest phase set). `hap` is the haplotype with more votes, `p` the two sided binomial test of the votes at 0.5. The reference reads of the same block should vote for the other haplotype of a heterozygous event (`ref_consistent`).

**Cis and trans.** Events with a haplotype and at least `--minVotes` votes in the same phase block are compared pairwise (the two breakends of one junction are not compared with each other).

## Output

A tab separated table with one line per event:

| Column | Meaning |
|---|---|
| `id`, `chrom`, `pos`, `kind` | the event (`pos` 1-based; `kind` is `breakend`, `indel` or `snv`) |
| `alt_reads`, `ref_reads` | reads that carry the event, reads that span it |
| `block` | phase set of the assignment, `NA` without votes |
| `alt_h1`, `alt_h2` | pair votes of the alt reads for each haplotype |
| `alt_far` | alt votes that rest only on SNVs at least 10 kb from the read |
| `p` | two sided binomial test |
| `hap` | `1`, `2` or `NA` |
| `ref_h1`, `ref_h2`, `ref_consistent` | votes of the reference reads, and whether they point to the other haplotype (`yes`, `no`, `NA`) |
| `contact_pairs`, `ct_h1`, `ct_h2` | read pairs between the two breakend windows and their votes (junction breakends only) |

After an empty line and the header `#cis/trans`, each `#pair` line gives two events, the block and the relation (`cis` or `trans`).

With intervals the columns `in_region` and with problem regions `in_problem_region` follow `ct_h2`.

`--holdout` removes the event positions from the phased SNVs, for a test of the accuracy on phased SNVs used as events.

## Search modes and resources

With none of these options the table is unchanged (the specification is `docs/sv_resources_spec.md`).

| Flag | Meaning |
|---|---|
| `--regionsFile BED [BED ...]`, `--resources SPEC [SPEC ...]` | Intervals (0-based, half open, chromosome names of the BAM header; names and lengths are checked, a wrong naming or genome build is an error); region resources of the manifest act as `--regionsFile`. |
| `--regionsMode {restrict,relax}` | `restrict` (default with intervals): events outside the intervals are skipped. A junction counts when one of its two breakends lies in an interval (then both breakend events are kept), a VCF record by its position; `--top` and the ids of the junctions are those of the table without intervals. `relax`: all events are kept, `in_region` is 1 for those in an interval. |
| `--regionMinSupport N` | With intervals a junction with a breakend in an interval needs the smaller of `--minSupport` and N deduplicated reads (default 0: no change). |
| `--problemFile BED [BED ...]` | Problem regions (low mappability, duplications, blacklists), flagged in `in_problem_region`, not a search space; region resources of the role `problem` act the same way. |
| `--resourceDir DIR`, `--species SPECIES` | Folder with `manifest.tsv` (default: `HICX_SV_RESOURCES`, else the installed data); species of the sample. |

## Parallelism

Events are processed by `--threads` threads and written in input order; the output is byte-identical for every thread count.

## Differences to the prototype

The options are named in the style of the other tools. A phased record with a single allele is skipped (the prototype stops with an error), and the junction table may be gzip compressed. When two phase blocks have the same number of votes the prototype chooses by the iteration order of a hash set, which differs between runs; the tool chooses the lowest phase set.
