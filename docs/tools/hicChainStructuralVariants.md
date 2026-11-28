# hicChainStructuralVariants

Links junction calls into rearrangement chains with Hi-C contacts as evidence. New in HiCExplorer 4.2.

```text
usage: hicChainStructuralVariants --contactBam CONTACTBAM --calls CALLS [CALLS ...]
                  --outFilePrefix OUTFILEPREFIX
                  [--minSupport MINSUPPORT] [--maxSegment MAXSEGMENT]
                  [--templated TEMPLATED] [--minEnrichment MINENRICHMENT]
                  [--minContacts MINCONTACTS] [--minExpected MINEXPECTED]
                  [--regionMinSupport REGIONMINSUPPORT]
                  [--regionsFile REGIONSFILE [REGIONSFILE ...]]
                  [--resources RESOURCES [RESOURCES ...]]
                  [--problemFile PROBLEMFILE [PROBLEMFILE ...]]
                  [--resourceDir RESOURCEDIR] [--regionsMode {restrict,relax}]
                  [--species SPECIES]
                  [--threads THREADS] [--help] [--version]
```

A complex rearrangement can join the same two loci through a third, shorter piece of the genome. The junctions of such a path are called one by one. `hicChainStructuralVariants` finds which junctions belong to one derivative chromosome. The method is that of the junction chaining script of the Hi-C discarded reads work; `hicChainStructuralVariants` gives the same links and chains.

## Method

**Candidate links.** Two junctions J1 = (A | X) and J2 = (Y | B) are linked through the reference segment between X and Y when X and Y lie on one chromosome, X < Y, X is a right-facing breakend (side R: the sequence continues to the right of X), Y is a left-facing breakend (side L) and the distance is at most `--maxSegment`. The derivative then reads A, the segment from X to Y, and B. A segment of at most `--templated` bp is a templated insertion. Junctions with fewer than `--minSupport` deduplicated reads, junctions with a breakend that has more than three partners (column 11 or 12 of the table of [hicFindJunctions](hicFindJunctions.md): ligation or repeat hubs) and calls within 20 bp of one of the 50 preceding calls are not used.

**Contact evidence.** The mates of the reads in the retained 50 kb window of A (side L: the window left of the position; side R: right of it) are counted inside the retained window of B (`rr`) and inside the same window shifted by 2, 3 and 4 window lengths to either side (the mean is `ctrl`). The enrichment is `(rr + 1) / (ctrl + 1)`. In the derivative A and B are |X - Y| apart, in the reference they need not be close. The contacts of A at the segment length in the direction the derivative continues give the expected number. A link needs an enrichment of at least `--minEnrichment`, at least `--minContacts` pairs and at least `--minExpected` times the expected number.

**Uninformative links.** When A and B lie within four windows of each other on one chromosome in the reference, the contacts cannot decide. Such links are kept for segments of at least 50 bp (shorter ones are reciprocal overlaps, for example of a balanced translocation) and are marked `(contacts_uninformative)`.

**Selection.** A breakend belongs to at most one link. Informative links are taken first, by decreasing enrichment, then the uninformative links. Equal enrichments are taken in the order in which the candidates are generated (chromosomes in order of first appearance in the calls, right-facing breakends by position, then the left-facing breakends to their right).

**Chains.** Junctions are nodes and links are edges. Paths are followed from the ends (nodes with one link), then cycles; chains are listed by decreasing number of junctions.

## Output

`PREFIX.links.tsv`: `outer_A`, `segment`, `segment_len`, `outer_B`, `class` (`adjacent_deletions`: reference order kept, two deletions in cis; `templated_insertion`; `segment_link`), `support_A`, `support_B`, `rr`, `ctrl`, `enrich`, `expected`.

`PREFIX.chains.tsv`: `chain`, `n_junctions`, `junctions` (separated by `;`, each `chrom:pos side|chrom:pos side`), `segments`.

With intervals the columns `in_region` and with problem regions `in_problem_region` follow the columns of both tables (1 when a junction of the link or of the chain has a breakend in an interval or a problem region).

## Search modes and resources

With none of these options the table is unchanged (the specification is `docs/sv_resources_spec.md`).

| Flag | Meaning |
|---|---|
| `--regionsFile BED [BED ...]`, `--resources SPEC [SPEC ...]` | Intervals (0-based, half open, chromosome names of the BAM header; names and lengths are checked, a wrong naming or genome build is an error); region resources of the manifest act as `--regionsFile`. |
| `--regionsMode {restrict,relax}` | `restrict` (default with intervals): a chain is kept, with its links, when one of its junctions has a breakend in an interval; the chains keep the numbers of the run without intervals. `relax`: all chains are written, `in_region` marks them. |
| `--regionMinSupport N` | With intervals a junction with a breakend in an interval needs the smaller of `--minSupport` and N deduplicated reads, and a link through such a junction the smaller of `--minContacts` and N read pairs (default 0: no change). |
| `--problemFile BED [BED ...]` | Problem regions (low mappability, duplications, blacklists), flagged in `in_problem_region`, not a search space; region resources of the role `problem` act the same way. |
| `--resourceDir DIR`, `--species SPECIES` | Folder with `manifest.tsv` (default: `HICX_SV_RESOURCES`, else the installed data); species of the sample. |

## Parallelism

Candidate links are scored by `--threads` threads, one task per outer breakend A, and combined in generation order; the output is byte-identical for every thread count.

## Differences to the prototype

The prototype collects candidate links in a hash set and receives the scored groups unordered. Links of equal enrichment are therefore processed in an order that changes from run to run. The tool uses the generation order described above. The results agree with the prototype wherever the choice is not a tie; with the set and the pool made ordered, the prototype gives the same files.
