# hicChainSV

Links junction calls into rearrangement chains with Hi-C contacts as evidence. New in HiCExplorer 4.2.

```text
usage: hicChainSV --contactBam CONTACTBAM --calls CALLS [CALLS ...]
                  --outFilePrefix OUTFILEPREFIX
                  [--minSupport MINSUPPORT] [--maxSegment MAXSEGMENT]
                  [--templated TEMPLATED] [--minEnrichment MINENRICHMENT]
                  [--minContacts MINCONTACTS] [--minExpected MINEXPECTED]
                  [--threads THREADS] [--help] [--version]
```

A complex rearrangement can join the same two loci through a third, shorter piece of the genome. The junctions of such a path are called one by one. `hicChainSV` finds which junctions belong to one derivative chromosome. The method is that of the junction chaining script of the Hi-C discarded reads work; `hicChainSV` gives the same links and chains.

## Method

**Candidate links.** Two junctions J1 = (A | X) and J2 = (Y | B) are linked through the reference segment between X and Y when X and Y lie on one chromosome, X < Y, X is a right-facing breakend (side R: the sequence continues to the right of X), Y is a left-facing breakend (side L) and the distance is at most `--maxSegment`. The derivative then reads A, the segment from X to Y, and B. A segment of at most `--templated` bp is a templated insertion. Junctions with fewer than `--minSupport` deduplicated reads, junctions with a breakend that has more than three partners (column 11 or 12 of the table of [hicFindJunctions](hicFindJunctions.md): ligation or repeat hubs) and calls within 20 bp of one of the 50 preceding calls are not used.

**Contact evidence.** The mates of the reads in the retained 50 kb window of A (side L: the window left of the position; side R: right of it) are counted inside the retained window of B (`rr`) and inside the same window shifted by 2, 3 and 4 window lengths to either side (the mean is `ctrl`). The enrichment is `(rr + 1) / (ctrl + 1)`. In the derivative A and B are |X - Y| apart, in the reference they need not be close. The contacts of A at the segment length in the direction the derivative continues give the expected number. A link needs an enrichment of at least `--minEnrichment`, at least `--minContacts` pairs and at least `--minExpected` times the expected number.

**Uninformative links.** When A and B lie within four windows of each other on one chromosome in the reference, the contacts cannot decide. Such links are kept for segments of at least 50 bp (shorter ones are reciprocal overlaps, for example of a balanced translocation) and are marked `(contacts_uninformative)`.

**Selection.** A breakend belongs to at most one link. Informative links are taken first, by decreasing enrichment, then the uninformative links. Equal enrichments are taken in the order in which the candidates are generated (chromosomes in order of first appearance in the calls, right-facing breakends by position, then the left-facing breakends to their right).

**Chains.** Junctions are nodes and links are edges. Paths are followed from the ends (nodes with one link), then cycles; chains are listed by decreasing number of junctions.

## Output

`PREFIX.links.tsv`: `outer_A`, `segment`, `segment_len`, `outer_B`, `class` (`adjacent_deletions`: reference order kept, two deletions in cis; `templated_insertion`; `segment_link`), `support_A`, `support_B`, `rr`, `ctrl`, `enrich`, `expected`.

`PREFIX.chains.tsv`: `chain`, `n_junctions`, `junctions` (separated by `;`, each `chrom:pos side|chrom:pos side`), `segments`.

## Parallelism

Candidate links are scored by `--threads` threads, one task per outer breakend A, and combined in generation order; the output is byte-identical for every thread count.

## Differences to the prototype

The prototype collects candidate links in a hash set and receives the scored groups unordered. Links of equal enrichment are therefore processed in an order that changes from run to run. The tool uses the generation order described above. The results agree with the prototype wherever the choice is not a tie; with the set and the pool made ordered, the prototype gives the same files.
