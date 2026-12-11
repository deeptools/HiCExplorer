# hicChainStructuralVariants

Links junction calls into rearrangement chains with Hi-C contacts and ligation molecules as evidence. New in HiCExplorer 4.1.

```text
usage: hicChainStructuralVariants --calls CALLS [CALLS ...] --outFilePrefix OUTFILEPREFIX
                  [--contactBam CONTACTBAM]
                  [--junctionPairs JUNCTIONPAIRS [JUNCTIONPAIRS ...]]
                  [--walks WALKS [WALKS ...]]
                  [--moleculeJunctions MOLECULEJUNCTIONS [MOLECULEJUNCTIONS ...]]
                  [--minPairMolecules MINPAIRMOLECULES]
                  [--matchTolerance MATCHTOLERANCE]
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

**Molecule evidence.** Two junctions on one ligation molecule lie on one rearranged allele, which no contact count can show as directly. The input is the `PREFIX.junction_pairs.tsv` of [hicMoleculeWalks](hicMoleculeWalks.md) (`--junctionPairs`) or a walk table written by it (`--walks`, format `hicexplorer-walks` version 1). Both refer to the junction ids of `PREFIX.junctions.tsv`; the table next to the input is used (`PREFIX.junction_pairs.tsv`, `PREFIX.walks.tsv` and `PREFIX.walks.tsv.gz` give `PREFIX.junctions.tsv`), or one table per input is given with `--moleculeJunctions` (pairs inputs first, then walks inputs). A junction of hicMoleculeWalks is matched to the call that has the same chromosomes and sides and both breakends within `--matchTolerance` bp (either order of the breakends; the nearest call wins; junctions without a call are ignored). A candidate link of two calls is supported by the molecules that carry both junctions as consecutive junction edges of the walk. The segment between the two junctions must fit the candidate: for a walk, a single segment between them must lie inside the candidate segment on its chromosome (`--matchTolerance` bp slack) and read in the direction X to Y when J1 comes first in the walk (Y to X when J2 comes first); with more than one segment between them the molecule is accepted. For a pairs line the median number of bases between the junctions must not exceed the segment length plus `--matchTolerance`. The molecules are counted per walk table once each (a molecule that shows a pair twice counts once); inputs of the same run (the same junction table) are not added, the larger count is used, inputs of different runs (flow cells) are added. A candidate with at least `--minPairMolecules` molecules is linked by molecules. A `junction_pairs.tsv` line does not say which breakends of the two junctions face each other, so a pair that can form two candidates (for example two overlapping tandem duplications) supports both; the walk table decides by the strand and position of the segment between the junctions and is the more specific input. The table `PREFIX.walks.tsv.gz` that hicMoleculeWalks has always written (one line per molecule) is not a walk table in this sense and is refused. Walks relate only consecutive junctions, so a pair at the two ends of a three-junction molecule does not link through the one in the middle.

**Selection.** A breakend belongs to at most one link. Links with molecule evidence are taken first, by decreasing number of molecules; then the informative links by decreasing enrichment, then the uninformative links. A link with molecule evidence needs no contact evidence, and a candidate that fails the contact criteria is still linked when the molecules show it (the rule that drops uninformative links with segments shorter than 50 bp does not apply to links that the molecules show, since a molecule carries the segment between the junctions). Without molecule input the order is that of the contact evidence alone. Equal enrichments are taken in the order in which the candidates are generated (chromosomes in order of first appearance in the calls, right-facing breakends by position, then the left-facing breakends to their right).

**Chains.** Junctions are nodes and links are edges. Paths are followed from the ends (nodes with one link), then cycles; chains are listed by decreasing number of junctions.

## Output

`PREFIX.links.tsv`: `outer_A`, `segment`, `segment_len`, `outer_B`, `class` (`adjacent_deletions`: reference order kept, two deletions in cis; `templated_insertion`; `segment_link`), `support_A`, `support_B`, `rr`, `ctrl`, `enrich`, `expected`.

With molecule input the links table has three more columns. `evidence`: `contacts` (the contact criteria hold, no molecules), `molecules`, `both`, or `uninformative` (outer breakends within four windows and no molecules; kept by geometry as before). `molecules`: the molecules that show the pair (also for links without enough molecules). `median_bp_between`: median aligned bases between the two junctions on those molecules (`NA` without molecules). Without `--contactBam` (allowed when `--junctionPairs` or `--walks` is given) the contact columns `rr`, `ctrl`, `enrich` and `expected` are `NA`; every link is then a molecule link (candidates without molecule evidence are not kept, since the geometry rule for uninformative links would otherwise link every pair of facing breakends). Standard output adds the line `links by evidence: contacts N, molecules N, both N, uninformative N`. Without `--junctionPairs` and `--walks` the output is byte-identical to that of the version without molecule evidence.

`PREFIX.chains.tsv`: `chain`, `n_junctions`, `junctions` (separated by `;`, each `chrom:pos side|chrom:pos side`), `segments`.

With intervals the columns `in_region` and with problem regions `in_problem_region` follow the columns of both tables, before the columns of the molecule evidence (1 when a junction of the link or of the chain has a breakend in an interval or a problem region).

## Search modes and resources

Intervals and resources are checked against the header of `--contactBam`, so they need that option; a run with `--junctionPairs` or `--walks` only cannot use them.

With none of these options the table is unchanged (the specification is `docs/sv_resources_spec.md`).

| Flag | Meaning |
|---|---|
| `--regionsFile BED [BED ...]`, `--resources SPEC [SPEC ...]` | Intervals (0-based, half open, chromosome names of the BAM header; names and lengths are checked, a wrong naming or genome build is an error); region resources of the manifest act as `--regionsFile`. |
| `--regionsMode {restrict,relax}` | `restrict` (default with intervals): a chain is kept, with its links, when one of its junctions has a breakend in an interval; the chains keep the numbers of the run without intervals. `relax`: all chains are written, `in_region` marks them. |
| `--regionMinSupport N` | With intervals a junction with a breakend in an interval needs the smaller of `--minSupport` and N deduplicated reads, and a link through such a junction the smaller of `--minContacts` and N read pairs and of `--minPairMolecules` and N molecules (default 0: no change). |
| `--problemFile BED [BED ...]` | Problem regions (low mappability, duplications, blacklists), flagged in `in_problem_region`, not a search space; region resources of the role `problem` act the same way. |
| `--resourceDir DIR`, `--species SPECIES` | Folder with `manifest.tsv` (default: `HICX_SV_RESOURCES`, else the installed data); species of the sample. |

## Parallelism

Reading the molecule evidence is sequential and is done before the contacts are scored. Candidate links are scored by `--threads` threads, one task per outer breakend A, and combined in generation order; the output is byte-identical for every thread count.

## Differences to the prototype

The prototype collects candidate links in a hash set and receives the scored groups unordered. Links of equal enrichment are therefore processed in an order that changes from run to run. The tool uses the generation order described above. The results agree with the prototype wherever the choice is not a tie; with the set and the pool made ordered, the prototype gives the same files.

## Usage examples

The test files are in `cpp/tests/fixtures/sv_walks_chain`. They hold four junction calls on three chromosomes.

**Molecules only.** Without a BAM file the tool links junctions that lie on the same molecules. Give the junction pairs of `hicMoleculeWalks` or its walk table.

```bash
hicChainStructuralVariants --calls mol.calls.tsv --junctionPairs mol.junction_pairs.tsv -o chain
hicChainStructuralVariants --calls mol.calls.tsv --walks mol.walks.tsv -o chain_walks
```

```text
junctions 4, candidate links 4, links 2, chains 1
links by evidence: contacts 0, molecules 2, both 0, uninformative 0
```

The file `chain.chains.tsv` has one chain of three junctions. The file `chain.links.tsv` has the columns `evidence`, `molecules` and `median_bp_between` after `expected`. The contact columns are `NA` without `--contactBam`. The tool also reads the junction table of `hicMoleculeWalks` that belongs to the input, here `mol.junctions.tsv`. It finds the table from the file name, and `--moleculeJunctions` names it when the name differs.

**Contacts and molecules.** With `--contactBam` a link may rest on either kind of evidence. The column `evidence` says which (`contacts`, `molecules`, `both`).

```bash
hicChainStructuralVariants --contactBam chain1.bam --calls chain1.calls.tsv \
    --junctionPairs bam.junction_pairs.tsv -o chain_both
```
