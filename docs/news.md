# News

### Release 4.1.0
**December 2026**

HiCExplorer 4.1 adds the tools for structural variants, insertions, multimapping read pairs and Pore-C molecules, and the random-ligation estimate. The tools of release 4.0 are unchanged in their commands and outputs, except for the new options named below.

Search modes and resources of the structural variant tools:

- `hicFindInsertions` has regions mode (`--regionsFile`, `--regionsMode`, `--regionMinSupport`), sequence mode (`class`, `use=START-END`, `species` and `source` fields in the `--library` FASTA header) and an optional classification of the reported sequences (`--classify`, `--species`), and reads named resources of a manifest (`--resources`, `--resourceDir`, the folder `data/sv_resources`). Without these options the output is unchanged.
- `hicFindJunctions`, `hicFindSmallVariants` and `hicPrepareVariantBam` have the same regions mode (`--regionsFile`, `--regionsMode`, `--resources`, `--problemFile`; `--regionMinSupport` and `--dropProblemRegions` where there are thresholds and events): the search of known hot spots with lowered support thresholds, the subset of the intervals as a BAM file, and the columns `in_region` and `in_problem_region`. Without these options the output is unchanged.
- `hicMatrixStructuralVariants` and `hicPlotStructuralVariants` take the same resource options (`--regionsFile`, `--resources`, `--resourceDir`, `--regionsMode`, `--problemFile`). In `hicMatrixStructuralVariants` intervals restrict the scored read junctions and the matrix-only candidates to those with a breakend in an interval (or only flag them, `--regionsMode relax`), `--regionMinSupport` lowers `--minSupport` there, and problem regions are excluded like `--excludeJunctions` (`--problemMode add|replace`, `--dropProblemRegions`); the columns `in_region` and `in_problem_region` exist only with their option. In `hicPlotStructuralVariants` `--excludeRegions` also accepts resource names, and intervals select the events that are drawn. Without these options the output is byte-identical.
- `hicMoleculeWalks`, `hicStructuralVariantHaplotype` and `hicChainStructuralVariants` take intervals (`--regionsFile`, region resources, `--regionsMode restrict|relax`, `--regionMinSupport`) and problem regions (`--problemFile`): walks, events or chains outside the intervals are left out or flagged (`in_region`, `in_problem_region`). `hicMoleculeWalks` also takes a sequence library (`--library`, sequence resources, `--classify`): unaligned pieces of reads that match a record become nodes of the walk (edge `*`, column `library_class`). Without these options the output is unchanged.

Fixes:

- `hicFindSmallVariants`: the allele fraction of tandem duplications was wrong. (1) The reference 20-mer at the junction was searched in the reads within 300 bases of the event start, but the junction lies at start + length. When no read of that window reaches the end of the reference 20-mer (duplications of about 500 bp and longer for 150 bp reads), the reads within 300 bases of the junction are searched as well; the allele fraction was about 1 there. (2) The duplicated allele carries the reference 20-mer too, at the end of its second copy, so all molecules with the reference 20-mer were counted as reference and the allele fraction was too low. `ref_reads` of a duplication is now the molecules with the reference 20-mer minus the molecules with the 20-mer across the event. The columns `ref_reads` and `af` of `DUP` rows change, every other column and every `DEL`, `INS` and `INS?` row stay byte-identical to 4.1.

- `hicFindSmallVariants` has two more support columns for every tandem duplication, appended at the end of the table (empty for `DEL`, `INS` and `INS?`): `outward_pairs`, the molecules of read pairs inside `[start - 50, end + 50]` whose left mate is on the reverse and whose right mate is on the forward strand (they join the end of one copy to the start of the next), and `copy_ratio`, the reads inside the duplicated segment over the mean of the two flanks of the same length. The two values do not depend on the k-mer or the clip of the call and are not used to filter. All existing columns and rows are unchanged.

- `hicConvertFormat --outputFormat mcool --resolutions` and `hicBuildMatrix` with several `--binSize` values into an mcool file: the coarser resolutions lost contacts at the ends of the chromosomes. The merge dropped the last group of bins of a chromosome when it had fewer than half the bins of a merged bin, together with all its contacts, so a chromosome shorter than half the coarser bin size disappeared from that resolution (chrM from 50 kb when merged from 5 kb bins) and every chromosome lost its last partial bin. The coarser resolutions now keep every group: the last bin of a chromosome is shorter, as in `cooler zoomify`, and every resolution has the contacts of the input. Bin tables of restriction fragments are merged as before. `hicMergeMatrixBins` is unchanged.

- `hicConvertFormat --outputFormat mcool --resolutions` takes `--chromosomeSizes` for any input format (it was used for `2D-text` input only). The bins of every resolution, the input resolution too, then follow the chromosome lengths of the file, in its order: chromosomes or chromosome ends without bins in the matrix become empty bins, so that all matrices of one genome have the same bins at every resolution. The matrix must have fixed-size bins and every chromosome of the matrix must be in the file with a matching length. `hicMergeMatrixBins` has the same option for a single resolution.

New tools:

- `hicFindJunctions` finds genomic junctions, the candidate breakpoints of structural variants, in the split reads of a Hi-C library. It removes Hi-C ligations with the ligation motifs and the restriction sites of the enzyme (Arima, MboI, DpnII, NlaIII, HindIII or none), realigns soft clips locally, and reports clustered junctions with the number of independent molecules. It gives the same calls as the read level junction caller of the Hi-C discarded reads work.
- `hicFindInsertions` finds non-reference insertions and integration sites, such as transposable elements, vectors and viruses, in Hi-C reads whose partner sequence does not map to the reference. The evidence is a pair with an unmapped mate next to a uniquely mapped mate, and a soft clip of a confidently mapped read that is not placed elsewhere and is not a Hi-C ligation. Evidence is clustered by position and orientation, molecules are collapsed by their outer read ends, and the clusters of the two junctions are paired into one event with the target site duplication between them. The sequences of an event are compared with the k-mer index of any FASTA library (best sequence, strand and coordinate on the element) and assembled into a consensus, so that an insertion without a library match is reported with its sequence. The k-mer search reproduces the vector search of the MOLM-13 feasibility test (bbduk, k=25) read by read. With `--walks` the unplaced read stretches between the unique segments of a molecule walk table (`hicMoleculeWalks --outWalks`) are insertion evidence with both junctions at base pair resolution and the inserted sequence itself.
- `hicFindSmallVariants` finds insertions, deletions and tandem duplications (ITDs) of about 3 bp to 1 kb in Hi-C reads, below the size where the aligner splits a read. It reads the events from CIGAR operations and from soft clips that continue elsewhere in the local reference, skips clips at a ligation motif, collapses PCR duplicates by the outer read ends and reports the allele fraction. It gives the same table as the small indel caller of the Hi-C discarded reads work.
- `hicStructuralVariantHaplotype` assigns structural variants and small variants to a haplotype with Hi-C read pairs. The reads that carry an event and the reads that span it vote, on the read and on its mate, for the haplotype whose alleles they carry at phased SNVs; the mate is a ligation partner that can lie megabases away, so the vote reaches phased sites that WGS pairs and long reads do not reach. Junctions between chromosomes or more than 1 Mb apart also get contact votes from the read pairs that join the two breakend windows. It gives the same table as the haplotype caller of the Hi-C discarded reads work. The phasing itself (HapCUT2, WhatsHap) stays outside.
- `hicHaplotypeContacts` labels every Hi-C read pair in given regions by the phased alleles it carries and writes the contacts of each haplotype (and of the pairs that join two phase blocks, such as the two chromosomes of a translocation) as its own cool file, together with the pair counts between chosen regions.
- `hicAllocateMultimappers` allocates multimapping Hi-C read pairs, the pairs with a mate that the aligner lists with alternative hits (XA tag), to one of their candidate positions. It is the model of mHi-C (Zheng, Ay and Keles, eLife 2019): the prior of a candidate is the contact probability at its distance, estimated from the uniquely mapped pairs, and an EM weighs the prior, the unique contact counts and the other multimapping pairs. With junction tables of `hicFindJunctions` the distance of the prior is computed along the derivative chromosome, so that candidates near a breakend are placed by their distance on the rearranged genome. It writes the posteriors in the format of mHi-C, a table with the allocation of every pair and the two per-mate BAM files with the allocated mates moved. The BAM files go into `hicBuildMatrix` or `hicBuildMatrixMicroC` before the matrix is built, which adds the multimapping pairs of repeats and segmental duplications to the contact matrix (the allocated mates have mapping quality `--allocatedMapq`, above the default `--minMappingQuality`), and into `hicPrepareVariantBam` for variant calling. `--candidates bestScore` restricts the candidates of a multimapping mate to its best scoring alignments (opt-in; the default is the model of mHi-C). The prior is the FITPACK fit of SciPy's `UnivariateSpline`, so that prior and posteriors equal those of mHi-C byte for byte. `--regionsFile`, `--regionsMode`, `--problemFile`, `--resources`, `--regionMinSupport` and `--dropProblemRegions` restrict the allocation to intervals, flag multimapping pairs in problem regions and lower the junction support near hot spots; without them the output does not change. With `--walks` (the table of `hicMoleculeWalks --outWalks`) every unique segment of a molecule anchors its multimapping segments, so that the multimapping pieces of a mate after a ligation are allocated as well. With `--segments` (and `--segmentsFromJunctions`) allocates the pairs of a duplicated or inserted segment, a stretch of the reference that the sample carries at its original locus and at one or more other sites, to the copy they come from. The pairs map uniquely to the one reference copy; the candidates are the copies, the contact probability of the other mate follows from the distance on the derivative chromosome, and an EM over all pairs of the segment estimates the share of the contacts of each copy (and from it the copy number of each site), with split reads across a junction as anchors. The mates of an inserted copy are moved to the derivative position, so that the contacts across the insertion site show in the matrix, and a presence test for each site is a second line of evidence beside the split reads.
- `hicChainStructuralVariants` links junction calls into the paths of a rearranged chromosome: two junctions that share a reference segment between a right-facing and a left-facing breakend are linked when the Hi-C contacts between their outer breakends are enriched over shifted control windows. The links give templated insertions, segment links and adjacent deletions, and are followed into chains. With junction pairs or walk tables of `hicMoleculeWalks` (`--junctionPairs`, `--walks`), junctions that lie on one ligation molecule are linked directly, with or without contact evidence.
- `hicPrepareVariantBam` turns the two per-mate alignment files of a Hi-C library into one paired, mate-fixed, coordinate sorted and duplicate-marked BAM for variant calling. It masks the bases next to soft clips (base quality 2), because they are unreliable at ligation junctions. The records are those of the samtools `fixmate -m`, `sort` and `markdup` pipeline.
- `hicMoleculeWalks` reconstructs the walk of every ligation molecule from Hi-C read pairs, long reads or HiPore-C fragment tables: the ordered segments of the molecule, joined by ligations, genomic junctions, mate gaps, read gaps and fold-backs. From the walks it calls genomic junctions (single linkage clustering, support by distinct molecules, the number of molecules with three or more loci), the contacts of the rearranged allele of every called junction, and pairs of junctions on one molecule. The four output files equal those of `caller/molecule_walks.py` of the Hi-C discarded reads work.
- `hicBuildMatrixPoreC` builds a contact matrix from Pore-C, HiPore-C or long-read ligation molecules. It uses the walks of `hicMoleculeWalks`, decomposes every molecule into fragment pairs (all pairs, adjacent pairs or weighted pairs) and writes the three counts and the number of molecules of every pixel as columns of a normal cool or mcool file. The molecules stay in the file: the fragments of every molecule in walk order with position, strand and edge type, and for every bin the molecules that touch it, so that the molecules that join two bins can be listed. Optional bin triplets, a sorted 4DN pairs file with the distance in the walk and iterative correction are included.
- `hicMatrixStructuralVariants` scores structural variant junctions from read-level calling against the balanced contact matrix
  and detects matrix-only candidates (translocations, deletions, duplications, inversions).
  The balanced and raw counts of a pixel come together from the new `for_each_balanced_raw_pixel_chunk` of the cool layer.
- `hicCorrectRandomLigation` estimates the fraction phi of the contacts of a matrix that come from random ligation and removes it. After balancing, random ligation is one constant on every pixel. Without a reference library phi comes from the trans contacts (`--estimationBinSize`). With `--reference` it is the excess over a library of the same cell type. `--phi` sets it directly. `--outFileName` writes the corrected balanced matrix and `--report` the estimate as JSON. Example: `hicCorrectRandomLigation -m matrix.cool --report rl.json -o matrix_corrected.cool`. See [Random-ligation QC and correction](example-usage/random-ligation.md).

- `--assay {hic,microc}` of `hicFindJunctions`, `hicFindSmallVariants`, `hicMoleculeWalks` and `hicFindInsertions` adds a Micro-C and Omni-C mode to the read layer. Without a restriction motif a ligation and a genomic junction look the same in one read, so in `microc` mode a junction is genomic when independent molecules (read pairs) split at the identical base pair more often than the ligation null of the library predicts (a Poisson test with Benjamini-Hochberg q-values, an independence model of the two MNase ends beyond 1 kb and the measured collision rate below). `hicFindJunctions` adds the columns `exact_molecules`, `position_spread`, `partner_loci`, `multi_joint_molecules`, `ligation_expected`, `p_recurrence`, `q_recurrence`, `assay_class` and `cluster_molecules`, and reports the multi-joint rate of the library. `hicFindSmallVariants` tests the clip evidence of deletions and duplications the same way, and `hicMoleculeWalks` calls an edge genomic only when it matches a called junction. With `--assay hic`, a read pair whose two mates read the same junction (or carry the same small variant) now counts as one molecule in `hicFindJunctions` and `hicFindSmallVariants` (`--countMolecules pair`, the default). This changes only the support columns and the rows that depend on them; `--countMolecules outerEnds` restores the counting of the first version of the tool, byte for byte. `hicFindJunctions --polyGMask` drops junctions with a poly-G (or poly-C) piece, on by default for `--assay microc`.

New options and outputs of the structural variant tools:

- `hicMoleculeWalks --outWalks FILE` writes the walk table (format `hicexplorer-walks` version 1): one row per segment of every molecule, including the multimapping segments and the unplaced read stretches that the walk drops, with the called junction of each edge. `--maxUnplacedSeq` limits the length of the unplaced stretches written with their bases. All other outputs are unchanged by it, also with `--library`, for which the table describes the walk without the library nodes.
- `hicFindInsertions --walks` reads walk tables: an unplaced stretch between two unique segments of one locus, or next to one segment, is insertion evidence with the inserted sequence. The columns `walk_full_span`, `walk_partial` and `walk_seq_len_max` are added.
- `hicAllocateMultimappers --walks` and `--walkAnchors {all,adjacent}` use all unique segments of a molecule (or the nearest one on each side) as anchors of its multimapping segments, so that the multimapping pieces of a mate after a ligation are allocated as well; the allocations of such segments are written to `PREFIX.walk_allocations.tsv`.
- `hicAllocateMultimappers --segments`, `--segmentsFromJunctions`, `--segmentMinLength`, `--segmentMaxLength`, `--segmentSiteTolerance`, `--segmentAllocation {em,uniform}`, `--originalCopies`, `--segmentTestWindow` and `--anchorTolerance` allocate the pairs of duplicated or inserted segments to the copy they come from, estimate the copy number of each site and write `PREFIX.segments.tsv`.
- `hicChainStructuralVariants --junctionPairs`, `--walks`, `--moleculeJunctions`, `--minPairMolecules` and `--matchTolerance` link junctions that lie on the same ligation molecules. The BAM given by `--contactBam` is optional when molecule input is given; the links table then has the columns `evidence`, `molecules` and `median_bp_between`.
- `hicPlotStructuralVariants` writes `report.html`, an interactive page with the complete tables and a genome browser (`--noHtml` leaves it out), and the complete tables `events.bedpe`, `small_variants.tsv` and `small_variants.vcf`. `--genes` annotates the events with genes, `--genomeMaxSmall` limits the small variants drawn on the genome pages and `--smallMinSupport` the small variants that are listed.
- `hicMatrixQC` and `hicQuickQC` have a random-ligation panel (`--protocol`; for `hicMatrixQC` also `--randomLigationBinSize`, `--randomLigationEstimationBinSize`, `--randomLigationChromosomes` and `--noRandomLigation`); `hicQuickQC` writes `random_ligation_qc.tsv`.

### Release 4.0.0
**November 2026**

HiCExplorer 4.0 is a new major version. Every tool of release 3.7.6 keeps its name, command line, file
formats and outputs, checked tool by tool against 3.7.6, and the Python modules keep their API. The tools
now run on a new compiled core. On real data the analysis tools run three to eight times faster than in 3.7.6
with two to four times less memory, `hicBuildMatrix` needs about a twelfth of the CPU time, and most
tools run multithreaded (`--threads`):

| Task | 3.7.6 | 4.0 | Speedup |
|---|---|---|---|
| `hicBuildMatrix`, 92.7M read pairs, 10 kb, CPU time | 2,245 s | 197 s | 11.4x |
| `hicDetectLoops`, GM12878 chr1, 10 kb | 20.0 s | 6.3 s | 3.2x |
| `hicFindTADs`, GM12878 chr1, 10 kb | 32.3 s | 4.0 s | 8.2x |
| `hicPCA`, GM12878 chr1, 100 kb | 11.1 s | 4.0 s | 2.8x |

See [Benchmarks](benchmarks.md) for memory, threads, the CHiCAGO tools and the comparison with
Stripenn.

New tools:

- `chicChicagoBackgroundModel`, `chicChicagoScores` and `chicChicagoSignificantInteractions` score capture
  Hi-C interactions with the CHiCAGO method, from cool, h5 or `.hic` matrices or from CHiCAGO `.chinput`
  files. `chicChicagoPlotViewpoint` plots the viewpoints as scatter plots or arcs, for one bait or all baits
  of a region, and writes the interactions as a pyGenomeTracks links file. See the
  [CHiCAGO tutorial](example-usage/chicago-tutorial.md).
- `hicDifferentialAnalysis` tests TADs, loops and A/B compartments for differences between conditions with
  replicates, using a negative binomial model.
- `hicDetectStripes` detects architectural stripes with the method of Stripenn (Yoon et al. 2022); it gives the same stripes, p-values and stripiness scores as Stripenn.
- `hicArrowhead` calls contact domains with the Arrowhead algorithm of Juicer tools.
- `hicMatrixQC` writes a quality-control report for finished cool and mcool matrices. `hicBuildMatrix` and
  `hicBuildMatrixMicroC` now store their QC statistics in the cool metadata (key `hicexplorer_qc`), which the
  report reads back.

Removed:

- `hicTADClassifier` and `hicTrainTADClassifier` are removed.
- `hicPlotTADs` is removed because it only called pyGenomeTracks. Use `pyGenomeTracks` directly with the
  same track files (`pyGenomeTracks --tracks tracks.ini --region chr1:1000000-4000000 -o image.png`). See the
  [pyGenomeTracks documentation](https://pygenometracks.readthedocs.io).

New options and features:

- `hicConvertFormat` reads CHiCAGO `.chinput` files (`--inputFormat chinput`, with `--rmap`), reads `.hic`
  files of versions 6 to 9 and writes `.hic` files of versions 8 and 9 (`--outputFormat hic`). A cool or
  mcool file is converted to `.hic` by streaming its pixels, with raw counts as pixels;
  `--hicNormalizations auto`, the default, keeps the normalization vectors the file stores and computes
  VC, VC_SQRT, KR and SCALE only when it stores none.
- `hicBuildMatrix` reads deduplicated read pairs in the 4DN `.pairs` format (`--pairsFile`) as well as
  SAM/BAM files.
- `hicFindTADs` calls nested domains within the domains of its first pass (`--nestedMinDepth`,
  `--nestedMaxDepth`, `--nestedStep`) and keeps boundaries with divergent CTCF motifs, a reverse site
  before and a forward site after the boundary (`--ctcfFile`).
- `hicCorrelate --method` computes the reproducibility measures SCC (HiCRep), GenomeDISCO, HiC-Spector,
  QuASAR-Rep and ENT3C, with the default parameters of their reference implementations.
- `hicPlotMatrix --matrix2` draws two matrices as the upper and lower triangle of one heatmap.
- `hicPCA --eigenSolver lanczos` computes the eigenvectors of large matrices with less time and memory.
- `hicDifferentialTAD` and `chicSignificantInteractions` accept `--correctForMultipleTesting` and
  `hicDifferentialTAD` accepts `--sharedMask`.
- `hicCompartmentalization --noPlot` writes the numeric results without drawing the figure.
- `hicBuildMatrix` and the CHiCAGO tools produce the same output for every number of threads.
- A cool or h5 matrix file whose sparse structure points outside the matrix (row offsets that do not
  span the stored entries, column or bin indices beyond the matrix) is rejected with an error before any
  tool uses it.

Fixed (these results differ from 3.7.6, where 3.7.6 was wrong):

- `hicConvertFormat --outputFormat mcool` and `hicBuildMatrix` with several bin sizes write the root of the mcool
  with `format = HDF5::MCOOL` and `format-version = 2`, as cooler's zoomify does. The root was marked as a
  cooler, so cooler listed `/` as a cooler and warned that it is corrupt (#952).
- `hicAdjustMatrix --regions` includes the last bin of a chromosome when the region end equals the chromosome length
  (3.7.6 wrote an empty matrix with exit code 0), and `--action keep`, `remove` and `mask` stop with an error
  when the selection matches no bin (#934).
- `hicPCA` computes the eigenvectors 1 and 2 without `--whichEigenvectors`. The default was the string '1 2',
  which 3.7.6 split into the characters '1', ' ' and '2', so the run failed on a space (#867, #883).
- `hicBuildMatrix`, `hicBuildMatrixMicroC` and `hicQuickQC` no longer count two different inter-chromosomal pairs as
  one contact plus a duplicated pair when the positions are exchanged between the chromosomes (#957). The duplicate
  key now orders the two (chromosome, position) mates together, so two pairs are duplicates only when both
  mates agree, whichever mate comes first.
- `hicDifferentialTAD` and `hicInterIntraTAD` cut the inter-TAD blocks of every TAD from the bins of the
  neighbouring TADs. In 3.7.6 the right block of a cool matrix lacked the last bin of the next TAD, the last
  TAD of a chromosome was compared with a wrong or empty block, and the second of two TADs on a
  chromosome had no left block. h5 and cool matrices now give the same result, and `hicInterIntraTAD`
  reads h5 matrices, which ended with a division by zero in 3.7.6.
- `hicCorrectMatrix --transCutoff` clips the inter-chromosomal counts above the given percentile and
  `--inflationCutoff` removes the bins that the correction inflated; both had no effect or failed in
  3.7.6.
- `hicBuildMatrix` writes an mcool for two or more bin sizes (3.7.6: three or more), refuses several bin
  sizes with an h5 or cool output name, and stores the plain version string in the metadata of every
  resolution.
- `hicConvertFormat` stops with an error, before writing, when several matrices are given together with
  `--resolutions`; 3.7.6 logged an error and wrote the output repeatedly.
- `hicCreateThresholdFile` accepts `--help` and `--version`.
- `hicBuildMatrix`, `hicBuildMatrixMicroC` and `hicQuickQC` count a pair as "One mate not unique" only
  when both mates have mapping quality 0, on BAM and `.pairs` input; 3.7.6 looked at the first mate only.
- `hicBuildMatrix --keepSelfCircles` decides about self circles: without it they are removed, and with
  several restriction sequences a self circle is counted once. 3.7.6 kept them in both cases and counted
  them once per sequence.
- The per-bin read coverage that `hicBuildMatrix` stores puts each mate into its own bin and counts the
  last cell of every bin; 3.7.6 used the second mate's bin for both and skipped the last cell.
- `hicBuildMatrix --outBam` writes the insert size of each pair (3.7.6: 0), `--region` together with
  `--restrictionCutFile` keeps the cut sites inside the region (3.7.6: usually none), and `--doTestRun`
  leaves no empty output file behind. Chromosomes and bins beyond 4.29 Gb no longer wrap around.
- `hicFindTADs` computes the delta of a boundary candidate as the mean of the scores left and right of
  it, without the minimum itself; 3.7.6 averaged a window that contained the minimum, so deltas were too
  small and fewer boundaries passed `--delta`. Window lengths and the bin size in the `_tad_score.bm`
  header use the bin size of the enlarged bins, the `_zscore_matrix` stores no NaN entries beyond
  `2 * maxDepth`, chromosome starts and ends are kept apart in the boundary list, and invalid depths exit
  with status 1.
- `hicMergeMatrixBins` keeps the full length of every chromosome and all counts when bins are merged; 3.7.6
  shortened the chromosomes and lost counts of the last bins (#787, #906).
- `hicAdjustMatrix --maskBadRegions` masks the regions of its BED file; 3.7.6 never read the file.
  `hicAdjustMatrix` exits with status 1 when no selection or an unknown chromosome name is given, and
  `--regions --action remove` removes only the given regions; 3.7.6 also deleted every empty bin.
- An h5 matrix keeps its correction factors in `/correction_factors` when a tool reads and writes it, and
  the factors follow their bins when bins are selected or reordered; 3.7.6 wrote them as
  `/distance_counts`. Tools whose output values are not the counts the factors belong to
  (`hicCompareMatrices`, `hicNormalize`, `hicSumMatrices`, `hicTransform`, `hicMergeMatrixBins`,
  `hicMergeTADbins`, and the intermediate matrices of `hicFindTADs`, `hicPCA` and `hicAggregateContacts`)
  write no correction factors; 3.7.6 carried the input's factors into them.
- The expected contacts at a distance are the sum divided by the diagonal length n - d (3.7.6: n + 1 - d),
  each pair is divided by the expected value of its own distance (3.7.6: of ceil(d / 2)), and the obs/exp
  ratio of an integer matrix stays a floating-point number (3.7.6: truncated). This changes the loops of
  `hicDetectLoops`, the obs/exp matrices of `hicTransform` and the eigenvectors of `hicPCA --method
  lieberman`.
- `hicDetectLoops` cuts the window of the peak test around the candidate itself; 3.7.6 cut it around a
  wrong position whenever the candidate's value occurred twice in its window.
- `hicMergeLoops` merges inter-chromosomal loops in the tree of their own y chromosome and keeps one copy
  of a loop that appears identically in several inputs; 3.7.6 failed or merged against the wrong
  chromosome, and dropped every copy of a repeated loop.
- `utilities.compute_zscore` subtracts the expected value from the observed value (3.7.6: from zero, so
  the z-scores did not depend on the data), and the `utilities` functions for expected values and obs/exp
  matrices handle explicitly stored zeros (3.7.6 misaligned values and distances). An interval tree built
  from a bin list keeps every run of a chromosome that appears more than once.
- `hicConvertFormat --outputFormat ginteractions` writes the file given in `--outFileName` (3.7.6:
  `<outFileName>.tsv`), `--outputFormat hicpro` writes each contact once, every resolution of an mcool
  carries the genome assembly, and `--enforce_integer` stops with an error when rounding would set every
  pixel of a corrected matrix to zero (3.7.6 wrote an empty matrix).
- `hicBuildMatrix` and `hicBuildMatrixMicroC` count the entries of the SA tag one by one. 3.7.6 counted the
  `;` characters, so a reference name that contains `;` (for example `Sc1;HRSCAF=2`) inflated the number of
  supplementary alignments, consumed the following reads and ended with "Be sure that the sam files have the
  same read order" (#387).
- `hicPlotDistVsCounts` stops with a message and exit code 1 when no curve with more than one point can be
  drawn, for example with `--maxdepth` close to the bin size; 3.7.6 ended with `UnboundLocalError` for `lgd`
  (#836).
- `chicViewpoint` names the sample group of an mcool URI after the file (`A.mcool::resolutions/10000` gives
  `A`); 3.7.6 took the text before the first dot of the whole URI, so two mcool files collided on the group
  `10000` and the run stopped with `Unable to create group (name already exists)` (#828). Names of cool and
  h5 files are unchanged.
- `hicMergeDomains` accepts the domain files in any order and merges them from the finest to the coarsest bin
  size. 3.7.6 merged in command line order and stopped with `IndexError: list index out of range` in the
  relation tree for 100, 50, 10 kb (#790, #803, #839). The trees now contain the relation that opens each
  chromosome after the first and the TADs left over on the last chromosome, which 3.7.6 left out.
- `hicConvertFormat --inputFormat 2D-text` writes one pixel per line, at the bins that contain the start
  coordinates of the two anchors (#808). 3.7.6 also looked up the bins of the exclusive end coordinates and
  assigned both, so every line whose end lies in the next bin made two pixels.
- `hicConvertFormat --outputFormat ginteractions`, `homer` and `hicpro` write the negative values of a matrix,
  for example after `hicTransform --method pearson` (#584). 3.7.6 took the maximum of the upper triangle and
  its transpose, which set every negative off-diagonal value to 0.
- `hicCorrectMatrix --correctionMethod ICE` with a cool matrix writes the raw counts and the weights, as KR
  does (#586). 3.7.6 wrote the already corrected counts together with the weights, so cooler's balanced
  values applied the correction twice. An output name ending in `.h5` keeps the corrected values.
- `hicSumMatrices` writes every pixel of every input, so the sum of the result equals the sum of the inputs
  (#814). 3.7.6 masked the bins that are empty in either input after the addition and discarded the counts in
  them (5,142 pixels for GSM2644945 plus GSM2644947), and wrote an integer matrix as float64.

### Release 3.7.6
**27 November 2024**

- Add a new hicBuildMatrixMicroC script to build matrices from Micro-C data. It is the same as hicBuildMatrix but without the enforcement of the restriction cut site file, restriction sequence and dangling end since this is not necessary for Micro-C data.
- Update to include support for Python 3.11 and 3.12

### Release 3.7.5
**June 2024**

- Update the version file.

### Release 3.7.4
**24 April 2024**

- Allow chicAggregateStatistic.py to to extract the aggregated data from the views.hdf based on differential.hdf or differential_target.bed. Now the BED may have the target name in the 4th column. In that case, the aggregation is done per target.
- Allow hicCorrectMatrix.py to write filtered out regions to a BED file

Thanks @pavanvidem

Warning: In this version the version file has not been modified so the tools gives 3.7.3 as version.

### Release 3.7.3
**17 November 2023**

- Maintenance update for HiCExplorer to keep up to date with APIs of dependencies
- Add additional of the polarization ratio to the output of hicCompartmentalization. Thanks @contessoto.

### Release 3.7.2
**1 October 2021**

- Fixing a bug in hicHyperoptDetectLoops concerning the validation of the loop locations
- Fixing a bug in hicValidateLocations concerning the computation of TADs
- Adding the -v option for the version for hicInfo
- Adding documentation concerning the native file formats of HiCExplorer
- Fixing the way A/B compartments are computed based on Lieberman-Aiden 2009. The intermediate Pearson matrix is not used anymore.

### Release 3.7.1
**9 August 2021**

The promised functions for the strand information in 3.7 were not part of the release due to confusion in merging multiple branches. Therefore they are now included in the 3.7.1 release:

- hicAggregateContacts: Option to consider the strand orientation (#633)
- hicAverageRegions: Option to consider the strand orientation (#633)

Additionally, a small bug fix in hicInfo concerning the correct sum of the interaction matrix.

### Release 3.7
**27 July 2021**

- A new TAD prediction method: `hicTADClassifier` and a method to train own classifiers `hicTrainTADClassifier`. Thanks @AlbertLidel for the design and implementation.
- New file formats for capture Hi-C modules. `chicViewpoint`, `chicSignificantInteractions`, `chicAggregateStatistic` and `chicDifferentialTest` use now HDF5 based files. A new export script `chicExportData` is provided to retrieve text files from these HDF5 files.
- Implementing a few feature requests:
    - `hicPlotMatrix`: TADs can be visualized with hicPlotMatrix
    - `hicAdjustMatrix` is able to remove intra- or inter-chromosomal contacts (#664, #704)
    - `hicValidateLocations`: An option to validate TADs and to use additional data stored in `cool` matrices
    - `hicPCA`: Adding a function to select which eigenvector should be used for the output (#669)
    - `hicConvertFormat`: Adding the function to export hicpro file format and to import `2D-text` files.
    - `hicFindRestSites`: Support of multiple restriction cut sequences (#659)
    - `hicPlotMatrix`: Option for loop locations spanning more than one bin to define if the start, center or end should be used for plotting (#640)
    - `hicInterIntraTAD`: A new script to compute the ratio of inter and intra TAD. ($404)
    - `hicAggregateContacts`: Option to consider the strand orientation (#633)
    - `hicAverageRegions`: Option to consider the strand orientation (#633)
    - `hicCompareMatrices`: An option to not normalize the matrices before the computation. (#677, #645) Thanks @lldelisle
    - `hicDifferentialTAD`: Adding rank sum statistics to the output (#728, #727). Thanks @dawe
    - `hicPlotDistVsCounts`: Adding a function to plot the counts vs distance in TAD regions. (#696) Thanks @lldelisle
- Bug fixes:
     - `hicCorrectMatrix`: A bug that lead to wrong correction factors for the KR correction for `cool` files (#724)
     - `hicDifferentialTAD`: Solved multicore issue related to skipping data at the start and end of chromosomes (#725, #685)
     - `hicHyperoptDetectLoops`: Added an option to set if the `chr` prefix should be added or removed (#723)
     - `hicPCA`: Solving an issue if the region defined by the gene track is larger the region stored in the interaction matrix (#655, #710, #716, #719)
     - `hicPCA`: Fixing a bug where the masking of bins was automatically applied which lead to differing matrix dimensions for the e.g. the Pearson correlation matrices (#618)
     - `hicBuildMatrix`: Solving a bug if multiple restriction cut sites have the same dangling ends (#720)
     - `hicBuildMatrix`: Solving a bug that the parameter `--removeSelfLigations` was always set to true. Changed parameter name to `--keepSelfLigations` to keep the functionality. If the parameter is not set, the self ligations are removed.
     - `hicBuildMatrix`: If a region is specified, only the restrictionCutSite file information for that region is loaded to save memory (#646)
     - `hicConvertFormat`: Fixing a bug to copy the genome annotation information in the case of a `cool` to `cool` file conversion (#657)
     - `hicCorrelate`: Correcting the range of colors for the heatmap (#585)
     - `hicCompartmentalization`: Fixed index bug (#635, #637) Thanks  @LeilyR
- Updating `hicBuildMatrix` to be able to work with biopython versions > 1.77. Thanks @lldelisle (#691)

### Release 3.6
**10 November 2020**

- hicAggregateContacts, thanks @LeilyR:
    - hicAggragateContact has been updated to be able to handle inter chromosomal contacts as well as inter chromosomal contacts
    - Added scikit-learn to dependencies
- hicBuildMatrix: Fixing another bug concerning scaffolds without any restriction enzyme cut site
- Updated dependencies
- Adding default values to the documentation. Thanks @lldelisle
- hicTransform: Fixing a bug in case one of the intermediate matrices is empty
- Official Python 3.8 support:
   - Manually setting 'fork' as the start method for multiprocessing because the default on macOS was set to 'spawn'

### Release 3.5.3
**14 October 2020**

- Bug fix release: 
   - Reads from scaffolds without any restriction enzyme cut site are considered as 'same fragment'. An appearance of such a read will not lead to a crash anymore
- Minor documentation improvements

### Release 3.5.2
**06 October 2020**

- Bug fix release: 
   - enforcing version 15 of HiCMatrix. Version 14 had a bug concerning the application of the correction factors of cool files. See issue #595
   - Fixing a bug in hicDetectLoops in single-core mode. Thanks @alecw
   - Fixing a bug in hicDifferentialTAD concerning multiple chromosomes in the bed file. See issue #587
   - Updating dependencies to newest versions, except biopython. Forcing here <1.77 because their API change is breaking our source code. See issue #609
   - Fixing #596
- Changing internal structure of the docs. Navigation should be better now.

### Release 3.5.1
**11 August 2020**

- patch hicCorrelate
- hicBuildMatrix: Better help text
- patch for hicPlotMatrix if matrix does not start at 0 and --region is used
- bug fix for remove option in hicAdjustMatrix

### Release 3.5
**10 July 2020**

- Major update for hicDetectLoops: Results are now closer to HiCCUPS, it is faster and needs less memory. 
- hicHyperoptDetectLoops: New tool to compute the best parameter setting if the number of expected loops is given and a protein boundary file (e.g. CTCF on mammals) is provided
- hicHyperoptDetectLoopsHiCCUPS: New tool to compute the best parameter setting for Juicers HiCCUPS. HiCCUPS and all its dependencies are not part of HiCExplorer and must be provided by the user. Number of expected loops and a protein boundary file (e.g. CTCF on mammals) must be provided.
- hicMergeDomains: New tool to compute a merge of TADs computed on different resolutions. Moreover it provides a cleaning of the boundaries with the help of a protein peak file, and the hierarchical dependencies of TADs can be plotted. This tool is the result of the Bachelor thesis from Sarah Domogalla (@SarahMaria27). Thanks for your contribution!
- hicDifferentialTAD: New tool to compute differential TADs between two samples
- Bug fix for hicFindTADs: The format of the intermediate z-score matrices are now depending on the format of the input Hi-C matrix
- Bug fix for chic*-modules: Fixate range is now correct applied.
- chicSignificantInteractions, hicDetectLoops: Option to use a per relative position p-value with a p-value threshold file
- Adding hicCreateThresholdFile: A script to generate a per position p-value threshold for hicDetectLoops and chicSignificantInteractions 
- Bug fix for hicPlotMatrix:
   - multiple bigwig tracks in the vertical setting are now supported
   - correct plot of bigwig if the given matrix does not start at the beginning of the chromosome
   - new parameters 'increaseFigureWidth' and 'increaseFigureHeight' to add more space to the plot if multiple bigwigs are plotted. Adjust this parameter to correct the plot of the heatmap which may be not quadratic anymore.
   - restriction of the loop regions to the user given range. This effects especially SVGs that will now contain less objects as before.
- New feature for hicBuildMatrix:
   - multiple restriction cut sequences, dangling ends and restriction cut sites files are now supported
   - restriction cut sequences, dangling ends and restriction cut sites files are now mandatory parameters. This is now enforced to guarantee a correct detection of self ligations and self circles
- hicPrepareQCreport: New support for multiple dangling ends
- hicQuickQC: restriction cut sequences, dangling ends and restriction cut sites files are now mandatory parameters
- hicFindRestSite: gz support for fasta file
- Add fallback modes to multiple scripts if the parallelization fails.
- hicAggregate: interactions between two bed files by comparing every row in the first bed file with its corresponding row in the second file. (issue #390)
- hicAdjustMatrix:  fix #341, 454
   - fixed --action remove:  it actually remove the part from the matrix previously was masking it
   - the case where the end of the chromosome need to be removed.
- New Azure testing for the general test cases, the trivial ones run on travis

### Publication
**02 July 2020** 

Galaxy HiCExplorer 3: a web server for reproducible Hi-C, capture Hi-C and single-cell Hi-C data analysis, quality control and visualization 
Joachim Wolff, Leily Rabbani, Ralf Gilsbach, Gautier Richard, Thomas Manke, Rolf Backofen, Björn A Grüning
Nucleic Acids Research, Volume 48, Issue W1, 02 July 2020, Pages W177–W184

### Release 3.4.3
**23 March 2020**

- Fixing the wrong p-value computation in for chicViewpoint. New method is more accurate for floating points.
- Fixing a bug in chicViewpointBackgroundModel and chicQualityControl if an non-existing reference point was used.
- Improving all chic* modules with a capturing of errors in sub-processes. It is now guaranteed that the computation will terminate. Either successful or by error. 
- Add option 'truncateZero' to chicViewpointBackgroundModel: This removes all zero values for the distributions before fitting to fight over dispersion.
- Add option 'decimalPlaces' to chicViewpoint to adjust the decimal places in the output for all floating values. Helpful for really small p-values
- Add option 'truncateZeroPvalues' to chicSignificantInteractions to set all p-values which are 0 to 1 and are therefore ignored.
- Add option 'truncateZeroPvalues' to chicPlotViewpoint to set all p-values which are 0 to 1 and do not disturb the presentation of real p-values

### Release 3.4.2
**7 March 2020**

- This release fixes the wrong name scheme which was used in the chicModules. The most .bed files are now .txt files.
- hicDetectLoops got an inner chromosome parallelization to decrease the compute time.
- hicPlotMatrix got three new parameters: rotationX, rotationY and fontSize to adjust the position and font size of the labels. We hope this can lead in certain cases to a a better readability
- hicPlotMatrix: fixed a bug that occurred if the list of chromosomes was given and the last chromosome appeared as an additional label. 
- Improving and updating the documentation.

### Preprint
**6 March 2020**

The preprint of the loop detection algorithm is online via biorXiv: `<https://www.biorxiv.org/content/10.1101/2020.03.05.979096v1>`_

### Release 3.4.1
**3 February 2020**

- This release fixes a bug in chicViewpoint that caused a crash if the data to be averaged is less than the window size.

### Release 3.4
**28 January 2020**

- Fixing a bug in hicAdjustMatrix: `keep` option had a bug concerning the cutting before the end of a chromosome or the start position was not from the beginning of the chromosome 
- hicCompartmentPolarization was renamed to hicCompartmentalization and got some bug fixes 
- Extending the option on how the observed vs. Expected matrix is computed and adding the parameter `--ligation_factor` to achieve a rescale behaviour of the values as it is implemented in Homer. The same changes are applied to `hicTransform` 
- Improved the documentation 
- Adding an option in hicAverageRegions to select start, end, center or start_end as start index for up/downstream range. 
- hicBuildMatrix: Removed default value of binSize to enable mutually exclusive group error if not one of them is set. Behaviour so far was that the binSize was taken. 
- hicPlotSVL: adding xlegend to plot of SVL ratios to indicate the data points per boxplots are the chromosome ratios 
- hicQuickQC: Removed binSize option of hicQuickQC because it does not matter for QC calculation and adding a sentence to recommend the usage of restriction enzyme and dangling end sequence. Fixing bug issue #464 
- hicNormalize: Adding option in hicNormalize to remove values after the normalization if values are smaller than a given threshold 
- Capture Hi-C modules: Change background model distribution assumption from negative binomial to continuous negative binomial by using Gamma functions as a replacement for the binomial coefficient. Source: https://stats.stackexchange.com/questions/310676/continuous-generalization-of-the-negative-binomial-distribution/311927 
- hicInfo: Implementing feature request #456. The length of chromosomes is now show in the information too 

### Release 3.3.1
**15 November 2019**

- Fixing a bug in the labeling of chicPlotViewpoints if the value range is counted in MB
- Add an option to chicViewpoint to pre-compute a x-fold of p-value over the maximum value of the relative distance

### Release 3.3
**8 October 2019**

- Fixing many bugs:
   - A bug in hicDetectLoops if a sub-matrix was very small
   - A bug in hicPlotMatrix if the region defined by --region was only a chromosome and loops should be plotted too
   - A bug in hicPlotMatrix if a loop region should be plotted and chromosomeOrder argument was used too
   - A bug in hicAggregateContacts (issue #405) if chromosomes were present in the matrix but not in the bed file
   - A bug in hicAdjustMatrix concerning a bed file and consecutive regions, see issue #343
   - A bug in hicAdjustMatrix if a chromosome is present in the matrix but not in the bed file, see issue #397
   - A bug in hicCompartmentsPolarization concerning the arguments 'quantile' and 'outliers' were interpreted as strings but should be integers
   - A bug in hicAdjustMatrix concerning the 'keep' option and how matrices are reordered internally. Thanks @LeilyR

- Added features as requested:
   - hicPCA ignores now masked bins, see issue #342
   - chicPlotViewpoint: 
      - Better legend handling on x-axis
      - Peaks are now display with their fill width
      - Add option `--pValueSignificantLevels` to categorize the p-values in x levels (e.g. 0.001 0.05 0.1)
   - chicViewpoint:
      - adding sorting via viewpoints and not by samples option (--allViewpointsList)
   - Adding an option to hicNormalize to normalize via multiplication and a use defined value (see issues #385, #424)

- Rearrange hicAdjustMatrix to have a better accessibility to its functions from outside of main
- Improving the documentation and fixing grammar / spelling mistakes. Thanks @simonbray
- New script: hicPlotSVL to investigate short range vs long range ratios.

### Release 3.2
** 22 August 2019**

- Adding the new captured Hi-C module. Viewpoint analysis based on a background model, significant interaction detection and differential analysis are provided.
- Adding documentation for captured Hi-C module and a tutorial on how to use it.
- Adding a module to be able to detect quite fast the quality of a Hi-C data set: hicQuickQC.
- Adding a tool to merge loops of different resolutions.
- Improving validation of locations: Presorting is no longer necessary; adding feature to add 'chr' prefix to loop or protein chromosome name
- Change loop detection slightly to improve results and fixed bugs:
   - preselection p-value was ignored and only p-value was used 
   - adding additional test to the peak region test to decrease false discoveries
   - exchanging pThreshold / ln(distance) to remove too low values by a share of the maximum value of the distance. New parameter 'maximumInteractionPercentageThreshold'
- Removal of the folder 'scripts' and its content. These were outdated scripts and will maybe part of regular Hi-C tools in the future.

### Release 3.1
**9 July 2019**

- KR correction improvements: It is now able to process larger data sets like GM12878 primary+replicate on 10kb resolution.
- Adding script for validation of loop locations with protein peak locations
- Adding script hicCompartmentsPolarization: Rearrange the average interaction frequencies using the first PC values to represent the global compartmentalization signal

### Release 3.0.2
**28 June 2019**

- Pinning dependencies to:

   - hicmatrix version 9: API changes in version 10
   - krbalancing version 0.0.4: API changes in version 0.0.5
   - matplotlib version 3.0: Version 3.1 raises 'Not implemented error' for unknown reasons.

- Set fit_nbinom to version 1.1: Version 1.0 Had deprecated function call of scipy > 1.2.
- Small documentation fixes and improvements.

### Release 3.0.1
**5 April 2019**

- Fixes KR balancing correction factors
- Deactivates log.debug

### Release 3.0
**3 April 2019**

- Python 3 only. Python 2.X is no longer supported
- Additional Hi-C interaction matrix correction algorithm 'Knight-Ruiz' as a C++ module for a faster runtime and less memory usage.
- Enriched regions detection tool: 'hicDetectLoops' based on strict candidate selection, 'hicFindEnrichedContacts' was deleted
- Metadata for cooler files is supported: hicBuildMatrix and hicInfo are using it 
- New options for hicPlotMatrix: --loops to visualize computed loops from hicDetectLoops and --bigwigAdditionalVerticalAxis to display a bigwig track on the vertical axis too.

### Release 2.2.3
**22 March 2019**

- This bug fix release patches an issue with cooler files, hicBuildMatrix and the usage of a restriction sequence file instead of fixed bin size.

### Release 2.2.2
**27 February 2019**

- This bug fix release removes reference to hicExport that were forgotten to delete in 2.2. Thanks @BioGeek for this contribution.

### Release 2.2.1
**7 February 2019**

- Muting log output of matplotlib and cooler
- Set version number of hicmatrix to 7
- Optional parameter for hicInfo to write the result to a file instead to the bash

### Release 2.2
**18 January 2019**

This release contains:

- replaced hicExport by hicConvertFormat and hicAdjustMatrix
- extended functionality for hicConvertFormat

   - read support for homer, hicpro, cool, h5
   - write support for h5, homer, cool
   - convert hic to cool
   - creation of mcool matrices

- hicAdjustMatrix

   - remove, keep or mask specified regions from a file, or chromosomes

- hicNormalize

   - normalize matrices to 0 - 1 range or to the read coverage of the lowest given

- hicBuildMatrix

   - support for build mcool

- restructuring the central class HiCMatrix to object oriented model and moved to its own library: [deeptools/HiCMatrix ](https://github.com/deeptools/HiCMatrix).

   - Extended read / write support for file formats
   - better (faster, less memory) support for cool format 
   - remove of old, unused code
   - restrict support to h5 and cool matrices, except hicConvertFormat 

- hicFindTADs: Option to run computation per specified chromosomes
- hicPlotTADs: removed code and calls pyGenomeTracks
- hicAverageRegions: Sum up in a given range around defined reference points. Useful to detect changes in TAD structures between different samples. 
- hicPlotAverageRegions: Plots such a average region
- hicTransform: Restructuring the source code, remove of option 'all' because it was generating confusion. Adding option 'exp_obs', exp_obs_norm and exp_obs_lieberman. These three different options use different expectation matrix computations. 
- hicPCA

  - Adding --norm option to compute the expected matrix in the way HOMER is doing it. Useful for drosophila genomes
  - Adding option to write out the intermediate matrices 'obs_exp' and 'pearson' which are necessary in the computation of the PCA

- hicPlotMatrix

  - Add option to clip bigwig values
  - Add option to scale bigwig values

- Removed hicLog2Ration, functionality is covered by hicCompareMatrices
- Extending test cases to cover more source code and be hopefully more stable.
- Many small bugfixes 

### Publication
**13 June 2018**

We are proud to announce our latest publication:

Joachim Wolff, Vivek Bhardwaj, Stephan Nothjunge, Gautier Richard, Gina Renschler, Ralf Gilsbach, Thomas Manke, Rolf Backofen, Fidel Ramírez, Björn A Grüning. 
"Galaxy HiCExplorer: a web server for reproducible Hi-C data analysis, quality control and visualization", 
Nucleic Acids Research, Volume 46, Issue W1, 2 July 2018, Pages W11–W16, doi: https://doi.org/10.1093/nar/gky504

### Release 2.1.4
**25 May 2018**

- cooler file format correction factors are applied as they should be
- parameter '--region' of hicBuildMatrix works with Python 3

### Release 2.1.3
**7 May 2018**

The third bugfix release of version 2.1 corrects an error in hicPlotViewpoint. It adds a feature requested in issue #169 which should have been included in release 2.1 but was accidentally not.

From 2.1 release note:
hicPlotViewpoint: Adds a feature to plot multiple matrices in one image

### Release 2.1.2
**26 April 2018**

The second bug fix release of 2.1 includes:

- documentation improvements
- fixing broken Readthedocs documentation
- Small bug fix concerning hicPlotMatrix and cooler: --chromosomeOrder is now possible with more than one chromosome
- Small fixes concerning updated dependencies: Fixing version number a bit more specific and not that strict in test cases delta values.

### Release 2.1.1
**27 March 2018**

This release fixes a problem related to python3 in which chromosome names were of bytes type

### Release 2.1
**5 March 2018**

The 2.1 version of HiCExplorer comes with new features and bugfixes.

- Adding the new feature `hicAggregateContacts`: A tool that allows plotting of aggregated Hi-C sub-matrices of a specified list of positions.
- Many improvements to the documentation and the help text. Thanks to Gina Renschler and Gautier Richard from the MPI-IE Freiburg, Germany.
- hicPlotMatrix

    - supports only bigwig files for an additional data track.
    - the argument `--pca` was renamed to `--bigwig`
    - Smoothing the bigwig values to neighboring bins if no data is present there
    - Fixes to a bug concerning a crash of `tight_layout`
    - Adding the possibility to flip the sign of the values of the bigwig track
    - Adding the possibility to scale the values of the bigwig track 

- hicPlotViewpoint: Adds a feature to plot multiple matrices in one image
- cooler file format

   - supports mcool files
   - applies correction factors if present
   - optionally reads `bin['weight']`

- fixes

    - a crash in hicPlotTads if `horizontal lines` were used
    - checks if all characters of a title are ASCII. If not they are converted to the closest looking one.

- Updated and fixate version number of the dependencies

### Release 2.0

**December 21, 2017**

This release makes HiCExplorer ready for the future:

* Python 3 support
* [Cooler ](https://github.com/mirnylab/cooler) file format support
* A/B comparment analysis
* Improved visualizations

 * bug fixes for `--perChr` option in hicPlotMatrix
 * eigenvector track with `--pca` for hicPlotMatrix
 * visualization of interactions around a reference point or region with hicPlotViewpoint

* Higher test coverage
* re-licensing from GPLv2 to GPLv3

### Release 1.8.1

**November 27, 2017**

Bug fix release:

* a fix concerning the handling chimeric alignments in hicBuildMatrix. Thanks to Aleksander Jankowski @ajank
* handling of dangling ends was too strict
* improved help message in hicBuildMatrix

### Release 1.8

**October 25, 2017**

This release is adding new features and fixes many bugs:

 * hicBuildMatrix: Added multicore support, new parameters --threads and --inputBufferSize
 * hicFindTADs:

  * One call instead of two: hicFindTADs TAD_score and hicFindTADs find_TADs merged to hicFindTADs.
  * New multiple correction method supported: False discovery rate. Call it with --correctForMultipleTesting fdr and --threshold 0.05.

 * Update of the tutorial: mES-HiC analysis.
 * Additional test cases and docstrings to improve the software quality
 * Fixed a bug occurring with bigwig files with frequent NaN values which resulted in only NaN averages
 * hicPlotTADs: Support for plotting points
 * Moved galaxy wrappers to https://github.com/galaxyproject/tools-iuc
 * Fixed multiple bugs with saving matrices
 * hicCorrelate: Changes direction of dendograms to left

### Release 1.7.2

**April 3, 2017**

 * Added option to plot bigwig files as a line hicPlotTADs
 * Updated documentation
 * Improved hicPlotMatrix --region output
 * Added compressed matrices. In our tests the compressed matrices are significantly smaller.

**March 28, 2017**

### Release 1.7

**March 28, 2017**

This release adds a quality control module to check the results from hicBuildMatrix. By default, now hicBuildMatrix
generates a HTML page containing the plots from the QC measures. The results from several runs of hicBuildMatrix can
be combined in one page using the new tool hicQC.

Also, this release added a module called hicCompareMatrices that takes two Hi-C matrices and computes
the difference, the ratio or the log2 ratio. The resulting matrix can be plotted with hicPlotMatrix
to visualize the changes.

### Preprint introducing HiCExplorer is now online

**March 8, 2017**

Our #biorXiv preprint on DNA sequences behind Fly genome architecture is online!

Read the article here : `<http://biorxiv.org/content/early/2017/03/08/115063>`_

In this article, we introduce HiCExplorer : Our easy to use tool for Hi-C data analysis, also available in [Galaxy ](https://galaxyproject.org/).

We also introduce [HiCBrowser ](https://github.com/maxplanck-ie/HiCBrowser) : A standalone software to visualize Hi-C along with other genomic datasets.

Based on HiCExplorer and HiCBrowser, we built a useful resource for anyone to browse and download the chromosome
conformation datasets in Human, Mouse and Flies. It's called [the chorogenome navigator ](http://chorogenome.ie-freiburg.mpg.de/)

Along with these resources, we present an analysis of DNA sequences behind 3D genome of Flies. Using high-resolution
Hi-C analysis, we find a set of DNA motifs that characterize TAD boundaries in Flies and show the importance of these motifs in genome organization.

We hope that these resources and analysis would be useful for the community and welcome any feedback.

### HiCExplorer wins best poster prize at VizBi2016

**March 20, 2016**

We are excited to announce that HiCExplorer has won
the [NVIDIA Award for Best Scientific Poster ](https://vizbi.org/blog/2016/02/11/nvidia-award-for-best-scientific-poster/)
in VizBi2016, the international conference on visualization of biological data.

[Read more here ](https://vizbi.org/blog/2016/03/20/winner-of-nvidia-best-scientific-poster-award-2/)

This was our poster :

![HiCExplorer poster](https://vizbi.org/Posters/Images/2016/B12.png)
