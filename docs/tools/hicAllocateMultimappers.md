# hicAllocateMultimappers

Adds multimapping Hi-C read pairs to the contact matrix. The pairs have a mate with alternative alignments, as in repeats and segmental duplications; the tool allocates each to one of its candidate positions with the model of mHi-C, on the reference genome or on the rearranged genome of called junctions. It runs before [hicBuildMatrix](hicBuildMatrix.md). New in HiCExplorer 4.1.

```text
usage: hicAllocateMultimappers --samFiles MATE1 MATE2 --outFilePrefix OUTFILEPREFIX
                               [--binSize BINSIZE] [--minDistance MINDISTANCE]
                               [--uniqueMapq UNIQUEMAPQ] [--chromosomes CHROMOSOMES [CHROMOSOMES ...]]
                               [--threshold THRESHOLD] [--splineBins SPLINEBINS]
                               [--splinePasses SPLINEPASSES]
                               [--priorMinDistance PRIORMINDISTANCE]
                               [--priorMaxDistance PRIORMAXDISTANCE] [--biasFile BIASFILE]
                               [--priorFile PRIORFILE]
                               [--junctions JUNCTIONS [JUNCTIONS ...]] [--minSupport MINSUPPORT]
                               [--derivativeWindow DERIVATIVEWINDOW] [--walks WALKS]
                               [--walkAnchors {all,adjacent}] [--noBam]
                               [--candidates {all,bestScore}] [--scoreTolerance SCORETOLERANCE]
                               [--allocatedMapq ALLOCATEDMAPQ] [--unallocatedMapq UNALLOCATEDMAPQ]
                               [--mhicDirectory MHICDIRECTORY]
                               [--segments SEGMENTS] [--segmentsFromJunctions]
                               [--segmentMinLength SEGMENTMINLENGTH] [--segmentMaxLength SEGMENTMAXLENGTH]
                               [--segmentSiteTolerance SEGMENTSITETOLERANCE]
                               [--segmentAllocation {em,uniform}]
                               [--originalCopies ORIGINALCOPIES] [--segmentTestWindow SEGMENTTESTWINDOW]
                               [--anchorTolerance ANCHORTOLERANCE]
                               [--regionsFile REGIONSFILE [REGIONSFILE ...]]
                               [--resources RESOURCES [RESOURCES ...]]
                               [--problemFile PROBLEMFILE [PROBLEMFILE ...]]
                               [--resourceDir RESOURCEDIR] [--regionsMode {restrict,relax}]
                               [--species SPECIES]
                               [--regionMinSupport REGIONMINSUPPORT] [--dropProblemRegions]
                               [--threads THREADS] [--help] [--version]
```

Hi-C reads that map to several places, in repeats and segmental duplications, are lost to most pipelines: their mapping quality is 0 and they are filtered. In a library of 100 bp reads about one pair in ten has one unique mate and one mate with alternative hits. `hicAllocateMultimappers` gives such a pair to one of its candidate positions when the data support it, with the generative model of Zheng, Ay and Keles (eLife 2019, [mHi-C](https://github.com/yezhengSTAT/mHiC), MIT licence). The tool is a C++ implementation of steps 4 to 6 of mHi-C; the original is the oracle the tables and posteriors are checked against. With junction tables of [hicFindJunctions](hicFindJunctions.md) the prior is computed on the rearranged genome. With `--segments` (new in HiCExplorer 4.1) the same prior allocates the read pairs of a duplicated or inserted segment, which map uniquely, to the copy of the segment they come from (see Duplicated or inserted segments).

## Use with hicBuildMatrix

The allocated BAM files go into [hicBuildMatrix](hicBuildMatrix.md) (or [hicBuildMatrixMicroC](hicBuildMatrixMicroC.md)) in place of the original ones. The pairs are filtered there by mapping quality, `--minMappingQuality` (default 15). The tool sets the mapping quality of every multimapping mate it allocated, the mates that are moved and the mates that stay at their primary alignment, to `--allocatedMapq` (default 30), so that these pairs pass the filter. The multimapping mates of the other pairs keep the quality of the aligner and are removed as before when it is below 15, which holds for 64 percent of the mates with an XA tag in the first 2 million records of the U-937 library below (minibwa gives the others a quality of 15 or more). `--unallocatedMapq 0` removes all of them, including the mates of the unallocated pairs that the aligner gave a mapping quality of 15 or more.

```text
hicAllocateMultimappers --samFiles mate1.bam mate2.bam --outFilePrefix alloc \
    --binSize 10000 --threads 16
hicBuildMatrix --samFiles alloc.mate1.bam alloc.mate2.bam \
    --restrictionCutFile restriction_sites.bed --restrictionSequence GATC GA.TC \
    --danglingSequence GATC A.T --binSize 10000 50000 --genomeAssembly hg19 \
    --QCfolder QC --outFileName matrix.mcool
```

For Micro-C, `hicBuildMatrixMicroC --samFiles alloc.mate1.bam alloc.mate2.bam --binSize 10000 ...` takes the same files. The input of `hicAllocateMultimappers` are the two per-mate BAM files of the aligner with the alternative hits in the XA tag (see Input); `--binSize` is the bin of the model and of the candidate positions, and is best the finest bin size of the matrix. With `--junctions` the same command allocates on the rearranged genome. The QC log of `hicBuildMatrix` counts the added pairs under "Hi-C contacts". Pairs whose candidates all lie in one bin pair and pairs with one valid candidate are allocated as well and get the same mapping quality. For an `.mcool` the bin sizes of `hicBuildMatrix` have to be multiples of the first one.

## Input

The two per-mate BAM files of the library, the same reads in the same order (the input of [hicPrepareVariantBam](hicPrepareVariantBam.md) and of mHi-C). The aligner has to list alternative hits in the XA tag (bwa mem, minibwa with `--xa=50`). A mate is *unique* when it is mapped, has a mapping quality above `--uniqueMapq` and no XA tag. A mate with an XA tag is *multimapping*; its candidates are the primary alignment and the XA hits. A pair of two mapped mates, one of which is neither unique nor multimapping (low mapping quality, no XA: too many hits to list), is dropped, as in mHi-C. All combinations of the candidates of the two mates are candidate contacts.

## Method

**Candidate contacts (mHi-C step 3).** The position of an alignment is its start plus half its aligned length. A candidate contact is valid when its two positions do not fall into one bin and, on one chromosome, are at least `--minDistance` apart. A pair with one valid candidate counts as a unique contact. The restriction fragment filters of mHi-C (dangling ends, self circles, religation) are not applied here; they need the fragment map of the enzyme and are a property of the library preparation, not of the allocation.

**Duplicates and binning (step 4).** Unique contacts with the same two positions and strands count once. Candidate contacts of multimapping pairs are deduplicated in the same way; a multimapping pair that shares a candidate with a unique contact is removed with all its candidates. A pair whose candidates fall into one bin pair is a unique contact of that bin pair. The remaining pairs are the multi reads of the EM. The order of the rows is that of the sort pipeline of mHi-C (C locale), because the original removes consecutive repeated rows of a sorted file; the tables are identical to those of mHi-C.

**Prior (step 5).** The null model of Fit-Hi-C on the unique contacts: equal occupancy bins of the genomic distance (`--splineBins`), the contact probability per bin, a cubic smoothing spline with the residual budget s = min(p)^2 through the bin means, and an isotonic non-increasing fit. In the second pass (`--splinePasses 2`) the contacts whose binomial p value under the first fit is below 1 over the number of possible pairs are left out. Contacts at distances up to `--priorMinDistance` do not enter the prior. The prior for bin pairs on different chromosomes is half the smallest probability of the prior. The probabilities are rounded to 15 decimals, as in the prior file of mHi-C, and `PREFIX.prior.tsv` has that format.

**EM (step 6).** pi starts at the prior. Every iteration the posterior of a candidate bin pair of a read is its pi divided by the sum of pi over the candidates of that read. Then pi of a bin pair becomes pi times the sum of the inverse read sums over the reads that list it, plus its unique contact count, plus the prior times the weight of the prior. The weight of the prior is, as computed by the published code, the number of multi reads minus one plus the unique contact counts of the bin pairs of the multi reads. The iteration stops when pi changes by less than 0.01 (Euclidean norm) and no posterior crosses `--threshold`, or after 500 iterations.

**Candidates by alignment score (opt-in).** The model of mHi-C treats the primary alignment and the XA hits of a mate as equal candidates; the alignment score is not used. With `--candidates bestScore` a candidate is kept when its score is within `--scoreTolerance` (default 0) of the best score of the mate, with score = aligned query bases - 5 * NM (the default scoring of bwa mem and minibwa: a match scores 1, an edit costs the match and 4 more). The primary alignment alone remains when it scores better than every XA hit, and the pair is then a pair with one valid candidate; the contact prior and the EM decide among the tied candidates only. The default `--candidates all` is the model of mHi-C and is checked byte for byte against it.

**Allocation.** A read pair is allocated to the candidate bin pair whose posterior is above `--threshold`. If several alignments of the pair fall into that bin pair, the first one in the order primary, XA hits is used. The status of every multimapping pair is in `PREFIX.allocations.tsv`.

## Molecule walks

With `--walks FILE` (a table of `hicMoleculeWalks --outWalks`, format `hicexplorer-walks` version 1, plain or gzip) every unique segment of a ligation molecule is an anchor for the multimapping segments of the same molecule. Without it only the unique mate anchors the multimapping mate. A multimapping piece of a read after a ligation, which the pair model never sees, and a mate whose other piece is unique then have anchors as well.

*Anchors and candidates.* An anchor is a segment of status `unique` without alternative placements (`alt` is `.`), as the unique mate of the pair model. A segment with alternative placements is allocatable. Its candidates are its primary placement and the placements of `alt`, in this order. Segments of status `multi` without `alt` (mapping quality below the threshold of the walk table, too many hits to list) are neither anchors nor allocatable, as the mates of the pair model that are dropped. Segments of an unplaced stretch have no position.

*Model.* The weight of a candidate c of a segment with anchors u1 ... uk is the product over the anchors of pi(bin(c), bin(ui)), the contact probability of the bin pair that mHi-C estimates (prior, unique contact counts and the other multimapping segments); the posterior of the candidate is its weight divided by the sum over the candidates. Products are used because the anchors are independent evidence for the position of the segment given its molecule; they are not summed. In the EM the responsibility of a candidate is given to every bin pair that enters its weight, so that a bin pair is supported by all the segments that list it. With one anchor the weight is pi of one bin pair and the iteration is that of mHi-C: for the read pairs of a library in which every molecule has one unique segment per mate (the pair model) the posteriors, allocations, prior and BAM files are those of the run without `--walks`, byte for byte (ctest `hicAllocateMultimappers_cli`). The distance of a bin pair is the reference distance or, with `--junctions`, the distance along the derivative chromosome, as before.

*Which segments are allocated how.* The primary record of a multimapping mate of a read pair is matched to its segment in the walk (chromosome, start and mate). This mate is allocated as before, with the candidate contacts of the two mates; the unique segments of the molecule other than the unique mate are further anchors of its candidates (the molecule is found by the read name; the walk table has to be made from the same two BAM files). The distance floor `--minDistance` and the same-bin rule apply to the contact of the two mates only. A further anchor that is close to a candidate is evidence for it, and its factor is the prior at the smallest distance of the prior. Pairs with two multimapping mates keep the pair model. Every other allocatable segment of the walk (typically the multimapping 3' piece of a mate after a ligation, the supplementary alignment of the mate) is a new item of the EM: its candidates are bin pairs with its nearest anchor in the walk (the earlier one on a tie), the other anchors are further factors, and candidates with the same bin pair count once. A new item with one distinct bin pair is a unique contact of that bin pair, as a pair with one valid candidate. New items are listed in `PREFIX.walk_allocations.tsv`; the BAM files are changed only for the multimapping primary records of the mates, as without `--walks`. A walk without any unique segment gives its segments the status `no_anchor`.

`--walkAnchors adjacent` restricts the anchors of a segment to the nearest unique segment on each side of it in the walk. The default `all` is the model described above.

*Pore-C and long reads.* A walk table of source `porec` or `bam` is read and reported (the number of multimapping segments, and how many of them have alternative placements), then the tool stops. The allocation of long-read walks is not implemented. It needs a prior from the unique contacts of the same library, which the mate BAM files provide for Hi-C. The tables made from `--poreCTable` carry the mapping quality but no alternative placements, because the CSV of the Pore-C pipelines has no XA field. In such a table `alt` is `.` for every segment, nothing is allocatable, and the tool says so (a table of 300,000 K562 Pore-C molecules has 200,159 multi segments, none with alternative placements). These molecules need a BAM of the long reads with XA tags (`hicMoleculeWalks --bam`).

## Rearranged genome

With `--junctions` the genomic distance of a candidate contact is computed along the derivative chromosomes. A junction joins breakend A (chromosome, position, side) to breakend B; side L means that the sequence left of the position is retained, R that the sequence right of it is. A position x on the retained side of A, at most `--derivativeWindow` bp from it, and a position y on the retained side of B, within the same reach, are |x - A| + |y - B| + 1 bp apart on the derivative chromosome (the bin midpoints are used). The distance of a candidate contact is the smaller of its reference distance (on one chromosome) and the smallest derivative distance over the junctions; pairs on different chromosomes without a junction keep the prior of inter-chromosomal contacts. The prior and the unique contact counts are not changed; only the distance at which the prior is read. Junctions with fewer than `--minSupport` deduplicated molecules and junctions with a hub breakend (more than three partners in the columns 11 and 12 of the table) are not used. A derivative path through two junctions (a chain of [hicChainStructuralVariants](hicChainStructuralVariants.md)) is not followed.

## Search modes and resources

The options are those of the other structural variant tools (specification `docs/sv_resources_spec.md`, section 6). They restrict the allocation to regions of interest, flag the multimapping pairs in problem regions and lower the support that a junction needs near a hot spot. Without them the tool is unchanged: the output files are byte for byte those of a run without the options.

- `--regionsFile BED [BED ...]` and the region resources of `--resources` give intervals (the union of all of them; chromosome names and lengths are checked against the BAM header, an unknown naming or genome build is an error). The position of an alignment is its start plus half its aligned length. A multimapping pair is *in the intervals* when a valid candidate contact of it has a position in an interval. With `--regionsMode restrict` (default with intervals) only these pairs go into the EM; the others get the status `outside_regions`, are not allocated and their records in the BAM files stay as the input (`--unallocatedMapq` applies to them as to every unallocated pair). The tables of step 4 are not changed, so the unique contacts, the prior and the pairs that need no EM (one valid candidate, one bin pair, duplicate of a unique contact) are those of a run without intervals; the weight of the prior in the EM follows the smaller number of multi reads. With `--regionsMode relax` every pair is allocated as without intervals, and the posteriors are identical to those of a run without intervals. The tool allocates faster in `restrict` mode when the intervals are small, because the EM works on fewer reads.
- `--problemFile BED [BED ...]` and the resources of the role `problem` (low mappability, segmental duplications, blacklists, the multimapper rich regions of the manifest) are not a search space. They are flagged: `.allocations.tsv` gets the column `in_problem_region` (1 when a valid candidate contact of the pair has a position in them). `--dropProblemRegions` does not allocate these pairs instead (status `problem_region`, records unchanged).
- `--regionMinSupport N` (needs intervals): a junction of `--junctions` with fewer than `--minSupport` deduplicated molecules is used when it has at least N and a breakend inside an interval. The junction hub filter is not changed. Default 0: the same threshold everywhere.
- With intervals `.allocations.tsv` gets the column `in_region` (1 or 0) after the 12 columns of the table; with problem regions the column `in_problem_region` follows. `PREFIX.summary.tsv` counts `region_intervals`, `problem_intervals`, `pairs_multi_outside_regions`, `pairs_multi_problem_region` and `multi_pairs_left_out_of_em`. One line for every resource file goes to the standard error stream.
- With `--walks` the multimapping segments of a walk follow the same rules as the multimapping pairs: a segment without a candidate in an interval has the status `outside_regions` in `PREFIX.walk_allocations.tsv` (restrict mode), and one with a candidate in a problem region the status `problem_region` with `--dropProblemRegions`.
- Sequence resources and `--classify` are not used by this tool (it works on the alignments of the aligner) and are an error; `--species` is accepted and has no effect.

## Duplicated or inserted segments

`--segments`, `--segmentsFromJunctions` and the options that go with them are new in HiCExplorer 4.1. The pairs of the segments are uniquely mapped and are not limited by intervals or problem regions (see Search modes and resources), which decide only which multimapping pairs and walk segments are allocated.

A segment of the reference that the sample carries at several places, at its original locus and at one or more insertion sites (a dispersed insertion such as the 7 Mb piece of chromosome 9 in the KMT2A intron of MOLM-13, a tandem duplication, an amplicon unit), is not multimapping in the sense above. Its reads map uniquely to the one reference copy, but in the cell each read pair with a mate in the segment comes from one of k copies. For one pair this stays uncertain. Pooled over thousands of pairs it is not: the other mate of a pair from a copy lies near the site of the copy on the derivative chromosome, and the share of the pairs that do so is the share of that copy among the copies of the segment. The mode estimates this share per copy (and from it the copy number of each site), moves the contacts of an inserted copy to its derivative position, so that the contacts across the insertion site show in the matrix, and tests whether a segment sits at a site at all, as a second line of evidence beside split reads.

**Input.** `--segments` takes a table (TSV) with one line per copy site: `segment`, `chrom`, `start`, `end` (the segment; start 0-based, end exclusive), `siteChrom`, `sitePos` (0-based; the copy is inserted before this base), `orientation` (`+`, or `-` for an inserted reverse complement) and an optional `label`. Lines with the same segment name are the sites of one segment; the original locus is always a copy and need not be listed. The table is the input because the insertion site and orientation are properties of the sample that a user can read from the junction calls, from long reads or from a karyotype, and because a site that is only suspected can be tested (see below). `--segmentsFromJunctions` derives the table from the junction tables given with `--junctions` (with `--minSupport`): two junctions that join the two sides of one site (the breakends are at most `--segmentSiteTolerance` bp apart, a target site duplication or a small deletion) to the two ends of one stretch of `--segmentMinLength` to `--segmentMaxLength` bp are an insertion, forward when the left side of the site joins the start of the stretch and reverse when it joins its end; one junction that joins the right end of a stretch to its start on one chromosome, and that is not part of an insertion, is a tandem duplication (the copy follows the original). The segments used are written to `PREFIX.segments.tsv` in the format of `--segments`, so that they can be checked and edited. Junctions with a hub breakend (more than three partners) are not used, as for the distance prior above; a segment whose junctions are not called, or whose sites are in repeats, is given in the table.

**Derivative chromosomes.** The reference with all copies inserted at their sites, each before its `sitePos`, is the derivative chromosome. The derivative coordinate of a reference position is the position plus the length of the copies inserted before it; a position of the segment in a copy is the site plus the length of the copies before it plus its offset in the segment (counted from the end for a reverse copy). The distance of a segment mate in a copy from the other mate is the difference of the derivative coordinates when both are on one derivative chromosome, and inter-chromosomal otherwise. This is the same distance as `--junctions`, but computed for every copy.

**Candidates and EM.** A uniquely mapped pair with exactly one mate in a segment (the mate counts when the middle of its alignment lies inside) has the copies of the segment as candidates. The likelihood of a candidate is the contact probability of the prior at its derivative distance (fitted on the unique pairs outside the segments, as above; inter-chromosomal pairs use the inter-chromosomal prior). The weight of a copy is its share of the pairs of the segment. The EM starts with equal weights; it computes the posterior of a candidate as weight times likelihood, normalised over the copies, and sets the weight of a copy to the mean posterior over the pairs of the segment, until the weights change by less than 1e-9. The mean of the posteriors is the share of the contacts of the copy; the ratio of the weight of a copy to that of the original locus times `--originalCopies` (default 2) is the estimated number of copies at the site. A pair is allocated to the copy with a posterior above `--threshold`; a pair whose best posterior is lower is drawn from its posterior with a hash of the read name (reproducible), so that the matrix contains the expected share of such pairs. Pairs with both mates in the same segment have no partner outside the segment that tells the copies apart; they are drawn from the weights. Pairs with a mate in each of two segments are left in place. Pairs of which a mate is multimapping are handled as before, without regard to segments.

**Anchors.** A mate that lies within `--anchorTolerance` bp (default 200) of an edge of the segment and has a supplementary alignment within the same distance of the site of a copy, on the side that the orientation of the copy joins to that edge, is a read across the junction of that copy. Its pair is assigned to the copy with posterior 1, and it counts in the weight of the copy like any other pair. The anchored pairs are the only pairs of which the copy is known; the other pairs make the weights available to the pairs that are ambiguous. `--segmentAllocation uniform` gives all copies the same weight and ignores the anchors; it is the control of the evaluation below.

**Presence test.** For every site the pairs with a segment mate and a partner within `--segmentTestWindow` bp (default 500 kb) of the site are counted. The expectation is the mean of the same count in up to 20 windows of that size on the chromosome of the site that cannot hold a copy (no other site, and not the segment); if site and segment share a chromosome, only windows at 0.5 to 2 times the distance of the site from the segment are used, because the contacts of the segment decay with the distance. The p value is the upper tail of a Poisson variable with that mean (at least 0.5). The call is `present` when log10 p < -3 and the count is at least twice the expectation, `not_supported` otherwise and `no_control` when there is no control window. The test uses the partners only and is independent of the EM.

**BAM output.** The mate of a pair that the EM places in a copy is written at its derivative position, expressed in the reference frame of its partner: the position is the derivative coordinate of the mate minus the length of the copies inserted before the partner. Its distance from the partner is then the derivative distance, whichever side of the insertion the partner is on. A mate in a reverse copy gets the opposite strand, the reverse complement sequence and the reversed CIGAR. The tag `YO` has the original position as for moved multimapping mates, `YP` the posterior; the mapping quality is kept. Mates of pairs at the original locus move only when copies inserted between the mate and its partner change their derivative distance. The contacts between two loci on either side of an insertion that are not in a segment are not changed. The matrix of the allocated BAM files therefore has the contacts of the copy at its insertion site; contacts of a reference allele (a sample that is heterozygous for the insertion) and of the derivative allele are not told apart, as the reads do not tell them apart.

**Output tables.** `PREFIX.segments.tsv` (the segments and sites used), `PREFIX.segmentShares.tsv` (per copy: pairs of the segment, anchored pairs, pairs assigned, weight, ratio to the original locus, estimated copies, pairs near the site, expected pairs near the site, log10 p and call of the presence test) and `PREFIX.segmentPairs.tsv` (per pair with a segment mate: segment, type `allocated`, `drawn`, `anchored` or `within_segment`, copy, posterior and the posterior of every copy). The counters `segment_*` are in the summary.

**Limits.** Only pairs with two uniquely mapped mates are used. A copy inserted within a few bins of the segment is hardly distinguishable from the original locus by the distances of the partners. The model has one weight per copy; a copy that exists in a part of the cells only appears as a smaller weight. The distance prior is that of the reference genome, so that a copy whose neighbourhood has a different contact density (a compartment change) is down-weighted. The tool does not know the ploidy of the original locus: `--originalCopies` converts the ratio into copies. Cross-copy contacts (the original locus and a copy of the same segment in one pair) are not candidates.

## Output

- `PREFIX.posteriors.tsv`: read name, chromosome, bin, chromosome, bin, posterior of every distinct candidate bin pair of every multi read. The format is that of `.mHiC`, floats printed as Python prints them.
- `PREFIX.allocations.tsv`: one row per multimapping pair: `kind` (`anchor_multi`: one unique mate, `multi_multi`), number of valid candidates, number of bin pairs, `status`, the best bin pair, its posterior, and the candidate of each mate (0 the primary alignment, i the i-th XA hit). Status is `allocated`, `ambiguous` (best posterior below the threshold), `one_bin_pair` (all candidates in one bin pair), `single_valid_candidate`, `duplicate_of_unique`, `not_in_model` or `no_valid_candidate`.
- `PREFIX.prior.tsv`: distance and probability.
- With `--walks`: `PREFIX.walk_allocations.tsv` (molecule_id, read_name, seg_index, status, n_candidates, n_anchors, chosen_candidate, chrom, start, end, posterior; one row per allocatable segment that is not the multimapping mate of a read pair; status as in the allocation table or `no_anchor`; chosen_candidate 0 is the primary placement, i the i-th XA hit; start and end 0-based half-open) and `PREFIX.walk_pair_anchors.tsv` (read pairs whose multimapping mate had further anchors, and their number). The counters `walks_*` (segments by status, with alternatives) and `walk_segment*` (allocatable segments, their candidates, statuses) are in the summary.
- `PREFIX.summary.tsv` and the standard output: the counters.
- `PREFIX.mate1.bam`, `PREFIX.mate2.bam` (unless `--noBam`): the records of the input in the input order. Of an allocated pair the mates that were not at the allocated candidate are moved: position, strand, CIGAR and NM are those of the XA hit, the sequence and qualities are reverse complemented when the strand changes, the mapping quality is `--allocatedMapq`, XA, MD, AS and XS are removed, and the tags `YP` (posterior) and `YO` (the former chromosome, position and strand) are added. SA tags are kept. A mate is not moved when the CIGAR of the hit does not fit the read. A multimapping mate of an allocated pair that is at the allocated candidate already (the primary alignment) is not moved: it gets the mapping quality `--allocatedMapq`, loses its XA tag and gets `YP`. With `--unallocatedMapq N` the primary alignment of every mate with an XA tag in a pair that is not allocated gets mapping quality N; without it these records are unchanged.
- `--mhicDirectory`: the files of the mHi-C pipeline (`sample.validPairs` and the tables of step 4) for comparison with the original.

## Parallelism

The EM runs on `--threads` threads over fixed blocks of reads and bin pairs; the sums that depend on the order of the additions are formed in the order of the original. The output is byte-identical for every thread count.

## Evaluation

**Synthetic library with a duplicated segment and a translocation.** Two identical 60 kb copies of a segment on chrA, a translocation joining chrA (3.01 Mb, left side kept) to chrB (5.00 Mb, right side kept), and 400,000 read pairs drawn from the derivative chromosomes. The 839 pairs with one mate in the copy next to the breakpoint and the other mate across the junction have the true position in the copy next to the junction. With the reference distance the prior of the two candidates (the copy next to the junction and the other copy) is the inter-chromosomal prior for both, and 654 of the 839 pairs stay ambiguous; 104 are allocated correctly and 81 wrongly. With the junction table 753 are allocated correctly, 81 wrongly and 5 stay ambiguous. The 81 wrong allocations are the same in both runs. The other 5,742 pairs with a multimapping mate (candidates in the two copies, partners at a distance that does not separate the copies) are allocated identically by both prior distances: 3,914 correctly and 1,357 wrongly with the reference distance, 3,914 and 1,464 with the junction.

**U-937 Arima Hi-C (chr2 and chr7, 53.3 million read pairs with both mates on the two chromosomes, XA hits from minibwa with `--xa=50`).** Of the 5.13 million pairs with one unique mate and one multimapping mate, 2.32 million are allocated by the EM (posterior above 0.5) with the reference distance, 1.17 million have all candidates in one bin pair, 0.50 million have one valid candidate and 0.30 million stay ambiguous; 0.76 million vanish in the removal of repeated candidate alignments and 0.07 million have no valid candidate. With the junction table (3,413 junctions of `hicFindJunctions` with at least 5 molecules) 2.32 million are allocated, and 2,048 of the allocated pairs go to another bin pair, 1,407 ambiguous pairs become allocated and 3,130 allocated pairs become ambiguous. Running `hicPrepareVariantBam` and `hicFindJunctions` (`--clipWindow 20000`) on the allocated mates instead of the original mates changes the recall against the junctions of the ONT consensus of the same cell line (1,293 deletions, duplications, inversions and translocations on the two chromosomes) from 392 to 395 found with at least 2 molecules; the segmental duplication junctions go from 12 to 14 of 208, the tandem repeat junctions stay at 44 of 439. Allocation on the rearranged genome gives the same recall as allocation on the reference. The precision of the filtered calls does not change. The allocation therefore does not rescue the repeat junctions of this library; why was not investigated further.

**Note on the junction recall above.** The recall against the nanopore junctions was measured with a build whose moved mates had lost their SA, MD and ms tags (fixed since: the tags of a moved mate are kept). It was not measured again. The effect of the allocation on the contact matrix, measured with the fixed tool, follows.

**Contact matrix of the U-937 library (151 bp reads, chr2 and chr7).** The 53.3 million read pairs went into [hicBuildMatrix](hicBuildMatrix.md) (Arima restriction sites, `--minMappingQuality 15`) as the original BAM files (a), as the BAM files allocated with the reference distance (b), with the junction distance of the junction table above (c), and with `--candidates bestScore` (d). The bin size of the allocation was the bin size of the matrix. The matrices were balanced with ICE and the bin filter of [hicCorrectMatrix](hicCorrectMatrix.md) (`--filterThreshold -1.5 5`, the same for every matrix). A segmental duplication bin has at least half of its length in the exclusion table of segmental duplications and satellites (hg19); centromere and gap bins are left out of the restored and newly masked counts. The fixed cut is 10 percent of the median bin coverage of the bins that are valid in a (155, 371 and 719 contacts at 10, 25 and 50 kb). Contacts are the cis contacts of the two chromosomes.

| bin size | matrix | contacts (higher: more data) | masked bins (lower is better) | masked segdup bins (lower is better) | restored (higher is better) | restored in segdup | newly masked (lower is better) | masked, fixed cut (lower is better) |
|---|---|---|---|---|---|---|---|---|
| 10 kb | a, unique pairs | 33,717,610 | 2,253 | 1251 of 2365 | - | - | - | 741 (568 segdup) |
| 10 kb | b, + allocated (reference distance) | 36,219,674 | 1,517 | 250 of 2365 | 1,087 | 940 | 449 | 172 (5 segdup) |
| 10 kb | c, + allocated (junction distance) | 36,217,980 | 1,506 | 250 of 2365 | 1,087 | 940 | 438 | 172 (5 segdup) |
| 10 kb | d, + allocated (best scoring candidates) | 36,144,494 | 1,515 | 224 of 2365 | 1,064 | 961 | 427 | 168 (2 segdup) |
| 25 kb | a, unique pairs | 33,717,610 | 935 | 528 of 949 | - | - | - | 266 (209 segdup) |
| 25 kb | b, + allocated (reference distance) | 36,055,854 | 602 | 95 of 949 | 450 | 398 | 157 | 56 (2 segdup) |
| 25 kb | c, + allocated (junction distance) | 36,054,736 | 601 | 94 of 949 | 451 | 399 | 157 | 56 (2 segdup) |
| 25 kb | d, + allocated (best scoring candidates) | 36,016,508 | 609 | 84 of 949 | 440 | 407 | 158 | 53 (2 segdup) |
| 50 kb | a, unique pairs | 33,717,610 | 505 | 273 of 465 | - | - | - | 113 (92 segdup) |
| 50 kb | b, + allocated (reference distance) | 35,964,522 | 338 | 46 of 465 | 229 | 203 | 88 | 20 (0 segdup) |
| 50 kb | c, + allocated (junction distance) | 35,961,546 | 339 | 47 of 465 | 228 | 202 | 88 | 20 (0 segdup) |
| 50 kb | d, + allocated (best scoring candidates) | 35,918,710 | 361 | 39 of 465 | 225 | 209 | 108 | 20 (0 segdup) |

At 10 kb the allocation adds 7.4 percent of the contacts. Of the 2,253 bins that the balancing masks in the unique matrix 1,087 are valid after the allocation, 940 of them segmental duplication bins, and the coverage of the segmental duplication bins rises from 1.71 to 4.18 million contacts. 449 bins are masked after the allocation that were valid before, 35 of them segmental duplication bins; they are bins whose coverage now exceeds the filter of the balancing. The junction distance changes the matrix by 1,700 contacts at 10 kb and the number of masked bins by 11.

P(s) is the contact frequency per valid bin pair as a function of the distance, normalised to the contacts of its matrix, on the bins that are valid in all four matrices. The first table gives the ratio to a for b, c and d. The second table gives the Pearson correlation of the balanced values of b, c and d with a per distance over the valid bin pairs (higher is more similar to a); the mean and the minimum are over the distances of the window.

| bin size | bins | 100 kb | 1 Mb | 10 Mb | 100 Mb |
|---|---|---|---|---|---|
| 10 kb | outside repeats | 1.010 / 1.010 / 1.005 | 1.009 / 1.009 / 1.006 | 1.028 / 1.028 / 1.009 | 1.123 / 1.123 / 1.021 |
| 10 kb | touching segdup bins | 1.012 / 1.012 / 1.012 | 0.976 / 0.976 / 1.028 | 1.274 / 1.274 / 1.128 | 1.572 / 1.572 / 1.217 |
| 25 kb | outside repeats | 1.014 / 1.014 / 1.008 | 1.014 / 1.014 / 1.008 | 1.033 / 1.033 / 1.013 | 1.185 / 1.185 / 1.034 |
| 25 kb | touching segdup bins | 1.045 / 1.045 / 1.048 | 1.009 / 1.009 / 1.039 | 1.153 / 1.152 / 1.030 | 1.449 / 1.449 / 1.001 |
| 50 kb | outside repeats | 0.983 / 0.983 / 0.994 | 1.019 / 1.019 / 1.011 | 1.041 / 1.041 / 1.014 | 1.178 / 1.178 / 1.029 |
| 50 kb | touching segdup bins | 0.809 / 0.809 / 0.936 | 1.046 / 1.045 / 1.057 | 1.567 / 1.567 / 1.144 | 1.340 / 1.340 / 0.978 |

| bin size | bins | distance (kb) | mean of b / c / d | minimum of b / c / d |
|---|---|---|---|---|
| 10 kb | outside repeats | 20-100 | 0.970 / 0.970 / 0.984 | 0.960 / 0.960 / 0.978 |
| 10 kb | outside repeats | 100-1000 | 0.981 / 0.981 / 0.989 | 0.858 / 0.858 / 0.966 |
| 10 kb | outside repeats | 1000-5000 | 0.969 / 0.969 / 0.984 | 0.522 / 0.522 / 0.955 |
| 10 kb | touching segdup bins | 20-100 | 0.511 / 0.511 / 0.673 | 0.176 / 0.176 / 0.322 |
| 10 kb | touching segdup bins | 100-1000 | 0.636 / 0.636 / 0.761 | 0.061 / 0.061 / 0.092 |
| 10 kb | touching segdup bins | 1000-5000 | 0.699 / 0.699 / 0.810 | 0.033 / 0.033 / 0.100 |
| 25 kb | outside repeats | 20-100 | 0.971 / 0.971 / 0.984 | 0.941 / 0.941 / 0.971 |
| 25 kb | outside repeats | 100-1000 | 0.990 / 0.990 / 0.994 | 0.970 / 0.970 / 0.981 |
| 25 kb | outside repeats | 1000-5000 | 0.971 / 0.971 / 0.988 | 0.608 / 0.608 / 0.973 |
| 25 kb | touching segdup bins | 20-100 | 0.652 / 0.652 / 0.837 | 0.518 / 0.517 / 0.714 |
| 25 kb | touching segdup bins | 100-1000 | 0.720 / 0.720 / 0.856 | 0.164 / 0.164 / 0.380 |
| 25 kb | touching segdup bins | 1000-5000 | 0.679 / 0.679 / 0.803 | -0.005 / -0.005 / 0.040 |
| 50 kb | outside repeats | 20-100 | 0.972 / 0.972 / 0.980 | 0.957 / 0.957 / 0.971 |
| 50 kb | outside repeats | 100-1000 | 0.990 / 0.990 / 0.993 | 0.967 / 0.967 / 0.973 |
| 50 kb | outside repeats | 1000-5000 | 0.977 / 0.977 / 0.992 | 0.757 / 0.757 / 0.971 |
| 50 kb | touching segdup bins | 20-100 | 0.693 / 0.694 / 0.847 | 0.618 / 0.619 / 0.789 |
| 50 kb | touching segdup bins | 100-1000 | 0.702 / 0.702 / 0.834 | 0.202 / 0.202 / 0.380 |
| 50 kb | touching segdup bins | 1000-5000 | 0.674 / 0.674 / 0.833 | 0.100 / 0.099 / 0.171 |

Outside the repeats P(s) of b and c stays within 3 percent of a from 100 kb to 3 Mb at the three bin sizes, is 4 percent lower at the distance of one bin at 25 and 50 kb, and rises at the largest distances (12 percent at 100 Mb at 10 kb), where few bin pairs contribute. The Pearson correlation outside the repeats is 0.97 to 0.99 for b and c and 0.98 to 0.99 for d. Around the segmental duplications the matrices differ, as expected from the added contacts (0.51 to 0.72 for b and c, 0.67 to 0.86 for d).

**Accuracy against the same molecules read at 151 bp.** The reads of the 53.3 million pairs were cut to the first 50 bp of each mate, mapped with minibwa (`--xa=50`) and allocated as above. The 151 bp alignment of the same read is the truth. 9,865,628 multimapping 50 bp mates (an XA tag) have a unique 151 bp alignment (MAPQ above 24, no XA tag). A mate is placed correctly when the 5' end of its alignment lies in the truth bin (the bin size of the allocation) or, in the second accuracy column, within 500 bp. The primary alignment is the baseline of a pipeline without allocation. The columns of the primary alignment and of the uniform split over the candidates give the fraction correct over the mates that the variant allocated, so that they can be compared with its accuracy; the primary alignment is also given over all mates. The ambiguous fraction is the fraction of the mates whose pair has a best posterior of at most 0.5.

| bin | variant | mates | allocated (n) | allocated (fraction) | ambiguous (lower) | correct bin, allocated (higher) | correct within 500 bp (higher) | primary alignment, same mates (higher) | primary, all mates (higher) | uniform over candidates, same mates (higher) |
|---|---|---|---|---|---|---|---|---|---|---|
| 10 kb | default (mHi-C) | 9,865,628 | 6,672,166 | 0.676 | 0.063 | 0.599 | 0.598 | 0.682 | 0.669 | 0.236 |
| 10 kb | best score candidates | 9,865,628 | 6,048,767 | 0.613 | 0.035 | 0.755 | 0.755 | 0.651 | 0.669 | 0.223 |
| 10 kb | junction distance | 9,865,628 | 6,672,351 | 0.676 | 0.063 | 0.599 | 0.598 | 0.682 | 0.669 | 0.236 |
| 25 kb | default (mHi-C) | 9,865,628 | 6,546,877 | 0.664 | 0.062 | 0.540 | 0.538 | 0.680 | 0.670 | 0.237 |
| 25 kb | best score candidates | 9,865,628 | 5,775,728 | 0.585 | 0.033 | 0.714 | 0.713 | 0.627 | 0.670 | 0.218 |
| 25 kb | junction distance | 9,865,628 | 6,547,008 | 0.664 | 0.062 | 0.540 | 0.538 | 0.680 | 0.670 | 0.237 |
| 10 kb | best score, tolerance 5 | 9,865,628 | 6,483,134 | 0.657 | 0.054 | 0.660 | 0.660 | 0.675 | 0.669 | 0.230 |
| 10 kb | best score, tolerance 10 | 9,865,628 | 6,658,749 | 0.675 | 0.062 | 0.603 | 0.603 | 0.682 | 0.669 | 0.236 |

With the reference distance the contact model places 0.599 of the allocated mates in the correct 10 kb bin, the primary alignment of the same mates 0.682 and the primary alignment of all mates 0.669. The model decides without the alignment score and moves 51 percent of the allocated mates away from their primary alignment. The junction distance changes the accuracy by 0.0001, since the junctions touch few pairs on chr2 and chr7. With `--candidates bestScore` the model chooses among the best scoring alignments only: 0.755 of the allocated mates are correct against 0.651 for the primary alignment of the same mates, and 0.613 instead of 0.676 of the mates are allocated. A larger `--scoreTolerance` moves the result back towards the default (tolerance 5: 0.660, tolerance 10: 0.604), which is why the tolerance is 0 by default. A uniform split places 0.24 of the mates correctly.

**Matrices of the 50 bp reads against the matrix of the 151 bp reads.** T is the matrix of the unique pairs of the 151 bp reads. It lacks the contacts of the pairs that also multimap at 151 bp, so that the arms, which place some of these, have more contacts than T in the segmental duplication bins when T and the arms are built from all pairs. The comparison of the arms with T therefore counts every arm pair by pair over the pairs with two unique 151 bp mates (48.6 million of 53.3 million), with the midpoints of the alignments as positions and without the restriction fragment filters, so that T and the arms describe the same molecules. The arms are the 50 bp unique pairs (U, MAPQ at least 15), every pair at its primary alignments (N, no mapping quality filter), the unique pairs with the allocated pairs for the reference distance (AR), the junction distance (AJ) and the best scoring candidates (BS), and the unique pairs without a multimapping mate with the multimapping pairs split uniformly over their candidate bin pairs (B2). A bin multimaps at 50 bp when at least 20 percent of at least 10 mates with their primary alignment in the bin have a mapping quality below 15 (1,455 and 1,598 bins at 10 kb on chr2 and chr7, 359 and 517 at 25 kb); the segmental duplication bins are defined as above (759 and 1,326 bins at 10 kb). A bin pair belongs to a class when one of its bins does. A cell gives the mean over the distances of the window of the Pearson correlation with T (higher is better), and after the slash the mean absolute log2 ratio to T (lower is better); the arm is scaled to the contacts of T in the class and a pseudocount of 1 is added. The last table of each size gives the contacts of the arm over the contacts of T in the class (1 is the same amount).

10 kb bins, restricted to the pairs of T:

| bins | distance (kb) | 50 bp unique | 50 bp, primary alignment | + allocated (reference) | + allocated (junction) | + allocated (best score) | + uniform split |
|---|---|---|---|---|---|---|---|
| all bins | 20-100 | 0.976 / 0.241 | 0.991 / 0.139 | 0.987 / 0.125 | 0.987 / 0.125 | 0.994 / 0.111 | 0.979 / 0.185 |
| all bins | 100-1000 | 0.957 / 0.235 | 0.976 / 0.141 | 0.945 / 0.118 | 0.945 / 0.118 | 0.972 / 0.108 | 0.942 / 0.175 |
| all bins | 1000-5000 | 0.916 / 0.064 | 0.935 / 0.038 | 0.826 / 0.038 | 0.826 / 0.038 | 0.904 / 0.032 | 0.832 / 0.054 |
| all bins | all | 0.924 / 0.098 | 0.943 / 0.058 | 0.850 / 0.054 | 0.850 / 0.054 | 0.918 / 0.047 | 0.854 / 0.078 |
| bins multimapping at 50 bp | 20-100 | 0.919 / 0.481 | 0.965 / 0.255 | 0.911 / 0.266 | 0.911 / 0.266 | 0.968 / 0.207 | 0.878 / 0.372 |
| bins multimapping at 50 bp | 100-1000 | 0.854 / 0.399 | 0.891 / 0.234 | 0.738 / 0.193 | 0.738 / 0.193 | 0.860 / 0.163 | 0.702 / 0.279 |
| bins multimapping at 50 bp | 1000-5000 | 0.765 / 0.101 | 0.767 / 0.064 | 0.589 / 0.062 | 0.589 / 0.062 | 0.716 / 0.048 | 0.558 / 0.094 |
| bins multimapping at 50 bp | all | 0.783 / 0.161 | 0.792 / 0.098 | 0.621 / 0.089 | 0.621 / 0.089 | 0.746 / 0.071 | 0.589 / 0.132 |
| segdup bins | 20-100 | 0.911 / 0.568 | 0.965 / 0.272 | 0.847 / 0.317 | 0.847 / 0.317 | 0.961 / 0.217 | 0.781 / 0.474 |
| segdup bins | 100-1000 | 0.847 / 0.366 | 0.872 / 0.201 | 0.669 / 0.174 | 0.669 / 0.174 | 0.822 / 0.136 | 0.621 / 0.273 |
| segdup bins | 1000-5000 | 0.767 / 0.080 | 0.727 / 0.052 | 0.544 / 0.050 | 0.544 / 0.050 | 0.680 / 0.036 | 0.500 / 0.085 |
| segdup bins | all | 0.784 / 0.140 | 0.757 / 0.082 | 0.571 / 0.077 | 0.571 / 0.077 | 0.710 / 0.057 | 0.526 / 0.126 |

| bins (contacts of the arm / contacts of T) | AJ | AR | B2 | BS | N | U |
|---|---|---|---|---|---|---|
| all | 0.935 | 0.935 | 0.871 | 0.938 | 0.91 | 0.825 |
| multi50 | 0.888 | 0.888 | 0.721 | 0.885 | 0.795 | 0.554 |
| segdup | 0.939 | 0.94 | 0.768 | 0.918 | 0.84 | 0.548 |

25 kb bins, restricted to the pairs of T:

| bins | distance (kb) | 50 bp unique | 50 bp, primary alignment | + allocated (reference) | + allocated (junction) | + allocated (best score) | + uniform split |
|---|---|---|---|---|---|---|---|
| all bins | 20-100 | 0.988 / 0.182 | 0.997 / 0.090 | 0.992 / 0.113 | 0.992 / 0.114 | 0.997 / 0.088 | 0.987 / 0.154 |
| all bins | 100-1000 | 0.982 / 0.229 | 0.990 / 0.137 | 0.956 / 0.119 | 0.956 / 0.119 | 0.983 / 0.104 | 0.961 / 0.172 |
| all bins | 1000-5000 | 0.941 / 0.189 | 0.935 / 0.115 | 0.778 / 0.121 | 0.778 / 0.121 | 0.881 / 0.098 | 0.789 / 0.160 |
| all bins | 5000-10000 | 0.919 / 0.100 | 0.879 / 0.060 | 0.686 / 0.078 | 0.686 / 0.078 | 0.813 / 0.058 | 0.689 / 0.105 |
| all bins | all | 0.934 / 0.148 | 0.912 / 0.089 | 0.748 / 0.099 | 0.749 / 0.099 | 0.857 / 0.079 | 0.755 / 0.133 |
| bins multimapping at 50 bp | 20-100 | 0.949 / 0.572 | 0.983 / 0.279 | 0.893 / 0.496 | 0.893 / 0.496 | 0.972 / 0.316 | 0.844 / 0.664 |
| bins multimapping at 50 bp | 100-1000 | 0.927 / 0.494 | 0.908 / 0.289 | 0.699 / 0.288 | 0.699 / 0.289 | 0.843 / 0.206 | 0.667 / 0.444 |
| bins multimapping at 50 bp | 1000-5000 | 0.820 / 0.275 | 0.696 / 0.181 | 0.507 / 0.175 | 0.507 / 0.175 | 0.643 / 0.128 | 0.442 / 0.268 |
| bins multimapping at 50 bp | 5000-10000 | 0.773 / 0.139 | 0.713 / 0.093 | 0.539 / 0.105 | 0.539 / 0.104 | 0.682 / 0.073 | 0.485 / 0.167 |
| bins multimapping at 50 bp | all | 0.807 / 0.228 | 0.725 / 0.147 | 0.542 / 0.152 | 0.542 / 0.152 | 0.682 / 0.109 | 0.486 / 0.236 |
| segdup bins | 20-100 | 0.946 / 0.610 | 0.984 / 0.295 | 0.892 / 0.524 | 0.892 / 0.524 | 0.977 / 0.324 | 0.840 / 0.715 |
| segdup bins | 100-1000 | 0.924 / 0.507 | 0.907 / 0.294 | 0.686 / 0.305 | 0.686 / 0.305 | 0.838 / 0.207 | 0.653 / 0.469 |
| segdup bins | 1000-5000 | 0.828 / 0.268 | 0.697 / 0.174 | 0.504 / 0.175 | 0.505 / 0.175 | 0.643 / 0.120 | 0.440 / 0.265 |
| segdup bins | 5000-10000 | 0.784 / 0.140 | 0.701 / 0.092 | 0.496 / 0.105 | 0.496 / 0.105 | 0.662 / 0.070 | 0.440 / 0.167 |
| segdup bins | all | 0.815 / 0.227 | 0.720 / 0.144 | 0.519 / 0.154 | 0.519 / 0.154 | 0.672 / 0.104 | 0.461 / 0.237 |

| bins (contacts of the arm / contacts of T) | AJ | AR | B2 | BS | N | U |
|---|---|---|---|---|---|---|
| all | 0.946 | 0.946 | 0.881 | 0.947 | 0.912 | 0.826 |
| multi50 | 0.997 | 0.998 | 0.84 | 0.954 | 0.852 | 0.551 |
| segdup | 1.019 | 1.019 | 0.869 | 0.964 | 0.87 | 0.56 |

In the bins that multimap at 50 bp the two measures rank the arms differently. At 10 kb the Pearson correlation over all distances is 0.792 for N, 0.783 for U, 0.746 for BS, 0.621 for AR and AJ and 0.589 for B2, and the mean absolute log2 ratio is 0.071 for BS, 0.089 for AR and AJ, 0.098 for N, 0.132 for B2 and 0.161 for U. The unique pairs hold 0.554 of the contacts of T in these bins, the pairs at the primary alignment 0.795, AR 0.888 and BS 0.885. The segmental duplication bins give the same order. At 25 kb the correlation of U (0.807) is above N (0.725), BS (0.682), AR (0.542) and B2 (0.486), and the log2 ratio of BS (0.109) is below N (0.147), AR (0.152), U (0.228) and B2 (0.236). The default model does not agree better with T than the primary alignment does in the correlation (10 and 25 kb) and in the log2 ratio at 25 kb; at 10 kb its log2 ratio is below that of the primary alignment. The best scoring candidates agree better than the primary alignment in the log2 ratio and not in the correlation.

10 kb bins, matrices of `hicBuildMatrix` (T built from all unique pairs, so that the arms contain contacts that T lacks):

| bins | distance (kb) | 50 bp unique | 50 bp, primary alignment | + allocated (reference) | + allocated (junction) | + allocated (best score) | + uniform split |
|---|---|---|---|---|---|---|---|
| all bins | 20-100 | 0.977 / 0.230 | 0.966 / 0.188 | 0.887 / 0.181 | 0.887 / 0.180 | 0.899 / 0.176 | 0.937 / 0.204 |
| all bins | 100-1000 | 0.957 / 0.225 | 0.809 / 0.162 | 0.647 / 0.127 | 0.647 / 0.127 | 0.672 / 0.120 | 0.698 / 0.178 |
| all bins | 1000-5000 | 0.908 / 0.061 | 0.681 / 0.042 | 0.614 / 0.037 | 0.614 / 0.037 | 0.657 / 0.033 | 0.572 / 0.055 |
| all bins | all | 0.918 / 0.093 | 0.709 / 0.066 | 0.625 / 0.056 | 0.625 / 0.056 | 0.664 / 0.051 | 0.600 / 0.080 |
| bins multimapping at 50 bp | 20-100 | 0.924 / 0.440 | 0.663 / 0.830 | 0.461 / 0.792 | 0.462 / 0.791 | 0.481 / 0.812 | 0.490 / 0.885 |
| bins multimapping at 50 bp | 100-1000 | 0.850 / 0.376 | 0.326 / 0.485 | 0.254 / 0.428 | 0.254 / 0.427 | 0.267 / 0.426 | 0.225 / 0.505 |
| bins multimapping at 50 bp | 1000-5000 | 0.746 / 0.095 | 0.320 / 0.116 | 0.362 / 0.101 | 0.362 / 0.101 | 0.390 / 0.096 | 0.256 / 0.141 |
| bins multimapping at 50 bp | all | 0.767 / 0.152 | 0.327 / 0.195 | 0.344 / 0.171 | 0.344 / 0.171 | 0.370 / 0.167 | 0.254 / 0.219 |
| segdup bins | 20-100 | 0.916 / 0.516 | 0.594 / 1.076 | 0.380 / 1.016 | 0.380 / 1.014 | 0.398 / 1.043 | 0.381 / 1.146 |
| segdup bins | 100-1000 | 0.838 / 0.351 | 0.254 / 0.568 | 0.200 / 0.489 | 0.200 / 0.488 | 0.209 / 0.489 | 0.168 / 0.596 |
| segdup bins | 1000-5000 | 0.737 / 0.077 | 0.288 / 0.128 | 0.344 / 0.098 | 0.344 / 0.098 | 0.377 / 0.096 | 0.232 / 0.150 |
| segdup bins | all | 0.758 / 0.134 | 0.287 / 0.224 | 0.318 / 0.184 | 0.319 / 0.184 | 0.347 / 0.183 | 0.223 / 0.247 |

| bins (contacts of the arm / contacts of T) | AJ | AR | B2 | BS | N | U |
|---|---|---|---|---|---|---|
| all | 1.007 | 1.007 | 0.931 | 1.002 | 0.951 | 0.819 |
| multi50 | 1.453 | 1.454 | 1.235 | 1.449 | 1.254 | 0.571 |
| segdup | 1.913 | 1.915 | 1.718 | 1.915 | 1.724 | 0.586 |

25 kb bins, matrices of `hicBuildMatrix`:

| bins | distance (kb) | 50 bp unique | 50 bp, primary alignment | + allocated (reference) | + allocated (junction) | + allocated (best score) | + uniform split |
|---|---|---|---|---|---|---|---|
| all bins | 20-100 | 0.988 / 0.169 | 0.972 / 0.179 | 0.870 / 0.233 | 0.870 / 0.232 | 0.877 / 0.215 | 0.954 / 0.228 |
| all bins | 100-1000 | 0.983 / 0.218 | 0.816 / 0.208 | 0.596 / 0.200 | 0.596 / 0.200 | 0.632 / 0.191 | 0.705 / 0.217 |
| all bins | 1000-5000 | 0.938 / 0.182 | 0.572 / 0.132 | 0.544 / 0.140 | 0.544 / 0.139 | 0.584 / 0.119 | 0.461 / 0.166 |
| all bins | 5000-10000 | 0.911 / 0.096 | 0.622 / 0.068 | 0.519 / 0.087 | 0.519 / 0.087 | 0.593 / 0.070 | 0.481 / 0.111 |
| all bins | all | 0.929 / 0.142 | 0.621 / 0.107 | 0.537 / 0.119 | 0.537 / 0.119 | 0.594 / 0.101 | 0.495 / 0.144 |
| bins multimapping at 50 bp | 20-100 | 0.954 / 0.480 | 0.535 / 1.440 | 0.406 / 1.306 | 0.407 / 1.302 | 0.425 / 1.301 | 0.420 / 1.572 |
| bins multimapping at 50 bp | 100-1000 | 0.928 / 0.463 | 0.228 / 1.079 | 0.158 / 0.900 | 0.158 / 0.898 | 0.162 / 0.918 | 0.148 / 1.130 |
| bins multimapping at 50 bp | 1000-5000 | 0.804 / 0.266 | 0.202 / 0.456 | 0.295 / 0.348 | 0.295 / 0.348 | 0.307 / 0.339 | 0.161 / 0.494 |
| bins multimapping at 50 bp | 5000-10000 | 0.749 / 0.136 | 0.308 / 0.213 | 0.311 / 0.179 | 0.311 / 0.179 | 0.342 / 0.171 | 0.250 / 0.258 |
| bins multimapping at 50 bp | all | 0.789 / 0.220 | 0.259 / 0.396 | 0.292 / 0.319 | 0.292 / 0.318 | 0.312 / 0.312 | 0.207 / 0.439 |
| segdup bins | 20-100 | 0.951 / 0.511 | 0.532 / 1.481 | 0.389 / 1.341 | 0.390 / 1.337 | 0.418 / 1.335 | 0.405 / 1.611 |
| segdup bins | 100-1000 | 0.926 / 0.475 | 0.223 / 1.105 | 0.151 / 0.927 | 0.151 / 0.926 | 0.156 / 0.946 | 0.145 / 1.157 |
| segdup bins | 1000-5000 | 0.812 / 0.260 | 0.218 / 0.459 | 0.326 / 0.349 | 0.326 / 0.349 | 0.345 / 0.341 | 0.170 / 0.497 |
| segdup bins | 5000-10000 | 0.762 / 0.136 | 0.394 / 0.213 | 0.380 / 0.180 | 0.380 / 0.180 | 0.450 / 0.171 | 0.286 / 0.258 |
| segdup bins | all | 0.798 / 0.218 | 0.309 / 0.399 | 0.338 / 0.322 | 0.338 / 0.322 | 0.382 / 0.316 | 0.228 / 0.443 |

| bins (contacts of the arm / contacts of T) | AJ | AR | B2 | BS | N | U |
|---|---|---|---|---|---|---|
| all | 1.033 | 1.033 | 0.955 | 1.022 | 0.963 | 0.819 |
| multi50 | 2.086 | 2.089 | 1.931 | 2.046 | 1.823 | 0.587 |
| segdup | 2.148 | 2.15 | 2.015 | 2.099 | 1.887 | 0.599 |

The per-distance tables, the allocation tables and the commands are in the evaluation directory of the run (`multimap_matrix_eval`). The allocation of the 53.3 million pairs took 12 to 55 minutes per run on 24 threads of a shared machine, with at most 17 GB of memory for the 151 bp library and 60 GB for the 50 bp library, which has 9.9 million multimapping mates with a unique 151 bp alignment.

**Walks, U-937 Arima Hi-C with 75 bp reads (chr2 and chr7, first 4.0 million read pairs of the library above, truth from the 150 bp reads of the same molecules).** The first 75 bases of every mate were mapped with minibwa (`--hic -Y --xa=50`), the walks were made with `hicMoleculeWalks --outWalks` (`--minMapq 25`, Arima), and the pairs were allocated without and with `--walks`. The truth of a multimapping segment is the unique alignment (mapping quality above 24, no XA tag) of the 150 bp read that covers most of the same read stretch. A choice is correct when its alignment lies within 500 bp (10 kb) of the truth; all values are fractions, higher is better unless marked otherwise. Evaluated are the 297,754 pairs with one unique and one multimapping mate whose multimapping mate has such a truth and a candidate within 500 bp of it. The aligner's primary alignment is correct for 0.921 of them. A random candidate would be correct for 0.302 (expected). Without `--walks` 230,072 of these pairs are allocated, with `--walks` 230,222. The fraction ambiguous (lower is better) is 0.0318 and 0.0313. Of the allocated pairs 0.6218 and 0.6212 are correct within 500 bp, 0.6235 and 0.6229 within 10 kb. The remaining 58,214 pairs are duplicates of a unique contact or have no valid candidate in both runs. The chosen candidate differs between the two runs for 698 pairs. 6,870 of the evaluated pairs have further anchors (36,326 of all 651,921 pairs with one multimapping mate); the other changes come from the shared EM, in which the new items of the walk model (below) add to the contact counts. For these 6,870 pairs the fraction ambiguous falls from 0.0269 to 0.0089, and 5,583 and 5,707 pairs are allocated. The fraction correct within 500 bp of the allocated pairs is 0.744 without `--walks` and 0.718 with it. Of the pairs whose result changed, 76 go from wrong to right, 176 from right to wrong, 42 from not allocated to right and 82 from not allocated to wrong. In 6,800 of the 6,870 pairs the further anchors are pieces of the unique mate (a ligation inside the unique mate); in 70 the multimapping mate itself has a unique piece, and none of these 70 changes. `--walkAnchors adjacent` gives the same picture (699 changed pairs). The contact model alone is therefore less accurate than the alignment score for these mates, as it is without `--walks`, and the further anchors of this library do not improve it. With `--walks` the run takes 4.1 min and 4.4 GB for the 4.0 million pairs, without it 3.1 min and 2.3 GB.

The new items of the walk model are the multimapping pieces of a mate that the pair model never sees. 37,387 such segments are in the walks; 12,272 have no unique segment in their molecule (`no_anchor`), 6,431 are removed in step 4 as duplicates of unique contacts or because all candidates are in one bin pair of a unique contact (`not_in_model`), 7,858 have all candidates in one bin pair, 9,584 are allocated by the EM and 1,242 stay ambiguous. 20,033 have a truth; of these 12,196 are allocated and 565 stay ambiguous (fraction ambiguous 0.028, lower is better). Of the allocated segments 0.656 are correct within 500 bp (0.658 within 10 kb); of all segments with a truth, 0.400 are correct within 500 bp. The primary placement of the aligner is correct for 0.259 of the segments with a truth. Without `--walks` none of these segments is allocated. The tables of the evaluation (`results_walks.tsv`, `results_walksadj.tsv`) and the scripts are in `/mnt/processed/wolffjoa/walks_dev/multimap_eval/` of the development machine.

## Evaluation of the segments

*Simulation.* The reads of MOLM-13 Arima Hi-C (minibwa, 151 bp) in chr17:35-47 Mb, 2.3 million pairs, are the template. A segment S = chr17:40.0 Mb + L (L = 50 kb, 200 kb, 1 Mb) is inserted at one, two or three additional sites (chr17:36.5 Mb forward, 38.5 Mb reverse, 45.0 Mb forward; for the 1 Mb segment with three sites the third is at 43.0 Mb, because a copy at 45.0 Mb would lie behind the window), with the framework of the in-silico structural variant simulations of the discarded reads work: the derivative chromosome is built, and with the allele fraction 0.5 or 0.25 a pair is re-read from it at its coordinates, so that the reads of a copy have the sequence of S and the reads across the junction of a copy are split reads. The other pairs are written unchanged. The read name carries no truth; the truth is a table with the copy of every mate (a read that overlaps a copy by at least 20 bases belongs to the copy). The libraries are mapped and given to `hicAllocateMultimappers --segments` with the table of the true sites; the arms are *no allocation* (every pair stays at the original locus, which is also what `--junctions` without `--segments` does: of 2.31 million records without an XA tag, none changed), *uniform split* (`--segmentAllocation uniform`), *EM without anchors* (`--anchorTolerance 0`) and *EM with anchors*. The prior is a fixed prior fitted on one library (`--priorFile`), because the spline fit of the tool fails on a library that covers only a window of 12 Mb (the fit was flat beyond 400 kb in one library and aborted with "all spline values are zero" in another); a genome-wide library does not have this problem.

The share of the contacts of each copy is estimated with a mean absolute error of 0.019 (median 0.014, largest 0.049) over all 54 copies. The first table gives the true share and the weight of the EM (true / estimated) of every copy. The share is that of the pairs with exactly one mate in the segment, so that it is not the allele fraction; the original locus has the largest share because it is present on both alleles.

| segment | extra sites | allele fraction | original | site 1 | site 2 | site 3 |
|---|---|---|---|---|---|---|
| 50 kb | 1 | 0.250 | 0.835 / 0.842 | 0.165 / 0.158 |  |  |
| 50 kb | 1 | 0.500 | 0.712 / 0.717 | 0.288 / 0.283 |  |  |
| 50 kb | 2 | 0.250 | 0.669 / 0.681 | 0.129 / 0.112 | 0.202 / 0.208 |  |
| 50 kb | 2 | 0.500 | 0.507 / 0.517 | 0.191 / 0.170 | 0.301 / 0.313 |  |
| 50 kb | 3 | 0.250 | 0.637 / 0.658 | 0.122 / 0.107 | 0.193 / 0.199 | 0.048 / 0.037 |
| 50 kb | 3 | 0.500 | 0.471 / 0.488 | 0.178 / 0.159 | 0.280 / 0.293 | 0.071 / 0.060 |
| 200 kb | 1 | 0.250 | 0.864 / 0.877 | 0.136 / 0.123 |  |  |
| 200 kb | 1 | 0.500 | 0.762 / 0.779 | 0.238 / 0.221 |  |  |
| 200 kb | 2 | 0.250 | 0.723 / 0.757 | 0.113 / 0.099 | 0.164 / 0.144 |  |
| 200 kb | 2 | 0.500 | 0.565 / 0.609 | 0.175 / 0.156 | 0.261 / 0.235 |  |
| 200 kb | 3 | 0.250 | 0.661 / 0.700 | 0.103 / 0.092 | 0.149 / 0.132 | 0.087 / 0.076 |
| 200 kb | 3 | 0.500 | 0.492 / 0.538 | 0.152 / 0.138 | 0.227 / 0.207 | 0.129 / 0.117 |
| 1000 kb | 1 | 0.250 | 0.832 / 0.833 | 0.168 / 0.167 |  |  |
| 1000 kb | 1 | 0.500 | 0.709 / 0.717 | 0.291 / 0.283 |  |  |
| 1000 kb | 2 | 0.250 | 0.656 / 0.607 | 0.134 / 0.138 | 0.210 / 0.255 |  |
| 1000 kb | 2 | 0.500 | 0.470 / 0.429 | 0.208 / 0.203 | 0.322 / 0.368 |  |
| 1000 kb | 3 | 0.250 | 0.606 / 0.566 | 0.124 / 0.132 | 0.193 / 0.238 | 0.077 / 0.064 |
| 1000 kb | 3 | 0.500 | 0.415 / 0.387 | 0.184 / 0.187 | 0.286 / 0.332 | 0.115 / 0.095 |

Higher is not better here: the closer the two numbers, the better. Pairs without a junction read are placed in the copy they come from with an accuracy of 0.887 on average (0.80 to 0.96), against 0.644 for no allocation and 0.365 for the uniform split; the anchors change nothing in this measure (they are 3 to 26 pairs per library, all assigned to the correct copy, and the weights are the same to the third decimal). Of the pairs without a junction read, 29 to 88 percent have a posterior above 0.9, and these are placed correctly in 96 to 99 percent.

| segment | extra sites | allele fraction | pairs | no allocation | uniform split | EM without anchors | EM with anchors | EM, posterior > 0.9 | fraction posterior > 0.9 |
|---|---|---|---|---|---|---|---|---|---|
| 50 kb | 1 | 0.250 | 10385 | 0.835 | 0.511 | 0.963 | 0.963 | 0.989 | 0.786 |
| 50 kb | 1 | 0.500 | 11850 | 0.713 | 0.511 | 0.954 | 0.954 | 0.983 | 0.880 |
| 50 kb | 2 | 0.250 | 13266 | 0.669 | 0.341 | 0.903 | 0.903 | 0.980 | 0.572 |
| 50 kb | 2 | 0.500 | 17761 | 0.508 | 0.343 | 0.904 | 0.904 | 0.969 | 0.426 |
| 50 kb | 3 | 0.250 | 13926 | 0.638 | 0.256 | 0.898 | 0.898 | 0.978 | 0.542 |
| 50 kb | 3 | 0.500 | 19115 | 0.472 | 0.255 | 0.899 | 0.899 | 0.967 | 0.395 |
| 200 kb | 1 | 0.250 | 30905 | 0.865 | 0.503 | 0.957 | 0.957 | 0.988 | 0.815 |
| 200 kb | 1 | 0.500 | 35028 | 0.762 | 0.502 | 0.946 | 0.946 | 0.978 | 0.818 |
| 200 kb | 2 | 0.250 | 36973 | 0.723 | 0.337 | 0.872 | 0.872 | 0.972 | 0.633 |
| 200 kb | 2 | 0.500 | 47439 | 0.565 | 0.336 | 0.860 | 0.860 | 0.968 | 0.480 |
| 200 kb | 3 | 0.250 | 40461 | 0.661 | 0.253 | 0.867 | 0.867 | 0.970 | 0.571 |
| 200 kb | 3 | 0.500 | 54400 | 0.492 | 0.253 | 0.859 | 0.859 | 0.966 | 0.481 |
| 1000 kb | 1 | 0.250 | 61361 | 0.832 | 0.500 | 0.922 | 0.922 | 0.974 | 0.736 |
| 1000 kb | 1 | 0.500 | 71174 | 0.709 | 0.499 | 0.903 | 0.903 | 0.959 | 0.750 |
| 1000 kb | 2 | 0.250 | 73437 | 0.657 | 0.334 | 0.824 | 0.824 | 0.980 | 0.459 |
| 1000 kb | 2 | 0.500 | 95215 | 0.470 | 0.334 | 0.829 | 0.829 | 0.972 | 0.348 |
| 1000 kb | 3 | 0.250 | 79426 | 0.606 | 0.250 | 0.800 | 0.800 | 0.975 | 0.396 |
| 1000 kb | 3 | 0.500 | 107237 | 0.415 | 0.249 | 0.798 | 0.798 | 0.966 | 0.289 |

Accuracy: higher is better; the first four columns are the fraction of the pairs with a mate in the segment (anchored pairs excluded) that are placed in the copy they come from.

The matrix is compared with the matrix that the true copies give in the same frame (every mate in the segment placed at the derivative position of its true copy, in the reference frame of its partner), at 25 kb. Around the copy blocks (the site plus or minus the length of the segment, with a partner within 1.5 Mb) the mean absolute log2 ratio is 0.18 for EM, against 0.24 for the uniform split and 0.37 for no allocation, and EM is closer than no allocation in all 18 libraries. At the original locus the uniform split is worse than no allocation (0.94 against 0.46, since it moves pairs that belong there), and EM is closer than no allocation in all libraries (0.37).

| segment | extra sites | allele fraction | copy blocks: no allocation | copy blocks: uniform split | copy blocks: EM without anchors | copy blocks: EM with anchors | original: no allocation | original: uniform split | original: EM without anchors | original: EM with anchors |
|---|---|---|---|---|---|---|---|---|---|---|
| 50 kb | 1 | 0.250 | 0.180 | 0.123 | 0.105 | 0.105 | 0.042 | 0.738 | 0.042 | 0.042 |
| 50 kb | 1 | 0.500 | 0.323 | 0.157 | 0.125 | 0.125 | 0.089 | 0.704 | 0.089 | 0.089 |
| 50 kb | 2 | 0.250 | 0.225 | 0.187 | 0.165 | 0.165 | 0.448 | 1.082 | 0.443 | 0.443 |
| 50 kb | 2 | 0.500 | 0.373 | 0.234 | 0.207 | 0.206 | 0.716 | 1.015 | 0.573 | 0.573 |
| 50 kb | 3 | 0.250 | 0.190 | 0.162 | 0.140 | 0.140 | 0.467 | 1.277 | 0.447 | 0.447 |
| 50 kb | 3 | 0.500 | 0.325 | 0.235 | 0.186 | 0.186 | 0.751 | 1.164 | 0.596 | 0.596 |
| 200 kb | 1 | 0.250 | 0.187 | 0.123 | 0.112 | 0.112 | 0.067 | 0.783 | 0.060 | 0.060 |
| 200 kb | 1 | 0.500 | 0.342 | 0.173 | 0.129 | 0.129 | 0.136 | 0.726 | 0.122 | 0.122 |
| 200 kb | 2 | 0.250 | 0.261 | 0.196 | 0.181 | 0.182 | 0.530 | 1.025 | 0.505 | 0.505 |
| 200 kb | 2 | 0.500 | 0.444 | 0.278 | 0.225 | 0.225 | 0.861 | 1.062 | 0.664 | 0.664 |
| 200 kb | 3 | 0.250 | 0.248 | 0.192 | 0.165 | 0.165 | 0.562 | 1.199 | 0.529 | 0.529 |
| 200 kb | 3 | 0.500 | 0.417 | 0.292 | 0.218 | 0.218 | 0.915 | 1.169 | 0.706 | 0.706 |
| 1000 kb | 1 | 0.250 | 0.379 | 0.246 | 0.162 | 0.162 | 0.167 | 0.664 | 0.121 | 0.121 |
| 1000 kb | 1 | 0.500 | 0.663 | 0.288 | 0.171 | 0.171 | 0.299 | 0.563 | 0.199 | 0.199 |
| 1000 kb | 2 | 0.250 | 0.422 | 0.306 | 0.232 | 0.232 | 0.373 | 0.982 | 0.313 | 0.313 |
| 1000 kb | 2 | 0.500 | 0.713 | 0.379 | 0.258 | 0.258 | 0.584 | 0.820 | 0.404 | 0.404 |
| 1000 kb | 3 | 0.250 | 0.381 | 0.297 | 0.235 | 0.235 | 0.497 | 1.088 | 0.357 | 0.357 |
| 1000 kb | 3 | 0.500 | 0.650 | 0.405 | 0.284 | 0.284 | 0.782 | 0.878 | 0.480 | 0.480 |

Lower is better (0 equals the matrix of the true copies).

The Pearson correlation to the true matrix per genomic distance (higher is better), for three extra sites and allele fraction 0.5; the grids of all libraries are in the evaluation directory of the run (`segments_eval/tables`). The correlation at the distance of the segment length of the 1 Mb segment is low for every arm (the pairs that join the far end of the segment with the flank), which the allocation does not repair.

| segment | arm | 50 kb | 100 kb | 200 kb | 400 kb | 1000 kb | 2000 kb |
|---|---|---|---|---|---|---|---|
| 50 kb | no allocation | 0.969 | 0.970 | 0.991 | 0.990 | 0.997 | 0.708 |
| 200 kb | no allocation | 0.907 | 0.858 | 0.865 | 0.992 | 0.972 | 0.296 |
| 1000 kb | no allocation | 0.691 | 0.647 | 0.697 | 0.578 | 0.717 | 0.996 |
| 50 kb | uniform split | 0.975 | 0.975 | 0.993 | 0.995 | 0.999 | 0.210 |
| 200 kb | uniform split | 0.978 | 0.929 | 0.888 | 0.993 | 0.993 | 0.366 |
| 1000 kb | uniform split | 0.962 | 0.904 | 0.897 | 0.820 | 0.733 | 0.982 |
| 50 kb | EM with anchors | 0.999 | 0.998 | 0.998 | 0.998 | 0.997 | 0.954 |
| 200 kb | EM with anchors | 0.988 | 0.987 | 0.964 | 0.997 | 0.977 | 0.929 |
| 1000 kb | EM with anchors | 0.962 | 0.950 | 0.957 | 0.924 | 0.750 | 0.997 |

The presence test accepts 33 of the 36 sites that are in the sample and rejects all 18 decoy sites (a site where no pair comes from). The three sites that it does not accept are the second site (38.5 Mb) of the 1 Mb segment, 1.5 Mb from the segment, where the contacts of the segment with the neighbourhood do not exceed twice those of the control windows at the same distance. A table with a false site changes the derivative frame of all pairs behind it: the decoy gets a weight below 0.0001 in every library, and the weights of the true sites differ by at most 0.013 from those of the runs without it.

| segment | extra sites | allele fraction | site | truth | log10 p | call | pairs near site | expected near site |
|---|---|---|---|---|---|---|---|---|
| 50 kb | 1 | 0.25 | site 1 | present in the sample | -300.00 | present | 1467.00 | 93.00 |
| 50 kb | 1 | 0.25 | decoy | absent | 0.00 | not_supported | 147.00 | 302.00 |
| 50 kb | 1 | 0.50 | site 1 | present in the sample | -300.00 | present | 2813.00 | 118.67 |
| 50 kb | 1 | 0.50 | decoy | absent | 0.00 | not_supported | 141.00 | 349.00 |
| 50 kb | 2 | 0.25 | site 1 | present in the sample | -300.00 | present | 1501.00 | 108.22 |
| 50 kb | 2 | 0.25 | site 2 | present in the sample | -300.00 | present | 2737.00 | 314.67 |
| 50 kb | 2 | 0.25 | decoy | absent | -0.00 | not_supported | 151.00 | 251.50 |
| 50 kb | 2 | 0.50 | site 1 | present in the sample | -300.00 | present | 2877.00 | 150.78 |
| 50 kb | 2 | 0.50 | site 2 | present in the sample | -300.00 | present | 4978.00 | 398.33 |
| 50 kb | 2 | 0.50 | decoy | absent | 0.00 | not_supported | 157.00 | 359.00 |
| 50 kb | 3 | 0.25 | site 1 | present in the sample | -300.00 | present | 1503.00 | 136.71 |
| 50 kb | 3 | 0.25 | site 2 | present in the sample | -300.00 | present | 2743.00 | 322.33 |
| 50 kb | 3 | 0.25 | site 3 | present in the sample | -300.00 | present | 580.00 | 65.50 |
| 50 kb | 3 | 0.25 | decoy | absent | -0.00 | not_supported | 161.00 | 261.50 |
| 50 kb | 3 | 0.50 | site 1 | present in the sample | -300.00 | present | 2881.00 | 199.71 |
| 50 kb | 3 | 0.50 | site 2 | present in the sample | -300.00 | present | 4994.00 | 416.67 |
| 50 kb | 3 | 0.50 | site 3 | present in the sample | -300.00 | present | 1129.00 | 99.33 |
| 50 kb | 3 | 0.50 | decoy | absent | 0.00 | not_supported | 177.00 | 375.50 |
| 200 kb | 1 | 0.25 | site 1 | present in the sample | -300.00 | present | 3400.00 | 302.78 |
| 200 kb | 1 | 0.25 | decoy | absent | 0.00 | not_supported | 565.00 | 942.33 |
| 200 kb | 1 | 0.50 | site 1 | present in the sample | -300.00 | present | 6383.00 | 381.67 |
| 200 kb | 1 | 0.50 | decoy | absent | 0.00 | not_supported | 606.00 | 1047.00 |
| 200 kb | 2 | 0.25 | site 1 | present in the sample | -300.00 | present | 3500.00 | 374.56 |
| 200 kb | 2 | 0.25 | site 2 | present in the sample | -300.00 | present | 5564.00 | 1158.33 |
| 200 kb | 2 | 0.25 | decoy | absent | -0.00 | not_supported | 650.00 | 845.50 |
| 200 kb | 2 | 0.50 | site 1 | present in the sample | -300.00 | present | 6604.00 | 521.33 |
| 200 kb | 2 | 0.50 | site 2 | present in the sample | -300.00 | present | 9752.00 | 1436.67 |
| 200 kb | 2 | 0.50 | decoy | absent | 0.00 | not_supported | 765.00 | 1215.50 |
| 200 kb | 3 | 0.25 | site 1 | present in the sample | -300.00 | present | 3539.00 | 475.14 |
| 200 kb | 3 | 0.25 | site 2 | present in the sample | -300.00 | present | 5589.00 | 1225.67 |
| 200 kb | 3 | 0.25 | site 3 | present in the sample | -300.00 | present | 3050.00 | 219.75 |
| 200 kb | 3 | 0.25 | decoy | absent | -0.00 | not_supported | 716.00 | 870.00 |
| 200 kb | 3 | 0.50 | site 1 | present in the sample | -300.00 | present | 6685.00 | 687.14 |
| 200 kb | 3 | 0.50 | site 2 | present in the sample | -300.00 | present | 9814.00 | 1572.67 |
| 200 kb | 3 | 0.50 | site 3 | present in the sample | -300.00 | present | 5955.00 | 327.08 |
| 200 kb | 3 | 0.50 | decoy | absent | 0.00 | not_supported | 911.00 | 1263.00 |
| 1000 kb | 1 | 0.25 | site 1 | present in the sample | -300.00 | present | 7830.00 | 1198.77 |
| 1000 kb | 1 | 0.25 | decoy | absent | 0.00 | not_supported | 4656.00 | 6334.75 |
| 1000 kb | 1 | 0.50 | site 1 | present in the sample | -300.00 | present | 14371.00 | 1337.23 |
| 1000 kb | 1 | 0.50 | decoy | absent | 0.00 | not_supported | 5392.00 | 7226.25 |
| 1000 kb | 2 | 0.25 | site 1 | present in the sample | -300.00 | present | 8301.00 | 1127.92 |
| 1000 kb | 2 | 0.25 | site 2 | present in the sample | -300.00 | not_supported | 14552.00 | 7881.83 |
| 1000 kb | 2 | 0.25 | decoy | absent | 0.00 | not_supported | 3186.00 | 7856.33 |
| 1000 kb | 2 | 0.50 | site 1 | present in the sample | -300.00 | present | 15268.00 | 1503.17 |
| 1000 kb | 2 | 0.50 | site 2 | present in the sample | -300.00 | present | 24219.00 | 8597.83 |
| 1000 kb | 2 | 0.50 | decoy | absent | 0.00 | not_supported | 2439.00 | 10072.67 |
| 1000 kb | 3 | 0.25 | site 1 | present in the sample | -300.00 | present | 8491.00 | 1031.70 |
| 1000 kb | 3 | 0.25 | site 2 | present in the sample | -229.81 | not_supported | 14731.00 | 11140.50 |
| 1000 kb | 3 | 0.25 | site 3 | present in the sample | -300.00 | present | 6507.00 | 2455.50 |
| 1000 kb | 3 | 0.25 | decoy | absent | 0.00 | not_supported | 3408.00 | 11571.00 |
| 1000 kb | 3 | 0.50 | site 1 | present in the sample | -300.00 | present | 15651.00 | 1536.80 |
| 1000 kb | 3 | 0.50 | site 2 | present in the sample | -300.00 | not_supported | 24588.00 | 12467.50 |
| 1000 kb | 3 | 0.50 | site 3 | present in the sample | -300.00 | present | 11061.00 | 3762.25 |
| 1000 kb | 3 | 0.50 | decoy | absent | 0.00 | not_supported | 2897.00 | 15074.50 |

log10 p: lower is stronger evidence for the site; `call` present needs log10 p < -3 and twice the expected number of pairs.

*Real libraries.* Two cell lines with a known duplicated or inserted segment, public Hi-C: MOLM-13 (Arima, untreated control) with the insertion ins(11;9), the 7.0 Mb segment chr9:13.39-20.41 Mb in the KMT2A intron at chr11:118.36 Mb, inserted as reverse complement, and K562 (MboI, ENCODE) with the amplified segment chr9:133.61-134.16 Mb (the ABL1 side of the BCR-ABL1 fusion, 548 kb) joined to chr22:23.63 Mb. All pairs of chr9 and chr11 (MOLM-13, 46.6 million pairs) or of chr9 and chr22 (K562, 22.3 million pairs) were taken from the library, so that the partners of every copy are complete for its chromosome, and the tool was run with the table of the segment (`--originalCopies 2`). The segment table of MOLM-13 is also what `--segmentsFromJunctions` derives from the junction table of [hicFindJunctions](hicFindJunctions.md) (`--minSupport 5`): the two junctions chr11:118,358,442 - chr9:20,412,830 and chr11:118,358,291 - chr9:13,392,526 give the segment, the site and the reverse orientation, and the weights equal those of the table to the fourth decimal. For K562 only one of the two junctions of the amplicon unit joins a segment end to a site (the other end of the segment joins chromosome 13), so that no insertion is derived and the table is given.

| library | arm | copy | pairs of the segment | anchored | weight | ratio to the original locus | estimated copies | pairs near the site | expected near the site | log10 p | call |
|---|---|---|---|---|---|---|---|---|---|---|---|
| MOLM-13 | EM | original chr9 | 362,236 | 0 | 0.479 | 1 | 2 | | | | |
| MOLM-13 | EM | chr11:118,358,366 (-) | 362,236 | 6 | 0.521 | 1.089 | 2.18 | 21,649 | 3,894 | < -300 | present |
| MOLM-13 | uniform split | original chr9 / site | 362,236 | 0 | 0.5 / 0.5 | 1 | 2 | 21,649 | 3,894 | < -300 | present |
| K562 | EM | original chr9 | 329,757 | 0 | 0.229 | 1 | 2 | | | | |
| K562 | EM | chr22:23,632,741 (+) | 329,757 | 26 | 0.771 | 3.374 | 6.75 | 135,247 | 4,933 | < -300 | present |
| K562 | uniform split | original chr9 / site | 329,757 | 0 | 0.5 / 0.5 | 1 | 2 | 135,247 | 4,933 | < -300 | present |

The weight is the share of the contacts of the segment (higher is not better; there is no truth). Estimated copies is `--originalCopies` times the ratio. The anchors do not change the weights in either library (6 and 26 pairs of 362,236 and 329,757).

The share of MOLM-13 is 0.52, a half: the segment is inserted into chromosome 11 and, in an insertion, lost from the chromosome 9 it came from, so that the sample has one original locus and one copy, and the share of the copy is one half. The coverage of the segment in the library is 1.1 to 1.2 times that of the chromosome 9 around it, which is a total of two copies, not three; a share of one third (one copy at KMT2A and two at the original locus) is not what the pairs show. With `--originalCopies 1` the estimate is 1.09 copies. In K562 the amplicon has 3.4 times as many contacts at the site of the BCR as at the original locus; with two original copies this is 6.7 copies of the unit at the BCR in addition to the original locus, and the coverage of chr9:133.6-134.1 Mb is about 6 times that of its neighbourhood. The estimate depends on the number of copies of the original locus, which the tool does not know, and on the density of the contacts around the site relative to that around the original locus (in K562 the chr22 side of the unit is amplified as well, so that its neighbourhood is rich in contacts).

The tool moved 719,540 mates (MOLM-13) and 545,762 mates (K562) to the derivative position. The matrices from the allocated BAM files (`hicBuildMatrix`, 25, 50 and 100 kb) have the contacts of the segment at its site: in MOLM-13 the trans block of the 80 bins at the end of the segment against the 80 bins around the site has 12,120 contacts at 25 kb in the reference matrix and 652 in the matrix of the allocated BAM files (the contacts of the segment end with chr11:118.0-118.4 Mb move into the cis part of chr11), in K562 the block of the 80 bins at the start of the segment against the site has 153,054 and 18,567. The second table compares the cis contacts around the site and the trans block before and after.

| library | bin size (kb) | cis contacts of the 80 x 80 bins around the site, reference | allocated | contacts of the trans block (80 bins of the segment against the 80 bins around the site), reference | allocated |
|---|---|---|---|---|---|
| MOLM-13 | 25 | 385,560 | 457,548 | 12,120 | 652 |
| MOLM-13 | 50 | 744,840 | 903,227 | 17,808 | 1,019 |
| MOLM-13 | 100 | 1,383,128 | 1,694,962 | 43,345 | 2,539 |
| K562 | 25 | 1,085,369 | 1,737,518 | 153,054 | 18,567 |
| K562 | 50 | 1,888,261 | 2,818,349 | 176,718 | 26,443 |
| K562 | 100 | 3,228,913 | 4,597,926 | 203,827 | 38,710 |

The tandem segments that `--segmentsFromJunctions` derives from the junction tables of the two lines besides these (1 to 7 kb duplications of repeats and germline polymorphisms, one junction each) have a copy next to the original locus; their weights are not identifiable (the distances of the partners are the same for both copies), so that their ratio is arbitrary and the presence test has no control window. They are removed with `--segmentMinLength` or by a higher `--minSupport`.

## Agreement with mHi-C

The tables of step 4 (unique bin pair counts, multi read bin pairs), the prior of step 5 and the posteriors of step 6 are identical to those of mHi-C, byte for byte (ctest `hicAllocateMultimappers_cli`; the original was run with Python 3.10 and SciPy 1.11). The smoothing spline of step 5 is the FITPACK fit that SciPy's `UnivariateSpline` runs for mHi-C, translated to C++ with the order of its floating point operations, including the two calls that `UnivariateSpline` makes (a first one with at most max(m / 2, 8) knots, a second one that goes on from those knots when they are too few; the schedule of the added knots restarts in the second call, which changes the final knots). Knots and values equal those of SciPy bit for bit on the 13 cases of the unit test (decaying contact curves with noise, polynomial and interpolating fits, a budget that cannot be reached) and on the posteriors of the synthetic library of the command line test. `--priorFile` reads the prior of the original.

Other differences: the normalisation of the unique contacts by ICE or KR of mHi-C is not part of the tool (`--biasFile` takes the biases for the outlier test of the prior); the restriction fragment filters of step 3 are not applied (see above); chromosome names must not be used in the `chr_bin_chr_bin` keys of mHi-C, which here are structured values, so names with underscores work.

## Usage examples

The test files are in `cpp/tests/fixtures/sv_multimap` and `cpp/tests/fixtures/sv_segments`.

**Allocate with a walk table.** `--walks` takes the table of `hicMoleculeWalks --outWalks`. The unique segments of a molecule anchor its multimapping segments.

```bash
hicAllocateMultimappers -s lib.mate1.bam lib.mate2.bam -o alloc_walks --binSize 20000 \
    --splineBins 60 --walks lib.walks.tsv.gz --threads 2
```

The file `alloc_walks.walk_allocations.tsv` lists the segments that were allocated, with their candidates and posteriors. The file `alloc_walks.walk_pair_anchors.tsv` lists the read pairs that have further anchors. Use `--walkAnchors adjacent` to take only the nearest unique segment on each side.

**Allocate the pairs of a duplicated segment.** The table `seg.segments.tsv` gives the segment `SEG` at chrA:1,000,000-1,200,000 and two further copies.

```bash
hicAllocateMultimappers -s seg.mate1.sam seg.mate2.sam -o alloc_seg --binSize 20000 \
    --priorFile seg.prior.tsv --segments seg.segments.tsv --noBam
```

The file `alloc_seg.segmentShares.tsv` has one row for each copy with its weight, the estimated number of copies, and the call of the presence test (`present` for the copy C1 here). The pairs of the segment are listed in `alloc_seg.segmentPairs.tsv`.

**Derive the segments from junctions.** With `--segmentsFromJunctions` the segments come from junction tables of `hicFindJunctions`. They are written to `alloc_segj.segments.tsv`.

```bash
hicAllocateMultimappers -s seg.mate1.sam seg.mate2.sam -o alloc_segj --binSize 20000 \
    --priorFile seg.prior.tsv --junctions seg.junctions.tsv --segmentsFromJunctions \
    --minSupport 3 --noBam
```
