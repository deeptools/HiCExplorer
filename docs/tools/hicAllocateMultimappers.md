# hicAllocateMultimappers

Allocates multimapping Hi-C read pairs with the model of mHi-C, on the reference genome or on the rearranged genome of called junctions. New in HiCExplorer 4.2.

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
                               [--derivativeWindow DERIVATIVEWINDOW] [--noBam]
                               [--allocatedMapq ALLOCATEDMAPQ] [--mhicDirectory MHICDIRECTORY]
                               [--threads THREADS] [--help] [--version]
```

Hi-C reads that map to several places, in repeats and segmental duplications, are lost to most pipelines: their mapping quality is 0 and they are filtered. In a library of 100 bp reads about one pair in ten has one unique mate and one mate with alternative hits. `hicAllocateMultimappers` gives such a pair to one of its candidate positions when the data support it, with the generative model of Zheng, Ay and Keles (eLife 2019, [mHi-C](https://github.com/yezhengSTAT/mHiC), MIT licence). The tool is a C++ implementation of steps 4 to 6 of mHi-C; the original is the oracle the tables and posteriors are checked against. With junction tables of [hicFindJunctions](hicFindJunctions.md) the prior is computed on the rearranged genome.

## Input

The two per-mate BAM files of the library, the same reads in the same order (the input of [hicPrepareVariantBam](hicPrepareVariantBam.md) and of mHi-C). The aligner has to list alternative hits in the XA tag (bwa mem, minibwa with `--xa=50`). A mate is *unique* when it is mapped, has a mapping quality above `--uniqueMapq` and no XA tag. A mate with an XA tag is *multimapping*; its candidates are the primary alignment and the XA hits. A pair of two mapped mates, one of which is neither unique nor multimapping (low mapping quality, no XA: too many hits to list), is dropped, as in mHi-C. All combinations of the candidates of the two mates are candidate contacts.

## Method

**Candidate contacts (mHi-C step 3).** The position of an alignment is its start plus half its aligned length. A candidate contact is valid when its two positions do not fall into one bin and, on one chromosome, are at least `--minDistance` apart. A pair with one valid candidate counts as a unique contact. The restriction fragment filters of mHi-C (dangling ends, self circles, religation) are not applied here; they need the fragment map of the enzyme and are a property of the library preparation, not of the allocation.

**Duplicates and binning (step 4).** Unique contacts with the same two positions and strands count once. Candidate contacts of multimapping pairs are deduplicated in the same way; a multimapping pair that shares a candidate with a unique contact is removed with all its candidates. A pair whose candidates fall into one bin pair is a unique contact of that bin pair. The remaining pairs are the multi reads of the EM. The order of the rows is that of the sort pipeline of mHi-C (C locale), because the original removes consecutive repeated rows of a sorted file; the tables are identical to those of mHi-C.

**Prior (step 5).** The null model of Fit-Hi-C on the unique contacts: equal occupancy bins of the genomic distance (`--splineBins`), the contact probability per bin, a cubic smoothing spline with the residual budget s = min(p)^2 through the bin means, and an isotonic non-increasing fit. In the second pass (`--splinePasses 2`) the contacts whose binomial p value under the first fit is below 1 over the number of possible pairs are left out. Contacts at distances up to `--priorMinDistance` do not enter the prior. The prior for bin pairs on different chromosomes is half the smallest probability of the prior. The probabilities are rounded to 15 decimals, as in the prior file of mHi-C, and `PREFIX.prior.tsv` has that format.

**EM (step 6).** pi starts at the prior. Every iteration the posterior of a candidate bin pair of a read is its pi divided by the sum of pi over the candidates of that read. Then pi of a bin pair becomes pi times the sum of the inverse read sums over the reads that list it, plus its unique contact count, plus the prior times the weight of the prior. The weight of the prior is, as computed by the published code, the number of multi reads minus one plus the unique contact counts of the bin pairs of the multi reads. The iteration stops when pi changes by less than 0.01 (Euclidean norm) and no posterior crosses `--threshold`, or after 500 iterations.

**Allocation.** A read pair is allocated to the candidate bin pair whose posterior is above `--threshold`. If several alignments of the pair fall into that bin pair, the first one in the order primary, XA hits is used. The status of every multimapping pair is in `PREFIX.allocations.tsv`.

## Rearranged genome

With `--junctions` the genomic distance of a candidate contact is computed along the derivative chromosomes. A junction joins breakend A (chromosome, position, side) to breakend B; side L means that the sequence left of the position is retained, R that the sequence right of it is. A position x on the retained side of A, at most `--derivativeWindow` bp from it, and a position y on the retained side of B, within the same reach, are |x - A| + |y - B| + 1 bp apart on the derivative chromosome (the bin midpoints are used). The distance of a candidate contact is the smaller of its reference distance (on one chromosome) and the smallest derivative distance over the junctions; pairs on different chromosomes without a junction keep the prior of inter-chromosomal contacts. The prior and the unique contact counts are not changed; only the distance at which the prior is read. Junctions with fewer than `--minSupport` deduplicated molecules and junctions with a hub breakend (more than three partners in the columns 11 and 12 of the table) are not used. A derivative path through two junctions (a chain of [hicChainSV](hicChainSV.md)) is not followed.

## Output

- `PREFIX.posteriors.tsv`: read name, chromosome, bin, chromosome, bin, posterior of every distinct candidate bin pair of every multi read. The format is that of `.mHiC`, floats printed as Python prints them.
- `PREFIX.allocations.tsv`: one row per multimapping pair: `kind` (`anchor_multi`: one unique mate, `multi_multi`), number of valid candidates, number of bin pairs, `status`, the best bin pair, its posterior, and the candidate of each mate (0 the primary alignment, i the i-th XA hit). Status is `allocated`, `ambiguous` (best posterior below the threshold), `one_bin_pair` (all candidates in one bin pair), `single_valid_candidate`, `duplicate_of_unique`, `not_in_model` or `no_valid_candidate`.
- `PREFIX.prior.tsv`: distance and probability.
- `PREFIX.summary.tsv` and the standard output: the counters.
- `PREFIX.mate1.bam`, `PREFIX.mate2.bam` (unless `--noBam`): the records of the input in the input order. Of an allocated pair the mates that were not at the allocated candidate are moved: position, strand, CIGAR and NM are those of the XA hit, the sequence and qualities are reverse complemented when the strand changes, the mapping quality is `--allocatedMapq`, XA, MD, AS and XS are removed, and the tags `YP` (posterior) and `YO` (the former chromosome, position and strand) are added. SA tags are kept. A mate is not moved when the CIGAR of the hit does not fit the read.
- `--mhicDirectory`: the files of the mHi-C pipeline (`sample.validPairs` and the tables of step 4) for comparison with the original.

## Parallelism

The EM runs on `--threads` threads over fixed blocks of reads and bin pairs; the sums that depend on the order of the additions are formed in the order of the original. The output is byte-identical for every thread count.

## Agreement with mHi-C

The tables of step 4 (unique bin pair counts, multi read bin pairs) and the posteriors of step 6, given the prior file of the original, are identical to those of mHi-C, byte for byte (ctest `hicAllocateMultimappers_cli`; the original was run with Python 3.10 and SciPy 1.11). The prior of step 5 is not always identical: the cubic smoothing spline is implemented here from the published algorithm of Dierckx (not from SciPy or FITPACK code). The knots are added one data point at a time by the same rule, but the number of knots added per round differs from the SciPy implementation in some situations, so the final knot sets differ by a few knots. On a library of 400,000 read pairs and 150 distance bins the largest relative difference of the prior from the original is 0.5 % (mean 0.01 %) and all 6,510 allocations are the same; on a small library with 60 bins the differences are larger. `--priorFile` reads the prior of the original.

Other differences: the normalisation of the unique contacts by ICE or KR of mHi-C is not part of the tool (`--biasFile` takes the biases for the outlier test of the prior); the restriction fragment filters of step 3 are not applied (see above); chromosome names must not be used in the `chr_bin_chr_bin` keys of mHi-C, which here are structured values, so names with underscores work.
