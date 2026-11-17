# Analysis

| Tool | Description |
|---|---|
| [hicCompareMatrices](hicCompareMatrices.md) | Computes the difference, ratio or log2 ratio between two matrices. |
| [hicPCA](hicPCA.md) | Computes the eigenvectors for A/B compartments. |
| [hicTransform](hicTransform.md) | Computes an observed/expected matrix (Lieberman-Aiden 2009), a Pearson correlation matrix and/or a covariance matrix. |
| [hicAverageRegions](hicAverageRegions.md) | Averages a set of given locations across one or more matrices, usually TAD regions. |
| [hicDetectLoops](hicDetectLoops.md) | Detects enriched interaction regions (peaks/loops). |
| [hicMatrixSV](hicMatrixSV.md) | Contact matrix evidence for structural variants: scores read-level junctions and detects matrix-only candidates. New in v4.2. |
| [hicDetectStripes](hicDetectStripes.md) | Detects architectural stripes with the method of Stripenn (Yoon et al. 2022). New in v4. |
| [hicFindJunctions](hicFindJunctions.md) | Finds genomic junctions (candidate structural variant breakpoints) in Hi-C split reads. New in v4.2. |
| [hicFindSmallVariants](hicFindSmallVariants.md) | Finds small insertions, deletions and tandem duplications (ITDs) in Hi-C reads. New in v4.2. |
| [hicFindInsertions](hicFindInsertions.md) | Finds non-reference insertions and integration sites (transposable elements, vectors, viruses) in Hi-C reads. New in v4.2. |
| [hicPrepareVariantBam](hicPrepareVariantBam.md) | Pairs, fixes, sorts and duplicate-marks the per-mate BAM files of a Hi-C library for variant calling. New in v4.2. |
| [hicMoleculeWalks](hicMoleculeWalks.md) | Reconstructs multi-fragment molecule walks from Hi-C pairs, long reads or Pore-C tables; calls junctions and their contacts. New in v4.2. |
| [hicSVHaplotype](hicSVHaplotype.md) | Assigns structural variants and small variants to a haplotype with Hi-C read pairs. New in v4.2. |
| [hicHaplotypeContacts](hicHaplotypeContacts.md) | Haplotype resolved Hi-C contacts, one cool file per haplotype. New in v4.2. |
| [hicAllocateMultimappers](hicAllocateMultimappers.md) | Allocates multimapping Hi-C read pairs with the mHi-C model, on the reference or the rearranged genome. New in v4.2. |
| [hicChainSV](hicChainSV.md) | Links junction calls into rearrangement chains with Hi-C contacts as evidence. New in v4.2. |
| [hicValidateLocations](hicValidateLocations.md) | Compares called loops with known protein peak positions. |
| [hicMergeLoops](hicMergeLoops.md) | Merges loop calls made at different resolutions. |
| [hicHyperoptDetectLoops](hicHyperoptDetectLoops.md) | Searches for the best hicDetectLoops parameter setting for a given dataset. Not yet available in HiCExplorer 4. |
| [hicHyperoptDetectLoopsHiCCUPS](hicHyperoptDetectLoopsHiCCUPS.md) | Searches for the best Juicer HiCCUPS parameter setting for a given dataset. Not yet available in HiCExplorer 4. |
| [hicCompartmentalization](hicCompartmentalization.md) | Computes the global compartmentalization (polarization) signal from PCA eigenvectors. |
| [hicPlotSVL](hicPlotSVL.md) | Computes and plots short-range versus long-range contacts. |
| [hicDifferentialAnalysis](hicDifferentialAnalysis.md) | Replicate-aware, count-based differential analysis of TADs/boundaries, loops or compartments. New in HiCExplorer 4. |
