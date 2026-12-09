# Pre-processing

| Tool | Description |
|---|---|
| [hicFindRestSite](hicFindRestSite.md) | Identifies the genomic locations of restriction sites. |
| [hicAllocateMultimappers](hicAllocateMultimappers.md) | Adds multimapping Hi-C read pairs (repeats, segmental duplications) to the contact matrix: allocates them with the mHi-C model before hicBuildMatrix, on the reference or the rearranged genome. New in HiCExplorer 4.2. |
| [hicBuildMatrix](hicBuildMatrix.md) | Creates a Hi-C matrix from the aligned BAM/SAM files (or a .pairs file) of the Hi-C sequencing reads. |
| [hicBuildMatrixMicroC](hicBuildMatrixMicroC.md) | Creates a Hi-C matrix from Micro-C data (hicBuildMatrix without the restriction-site machinery). |
| [hicBuildMatrixPoreC](hicBuildMatrixPoreC.md) | Builds a contact matrix from Pore-C, HiPore-C or long-read ligation molecules and keeps the molecules in the same cool file. New in HiCExplorer 4.2. |
| [hicSumMatrices](hicSumMatrices.md) | Adds Hi-C matrices of the same size. |
| [hicMergeMatrixBins](hicMergeMatrixBins.md) | Merges consecutive bins on a Hi-C matrix to reduce resolution. |
| [hicCorrectMatrix](hicCorrectMatrix.md) | Uses iterative correction (ICE) or Knight-Ruiz to remove biases from a Hi-C matrix. |
| [hicCorrectRandomLigation](hicCorrectRandomLigation.md) | Estimates the fraction of contacts from random ligation and removes it. New in v4.1. |
| [hicNormalize](hicNormalize.md) | Normalizes matrices to a 0-1 range or to the smallest total read count. |
