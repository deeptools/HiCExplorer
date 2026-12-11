# Random-ligation QC and correction

Random ligation joins two restriction fragments or two pieces of chromatin without regard to their position in the nucleus. It adds contacts without structure to a matrix. Most of them are inter-chromosomal, because most pairs of positions lie on different chromosomes. Libraries with half of their contacts between chromosomes are common among public Hi-C and Micro-C data.

This page shows how to measure the random-ligation fraction phi and how to remove it. New in HiCExplorer 4.1. The commands run on the test files in `hicexplorer/test/test_data`. Real libraries need millions of contacts for a stable phi.

## Step 1: build a matrix

```bash
hicBuildMatrix -s small_test_R1_unsorted.bam small_test_R2_unsorted.bam --outFileName matrix.cool \
    -bs 50000 --QCfolder qc --threads 4 --restrictionSequence GATC --danglingSequence GATC \
    -rs DpnII.bed --noPlot
```

## Step 2: check the library before deep sequencing

`hicQuickQC` reads the first lines of the two BAM files and writes `random_ligation_qc.tsv` to the QC folder. Name the protocol to compare the library with public libraries of that protocol.

```bash
hicQuickQC -s small_test_R1_unsorted.bam small_test_R2_unsorted.bam --QCfolder quick \
    -rs DpnII.bed --restrictionSequence GATC --danglingSequence GATC --protocol arima
```

The row `trans_pct` is the inter-chromosomal share. A value above the 90th percentile of the protocol warns of a library with much random ligation. The row `phi_upper_bound` is the largest phi that this share allows. The table is explained on the page of [hicQuickQC](../tools/hicQuickQC.md).

## Step 3: report phi of the matrix

`hicMatrixQC` has the same panel and estimates phi itself.

```bash
hicMatrixQC --matrices matrix.cool --outFileName qc.html --tableFileName qc.tsv --protocol arima
```

The rows `random_ligation.phi` and `random_ligation.phi_status` of `qc.tsv` give the value and the status of phi. phi passes below 0.3 and fails from 0.5. Below 5 million contacts the estimate is too high, and the row `random_ligation.notes` says so.

## Step 4: look at the estimate

```bash
hicCorrectRandomLigation -m matrix.cool --report rl.json
```

The tool prints phi, its upper bound, and the trans share. Check that phi is not above the bound and that `balancing_converged` in `rl.json` is true. Use a matrix of 100 kb to 1 Mb bins for the estimate.

## Step 5: correct the matrix

```bash
hicCorrectRandomLigation -m matrix.cool -o matrix_corrected.cool
```

The output is a balanced cool file. It keeps the estimate in its metadata under the key `random_ligation`. For an mcool file, name the resolution:

```bash
hicCorrectRandomLigation -m matrix.mcool::/resolutions/100000 -o matrix_100kb_corrected.cool
```

If a library of the same cell type with little random ligation exists, give it as `--reference`. phi is then the excess over that library. Without a reference the estimate counts every trans contact that has no compartment structure.

## Step 6: use the corrected matrix

```bash
hicPCA -m matrix_corrected.cool -o pca1.bw pca2.bw --format bigwig --chromosomes chr2L chr3L
hicFindTADs -m matrix_corrected.cool --outPrefix tads --correctForMultipleTesting fdr \
    --minDepth 150000 --maxDepth 500000 --step 50000 --numberOfProcessors 2
hicDetectLoops -m matrix_corrected.cool -o loops.bedpe --maxLoopDistance 2000000 \
    --windowSize 5 --peakWidth 2 --pValuePreselection 0.05 --pValue 0.05
```

The correction changes every diagonal by one factor. Observed over expected values and compartment eigenvectors stay the same, so `hicPCA` gives the same compartments. The domains and loops come from the corrected values. Compare the calls on the matrix before and after the correction to see the effect on your data. The toy matrix is too sparse for `hicDetectLoops` to find loops.

## Options at a glance

| Task | Option |
|---|---|
| Write the numbers as JSON | `hicCorrectRandomLigation --report` |
| Use a known phi | `hicCorrectRandomLigation --phi` |
| Subtract a reference library | `hicCorrectRandomLigation --reference` |
| Limit the chromosomes of the estimate | `hicCorrectRandomLigation --chromosomes` |
| Set the protocol of the reference percentiles | `hicQuickQC --protocol`, `hicMatrixQC --protocol` |
| Leave the panel out of the report | `hicMatrixQC --noRandomLigation` |
