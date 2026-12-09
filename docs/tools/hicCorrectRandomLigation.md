# hicCorrectRandomLigation

Estimates the fraction of contacts that come from random ligation and removes it. New in version 4.1.

```text
usage: hicCorrectRandomLigation --matrix MATRIX [--reference REFERENCE]
                                [--outFileName OUTFILENAME] [--report REPORT]
                                [--chromosomes CHROMOSOMES [CHROMOSOMES ...]]
                                [--estimationBinSize ESTIMATIONBINSIZE]
                                [--madThreshold MADTHRESHOLD] [--phi PHI]
                                [--seed SEED] [--help] [--version]
```

Random ligation joins two fragments independently of their position in the nucleus. Its expected count between two
bins is proportional to the product of their visibilities, like the true contacts, so genome-wide balancing (ICE and
KR give the same balanced matrix) turns it into one constant c on every pixel:

B = (1 - phi) T + c, with phi = c N,

where B is the balanced matrix with rows summing to 1 over the N valid bins, T the true contact map and phi the
fraction of contacts from random ligation. Because most bin pairs lie on two different chromosomes, the floor shows
up mostly as inter-chromosomal contacts. Libraries with half of their contacts between chromosomes are common
among public Hi-C and Micro-C data.

## Required arguments

| Flag | Meaning |
|---|---|
| `--matrix MATRIX, -m MATRIX` | Genome-wide matrix with raw counts (cool or `mcool::/resolutions/N`). Weights in the file are ignored. |

## Optional arguments

| Flag | Meaning |
|---|---|
| `--reference REFERENCE` | Raw-count matrix of a library of the same cell type with the same bins. phi is then the excess over this library. |
| `--outFileName OUTFILENAME, -o OUTFILENAME` | Write the corrected, balanced matrix (cool). |
| `--report REPORT` | Write the estimate as JSON. |
| `--chromosomes CHROMOSOMES [CHROMOSOMES ...]` | Chromosomes to use; the others are masked (default: the autosomes and X). |
| `--estimationBinSize ESTIMATIONBINSIZE` | Coarse bin size in bp for the estimation (default: 1000000). |
| `--madThreshold MADTHRESHOLD` | Bins whose log coverage is further than this many MADs from the median are masked (default: 4). |
| `--phi PHI` | Use this random-ligation fraction instead of estimating it. |
| `--seed SEED` | Seed of the binomial split of the reference (default: 0). |
| `--help, -h` | Show this help message and exit. |
| `--version` | Show program's version number and exit. |

## An example usage is

```bash
$ hicCorrectRandomLigation -m microc.mcool::/resolutions/100000 --report rl.json
$ hicCorrectRandomLigation -m microc.mcool::/resolutions/100000 -o microc_corrected.cool
$ hicCorrectRandomLigation -m microc.cool --reference hic.cool -o microc_corrected.cool
```

## Usage examples

The examples use a matrix that `hicBuildMatrix` made from the two test BAM files `small_test_R1_unsorted.bam` and `small_test_R2_unsorted.bam` of the repository, at 50 kb. A real library needs many more contacts.

**Check the estimate first.** Run the tool without `-o`. It prints the estimate and writes nothing else, apart from the optional JSON report.

```bash
hicCorrectRandomLigation -m matrix.cool --report rl.json
```

```text
method	trans_intercept
random-ligation fraction (phi)	0.1610
upper bound from trans share	0.1841
trans share (balanced)	0.1476
floor per balanced pixel (c)	6.79427e-05
valid bins	2369
```

phi is the fraction of the contacts that random ligation made. It cannot exceed the upper bound, which is the trans share divided by the probability that two random bins lie on different chromosomes. A phi close to the bound means that nearly all trans contacts are random. The tool prints a warning when phi is above the bound. The JSON report also holds `balancing_converged`, which should be true.

**Correct a matrix.** Give `-o` to write the corrected, balanced cool file.

```bash
hicCorrectRandomLigation -m matrix.cool -o matrix_corrected.cool
```

**Correct one resolution of an mcool file.** Name the resolution after the file name.

```bash
hicCorrectRandomLigation -m matrix.mcool::/resolutions/100000 -o matrix_100kb_corrected.cool
```

The estimate needs bins of 100 kb to 1 Mb. For finer matrices, estimate phi at a coarser resolution of the same file and pass it with `--phi` to the finer one.

**Set phi yourself.** `--phi` skips the estimate. The tool then only applies the correction.

```bash
hicCorrectRandomLigation -m matrix.cool --phi 0.1 -o matrix_phi01.cool
```

**Use a reference library.** With `--reference` the tool takes a library of the same cell type with the same bins, and phi is the excess over that library. Both files must have enough contacts. The toy matrices of the test data are too sparse for this option.

```bash
hicCorrectRandomLigation -m microc.cool --reference hic.cool -o microc_corrected.cool
```

**Restrict the estimate.** `--chromosomes` limits the chromosomes of the estimate, and `--estimationBinSize` sets the coarse bin size in bp. At least three usable pairs of chromosomes are needed.

```bash
hicCorrectRandomLigation -m matrix.mcool::/resolutions/100000 --estimationBinSize 5000000 --report rl.json
```

**Use the corrected matrix.** The output is a balanced cool file, so the tools that read balanced matrices take it as it is.

```bash
hicPCA -m matrix_corrected.cool -o pca1.bw pca2.bw --format bigwig --chromosomes chr2L chr3L
hicFindTADs -m matrix_corrected.cool --outPrefix tads --correctForMultipleTesting fdr \
    --minDepth 150000 --maxDepth 500000 --step 50000 --numberOfProcessors 2
hicDetectLoops -m matrix_corrected.cool -o loops.bedpe --maxLoopDistance 2000000 \
    --windowSize 5 --peakWidth 2 --pValuePreselection 0.05 --pValue 0.05
```

The correction scales each diagonal by one factor. Observed over expected values and compartment eigenvectors therefore stay the same, so `hicPCA` gives the same compartments. `hicFindTADs` and `hicDetectLoops` read the corrected values, which have the random-ligation floor removed. On the toy matrix `hicDetectLoops` finds no loops. See [Random-ligation QC and correction](../example-usage/random-ligation.md) for the whole workflow.

## Estimation

**Without a reference** (trans intercept). The balanced matrix is averaged into coarse bins of
`--estimationBinSize`. True trans contacts follow the A/B compartments, the floor does not. For every pair of
chromosomes the coarse cells are regressed on the product of the compartment vector at the two bins, which gives an
intercept and a slope; across pairs of chromosomes the intercept rises with the slope, and the intercept of that
second regression is c. The estimate counts every contact without compartment structure: random ligation plus true
trans contacts without compartment signal.

**With a reference** of the same cell type, the target trans cells are regressed on the reference trans cells. The
reference is split into two halves by binomial thinning, and one half instruments the other, which removes the
attenuation that the counting noise of the reference would cause. phi is then the random ligation in excess of the
reference.

The estimate is bounded by the trans share divided by the probability that a random pair of valid bins lies on two
chromosomes (`phi_cap` in the report); a warning is printed when phi exceeds it. Matrices of 100 kb to 1 Mb bins
suit the estimate. About 10M contacts give phi to about 0.02 at 1 Mb bins with `--estimationBinSize 5000000`; fewer
contacts bias phi upward.

## Correction

Most pixels of a sequenced library are empty, so the floor cannot be subtracted pixel by pixel. Each pixel keeps the
share of its contacts that is signal in expectation,

C = B (1 - c / E) / (1 - phi),

with E the expected balanced value of its distance (per chromosome) or of its pair of chromosomes. C equals T in
expectation along every diagonal and in every trans block, stays sparse and non-negative and does not amplify the
counting noise. The corrected matrix is scaled to the mean raw coverage and stores the estimate in its metadata
(key `random_ligation`).

The correction changes every diagonal by one factor, so observed over expected values, and with them compartment
eigenvectors and saddle strengths computed from them, do not change. The contrast that random ligation removes is
(B - c) / (E - c) instead of B / E.

## Quality control

`hicMatrixQC` reports phi for every matrix, and `hicQuickQC` its upper bound from a sample of read pairs, together
with the inter-chromosomal share, the short-range share of the cis contacts and the read orientations compared with
public libraries of the same protocol (option `--protocol` of both tools).
