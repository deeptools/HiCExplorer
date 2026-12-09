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
