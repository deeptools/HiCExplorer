# hicQuickQC

Estimates the quality of a Hi-C dataset from a sample of read pairs.

```text
usage: hicQuickQC --samFiles two sam files two sam files --QCfolder FOLDER
                  --restrictionCutFile BED file [BED file ...]
                  --restrictionSequence RESTRICTIONSEQUENCE
                  [RESTRICTIONSEQUENCE ...] --danglingSequence DANGLINGSEQUENCE
                  [DANGLINGSEQUENCE ...] [--lines LINES] [--protocol PROTOCOL]
                  [--help] [--version]
```

The tool hicQuickQC considers the first n lines of two bam/sam files to get a first estimate of the quality of the data. It is highly recommended to set the restriction enzyme and dangling end parameter to get a good quality report.

## Required arguments

| Flag | Meaning |
|---|---|
| `--samFiles two sam files two sam files, -s two sam files two sam files` | The two PE alignment sam files to process. |
| `--QCfolder FOLDER` | Path of folder to save the quality control data of the matrix. |
| `--restrictionCutFile BED file [BED file ...], -rs BED file [BED file ...]` | BED file(s) with all restriction cut places. |
| `--restrictionSequence RESTRICTIONSEQUENCE [RESTRICTIONSEQUENCE ...], -seq ...` | Sequence of the restriction site. |
| `--danglingSequence DANGLINGSEQUENCE [DANGLINGSEQUENCE ...]` | Sequence left by the restriction enzyme after cutting. |

## Optional arguments

| Flag | Meaning |
|---|---|
| `--lines LINES` | Number of lines to consider for the QC test run (Default: 1000000). |
| `--protocol PROTOCOL` | The protocol of the library for the random-ligation panel: `any`, `arima`, `microc`, `omnic`, `hic_4cutter`, `hic_6cutter`, `dnase_hic` (Default: any). New in 4.1. |
| `--help, -h` | show this help message and exit |
| `--version` | show program's version number and exit |

## Random-ligation panel

New in 4.1. Besides `QC.log`, the tables and `hicQC.html`, the QC folder holds `random_ligation_qc.tsv`. Random
ligation joins fragments independently of their position in the nucleus; it raises the share of inter-chromosomal
contacts and carries no structure. The panel compares the counts of `QC.log` with public Hi-C and Micro-C libraries
of the protocol given by `--protocol`:

| Metric | Status |
|---|---|
| `trans_pct`: inter-chromosomal share of the valid pairs | warn above the 90th percentile of the protocol |
| `phi_upper_bound`: the trans share divided by the probability that a random pair of positions lies on two chromosomes | pass below 0.3; the fraction phi itself needs a matrix, see `hicMatrixQC` and `hicCorrectRandomLigation` |
| `short_of_cis_pct`: share of the cis pairs closer than 20 kb | warn below the 10th percentile of the protocol |
| `outward_pct`: share of the outward pairs among the cis pairs | warn above 40% |
| `orientation_deviation_pct`: share of the cis pairs to move for 25% in each orientation | reported only |

The last row, `overall`, is the worst status. The reference percentiles come from a survey of about 4,000 public
libraries (first 10M read pairs each, MAPQ 30). A sample of 1M lines is enough for these shares; a library can be
checked this way after shallow sequencing, before it is sequenced deeply.

## Notes

For more information see [encode ](https://www.encodeproject.org/documents/75926e4b-77aa-4959-8ca7-87efcba39d79/@@download/attachment/comp_doc_7july2018_final.pdf) .
