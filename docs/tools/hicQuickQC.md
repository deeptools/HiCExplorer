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

## Usage examples

**The random-ligation panel from a sample of read pairs.** The first lines of the two BAM files are enough. The restriction sites come from a BED file of the cut positions, for example from `hicFindRestSite`.

```bash
hicQuickQC -s small_test_R1_unsorted.bam small_test_R2_unsorted.bam --QCfolder quick \
    -rs DpnII.bed --restrictionSequence GATC --danglingSequence GATC --protocol arima
```

The folder `quick` then holds `random_ligation_qc.tsv`.

```text
metric	value	status	reference
protocol	arima		
trans_pct	16.2394	pass	median 17.9%, 90th percentile 33.0% (Arima kit, 922 libraries)
phi_upper_bound	0.187624	pass	below the warning level 0.30
short_of_cis_pct	26.7036	pass	10th percentile 17.6%, median 27.5% (Arima kit, 922 libraries)
outward_pct	29.5621	pass	warn above 40.0%; 90th percentile 26.9% (Arima kit, 922 libraries)
orientation_deviation_pct	4.5621	n/a	share of pairs to move for 25% each
overall		pass	
```

How to read the table:

- The column `value` is the number measured on the sample. The column `status` is `pass`, `warn`, or `n/a` when the metric is only reported.
- The column `reference` gives the percentiles of the public libraries of the protocol and the number of these libraries. A `trans_pct` above the 90th percentile points to a library with much random ligation.
- `phi_upper_bound` is not phi. It is the largest phi that the trans share allows. Estimate phi itself with `hicMatrixQC` or `hicCorrectRandomLigation` once a matrix exists.
- `overall` is the worst status of the rows.

## Notes

For more information see [encode ](https://www.encodeproject.org/documents/75926e4b-77aa-4959-8ca7-87efcba39d79/@@download/attachment/comp_doc_7july2018_final.pdf) .
