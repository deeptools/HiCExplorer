# hicMatrixQC

Quality-control report for cool and mcool matrices. New in version 4; there is no counterpart in version 3.

```text
usage: hicMatrixQC --matrices MATRICES [MATRICES ...] --outFileName OUTFILENAME
                   [--tableFileName TABLEFILENAME] [--labels LABELS [LABELS ...]]
                   [--resolutions RESOLUTIONS [RESOLUTIONS ...]]
                   [--shortRangeCutoff BP] [--decayRange LOW HIGH]
                   [--mapResolutionContacts N] [--mapResolutionFraction F]
                   [--madThreshold LOWER UPPER] [--transThreshold X]
                   [--maxChromosomes N] [--weightColumn NAME]
                   [--protocol PROTOCOL] [--randomLigationBinSize BP]
                   [--randomLigationEstimationBinSize BP]
                   [--randomLigationChromosomes NAME [NAME ...]]
                   [--noRandomLigation] [--threads INT]
                   [--help] [--version]
```

`hicMatrixQC` does for a finished matrix what the QC of `hicBuildMatrix` does for the BAM files. It writes an HTML
report and a tab separated table of all statistics with one column per sample. An mcool file gives one sample per
resolution. Every matrix is read once, in chunks, so memory use depends on the number of bins and not on the number
of contacts; each thread holds two vectors with one value per bin. The report is plain HTML that needs no script and
reads at narrow widths; Galaxy's HTML sanitizer leaves it intact.

## Required arguments

| Flag | Meaning |
|---|---|
| `--matrices MATRICES [MATRICES ...], -m MATRICES [MATRICES ...]` | The cool or mcool matrices. |
| `--outFileName OUTFILENAME, -o OUTFILENAME` | File name of the HTML report. |

## Optional arguments

| Flag | Meaning |
|---|---|
| `--tableFileName TABLEFILENAME, -t TABLEFILENAME` | File name of the table of all statistics. Default: the report's name with the extension `.tsv`. |
| `--labels LABELS [LABELS ...]` | One label per matrix. Default: the file names. |
| `--resolutions RESOLUTIONS [RESOLUTIONS ...], -r RESOLUTIONS [RESOLUTIONS ...]` | The resolutions of an mcool file to analyse. Default: all resolutions present. Ignored for a cool file. |
| `--shortRangeCutoff BP` | Cis contacts closer than this distance (bp) are short range (default: 20000). |
| `--decayRange LOW HIGH` | Distances (bp) of the decay exponent fit (default: 100000 1000000). |
| `--mapResolutionContacts N` | Minimum number of contacts of a bin for the map resolution (default: 1000). |
| `--mapResolutionFraction F` | Fraction of the bins that must reach that number (default: 0.8). |
| `--madThreshold LOWER UPPER` | Modified z-scores of the coverage outside this range are removed by the MAD filter of hicCorrectMatrix (default: -1.5 5.0). |
| `--transThreshold X` | Chromosome pairs with an observed over expected ratio of trans contacts above X are flagged (default: 2.0). |
| `--maxChromosomes N` | The N longest chromosomes get rows of their own; the genome-wide statistics use all (default: 30). |
| `--weightColumn NAME` | The bin column of the balancing weights (default: weight). |
| `--protocol PROTOCOL` | The protocol of the library for the random-ligation panel: `any`, `arima`, `microc`, `omnic`, `hic_4cutter`, `hic_6cutter`, `dnase_hic` (default: any). |
| `--randomLigationBinSize BP` | phi is estimated from the pixels summed into bins of this size, read at the coarsest resolution of the file that divides it (default: 1000000). |
| `--randomLigationEstimationBinSize BP` | Coarse bin size of the trans cells of the estimate, as `--estimationBinSize` of `hicCorrectRandomLigation` (default: 5000000). |
| `--randomLigationChromosomes NAME [NAME ...]` | Chromosomes of the estimate (default: the autosomes and X). |
| `--noRandomLigation` | Leave out the random-ligation panel. |
| `--threads INT, -p INT` | Number of threads (default: 4). |
| `--help, -h` | Show this help message and exit. |
| `--version` | Show program's version number and exit. |

## An example usage is

```bash
$ hicMatrixQC --matrices matrix.cool --outFileName qc.html
$ hicMatrixQC --matrices sample1.mcool sample2.mcool --labels control treated --resolutions 10000 \
    --outFileName qc.html --tableFileName qc.tsv
```

## Usage examples

**The random-ligation panel.** The panel is part of the default report. Name the protocol of the library to compare it with public libraries of that protocol.

```bash
hicMatrixQC --matrices matrix.cool --outFileName qc.html --tableFileName qc.tsv --protocol arima
```

The table `qc.tsv` has one row for each statistic. The rows of the panel start with `random_ligation.`.

```text
random_ligation.protocol	arima
random_ligation.trans_pct	16.2394
random_ligation.trans_pct_status	pass
random_ligation.phi	0.212766
random_ligation.phi_status	pass
random_ligation.phi_upper_bound	0.230456
random_ligation.short_of_cis_pct	26.7036
random_ligation.outward_pct	29.5621
random_ligation.overall	pass
random_ligation.notes	phi is estimated from 36.7k contacts; below 5.00M contacts the estimate is biased upward.
```

How to read the rows:

- `phi` is the fraction of the contacts that comes from random ligation. It passes below 0.3, warns from 0.3, and fails from 0.5. The note names the number of contacts, because a small library gives a phi that is too high.
- `phi_upper_bound` is the largest phi that the trans share allows. A phi far below the bound means that most trans contacts have structure.
- `trans_pct` is the inter-chromosomal share of the contacts. The status compares it with the 90th percentile of public libraries of the protocol.
- `short_of_cis_pct` is the share of the cis contacts closer than 20 kb. It is compared with the 10th percentile of the protocol.
- `overall` is the worst status of the panel.

The phi of this table differs from the one of `hicCorrectRandomLigation` for the same file. The panel reads the matrix at the coarsest resolution that divides `--randomLigationBinSize`, while the tool uses the bin size of the file. Different bin sizes give different estimates.

**Leave the panel out.**

```bash
hicMatrixQC --matrices matrix.cool --outFileName qc.html --noRandomLigation
```

## Statistics

Counts are the counts of the stored pixels (raw, not balanced). The distance of a pixel is the distance between the
starts of its two bins. A pixel at offset d bins holds read pairs between d - 1 and d + 1 bin sizes apart, so every
distance threshold is exact only up to one bin size, and the match to the read-level numbers of `QC.log` is closer
for finer bins. The pairs inside one bin (the main diagonal) are closer than one bin size and are counted as short
range.

1. **Library statistics**, when `hicBuildMatrix` stored them: every count of `QC.log`, the parameters of the run, the
   distribution of the intra-chromosomal read pairs over distance, and the same split by read pair type (inward,
   outward, left, right). The distance is the distance between the read start positions, measured before binning.
2. **Contacts**: total, cis and trans fractions, cis short range and long range, the fractions of the main diagonal
   and of the first off-diagonal.
3. **Contact distance curve P(s)**: the contacts at each distance divided by the number of bin pairs at that distance,
   genome-wide, on the log-spaced distance bins of the QC tables of `hicBuildMatrix` (ten per decade). The decay
   exponent is the slope of log10 P(s) against log10 s between the two distances of `--decayRange`, fitted to ten
   groups of distances equally spaced on the log scale. It is given genome-wide and per chromosome.
4. **Map resolution** after Rao et al. (2014): the smallest bin size at which `--mapResolutionFraction` of the bins
   hold at least `--mapResolutionContacts` contacts (the row sum of the symmetric matrix). For an mcool file the
   resolutions present are used, for a single cool file the bins are aggregated to multiples of the bin size inside
   each chromosome. The fraction is taken over all bins and, in a second column, over the bins with a contact. When the
   smallest bin size of the file already reaches the fraction, the map resolution is that bin size or finer.
5. **Coverage per bin**: quantiles over the non-empty bins, the fraction of empty bins, the fraction of bins that the
   filter of `hicCorrectMatrix` (modified z-score of the coverage without the diagonal) would remove with
   `--madThreshold`, and the coverage along each chromosome as a row of coloured cells.
6. **Balancing**: whether the weight column exists, the attributes cooler stores on it (`converged`,
   `ignore_diags`, and so on), the fraction of bins with a NaN weight, and the coefficient of variation of the
   balanced marginals over the bins with a finite weight.
7. **Chromosome pairs**: the observed trans contacts of each pair of chromosomes divided by the expected ones. The
   expectation distributes the trans contacts between the listed chromosomes in proportion to the product of the two
   chromosomes' trans marginals and is normalised to the observed total. Pairs above `--transThreshold` are flagged.
8. **Random ligation** (new in 4.1): random ligation joins fragments independently of their position in the
   nucleus, raises the share of inter-chromosomal contacts and carries no structure. The panel gives
    - the inter-chromosomal share, which warns above the 90th percentile of public libraries of the same protocol;
    - phi, the fraction of contacts without compartment structure, estimated as in `hicCorrectRandomLigation`; it
      warns at 0.3 and fails at 0.5, and below 5M contacts a note says that the estimate is biased upward;
    - the effective contacts (1 - phi) x contacts, the contacts that carry structure;
    - the upper bound of phi, the trans share divided by the probability that a random pair of bins lies on two
      chromosomes;
    - the short-range share (< 20 kb) of the cis contacts, which warns below the 10th percentile of the protocol;
      it is compared only with read-level counts, because a matrix gives distances between bin starts;
    - the share of outward read pairs among the cis pairs, which warns above 40%, and the deviation from equal
      orientations.

   The library statistics stored by `hicBuildMatrix` are used when the matrix carries them. The reference
   percentiles come from a survey of about 4,000 public Hi-C and Micro-C libraries (first 10M read pairs each,
   MAPQ 30). The long-range share of the cis contacts is not part of the panel: it rises with random ligation, so a
   threshold on it favours noisy libraries.
9. **Further checks**: the ratio of the mean coverage per non-empty bin of chromosome X to that of the autosomes,
   whether chromosome Y and chromosome M exist and their share of the coverage. Names are matched with or without the
   prefix `chr`.

A matrix with bins of different sizes (for example restriction fragments) gets the library statistics only.

## Notes

The table has one row per statistic, named in groups (`contacts.*`, `decay.*`, `coverage.*`, `map_resolution.*`,
`balance.*`, `trans.*`, `checks.*`, `qc.*`, `random_ligation.*`), and an empty cell for a statistic that does not exist for a sample.
