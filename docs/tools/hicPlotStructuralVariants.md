# hicPlotStructuralVariants

Figures, an interactive report and complete tables of structural variants and small variants. New in HiCExplorer 4.1.

```text
usage: hicPlotStructuralVariants --matrix MATRIX --svs SVS --outFolder OUTFOLDER
                 [--smallVariants SMALLVARIANTS] [--genomeMatrix GENOMEMATRIX]
                 [--sampleName SAMPLENAME] [--maxEvents MAXEVENTS]
                 [--minSupport MINSUPPORT] [--genomeMinSupport N]
                 [--genomeMaxPartners N] [--genomeMaxEvents N] [--hideLowConfidence]
                 [--maxSmallEvents N] [--smallMinSupport N] [--genomeMaxSmall N]
                 [--genes GTF_OR_BED] [--noHtml]
                 [--itdMinLength N] [--excludeRegions BED_OR_NAME [BED_OR_NAME ...]]
                 [--regionsFile REGIONSFILE [REGIONSFILE ...]]
                 [--resources RESOURCES [RESOURCES ...]]
                 [--problemFile PROBLEMFILE [PROBLEMFILE ...]]
                 [--resourceDir RESOURCEDIR] [--regionsMode {restrict,relax}]
                 [--dpi DPI] [--threads THREADS]
                 [--help] [--version]

Draws the structural variants of a sample: one page per event with the contact matrix
around its breakpoints, and genome wide circos, matrix, karyogram and summary pages,
all collected in report.pdf. The table of hicMatrixStructuralVariants is read by column name.

Three kinds of output are written. report.pdf is an overview and shows a limited
number of events (see --genomeMaxEvents and --genomeMaxSmall). report.html is an
interactive, self-contained page with the complete tables and a genome browser.
events.tsv, events.bedpe, small_variants.tsv and small_variants.vcf hold every event
for further processing.

Required arguments:
  --matrix MATRIX, -m MATRIX
                        Balanced mcool (or cool) file. Pixels are read as balanced
                        values.
  --svs SVS             Table of hicMatrixStructuralVariants. Columns are read by name; missing
                        resolution columns and extra columns are tolerated.
  --outFolder OUTFOLDER, -o OUTFOLDER
                        Folder for events/<id>.pdf, genome_circos.pdf,
                        genome_matrix.pdf, karyogram.pdf, summary.pdf, report.pdf,
                        report.html, events.tsv, events.bedpe, small_variants.tsv and
                        small_variants.vcf.

Optional arguments:
  --smallVariants SMALLVARIANTS
                        Table of small variants (call_small_indels.py) with the
                        columns chrom, pos (or start0), type, length, support and af.
                        Genome wide tables are fine: only rows with at least
                        --smallMinSupport are kept. All of them are listed in
                        small_variants.tsv, small_variants.vcf and report.html; the
                        PDF shows a limited number (--genomeMaxSmall, --maxSmallEvents).
  --genomeMatrix GENOMEMATRIX
                        Cool file for the genome wide matrix page, for example a 1 Mb
                        cool. Default: the coarsest resolution of --matrix <= 1 Mb,
                        aggregated to 1 Mb.
  --sampleName SAMPLENAME
                        Name of the sample, for the title page.
  --maxEvents MAXEVENTS
                        Largest number of event pages, taken in the order of the
                        report (default: 200).
  --minSupport MINSUPPORT
                        Event pages for every event with at least this read support
                        (unique molecules), layers both and matrix_only always. Default:
                        the pages follow the genome page filter.
  --genomeMinSupport N  Genome wide pages (and, by default, event pages) show read_only
                        events with at least this read support (default: 10). Layers
                        both and matrix_only are always included.
  --genomeMaxPartners N
                        Genome wide pages show read_only events with at most this
                        number of partners at either breakend (default: 3).
  --hideLowConfidence   Do not show read_only events whose confidence column (hicFindJunctions
                        --repeatBed) is 'low': repeat junctions without unique anchors.
  --genomeMaxEvents N   Largest number of events drawn on the genome wide pages, by
                        priority: layer both (by q and score, then support),
                        matrix_only (by score, else o/e), read_only (by support)
                        (default: 100).
  --maxSmallEvents N    Largest number of event pages for small variants, a quota of its
                        own: ITD and DUP first, then by support (default: 50).
  --genomeMaxSmall N    Largest number of small variants drawn on the genome wide pages
                        and listed on the title page, in the priority below
                        (default: 40). Event pages follow --maxSmallEvents. Variants on
                        chromosomes that the genome pages do not draw (unplaced contigs,
                        chrM) are only in the tables and rank after all others.
  --smallMinSupport N   Small variants with at least this support are listed in
                        small_variants.tsv, small_variants.vcf and report.html and are
                        candidates for the PDF (default: 10).
  --itdMinLength N      A DUP of at least this length with an allele fraction above 0
                        ranks first among the small variants (default: 15). Then come
                        other variants with AF > 0 by support x AF; AF = 0 or a flag
                        set: last, marked low_confidence.
  --excludeRegions BED_OR_NAME [BED_OR_NAME ...]
                        Regions to hide; events with a breakend inside are hidden from
                        the genome wide pages, get no event page and are flagged in
                        events.tsv. An entry is a BED file or, when no such file exists,
                        a resource name of the manifest ([BUILD:]NAME, see --resources),
                        which counts as a file of its own in the caption.
  --genes GTF_OR_BED    Gene annotation: a GTF (gene records, gz allowed) or a BED6/BED12
                        file. The genes overlapping each breakend or small variant (else
                        the nearest gene within 50 kb, with its distance) are written to the
                        gene columns of the tables, the VCF, the evidence text of the event
                        pages and report.html, which also shows a gene track.
  --noHtml              Do not write report.html.
  --dpi DPI             Resolution of the raster parts of the figures (default: 200).
  --threads THREADS, -t THREADS
                        Accepted for compatibility; the output does not depend on it
                        (default: 4).
  --help, -h            show this help message and exit
  --version             show program's version number and exit

The figures are drawn with matplotlib, which needs a Python interpreter with
matplotlib (HICX_PLOT_PYTHON selects it). The option --plotData FILE (new in
HiCExplorer 4) writes the data of the figures as JSON to FILE instead of drawing
them.
```

hicPlotStructuralVariants draws the output of `hicMatrixStructuralVariants` (`--svs`) on a balanced mcool. The C++ tool selects and orders the events, chooses the resolutions, reads the contact crops through the matrix layer and computes the genome wide data. The figures are drawn with matplotlib by `plot/hicexplorer_plot/hicPlotStructuralVariants.py`, which does no computation beyond the layout. The tables, the VCF, the BEDPE file and the HTML page are written by the C++ tool.

## Three kinds of output

| Kind | Files | Purpose |
|---|---|---|
| Overview | `report.pdf`, `events/<id>.pdf`, `genome_circos.pdf`, `genome_matrix.pdf`, `karyogram.pdf`, `summary.pdf` | A short report to read. It shows at most `--genomeMaxEvents` structural events and `--genomeMaxSmall` small variants on the genome pages, one page for each of at most `--maxEvents` structural events and `--maxSmallEvents` small variants, and states on the title page how many events the input holds and where the complete list is. |
| Interactive | `report.html` (not written with `--noHtml`) | One file for a browser, opened from disk. It holds every event, a searchable and sortable table of each kind, and a genome browser. |
| Complete tables | `events.tsv`, `events.bedpe`, `small_variants.tsv`, `small_variants.vcf` | Every event, for further processing and for IGV. |

A genome wide table of small variants has millions of rows. Only rows with at least `--smallMinSupport` molecules (default 10) are kept, and the small variant table is read line by line, so memory does not grow with the size of the input. The title page states the number of small variants in the input, how many have the required support, how many are shown, and that the complete list is in `small_variants.tsv` and `report.html`. The same line is given for the structural events.

## Input

- `--svs`: table of `hicMatrixStructuralVariants`, read by column name. Extra columns and missing per-resolution columns are tolerated. Columns used: `id`, `chrom1`, `pos1`, `side1`, `chrom2`, `pos2`, `side2`, `type`, `size`, `support_dedup`, `partners1`, `partners2`, `layer`, `position_precision`, `nearest_read_junction`, `score`, `q_R`, `confidence` and `oe_pred_R`, `oe_adj_max_R`, `oe_opp_R`, `z_R`, `rho_R`, `status_R` for every resolution R present. Positions are 0-based. A cis event with `pos1 > pos2` is swapped (with its sides).
- `--smallVariants` (optional): table with a header and the columns `chrom`, `pos` (or `start0`, as written by `hicFindSmallVariants`), `type`, `length`, `support`, `af`; the columns `flag` and `ins_seq` are used when present and every other column is carried into `small_variants.tsv`. The position is 0-based. A small variant is an event of the layer `read_only`.
- `--genes` (optional): a GTF or GTF.gz (records of the feature `gene`, named by `gene_name`, else `gene_id`) or a BED6 or BED12 file (name in the fourth column). Chromosome names are matched with and without the prefix `chr`.
- `--excludeRegions`: BED files or names of resources of the manifest (see Search modes and resources); an event with a breakend inside a region is excluded from the genome pages and gets no event page, but stays in every table.

## Priority of the small variants

The rank of a small variant is its place in the priority used for the genome pages and the event pages. Tier `itd_like` first: a DUP (or ITD) of at least `--itdMinLength` bases (default 15) with an allele fraction above 0 and no flag, by support. Then tier `af_positive`: other variants with an allele fraction above 0, by support times allele fraction. Then tier `low_confidence`: an allele fraction of 0 or a flag set, by support. Variants inside an excluded region come after all others, and so do variants on chromosomes that the genome pages do not draw (unplaced contigs and chrM, which are not in the set chr1 to chr22, X, Y); both kinds keep their rank order among themselves. The first `--genomeMaxSmall` variants that are not excluded and on a drawn chromosome are shown on the genome pages and in the table of the title page. The pages of the event quota `--maxSmallEvents` are taken from the same list. Both limits are independent.

## Output files

| File | Content |
|---|---|
| `events/<id>.pdf` | one page per selected event |
| `genome_circos.pdf` | chromosome arcs with Mb ticks; Bezier chords for interchromosomal and cis events of at least 1 Mb (colour by layer, width by log read support); ticks inside the ring for cis events below 1 Mb, coloured by type; small variants as labelled dots |
| `genome_matrix.pdf` | genome wide balanced matrix at 1 Mb, chromosome borders, circles on interchromosomal and cis events of at least 1 Mb |
| `karyogram.pdf` | one bar per chromosome with a tick per breakpoint (colour by type, height by size class) and the small variants labelled |
| `summary.pdf` | counts by type and size class, one panel per layer |
| `report.pdf` | title page (sample, matrix, version, the numbers of events in the input, shown and listed in the complete files, counts by type, size class and layer, the first small variants), the four genome pages, then the event pages |
| `report.html` | the interactive report, described below |
| `events.tsv` | all structural events of the input and the small variants that are drawn (see below) |
| `events.bedpe` | all structural events as BEDPE |
| `small_variants.tsv` | all small variants with at least `--smallMinSupport` molecules |
| `small_variants.vcf` | the same small variants as VCF 4.3 |

Order of the event pages: layer `matrix_only`, `both`, `read_only`; within a layer interchromosomal events first (by read support), then cis events of at least 1 kb by size descending, then small events (below 1 kb, and the small variant table) with ITDs and duplications first. Pages 1 to 5 are the title, circos, genome matrix, karyogram and summary pages; event pages start at page 6.

Size classes: interchromosomal, below 1 kb, 1 kb to 100 kb, 100 kb to 1 Mb, 1 Mb to 10 Mb, 10 Mb and larger.

### events.tsv

One row for every structural event of `--svs` (events of a layer `matrix_secondary` or `matrix_subtelomeric` are not events and are left out), also those on a chromosome that is not in the matrix, and one row for every small variant that has an event page or a place on the genome pages (`source` is `small`). The complete list of small variants is `small_variants.tsv`. Missing values are `NA`, except in `gene` columns and in `event_page` and `hidden_reason`, which use `.`. Rows are in the order of the report (pages first). The first 17 columns keep their order from earlier versions.

| Column | Meaning |
|---|---|
| `page` | page number in `report.pdf` of the event page, `NA` without a page |
| `id` | identifier of the event; taken from the table, else generated from the coordinates; unique in the file |
| `file` | `events/<name>.pdf` of the event page, `NA` without a page |
| `chrom1`, `pos1`, `side1` | first breakend: chromosome, 0-based position, side `L` or `R` of the retained sequence (`?` unknown) |
| `chrom2`, `pos2`, `side2` | second breakend; for a small variant the end of the event |
| `type` | type from the input (`deletion-like`, `INS`, ...) |
| `size` | size in bp, `NA` for interchromosomal events |
| `layer` | `matrix_only`, `both` or `read_only` |
| `support` | supporting unique molecules, `NA` for matrix only events |
| `source` | `sv` or `small` |
| `status` | `page`, `above_maxEvents`, `above_maxSmallEvents`, `below_filter`, `excluded_region` or `chromosome_not_in_matrix` |
| `genome_page` | `yes` when the event passes the filters of the genome pages (support, partners, low confidence, excluded regions, drawable chromosome); the limits `--genomeMaxEvents` and `--genomeMaxSmall` are not applied |
| `flag` | `excluded_region`, `low_confidence` or `NA` |
| `size_class` | one of the size classes above |
| `partners1`, `partners2` | number of partners at each breakend (read junctions) |
| `score`, `q_best`, `oe_finest` | `score` and the smallest `q_<resolution>` of `hicMatrixStructuralVariants`, and the observed over expected value at the finest resolution |
| `precision` | `position_precision` of the input |
| `low_confidence` | `yes` when the confidence column of the input is `low` |
| `gene` | genes at the two breakends joined by `;`, `.` without a gene |
| `gene1`, `gene_distance1`, `gene2`, `gene_distance2` | per breakend the genes overlapping the position (up to four, comma separated), else the nearest gene within 50 kb, and the distance: 0 for an overlap, else bp; `.` without a gene or without `--genes` |
| `shown_genome` | `yes` when the event is drawn on the genome pages of the PDF |
| `event_page` | page number of the event page, `.` without a page |
| `hidden_reason` | `.` when shown, else `excluded_region`, `low_confidence`, `below_genomeMinSupport`, `above_genomeMaxPartners`, `above_genomeMaxEvents`, `above_genomeMaxSmall`, `non_canonical_chromosome` or `chromosome_not_in_matrix` |

### small_variants.tsv

One row for every small variant with at least `--smallMinSupport` molecules (or without a support value), in the order of the rank. Rows on a chromosome that is not in the matrix come last with rank `NA`.

| Column | Meaning |
|---|---|
| `rank` | position in the priority described above, 1 first |
| `tier` | `itd_like`, `af_positive` or `low_confidence` |
| input columns | all columns of `--smallVariants` in their order, unchanged (for `hicFindSmallVariants`: `chrom`, `start0`, `type`, `length`, `ins_seq`, `support`, `cigar_reads`, `clip_reads`, `ref_reads`, `af`, `flag`) |
| `shown_genome` | `yes` when the variant is drawn on the genome pages |
| `event_page` | page number of its event page, `.` without one |
| `hidden_reason` | `.` when shown, else `excluded_region`, `above_genomeMaxSmall`, `non_canonical_chromosome` or `chromosome_not_in_matrix` |
| `gene`, `gene_distance` | genes overlapping the variant (up to four, comma separated), else the nearest gene within 50 kb, and the distance (0 for an overlap); `.` without a gene or without `--genes` |

### events.bedpe

Standard BEDPE with a header line that starts with `#`. Columns 1 to 6 are `chrom1 start1 end1 chrom2 start2 end2` with 0-based starts and one base for each breakend. Column 7 `name` is the id, column 8 `score` the support (0 for matrix only events, which have none; IGV needs a number), columns 9 and 10 `strand1` and `strand2` are `+` for the side `L` and `-` for the side `R` of the retained sequence (`.` unknown). The named columns after them are `type`, `size`, `layer`, `support`, `partners1`, `partners2`, `gene`, `shown_genome`, `event_page` and `hidden_reason`, with the meaning of `events.tsv`. All structural events are listed, sorted by the chromosome order of the matrix and `pos1`.

### small_variants.vcf

VCF 4.3, sorted by the chromosome order of the matrix and position. The header has `##source=hicPlotStructuralVariants <version>` and a `##contig` line for every chromosome of the matrix with its length. Positions are 1-based (the input start plus 1), the reference base is `N` because no reference sequence is read, QUAL is `.`. The ALT allele is symbolic: `<DEL>`, `<DUP>`, `<INV>` or `<INS>` by the type of the input (an ITD is a `<DUP>`); variants of another type are not written. FILTER is `PASS`, `LowConf` (allele fraction 0 or flagged) or `ExcludedRegion`.

| INFO field | Meaning |
|---|---|
| `SVTYPE` | `DEL`, `DUP`, `INV` or `INS` |
| `SVLEN` | length in bp, negative for a deletion |
| `END` | 1-based end; equal to the position for an insertion |
| `SUPPORT` | supporting molecules |
| `AF` | allele fraction |
| `RANK` | rank in the priority |
| `TIER` | `itd_like`, `af_positive` or `low_confidence` |
| `GENE`, `GENEDIST` | genes and the distance as in `small_variants.tsv`; only with `--genes` and a gene |
| `CALLERFLAG` | the `flag` column of the input |
| `INSSEQ` | the inserted sequence of the input |

The file loads in IGV and `bcftools view` reads it.

## report.html

One file with its style and script inside; it makes no network request and works when opened from disk in a current Chrome or Firefox. The data are embedded as one JSON element in compact form (column arrays, integer coordinates, short type codes, positions as differences); a genome wide report with 200,000 small variants, 100,000 structural events and the genes of GENCODE is about 21 MB.

- Overview: sample, matrix, input files, tool version, the numbers of events in the input, shown and listed, and the counts by type, size class and layer of the title page of the PDF, and of all structural events by type and layer.
- Tables: one for the structural events and one for the small variants, with only the visible rows in the document, so that 200,000 rows scroll without delay. Click a column header to sort. Search takes a gene name, an id, a chromosome, a type or a coordinate (`chr13:28,608,260` or `chr13:28,600,000-28,620,000`). Filters: type, layer, chromosome, minimum length, minimum support, minimum allele fraction, "hide excluded and low confidence", and "only events shown in the PDF". The button below the filters downloads the rows that are currently listed as a TSV file. Each row that has an event page links to it (`page N` opens `report.pdf` at the page when both files are in the same folder).
- Genome browser: a canvas with the whole genome (chromosomes side by side); a click on a chromosome opens it. The mouse wheel zooms around the pointer down to 40 bp, dragging pans, and the locus box takes `chr13:28,600,000-28,620,000` or a gene name. Tracks: genes (strand arrows, names when there is room, a density plot when too many genes are in view); structural events (breakend ticks, arcs for intrachromosomal events, diamonds with the partner coordinate for breakends whose partner lies outside the view, a density plot for many breakends); small variants (ticks coloured by type, height by the logarithm of the support, width by length; a density plot when too many variants are in view, with markers on those shown in the PDF). A click on a feature shows its details and marks its row in the table; a click on a row moves the browser to the locus. Events that are not in the PDF are drawn pale; the box "show events not in the PDF" hides them.
- Colours: Okabe and Ito palette (deletion vermillion, duplication blue, insertion green, inversion purple, interchromosomal orange, other grey).

Coordinates in the tables, the locus box and the details are 0-based starts as in the input tables.

## Filter of the genome pages and event pages

The genome wide pages show the layers `both` and `matrix_only` and the `read_only` events with support of at least `--genomeMinSupport` (default 10) and at most `--genomeMaxPartners` partners at either breakend (default 3), without events that have a breakend inside a region of `--excludeRegions`. Event pages follow the same filter unless `--minSupport` is given; at most `--maxEvents` (default 200) pages are written, `matrix_only` and `both` first, then by read support. The caption of every genome page gives the numbers shown and hidden; `events.tsv` has the columns `genome_page`, `shown_genome`, `flag` and `hidden_reason`. The pass-through columns `nearby_junctions`, `chain_id`, `haplotype1` and `haplotype2` are shown in the derivative panel when present.

Priority, for the event pages and the genome pages: layer `both` first (by the best `q_<res>` of hicMatrixStructuralVariants, then `score`, then support), then `matrix_only` (by `score`, else the o/e at the finest resolution), then `read_only` by support; missing columns fall back to the next key. The genome pages draw at most `--genomeMaxEvents` (default 100) structural events, larger markers for higher priority, and at most `--genomeMaxSmall` (default 40) small variants. Marker colours: vermillion for `both`, black for `read_only`, purple for `matrix_only`. `cpp/scripts/make_exclude_bed_hg19.sh` builds a merged exclusion BED of segmental duplications, satellites and simple repeats from the hg19 repeat annotation.

## Search modes and resources

`--excludeRegions` takes BED files and names of the resource manifest (`hg38:problem_regions`; an entry that is no file is looked up as a resource, regions of either role); every entry is counted by name in the caption. `--regionsFile` and the region resources of `--resources` select the events to draw: with `--regionsMode restrict` (default) only events with a breakend in an interval are drawn, the others get the status `outside_regions` in `events.tsv` and no page; with `--regionsMode relax` all are drawn. The column `in_region` (1 or 0) is added to `events.tsv` only when intervals are given. `--problemFile` and the resources of the role `problem` hide events like `--excludeRegions`, as one file of their own (`problem regions` in the caption). The chromosome names and lengths for the checks are those of `--matrix`; the other options of the resource collection are described in `docs/sv_resources_spec.md`. Without these options the output is unchanged.

## Event page

All matrix panels are 80 x 80 bins of log10 balanced contacts with one colour scale per event (2nd to 99.5th percentile of the two panels); bins that are masked or outside the chromosome are grey. Axes are in Mb.

- Panel A: for interchromosomal events and cis events of at least 2 Mb, the resolution nearest to 25 kb, rows centred on `pos1` of `chrom1` and columns on `pos2` of `chrom2`. For cis events below 2 Mb and for small variants, a diagonal window centred on the event midpoint at the smallest available resolution of at least 5 kb whose window is at least 1.25 times the event size.
- Panel B: the same centres at the resolution nearest to 100 kb.
- The circle (radius 3 bins) is at the pixel of the breakpoint; the dashed rectangle is the predicted quadrant of 10 bins (resolution up to 25 kb) or 5 bins, drawn for events of at least 1 kb.
- Panel C: coordinates, type, size, layer, read support, position precision, with `--genes` the genes at the breakends (the nearest gene within 50 kb with its distance when none overlaps) and, for small variants, length, molecules and allele fraction; below the panels the matrix evidence per resolution.
- Panel D (events of 1 kb and more): summed balanced contacts at the resolution of panel A of the window of 10 (or 5) bins on the kept side of one breakend and on its other side, with every bin of the partner window, against the partner coordinate; once for each breakend. A true junction gives contacts only on the kept side.
- Panel E (events of 1 kb and more): the joined sequence with the direction of each segment, the coordinates, the read support and the pass-through columns.
- Panel D (events below 1 kb): the event on the reference, to scale.

## Notes

`--genomeMatrix` takes a coarse cool file for the genome matrix page. Without it the coarsest resolution of `--matrix` that is at most 1 Mb is aggregated to 1 Mb by the mean of the balanced values of the valid bin pairs times the number of bins aggregated, which keeps the scale of a balanced 1 Mb matrix. Reading the matrix is serialised by the HDF5 library; `--threads` does not change the output. PDF creation dates are left out, so equal input gives equal files.

## Version string

The title page and the header of `report.html` print `hicPlotStructuralVariants` followed by `hicx::kVersion`. CMake writes it into `hicx/version.hpp` at configure time from `hicexplorer/_version.py` (`core/CMakeLists.txt`, the variable `HICX_PYTHON_VERSION`), so the C++ tools report what the Python package reports. The value changes with `__version__` in `hicexplorer/_version.py` and a new CMake configure of the build directory.

## Usage examples

The example uses the synthetic generator `sv_fixture_gen` of the test suite, which writes balanced cool files with a few inserted rearrangements. The table of structural variants comes from `hicMatrixStructuralVariants`.

```bash
sv_fixture_gen ev events 7
hicMatrixStructuralVariants -m ev.50000.cool ev.250000.cool -o svs.tsv
hicPlotStructuralVariants --matrix ev.50000.cool --svs svs.tsv --outFolder plot_out --sampleName example
```

The folder `plot_out` holds the three kinds of output of this tool:

```text
report.pdf   summary.pdf   genome_circos.pdf   genome_matrix.pdf   karyogram.pdf   events/
report.html
events.tsv   events.bedpe
```

Open `report.html` in a browser. It is one file without network access. It has a sortable table of every event, a genome browser, and the evidence text of each event. The PDF report shows at most `--genomeMaxEvents` events, while the tables and the HTML page list all of them.

**Leave the HTML page out.**

```bash
hicPlotStructuralVariants --matrix ev.50000.cool --svs svs.tsv --outFolder plot_out --noHtml
```

**Add small variants and genes.** `--smallVariants` takes the table of `hicFindSmallVariants`. `--genes` takes a GTF or BED file. The folder then also holds `small_variants.tsv` and `small_variants.vcf`. The gene columns of the tables are filled.

```bash
hicPlotStructuralVariants --matrix sample.mcool --svs svs.tsv --smallVariants small.tsv \
    --genes genes.gtf --outFolder plot_out --sampleName sample
```

Matplotlib prints warnings on the synthetic matrix, because its chromosomes are short. The warnings do not affect the output.
