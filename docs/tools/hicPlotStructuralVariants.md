# hicPlotStructuralVariants

Figures and a PDF report of structural variants. New in HiCExplorer 4.2 (candidate).

```text
usage: hicPlotStructuralVariants --matrix MATRIX --svs SVS --outFolder OUTFOLDER
                 [--smallVariants SMALLVARIANTS] [--genomeMatrix GENOMEMATRIX]
                 [--sampleName SAMPLENAME] [--maxEvents MAXEVENTS]
                 [--minSupport MINSUPPORT] [--genomeMinSupport N]
                 [--genomeMaxPartners N] [--genomeMaxEvents N]
                 [--excludeRegions BED_OR_NAME [BED_OR_NAME ...]]
                 [--regionsFile REGIONSFILE [REGIONSFILE ...]]
                 [--resources RESOURCES [RESOURCES ...]]
                 [--problemFile PROBLEMFILE [PROBLEMFILE ...]]
                 [--resourceDir RESOURCEDIR] [--regionsMode {restrict,relax}]
                 [--dpi DPI] [--threads THREADS]
                 [--help] [--version]

Draws the structural variants of a sample: one page per event with the contact matrix
around its breakpoints, and genome wide circos, matrix, karyogram and summary pages,
all collected in report.pdf. The table of hicMatrixStructuralVariants is read by column name.

Required arguments:
  --matrix MATRIX, -m MATRIX
                        Balanced mcool (or cool) file. Pixels are read as balanced
                        values.
  --svs SVS             Table of hicMatrixStructuralVariants. Columns are read by name; missing
                        resolution columns and extra columns are tolerated.
  --outFolder OUTFOLDER, -o OUTFOLDER
                        Folder for events/<id>.pdf, genome_circos.pdf,
                        genome_matrix.pdf, karyogram.pdf, summary.pdf, report.pdf and
                        events.tsv.

Optional arguments:
  --smallVariants SMALLVARIANTS
                        Table of small variants (call_small_indels.py) with the
                        columns chrom, pos (or start0), type, length, support and af.
                        Drawn as events of the layer read_only.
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
  --genomeMaxEvents N   Largest number of events drawn on the genome wide pages, by
                        priority: layer both (by q and score, then support),
                        matrix_only (by score, else o/e), read_only (by support).
                        Small variants are always drawn (default: 100).
  --excludeRegions BED_OR_NAME [BED_OR_NAME ...]
                        Regions to hide; events with a breakend inside are hidden from
                        the genome wide pages, get no event page and are flagged in
                        events.tsv. An entry is a BED file or, when no such file exists,
                        a resource name of the manifest ([BUILD:]NAME).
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

hicPlotStructuralVariants draws the output of `hicMatrixStructuralVariants` (`--svs`) on a balanced mcool. The C++ tool selects and orders the events, chooses the resolutions, reads the contact crops through the matrix layer and computes the genome wide data. The figures are drawn with matplotlib by `plot/hicexplorer_plot/hicPlotStructuralVariants.py`, which does no computation beyond the layout.

## Input

- `--svs`: table of `hicMatrixStructuralVariants`, read by column name. Extra columns and missing per-resolution columns are tolerated. Columns used: `id`, `chrom1`, `pos1`, `side1`, `chrom2`, `pos2`, `side2`, `type`, `size`, `support_dedup`, `partners1`, `partners2`, `layer`, `position_precision`, `nearest_read_junction` and `oe_pred_R`, `oe_adj_max_R`, `oe_opp_R`, `z_R`, `rho_R`, `status_R` for every resolution R present. Positions are 0-based. A cis event with `pos1 > pos2` is swapped (with its sides).
- `--smallVariants` (optional): table with a header and the columns `chrom`, `pos` (or `start0`, as written by `call_small_indels.py`), `type`, `length`, `support`, `af`. A small variant is an event of the layer `read_only`; types containing `ITD` or `DUP` are ordered first among the small events.

## Output

| File | Content |
|---|---|
| `events/<id>.pdf` | one page per selected event |
| `genome_circos.pdf` | chromosome arcs with Mb ticks; Bezier chords for interchromosomal and cis events of at least 1 Mb (colour by layer, width by log read support); ticks inside the ring for cis events below 1 Mb, coloured by type; small variants as labelled dots |
| `genome_matrix.pdf` | genome wide balanced matrix at 1 Mb, chromosome borders, circles on interchromosomal and cis events of at least 1 Mb |
| `karyogram.pdf` | one bar per chromosome with a tick per breakpoint (colour by type, height by size class) and the small variants labelled |
| `summary.pdf` | counts by type and size class, one panel per layer |
| `report.pdf` | title page (sample, matrix, version, counts by type, size class and layer), the four genome pages, then the event pages |
| `events.tsv` | page number, id, file, coordinates, type, size, layer, support, source and status of every event; events without a page have page `NA` and the status `above_maxEvents`, `below_minSupport` or `chromosome_not_in_matrix` |

Order of the event pages: layer `matrix_only`, `both`, `read_only`; within a layer interchromosomal events first (by read support), then cis events of at least 1 kb by size descending, then small events (below 1 kb, and the small variant table) with ITDs and duplications first. Pages 1 to 5 are the title, circos, genome matrix, karyogram and summary pages; event pages start at page 6.

Size classes: interchromosomal, below 1 kb, 1 kb to 100 kb, 100 kb to 1 Mb, 1 Mb to 10 Mb, 10 Mb and larger.

## Filter of the genome pages and event pages

The genome wide pages show the layers `both` and `matrix_only` and the `read_only` events with support of at least `--genomeMinSupport` (default 10) and at most `--genomeMaxPartners` partners at either breakend (default 3), without events that have a breakend inside a region of `--excludeRegions`. Event pages follow the same filter unless `--minSupport` is given; at most `--maxEvents` (default 200) pages are written, `matrix_only` and `both` first, then by read support. The caption of every genome page gives the numbers shown and hidden; `events.tsv` has the columns `genome_page` and `flag` (`excluded_region`, `low_confidence`). The pass-through columns `nearby_junctions`, `chain_id`, `haplotype1` and `haplotype2` are shown in the derivative panel when present.

Priority, for the event pages and the genome pages: layer `both` first (by the best `q_<res>` of hicMatrixStructuralVariants, then `score`, then support), then `matrix_only` (by `score`, else the o/e at the finest resolution), then `read_only` by support; missing columns fall back to the next key. The genome pages draw at most `--genomeMaxEvents` (default 100) events, larger markers for higher priority, and always the small variants. Marker colours: vermillion for `both`, black for `read_only`, purple for `matrix_only`. `cpp/scripts/make_exclude_bed_hg19.sh` builds a merged exclusion BED of segmental duplications, satellites and simple repeats from the hg19 repeat annotation.

## Search modes and resources

`--excludeRegions` takes BED files and names of the resource manifest (`hg38:problem_regions`; an entry that is no file is looked up as a resource, regions of either role); every entry is counted by name in the caption. `--regionsFile` and the region resources of `--resources` select the events to draw: with `--regionsMode restrict` (default) only events with a breakend in an interval are drawn, the others get the status `outside_regions` in `events.tsv` and no page; with `--regionsMode relax` all are drawn. The column `in_region` (1 or 0) is added to `events.tsv` only when intervals are given. `--problemFile` and the resources of the role `problem` hide events like `--excludeRegions`, as one file of their own (`problem regions` in the caption). The chromosome names and lengths for the checks are those of `--matrix`; the other options of the resource collection are described in `docs/sv_resources_spec.md`. Without these options the output is unchanged.

## Event page

All matrix panels are 80 x 80 bins of log10 balanced contacts with one colour scale per event (2nd to 99.5th percentile of the two panels); bins that are masked or outside the chromosome are grey. Axes are in Mb.

- Panel A: for interchromosomal events and cis events of at least 2 Mb, the resolution nearest to 25 kb, rows centred on `pos1` of `chrom1` and columns on `pos2` of `chrom2`. For cis events below 2 Mb and for small variants, a diagonal window centred on the event midpoint at the smallest available resolution of at least 5 kb whose window is at least 1.25 times the event size.
- Panel B: the same centres at the resolution nearest to 100 kb.
- The circle (radius 3 bins) is at the pixel of the breakpoint; the dashed rectangle is the predicted quadrant of 10 bins (resolution up to 25 kb) or 5 bins, drawn for events of at least 1 kb.
- Panel C: coordinates, type, size, layer, read support, position precision and, for small variants, length, molecules and allele fraction; below the panels the matrix evidence per resolution.
- Panel D (events of 1 kb and more): summed balanced contacts at the resolution of panel A of the window of 10 (or 5) bins on the kept side of one breakend and on its other side, with every bin of the partner window, against the partner coordinate; once for each breakend. A true junction gives contacts only on the kept side.
- Panel E (events of 1 kb and more): the joined sequence with the direction of each segment, the coordinates, the read support and the pass-through columns.
- Panel D (events below 1 kb): the event on the reference, to scale.

## Notes

`--genomeMatrix` takes a coarse cool file for the genome matrix page. Without it the coarsest resolution of `--matrix` that is at most 1 Mb is aggregated to 1 Mb by the mean of the balanced values of the valid bin pairs times the number of bins aggregated, which keeps the scale of a balanced 1 Mb matrix. Reading the matrix is serialised by the HDF5 library; `--threads` does not change the output. PDF creation dates are left out, so equal input gives equal files.
