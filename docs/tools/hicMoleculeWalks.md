# hicMoleculeWalks

Reconstructs the multi-fragment walk of every ligation molecule from Hi-C read pairs, long reads or Pore-C fragment tables, and calls genomic junctions and their contacts from the walks. New in HiCExplorer 4.1.

```text
usage: hicMoleculeWalks (--hic MATE1 MATE2 | --bam BAM | --poreCTable TABLE [TABLE ...])
                        --outFilePrefix OUTFILEPREFIX
                        [--reference REFERENCE]
                        [--enzyme {arima,arima4,mboi,dpnii,nlaiii,hindiii,none}]
                        [--readMotif] [--minMapq MINMAPQ] [--minLength MINLENGTH]
                        [--minEvent MINEVENT] [--maxGap MAXGAP]
                        [--siteTolerance SITETOLERANCE]
                        [--clusterDistance CLUSTERDISTANCE]
                        [--minSupport MINSUPPORT] [--resolution RESOLUTION]
                        [--outWalks OUTWALKS] [--maxUnplacedSeq MAXUNPLACEDSEQ]
                        [--maxMolecules MAXMOLECULES] [--batchSize BATCHSIZE]
                        [--regionMinSupport REGIONMINSUPPORT]
                        [--library LIBRARY [LIBRARY ...]] [--libraryKmer LIBRARYKMER]
                        [--libraryMinHits LIBRARYMINHITS]
                        [--libraryMinLength LIBRARYMINLENGTH]
                        [--regionsFile REGIONSFILE [REGIONSFILE ...]]
                        [--resources RESOURCES [RESOURCES ...]]
                        [--problemFile PROBLEMFILE [PROBLEMFILE ...]]
                        [--resourceDir RESOURCEDIR] [--regionsMode {restrict,relax}]
                        [--species SPECIES] [--classify CLASSIFY [CLASSIFY ...]]
                        [--threads THREADS]
                        [--help] [--version]
```

A ligation molecule can join more than two fragments. Its walk is the ordered list of aligned segments. For a Hi-C pair the walk holds the pieces of read 1 in read order, then the pieces of read 2 in reverse order with the strand flipped, because read 2 is sequenced from the other end of the molecule. For a long read or a Pore-C read the walk holds the pieces of the read. Consecutive segments are joined by an edge. The method is that of `caller/molecule_walks.py` of the Hi-C discarded reads work; `hicMoleculeWalks` writes the same four files as that prototype.

The contact matrix of the same walks, with the molecules stored next to it, is built by [hicBuildMatrixPoreC](hicBuildMatrixPoreC.md), which reads its input and applies its filters through the same code.

## Method

**Segments.** The segments of a read are its primary alignment and the hits of its `SA` tag, in the orientation of the read as it was sequenced. Segments with a mapping quality below `--minMapq` or an aligned length below `--minLength` are dropped. Segments that continue each other in the reference (same chromosome and strand, less than `--minEvent` bases apart in the direction of the walk) are merged, because an indel broke the alignment. For a Pore-C table the segments are the rows of one read name, ordered by `read_start`.

**Edges.** The edge between two consecutive segments is one of

| Symbol | Meaning |
|---|---|
| `~` | Ligation. The reference has a restriction site within `--siteTolerance` bases of both segment ends. For short reads (`--hic`, or `--readMotif`) a ligation motif of the enzyme at the split point in the read is a ligation as well. For a Pore-C table the distances of the fragment ends to the nearest restriction site (`LvdF_pdist`, `RvdF_pdist`) decide. |
| `=` | Genomic. The segments are contiguous on the read (gap or overlap of at most `--maxGap` bases) and the edge is not a ligation. These edges are the candidate rearrangement junctions. |
| `\|` | Mate gap, the unsequenced middle of a Hi-C pair. When the last segment of read 1 and the first segment of the flipped read 2 are one locus (same chromosome and strand, overlapping or less than `--minEvent` bases apart) they are joined into one segment and the mate gap disappears. |
| `.` | Read gap. The segments are separated by unaligned read sequence of more than `--maxGap` bases. |
| `*` | Library. An edge to or from a node of a sequence library (`--library`), see below. |
| `^` | Fold-back. The next segment overlaps the previous one on the opposite strand, the inverted duplicate chimera of nanopore reads or a hairpin. It is not a junction. |

The ligation motifs and restriction sites per enzyme are those of [hicFindJunctions](hicFindJunctions.md).

**Junctions.** A genomic edge whose two breakends are on one chromosome closer than `--minEvent` bases is trivial and ignored. The others give a junction between the leaving breakend of the first segment and the entering breakend of the second (side convention of `hicFindJunctions`). Junctions with the same chromosomes and sides are clustered by single linkage: nanopore breakends scatter by more than a fixed tolerance around the true junction, so a junction joins a cluster when its first position is at most `--clusterDistance` bases beyond the last member added and its second position lies within `--clusterDistance` bases of the range of the members. The reported positions are the most frequent ones. The support of a call is the number of distinct molecules, counted by the outer ends of the whole walk, so that PCR duplicates count once. Calls with fewer than `--minSupport` molecules are dropped.

**Contacts and pairs.** For every called junction the other segments of its molecules are binned at `--resolution` and counted. Segments before the junction in the walk count for side A, the segments after it for side B; these are the contacts of the rearranged allele. Two called junctions on one molecule form a pair, reported with the number of molecules and the median number of segments and the median span in bases between them.

## Search modes and resources

The default run is unchanged by the options of this section (the specification is `docs/sv_resources_spec.md`).

**Intervals.** The input is always read completely, because the mates of a molecule are far apart and the file is not sorted. With `--regionsMode restrict` (the default with intervals) only the walks with a segment that overlaps an interval are kept: they are written to the walks file and give the junctions, contacts and pairs; the other molecules are counted as `molecules_outside_regions`. With `relax` all walks are kept, the walks file and the junction table get the column `in_region` (1 when a segment of the walk, or a breakend of the junction, lies in an interval), and `--regionMinSupport N` lowers `--minSupport` to the smaller of the two for a junction with a breakend in an interval. Problem regions (`--problemFile`, resources of the role `problem`) only add the column `in_problem_region`. `--minEvent` is not changed by the intervals. For a Pore-C table the names and lengths of the chromosomes come from the index of `--reference`.

**Sequence library.** For BAM input (`--hic`, `--bam`), `--library FASTA` (header fields `class=`, `use=`, `species=`, `source=` as in [hicFindInsertions](hicFindInsertions.md)), the sequence resources of `--resources` and the records of `--classify` form a library. A piece of a read that is not aligned (before the first segment, between two segments, after the last one; at least `--libraryMinLength` and more than `--maxGap` bases) and shares at least `--libraryMinHits` k-mers (`--libraryKmer`, default 25) with a record becomes a node of the walk, written `record:start-end:strand` with the coordinates on the record, and joined to its neighbours by `*`. An unmapped mate that matches a record is a node as well. The walks file gets the column `library_class`: the classes of the nodes of the walk (`other` for a record without class), `.` without a node. The loci, junctions, contacts and pairs are computed from the walk without the library nodes, so they are those of a run without a library; the counters get `edge*` and `library_nodes`. A walk of library nodes only is not reported.

## Input

Exactly one of

| Flag | Meaning |
|---|---|
| `--hic MATE1 MATE2` | BAM files of the two mates in the same read order (aligner output, not sorted), with `SA` tags. Pairs in which both mates are unmapped are skipped. The tool stops when the read names of the two files differ. |
| `--bam BAM` | BAM file of long reads or Pore-C reads with `SA` tags, in any order. Every primary mapped record is one molecule. |
| `--poreCTable TABLE [TABLE ...]` | HiPore-C fragment tables (csv, plain or gzip) with the columns `read_name`, `read_start`, `read_end`, `strand`, `chrom`, `start`, `end`, `MapQual` and, for the ligation test, `LvdF_pdist` and `RvdF_pdist`. Rows of one read must follow each other. A table without the two distance columns needs `--reference` and an enzyme other than `none`; the distance is then 0 where the reference has a restriction site within `--siteTolerance` bases of the fragment end and `--siteTolerance` + 1 otherwise. |

## Output

With `--outFilePrefix PREFIX` the tool writes four files, and the [walk table](#walk-table) with `--outWalks`.

`PREFIX.walks.tsv.gz` has one line per molecule with a segment: `molecule`, `n_loci` (number of distinct loci, segments within 1000 bases on one chromosome are one locus), and `walk`, the segments as `chrom:start-end:strand` joined by the edge symbols. With a library the column `library_class` follows, with intervals `in_region`, with problem regions `in_problem_region`.

`PREFIX.junctions.tsv` starts with a line that lists the counts of molecules and edges and the number of molecules per number of loci (`loci_per_molecule`, 10 stands for ten or more). Then one line per called junction, by decreasing support, with the columns of [hicFindJunctions](hicFindJunctions.md) (`gap` is always 0) and `id` (J1, J2, ...) and `multiway`, the number of molecules with three or more loci that support the junction.

`PREFIX.junction_contacts.tsv` has the columns `id`, `side` (A or B), `chrom`, `bin_start` and `segments`.

`PREFIX.junction_pairs.tsv` has the columns `id1`, `id2`, `molecules`, `median_segments_between` and `median_bp_between`.

The summary of the counts is printed on standard output. The content of the four files does not depend on `--threads` or `--batchSize`. The walks file is written as one gzip member per batch of molecules, compressed by the thread that made the batch, so its bytes depend on `--batchSize` but not on `--threads`.

## Walk table

`--outWalks FILE` writes the walks of all molecules as one table, the format `hicexplorer-walks` version 1 read by `hicFindInsertions --walks`, `hicAllocateMultimappers --walks` and `hicChainStructuralVariants --junctionPairs`. The walks file above keeps only the unique segments. The table keeps in addition

* **multi** segments, aligned pieces with a mapping quality below `--minMapq`, which the walk drops, with the alternative placements of their record (`XA` tag) in `alt`, and
* **unplaced** segments, read stretches of at least `--minLength` bases without alignment (also at the ends of a read, and a whole unmapped mate), with their bases in `seq`.

The first line is `#format=hicexplorer-walks version=1 source=<hic|bam|porec> enzyme=<name> minMapq=<int>`, the second line holds the column names after a `#`. Rows of one molecule are consecutive and in walk order (for a Hi-C pair: mate 1 in read order, then mate 2 reversed with the strand flipped). Molecules are in input order and the table does not depend on `--threads` or `--batchSize`. With `--library` the table describes the genomic walk, the walk without the nodes of the library that is counted and called, so that the table is the same with and without a library.

| # | Column | Meaning |
|---|---|---|
| 1 | `molecule_id` | 0-based running number of the molecule |
| 2 | `read_name` | read (pair) name |
| 3 | `seg_index` | 0-based position in the walk |
| 4 | `part` | `m1`, `m2` (mates of a Hi-C pair) or `read` |
| 5 | `status` | `unique` (MAPQ >= `--minMapq`), `multi` (aligned, MAPQ below) or `unplaced` |
| 6-8 | `chrom`, `start`, `end` | 0-based half-open reference interval; `.`, `-1`, `-1` for unplaced |
| 9 | `strand` | strand in walk orientation (`.` for unplaced) |
| 10-11 | `query_start`, `query_end` | interval on the read or mate as sequenced |
| 12 | `mapq` | mapping quality, `-1` for unplaced |
| 13 | `alt` | `XA` text of the record (`chr,+pos,CIGAR,NM;...`, 1-based positions), `.` when none. For a piece from the `SA` tag the `XA` of its supplementary record. |
| 14 | `edge_next` | edge to the next segment (`~ = \| . ^`), `-` for the last segment |
| 15 | `junction_next` | id of the called junction (as in `PREFIX.junctions.tsv`) on that edge, `.` otherwise |
| 16 | `seq` | bases of an unplaced stretch in walk orientation, `.` otherwise or when longer than `--maxUnplacedSeq` |

The edges between unique segments are those of the walk, and so are the junction ids; the number of rows with a junction id equals `support_reads` of that junction. An edge to or from a multi or unplaced segment is `=` when the two are contiguous on the read (gap or overlap of at most `--maxGap`) and `.` otherwise, never with a junction. The unique pieces of one merged walk segment (pieces that continue each other in the reference, for example the two sides of an insertion, or the overlapping last piece of mate 1 and first piece of mate 2) are separate rows, joined by `=` or `.` (`\|` between the mates) without junction, so that an inserted read stretch between them is visible as an unplaced row. A Pore-C table has no read sequence: `seq` is `.`, and unplaced rows are the gaps between two fragments on the read (read length unknown, no leading or trailing rows). When the primary record of a read is hard clipped, its unplaced rows have `seq` `.`.

## Required arguments

| Flag | Meaning |
|---|---|
| `--outFilePrefix PREFIX, -o PREFIX` | Prefix of the output files. |

## Optional arguments

| Flag | Meaning |
|---|---|
| `--reference REFERENCE, -r REFERENCE` | Indexed reference FASTA for the restriction site tests. Without it only the read motif (and for tables the distance columns) can detect a ligation. |
| `--enzyme` | `arima`, `mboi`, `dpnii`, `nlaiii`, `hindiii` or `none`. (Default: arima). |
| `--assay {hic,microc}` | `microc`: a split is a genomic edge only when it matches a genomic junction of `--junctions`, otherwise a ligation. Needs `--junctions`; BAM input only. (Default: hic). |
| `--junctions TSV` | (`microc`) Table of `hicFindJunctions --assay microc`. |
| `--regionsFile BED [BED ...]` | Intervals (0-based, half open, chromosome names of the header; names and lengths are checked, a wrong naming or genome build is an error). |
| `--resources SPEC [SPEC ...]` | Resources of the manifest (`[BUILD:]NAME[,NAME ...]`); region resources act as `--regionsFile`. |
| `--problemFile BED [BED ...]` | Problem regions (low mappability, duplications, blacklists), flagged, not a search space. Region resources of the role `problem` act the same way. |
| `--resourceDir DIR` | Folder with `manifest.tsv` (default: `HICX_SV_RESOURCES`, else the installed data). |
| `--regionsMode {restrict,relax}` | `restrict` (default): only walks with a segment in an interval are kept. `relax`: all walks are kept and flagged. |
| `--regionMinSupport N` | With intervals a junction with a breakend in an interval needs the smaller of `--minSupport` and N molecules (default 0: no change). |
| `--species SPECIES` | Species of the sample (default: from the genome build). |
| `--library FASTA [FASTA ...]` | Sequence library for walk nodes (BAM input). |
| `--libraryKmer N` | Odd k-mer size of the library search. (Default: 25). |
| `--libraryMinHits N` | k-mers a piece must share with a record. (Default: 3). |
| `--libraryMinLength N` | Shortest unaligned piece that is searched. (Default: 30). |
| `--classify SET [SET ...]` | Sequence resources or FASTA files whose records are searched and label the nodes. |
| `--readMotif` | Also call ligations from the motif in the read (long reads; always on for `--hic`). |
| `--minMapq MINMAPQ` | Minimum mapping quality of a segment. (Default: 20). |
| `--minLength MINLENGTH` | Minimum aligned length on the read of a segment. (Default: 20). |
| `--minEvent MINEVENT` | Segments closer than this in the reference are merged, genomic edges with closer breakends are trivial. (Default: 50). |
| `--maxGap MAXGAP` | Largest gap or overlap on the read of one edge. (Default: 30). |
| `--siteTolerance SITETOLERANCE` | Distance of a segment end to a restriction site for a ligation. (Default: 20). |
| `--clusterDistance CLUSTERDISTANCE` | Chaining distance of the breakends of genomic edges. (Default: 20). |
| `--minSupport MINSUPPORT` | Minimum number of distinct molecules of a called junction. (Default: 2). |
| `--resolution RESOLUTION` | Bin size of the junction contacts. (Default: 10000). |
| `--outWalks OUTWALKS` | Also write the full [walk table](#walk-table) (one row per segment, including the multimapping segments and the unplaced read stretches that the walk drops). gzip when the name ends in `.gz`. All other outputs are byte-identical with and without it. |
| `--maxUnplacedSeq MAXUNPLACEDSEQ` | Longest unplaced stretch written with its bases to the walk table; longer stretches are written with `.`. (Default: 10000). |
| `--maxMolecules MAXMOLECULES` | Stop after this many molecules; 0 reads all. (Default: 0). |
| `--batchSize BATCHSIZE` | Molecules per task and per gzip member of the walks file. The content of the output does not depend on it. (Default: 2000). |
| `--threads THREADS, -t THREADS` | Number of threads. (Default: 4). |

## Micro-C and Omni-C (`--assay microc`)

Micro-C and Omni-C have no ligation motif and no restriction site, so the ligation tests above cannot call a ligation. With `--assay microc` (BAM input; `--enzyme` and `--readMotif` are ignored) every contiguous split is a ligation (`~`) unless it matches a junction that `hicFindJunctions --assay microc` called as genomic: `--junctions` is the table of that tool (rows with `assay_class` `genomic`; all rows when the column is absent), and an edge matches when both of its breakends lie within `--clusterDistance` bases of the breakends of a row, with the same chromosomes and sides. Matching edges are genomic (`=`). The junctions are not computed internally, because the recurrence test needs the whole library and the walks are built molecule by molecule. `--assay hic` (the default) is unchanged.

## Examples

```bash
# Hi-C mates in read order, aligned with SA tags
hicMoleculeWalks --hic mate1.bam mate2.bam -r hg19.fa -o sample --enzyme arima --threads 16

# nanopore Pore-C reads
hicMoleculeWalks --bam porec.bam -r hg38.fa -o sample --enzyme nlaiii --readMotif

# HiPore-C fragment tables
hicMoleculeWalks --poreCTable reads_alignment.csv.gz -o sample --minSupport 2
```

### Usage example: the walk table

The test files `walks_m1.bam` and `walks_m2.bam` in `cpp/tests/fixtures/sv_walks_out` hold 11 Hi-C molecules. This command writes the usual tables with the prefix `walks` and the walk table `walks.table.tsv`.

```bash
hicMoleculeWalks --hic walks_m1.bam walks_m2.bam --enzyme mboi --minSupport 1 \
    -o walks --outWalks walks.table.tsv
```

```text
hicMoleculeWalks: walk table walks.table.tsv: edge==11 edge^=1 edges_with_called_junction=8 edge|=11 edge~=1 molecules=11 molecules_with_2plus_junctions=4 segments_multi=1 segments_unique=32 segments_unplaced=2
```

Each row of `walks.table.tsv` is one segment. The columns `status`, `edge_next` and `junction_next` give the kind of the segment (unique, multi or unplaced), the edge that follows it, the called junction (`J1`, `J2`, ...) on that edge. A name that ends in `.gz` gives a gzip file. The other outputs do not change when `--outWalks` is given. The table is the input of `hicFindInsertions --walks`, `hicAllocateMultimappers --walks` and `hicChainStructuralVariants --walks`.
