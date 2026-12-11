# Search modes and resource collection of the structural variant tools

Specification for HiCExplorer 4.1. The read level structural variant tools
(hicFindInsertions, hicFindJunctions, hicFindSmallVariants, hicMatrixStructuralVariants,
hicMoleculeWalks, hicPrepareVariantBam, hicStructuralVariantHaplotype,
hicChainStructuralVariants, hicAllocateMultimappers, hicPlotStructuralVariants)
share three search modes and one resource collection. All of it is C++
(`cpp/core/include/hicx/sv/resources.hpp`); the Python files only start the
executables.

**Default behaviour is unchanged.** With none of the options below the output of
every tool is byte identical to the release build (commit c7fa19d7). Every
new column, counter and table exists only when the option that produces it is
given. The output of every tool stays identical for any number of threads.

## 1. The three search modes

### 1.1 Unbiased genome-wide mode (default)

Calling is unchanged. The optional step `--classify SET [SET ...]` labels the
inserted or novel sequences a tool reports against the sequences of the
resource sets SET (names of the manifest, or FASTA paths). The label does not
change which events are called. `--species NAME` names the species of the
sample (default: derived from the build of the BAM header, see 3.4); the
transposon consensus sequences of that species form their own class
`transposon`, so that an element of the host genome is not reported as vector
or transgene (see 2.4).

### 1.2 Regions mode

`--regionsFile BED [BED ...]` and the region resources of `--resources`
(section 3) give a set of intervals (the union of all of them).

* `--regionsMode restrict` (default with intervals): the tool searches only the
  intervals. A read is processed once, by the first interval it overlaps.
  Events are reported only where the event position lies in an interval.
* `--regionsMode relax`: the search is genome-wide (or limited by `--regions`),
  the intervals only lower the thresholds (next point) and are marked in the
  output.
* `--regionMinSupport N` (per tool, the support thresholds of the tool): in an
  interval every support threshold of the tool is replaced by min(threshold, N),
  so that the full evidence in a known hot spot is reported although it is below
  the genome-wide thresholds. Without the option the thresholds are the same
  inside and outside. Thresholds of evidence quality (consensus length, mapping
  quality, ligation and restriction site tests) are not changed.
* Existing `--regions` strings keep their meaning (samtools syntax, reads
  overlapping the region). `--regions` together with intervals in `restrict`
  mode is an error (two competing restrictions); with `--regionsMode relax` the
  search is limited by `--regions` and the intervals only lower thresholds.
* With intervals the output tables get the column `in_region` (1 or 0).

BED input: three or more tab separated columns (further columns are ignored), a
line starting with `#`, `track` or `browser` is skipped, 0-based half open
intervals. Build check (section 3.5). The support counts in `restrict` mode are
the molecules that lie in the intervals (the unplaced mate or the clip of an event
at the interval edge is seen, its contacts far away are not).

**Problem regions.** `--problemFile BED [BED ...]` and the resources of the role
`problem` (low mappability, segmental duplications, blacklists) are not a search
space and never enter the union above. They are flagged: the output gets the column
`in_problem_region` (1 or 0). A tool may offer `--dropProblemRegions`, which removes
those events instead.

### 1.3 Sequence mode

`--library FASTA [FASTA ...]` as before, extended with metadata in the FASTA
header. After the name (the first word) every word of the form `key=value` is a
field; words without `=` are free text and ignored.

| key | value |
|---|---|
| `class` | `vector`, `virus`, `transgene`, `tag`, `transposon` or `other` |
| `use` | `START-END`: 1-based, inclusive, on the record. Only this part of the record is matched. |
| `species` | free text without space, e.g. `human`, `mouse` |
| `source` | free text without space (origin of the record) |

Other keys are kept in the header and ignored. A malformed `use`, a `use`
beyond the record, or an unknown class is an error that names the record.
Records without any of these fields behave exactly as before.

`use` restricts the k-mers that are indexed to those lying completely in
`START-END`; the coordinates of `element_start` and `element_end` stay the
coordinates of the whole record. Example: a plasmid record
`>pLV class=vector use=2201-5900` of which only the provirus (LTR to LTR) is
used: reads of the backbone or of the flanks outside the range have no hit; the
counts of the library table, the events and the anchoring of mates do not
change by them.

With class metadata in the library (or `--classify`) the event table gets the
column `element_class` (class of the best library sequence of the event, `.`
without). The library table gets the columns `class`, `use`.

## 2. Classification

### 2.1 Classes

`vector`, `virus`, `transgene`, `tag`, `transposon`, `other`, and
`transposon_other_species` (a transposon record whose `species` differs from
the species of the sample; assigned by the tool, not written in a FASTA file).
A record of the class `transposon` without `species`, or a sample whose species
is not known, gives `transposon`.

### 2.2 The step

For each reported event (confident and low confidence) the sequences of the event
(consensus, left and right junction sequence) are searched in the k-mer index of
the classification set (`--kmer`, `--minKmerHits` of the tool). The group of k-mer
matches with most k-mers gives the label. New columns, in this order:
`inserted_class`, `inserted_element`, `inserted_species`, `inserted_kmers`
(`.`, `.`, `.`, `0` without a hit).

### 2.3 Ties

Equal k-mer counts of two records are decided by the class priority (the first
wins): `transposon` of the sample species, `vector`, `transgene`, `tag`,
`virus`, `other`, `transposon_other_species`; then by the order of the records
as before. The priority is used where an index is built from records with a
class (classification, and the library of sequence mode); a library without any
class metadata keeps the old order.

### 2.4 Why transposons of the species are an own class

A vector record contains sequence that is also in the host genome (a promoter
with an Alu, a backbone with an L1 fragment). A read of a genomic transposon then
matches the vector as well as the transposon consensus with the same number of
k-mers. Because the transposon of the species wins the tie, the event is
labelled `transposon` and is not reported as a vector. A vector record that
matches with more k-mers than the transposon (an insertion that has the vector
specific part) is still labelled `vector`.

## 3. Resource collection

### 3.1 Folder

`data/sv_resources/` in the repository (installed as
`share/hicexplorer/sv_resources` next to `bin/`):

```
data/sv_resources/
  manifest.tsv
  hg19/  hg38/  chm13/  mm10/  mm39/     region BED files of the build
  sequences/                             build independent FASTA files
```

A build folder exists when it has at least one file. Region files are
named by content: `fusion_breakpoints`, `small_variant_hotspots`,
`problem_regions`; sequence files: `viruses`, `vectors` (trimmed to the integrated
part), `cassettes_tags`, `transposons` (consensus sequences, one file per
species, species in the column `species`).

### 3.2 Manifest

`manifest.tsv`, tab separated, first line the header, lines starting with `#`
and empty lines are skipped, `-` is an empty value.

| column | content |
|---|---|
| `name` | resource name used on the command line |
| `build` | `hg19`, `hg38`, `chm13`, `mm10`, `mm39`, or `all` (build independent) |
| `type` | `regions` (BED) or `sequences` (FASTA) |
| `class` | `sequences`: default class of the records of the file without `class=`; `regions`: the role, `interest` (default, `-`) or `problem` |
| `species` | species of the file (`human`, `mouse`, ...) or `-` |
| `file` | path relative to the manifest folder |
| `source` | origin (database, paper, URL) |
| `accession` | accession(s) of the records or the database release |
| `licence` | licence of the data |
| `checksum` | `sha256:` and 64 hex digits of the file |

A name is unique per (name, build, species). The checksum of every file a tool
loads is verified; a mismatch is an error that names the file.

### 3.3 Folder lookup

First match of: `--resourceDir DIR`; the environment variable
`HICX_SV_RESOURCES`; `<bin>/../share/hicexplorer/sv_resources` (installed);
`<bin>/../../../data/sv_resources` (build tree). Where the executable lies is
read from the operating system (`/proc/self/exe`, `_NSGetExecutablePath`). A
folder counts when it has `manifest.tsv`. No folder found is an error that lists
the places looked at; it occurs only when a resource is requested.

### 3.4 Names on the command line

`--resources SPEC [SPEC ...]`; SPEC is a comma separated list; an item
`BUILD:NAME` sets the build for itself and the following items without prefix:
`--resources hg38:fusion_breakpoints,problem_regions viruses` is the two regions of
hg38 and the build independent `viruses`. A name resolves to the entries with
that name and the requested build or the build `all`; several species give
several entries. A name that is not in the manifest is an error that lists
the names. The name `problem_regions` is a group alias: unless an entry has that name, it expands to every
regions entry of the role problem of the build (`problem_blacklist_v2`, `problem_gaps`, `problem_satellites`,
`problem_segdups`; the builds without one of them give the others). The default build for items without prefix is the build of the BAM
header (3.5); if that is unknown a region resource needs the prefix.
Region resources go to the regions mode; sequence resources are appended to the
library of the sequence mode. Sample species (when not given by `--species`):
hg19, hg38, chm13 give `human`; mm10, mm39 give `mouse`.

### 3.5 Build check

The build of a BAM or cool header is recognised from the length of chr1 or 1
(hg19 249250621, hg38 248956422, chm13 248387328, mm10 195471971,
mm39 195154279); anything else is `unknown`. A region resource of another build
than the recognised one is an error. For every BED file (resource or user file)
the chromosome names are compared with the header: names that are not in the
header are skipped and counted; no interval left is an error (wrong naming or
build); intervals that end beyond the chromosome are clipped, and more than 5 %
of them is an error (wrong build).

## 4. Core library

`cpp/core/include/hicx/sv/resources.hpp` and `cpp/core/src/sv/resources.cpp`,
namespace `hicx::sv`:

* `ResourceManifest::load(dir)`, `find(name, build)`, `verify(entry)`;
  `find_resource_directory(option)`;
* `parse_resource_spec(tokens)` into (build, name) requests;
* `RegionSet` (sorted, merged, `contains`, `overlaps`), `load_bed(path, header)`
  with the build check, `guess_build(names, lengths)`;
* `LibraryRecord` and `read_library_fasta(path)` (header fields, `use` range),
  `SequenceClassifier` (priority, sample species);
* `SelectedResources select_resources(request, names, lengths)`: one call that
  every tool makes; it returns the region set, the library records, the build
  and the species.

`hicx/sv/resource_options.hpp` adds the command line options of this section to a
tool's parser (`--regionsFile`, `--resources`, `--resourceDir`, `--regionsMode`,
`--species`, `--classify`) and reads them, so that all tools have the same names.
`LibraryIndex` takes a `use` range and a priority per record.

## 5. hicFindInsertions

* regions mode: the BED intervals become the searched regions (reads overlapping
  the intervals; the unmapped reads are always read, their mates are found in
  the intervals); `--regionMinSupport N` lowers `--minSupport`,
  `--minSingleSupport`, `--minAnchorSupport` and `--minJunctionSupport` in an
  interval; `--regionsMode relax` keeps the genome-wide search. Column
  `in_region`.
* sequence mode: `--library` records with metadata and `--resources` sequence
  entries; `use` ranges act on every library search of the tool (reads, clips,
  the flank test, events); column `element_class`.
* classification: `--classify`, `--species`; columns of 2.2.

Also: `--problemFile`, the role `problem` of region resources and
`--dropProblemRegions` (column `in_problem_region`). The tool logs one line for
every file it loaded to the standard error stream.

## 6. What the other tools need

Each tool calls `select_resources` once with the names and lengths of its own
header (BAM or cool) and adds the options of `resource_options.hpp`; the output
columns exist only with the option that fills them, as in section 5. The BAM based
tools reuse the region tasks of `insertions.cpp` (intervals sorted by (tid, begin),
`Region::prev_end` so that a read that overlaps two intervals is processed once,
unmapped tail always read) and the `lowered(threshold, chrom, pos)` rule.

| tool (name in the tree) | regions mode | thresholds lowered by `--regionMinSupport` | sequence mode / classification | other |
|---|---|---|---|---|
| hicFindJunctions | fetch only the intervals; a junction is kept when one breakend lies in an interval (`in_region1`, `in_region2` or one `in_region` for the pair, to be decided with the first integration) | `--minSupport`, `--rescueSupport`, `--minExactMolecules` (microc) | optional `--library`: clips of one sided junctions that match a library record get `partner_class` (virus or vector at a breakend); `--classify` for the clip sequence | `--repeatBed` and `--panelOfNormals` stay; problem regions are flagged like repeats |
| hicFindSmallVariants | fetch only the intervals (hot spots of FLT3, NPM1 and others come from `small_variant_hotspots`) | `--minSupport` and the minimum length when it is a support-like threshold | none (the inserted bases are the read's own) | `in_region` column |
| hicMatrixStructuralVariants | matrix tool: the header is the cool header; intervals restrict the candidate bin pairs to those with one bin in an interval; known `fusion_breakpoints` as the intervals of candidate partners | `--minSupport`; the FDR options are not changed | none | problem regions as `--excludeJunctions` equivalent (bins in them are not scored); existing `--excludeJunctions BEDPE` stays |
| hicMoleculeWalks | fetch only the intervals; a walk is kept when one of its loci lies in an interval | `--minSupport`, `--minEvent` | optional `--library`: pieces that do not map but match a record become walk nodes of that class (walks through a vector or virus); `--classify` labels them | `--junctions` stays |
| hicPrepareVariantBam | writes only reads of the intervals and the unmapped tail (the subset of a hot spot); problem regions are the `--mask` input | none | none | output BAM is a subset: document that the mates outside are kept by name |
| hicStructuralVariantHaplotype (hicStructuralVariantHaplotype) | events (`--junctions`, `--eventsVcf`) outside the intervals are skipped | `--minSupport` | none | `in_region` column |
| hicChainStructuralVariants (hicChainStructuralVariants) | a chain is kept when one of its calls lies in an interval | `--minSupport`, `--minContacts` | none | `in_region` column |
| hicAllocateMultimappers | done (4.1 line): `--regionsFile`/region resources with `restrict` (the EM runs only on multimapping pairs with a valid candidate position, start plus half the aligned length, in an interval; the others get the status `outside_regions` and their records stay; unique contacts and the prior always use the whole genome) and `relax` (as without intervals, column only) | `--regionMinSupport` lowers `--minSupport` of a junction with a breakend in an interval; the posterior threshold `--threshold` is not a support and is not changed | none: the tool works on the alignments of the aligner, sequence resources and `--classify` are an error, `--species` has no effect | `in_region` and `in_problem_region` columns of `.allocations.tsv` (only with the option), `--problemFile`, role `problem`, `--dropProblemRegions` (status `problem_region`); the multimapper rich regions of the manifest are the natural problem input |
| hicPlotStructuralVariants (hicPlotStructuralVariants) | draw only events that lie in the intervals | `--minSupport`, `--smallMinSupport`, `--genomeMinSupport` | `--classify` columns of the call tables are drawn as labels | `--excludeRegions` takes problem regions and `--resources` of the role problem |

Decisions of the first integration (hicFindJunctions, hicFindSmallVariants, hicPrepareVariantBam; the
shared part is `hicx/sv/region_search.hpp`):

* hicFindJunctions: one `in_region` column for the pair (1 when one of the two breakends lies in an
  interval), one `in_problem_region`. The columns come after all other columns (annotation, microc).
  `--regionMinSupport` lowers `--minSupport` and `--rescueSupport`, and with `--assay microc` also
  `--minExactMolecules`, of a call with a breakend in an interval. In restrict mode the molecules of
  a call are those whose own alignment lies in the intervals (a read whose primary record lies
  elsewhere and whose supplementary record lies in the interval is not read). Sequence mode: `--library`, the sequence
  resources and `--classify` (same effect, they all add records) form one library; the read piece retained at each
  breakend (split read piece, realigned clip) is matched; the columns `partner_class1/2`, `partner_element1/2`,
  `partner_reads1/2` give the label most reads of the call have (the class is `transposon_other_species` for a
  foreign transposon). Not with `--assay microc`.
* hicFindSmallVariants: an event belongs to an interval when its start does; `--minLength` is not
  a support threshold and stays. `--dropProblemRegions` and `in_problem_region` as for the junctions.
* hicPrepareVariantBam: restrict writes the read pairs of which a mapped record overlaps an interval
  and the pairs without a mapped record; relax writes all; problem regions set the base quality of
  the aligned bases inside them to 2 (the "mask").

Done for hicMatrixStructuralVariants and hicPlotStructuralVariants (as implemented):

* hicMatrixStructuralVariants: intervals restrict (`--regionsMode restrict`) the scored read junctions and the
  matrix-only candidates to those with a breakend in an interval, or only flag them (`relax`); a
  breakend is in an interval when its bin of the finest resolution overlaps it; the scans are not
  restricted (the detection null is calibrated over all corners), so the candidates are a subset of
  the unrestricted ones. `--regionMinSupport` lowers `--minSupport` for junctions in an interval.
  Problem regions mark events like `--excludeJunctions` (`artefact_blacklist`, never supported);
  `--problemMode add|replace` combines them with `--excludeJunctions`; `--dropProblemRegions`.
  Columns `in_region` and `in_problem_region` (1 or 0) after `cn_step2` only with their option.
* hicPlotStructuralVariants: `--excludeRegions` entries that are no file are resource names; intervals select the
  drawn events (`outside_regions` in events.tsv, column `in_region`); problem regions hide events as
  a file of their own.

Status of the first integrations (branch sv-res-walks): hicMoleculeWalks, hicStructuralVariantHaplotype and
hicChainStructuralVariants take `--regionsFile`, `--resources`, `--problemFile`, `--resourceDir`, `--regionsMode` and
`--species` (hicMoleculeWalks also `--classify`) and `--regionMinSupport`, which lowers `--minSupport`
(and `--minContacts` of hicChainStructuralVariants) for a junction with a breakend in an interval; `--minEvent` of
hicMoleculeWalks is not lowered. Decisions: the input of hicMoleculeWalks is always read completely (the
mates of a molecule lie far apart and the file is unsorted), so restrict keeps the walks with a segment in
an interval; the junction tables and the pair tools have one `in_region` column, 1 when either breakend (or,
for a chain, any junction) lies in an interval; problem regions are flagged only. hicMoleculeWalks
library nodes use the edge symbol `*` and the chromosome name of the record; the loci, junctions and
contacts are computed from the walk without them, so a library never changes them, and the walks file gets
the column `library_class`.

Shared work that is still open and needed before the tools above: a per-tool
`--dropProblemRegions` where wanted, the decision on one or two `in_region`
columns for pair events, and the real content of `data/sv_resources` (the staged
data of /mnt/processed/wolffjoa/flt3itd_hic/sv_resources_staging).

## 7. Tests

`cpp/tests/test_sv_resources.cpp` (unit), `cpp/tests/cli/hicFindInsertions_resources_cli.sh`
(synthetic library of `fixtures/sv_insert`). Output identity with the release:
`hicFindInsertions_cli.sh` (expected tables) and the md5 of the U-937 chr21 tables.
`cpp/tests/cli/hicAllocateMultimappers_resources_cli.sh` (intervals, problem regions and
`--regionMinSupport` of hicAllocateMultimappers on `fixtures/sv_multimap`) and the junction rule in
`cpp/tests/test_mhic.cpp`.
