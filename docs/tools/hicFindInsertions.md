# hicFindInsertions

Finds non-reference insertions and integration sites (transposable elements, vectors, viruses, any sequence) in Hi-C reads whose partner sequence does not map to the reference. New in HiCExplorer 4.1.

```text
usage: hicFindInsertions --bam BAM --reference REFERENCE --outFileName OUTFILENAME
                         [--library LIBRARY [LIBRARY ...]]
                         [--enzyme {arima,arima4,mboi,dpnii,nlaiii,hindiii,none}]
                         [--regions REGIONS [REGIONS ...]] [--kmer KMER]
                         [--minKmerHits MINKMERHITS] [--minClip MINCLIP]
                         [--clipWindow CLIPWINDOW] [--minMapq MINMAPQ]
                         [--anchorMapq ANCHORMAPQ] [--window WINDOW]
                         [--clusterDistance CLUSTERDISTANCE]
                         [--pairDistance PAIRDISTANCE] [--minSupport MINSUPPORT]
                         [--minJunctionSupport MINJUNCTIONSUPPORT]
                         [--siteTolerance SITETOLERANCE]
                         [--minConsensus MINCONSENSUS]
                         [--minSingleSupport MINSINGLESUPPORT]
                         [--minAnchorSupport MINANCHORSUPPORT]
                         [--linkDistance LINKDISTANCE]
                         [--multimapUnplaced] [--anchorAllHits] [--unplacedPairs]
                         [--requireLibrary] [--noLowConfidence]
                         [--libraryTables PREFIX] [--detailTables]
                         [--libraryClipMin LIBRARYCLIPMIN]
                         [--regionMinSupport REGIONMINSUPPORT]
                         [--regionsFile REGIONSFILE [REGIONSFILE ...]]
                         [--resources RESOURCES [RESOURCES ...]]
                         [--resourceDir RESOURCEDIR] [--regionsMode {restrict,relax}]
                         [--species SPECIES] [--classify CLASSIFY [CLASSIFY ...]]
                         [--walks WALKS]
                         [--chunkSize CHUNKSIZE] [--threads THREADS]
                         [--help] [--version]
```

A sequence that is absent from the reference leaves reads that the aligner cannot place. In a Hi-C library such reads are not rare: the reads of an integrated vector or of a transposable element copy are sequenced like any other genomic read, and the ligation partner of such a read is a normal, uniquely mapped read in the spatial neighbourhood of the insertion. `hicFindInsertions` collects these reads, clusters them by position, pairs the two junctions of an insertion and reports each event with the library sequence that matches it and with the assembled inserted sequence. The vector search of the MOLM-13 feasibility test (`scripts/transgene.py` of the Hi-C discarded reads work) is the oracle of the k-mer search; `hicFindInsertions` gives the same hit reads, anchors and clip counts as that script on the same alignments.

## Method

**Evidence.** All primary records of the BAM are read. The mates of a pair are found by read name, so the mates may have been aligned alone (one record per mate with the same name and no pair flags) or as a proper pair.

1. *Unplaced mate with a uniquely mapped partner.* An unmapped record is an unplaced read. With `--multimapUnplaced`, a record with MAPQ 0, no `XA` tag and a library hit is unplaced as well (without a library hit it lies in a repeat of the reference and says nothing about a sequence that is absent from it). The partner is the other primary record of the same name with MAPQ of at least `--anchorMapq` (default 30). Its 5' end is the anchor position, its strand the orientation.
2. *Soft clip that is not placed.* A record with MAPQ of at least `--minMapq` (default 30), without `XA` tag, with a soft clip of at least `--minClip` bases (default 20) gives an evidence if the clipped bases are not placed by an SA piece of any quality, are not found within `--clipWindow` bases of the clip point (ungapped, both strands, as in `hicFindJunctions`), and have no ligation motif of the enzyme in the read within 25 bases of the clip point. A clip that has a hit in the library is not placed by the SA pieces nor by the local search, because the copies of a repeat in the reference place it. The record is not used when the aligned part of the read has a library hit as well (the clip then marks the end of a copy of the library sequence in the reference, for instance a different length of a poly-A tail).
3. *Unplaced stretch of a molecule walk* (`--walks`, see below).
4. *Pairs without any placed mate* are counted per library sequence with `--unplacedPairs` (column `unplaced_pairs` of the library table); they have no position.

**Walk evidence (`--walks`).** The molecule walk table of `hicMoleculeWalks --outWalks` (format `hicexplorer-walks` version 1, plain or gzip) lists the segments of each molecule in walk order. A segment with status `unplaced` and read sequence of at least `--minClip` bases is read sequence that the aligner did not place. Its neighbours in the same mate or read decide what it is:

- *Full span.* Both neighbours are unique segments without alternative placement on the same chromosome and strand, and the end of the left flank and the start of the right flank (in reference order) are at most `--window` bases apart. The flanks continue the reference across the unplaced stretch, so the end of the left flank is the left junction, the start of the right flank is the right junction (their offset is the target site duplication, or a deletion when negative) and the unplaced sequence, turned into reference orientation, is the inserted sequence. A full span molecule is evidence of both junctions at base pair resolution.
- *Partial.* Otherwise an unplaced stretch that is contiguous on the read with a unique neighbour (edge `=`) gives the junction at that neighbour and the sequence that follows it. Stretches separated from their neighbour by a read gap (edge `.`) are not used: they may be a Hi-C ligation partner.

Each junction enters the clip evidence of the event finder as a clip with the sequence of the stretch, so the clustering, the restriction site and repeat tests, the consensus and the library search are those of the soft clips; a stretch with a library hit is exempt from the local realignment, any other stretch that is found within `--clipWindow` of the junction is dropped as a placed sequence. The duplicate key is that of the flank, which is also the key of a soft clip of the same read: a read whose soft clip and walk stretch have the same flank counts once, as does a molecule that gives both junctions (`support` counts it once). Junctions and sequences of the walks and of the soft clips of the same position are one event. The three columns `walk_full_span`, `walk_partial` and `walk_seq_len_max` give the walk share of the event; `support_left` and `support_right` include the walk molecules. Chromosomes that are not in the BAM header are ignored, `--regions` limits the walk junctions as it limits the reads. Without `--walks` the output has the columns listed below and is identical to that of a run without the option.

**Clustering.** Clips are clustered by chromosome, side of the junction and position (single linkage, `--clusterDistance`, default 10 bp); a cluster needs `--minJunctionSupport` molecules (default 2). A cluster is dropped when its position lies within `--siteTolerance` bases (default 4) of a restriction site of the enzyme in the reference (the clips of Hi-C ligations and fragment ends accumulate there), when the 50 bases of the reference around it are a tandem repeat or have a low complexity (fewer than 70 % distinct 4-mers: satellites, microsatellites), when its clips consist of adapter sequence or of one base, or when the consensus of its clips is shorter than `--minConsensus` bases (default 20): the clips of one insertion agree on the inserted bases, the clips of ligations to different partners do not. Anchors are clustered by chromosome, orientation and position (single linkage, `--window`, default 500 bp). Molecules are collapsed by the outer ends of the read for clips and by the anchor position, strand and the first 16 bases of the unplaced mate for anchors, so PCR duplicates count once. The clustering is that of `hicFindJunctions` (`cluster_junctions_single_linkage`).

**Events.** A clip cluster whose clipped bases follow the junction (left junction, last retained base at a) is paired with the clip cluster whose clipped bases precede it (right junction, first retained base at b) when b lies within `--pairDistance` of a + 1 (default 50 bp). The difference a + 1 - b is the target site duplication (`tsd`, negative for a gap). Junctions without partner stay events of their own. An anchor cluster belongs to the event nearest to it within `--window`; the others form events without junction (class `anchors`, the position is the median of the anchors). An event is reported when its distinct molecules (left, right and anchors) reach `--minSupport` (default 3); an event with one junction needs `--minSingleSupport` (default 6) and an event without junction `--minAnchorSupport` (default 10). An event without junction that has the library sequence of an event with junction within `--linkDistance` (default 100 kb) is marked in the column `linked`: the unplaced mates of an insertion lie in contact with the region around it, so their partners scatter over the neighbourhood.

**Sequence.** The clips of each junction are combined into a consensus (column-wise majority from the junction outwards, at least two reads per column and half of them in agreement). The longer one seeds a greedy overlap assembly that adds the other junction consensus and the unplaced mates of the anchors (both strands, at least 20 bases overlap at 90 % identity) in input order, so an insertion without a library match is reported with its sequence (`consensus`). Clip clusters that consist of adapter sequence or of a single base are dropped.

**Library.** The k-mer index holds every k-mer of the library FASTA files (`--kmer`, odd, default 25). A read hits the library when it shares at least `--minKmerHits` k-mers with it on either strand. The k-mer search follows `bbduk` (k = 25, no mismatches), the tool of the feasibility test: the middle base of a k-mer is a wildcard, k-mers of the library with an N are not indexed, and a read k-mer with an N is treated as `bbduk` treats it (the N counts as A, the reverse complement is cut at the N, and a k-mer is looked up when at least k/2 bases follow the N). The k-mers of a read are grouped by library sequence, strand and diagonal; the group with most k-mers gives the best library sequence, the strand (`-`: the reverse complement of the read lies on the element) and the coordinates on the element. With a library hit the strand of an event is the strand of its junction sequences; an event that has only anchors gets `.`.

## Micro-C and Omni-C (`--assay microc`)

`--assay microc` sets `--enzyme none` for the library: neither the ligation motif test of the clips nor the restriction site test of the junction clusters applies. Nothing else in the tool depends on the motif. A clip cluster is reported only when the clipped bases of its molecules agree in a consensus of at least `--minConsensus` bases, which the different ligation partners of one MNase end do not give. The anchor evidence (an unplaced mate next to a placed mate) needs no motif. Molecules are counted by their outer read ends as before, so a pair whose two mates both clip at the insertion counts twice; this is not changed (`--assay hic` is unchanged).

## Output

**Confidence.** The output file holds the confident events: events with both junctions (class `pair`, with or without a library sequence) and events with a library sequence (class `junction` or `anchors`). The remaining events, with one junction or with anchors only and without a library sequence, are written to the file named like the output with `.tsv` replaced by `.low_confidence.tsv` (`events.tsv` gives `events.low_confidence.tsv`); `--noLowConfidence` drops them. On chromosomes 1, 6 and 19 of the U-937 library these were 97 % of the junction events without library sequence that were not near an ONT insertion, so they are not meant for use without further evidence. The summary line on the standard error stream and the counters line of both files give the number of events per class (`events_pair`, `events_junction`, `events_anchors`, `low_confidence_events`, `low_confidence_junction`, `low_confidence_anchors`).

One tab separated line per event after the counters line (`#name=value`) and a header line, by chromosome and position:

| Column | Meaning |
|---|---|
| `chrom` | reference sequence |
| `pos` | 0-based first base after the left junction (`NA` when only the right junction was seen) |
| `right_pos` | 0-based first base after the insertion, the right junction (`NA` when only the left was seen) |
| `tsd` | `pos - right_pos`: target site duplication in bp, negative for a gap (`NA` without both junctions) |
| `class` | `pair` (both junctions at base pair resolution), `junction` (one junction) or `anchors` (unplaced mates only; the position is the median of the anchors) |
| `strand`, `element` | orientation and name of the best library sequence (`.` without hit) |
| `element_start`, `element_end` | span of the consensus on the library sequence (0-based, half open) |
| `library_reads` | clips and unplaced mates of the event that have a library hit |
| `support_left`, `support_right`, `support_anchor`, `support` | distinct molecules per kind and in total |
| `consensus_length`, `consensus_reads` | length of the assembled sequence and number of sequences in it |
| `linked` | `chrom:pos` of the event with junction that explains an event without junction |
| `left_seq`, `right_seq`, `consensus` | inserted bases from the left junction on, up to the right junction, and the assembly |
| `walk_full_span`, `walk_partial`, `walk_seq_len_max` | only with `--walks`: distinct molecules with a full span stretch and with a partial stretch in the junction clusters of the event, and the length of the longest inserted sequence taken from a walk |

`--libraryTables PREFIX` also writes `PREFIX.library.tsv` (reads, unmapped reads, anchored molecules, unplaced pairs and events per library sequence) and `PREFIX.coverage.tsv` (hit reads per 500 bp of the library sequence); with `--detailTables` also `PREFIX.hit_reads.tsv` (every read with a library hit with its best placement), `PREFIX.anchors.tsv` (chromosome, 1-based position and name of the uniquely mapped mate of every unplaced read with a library hit), `PREFIX.clips.tsv` (soft clips of at least `--libraryClipMin` bases of mapped library hit reads with MAPQ of at least 30, per position) (these three are large for a repeat library). With `--anchorAllHits` every read with a library hit anchors its partner, mapped or not: this is the vector search of the feasibility test and is meant for libraries that are absent from the reference (vectors, viruses). For a transposable element library most reads of the genome hit, and the option should not be used.

With `--walks` the counters line also holds `walk_molecules`, `walk_unplaced_segments`, `walk_full_span`, `walk_partial` (candidates) and `walk_realigned` (candidates dropped because the local search places them).

## Search modes and resources

The default is the unbiased genome-wide search described above. Three further modes use known information; with none of their options the output is byte-identical to the default (the specification is `docs/sv_resources_spec.md`).

**Regions mode.** `--regionsFile BED` and the region resources of `--resources` give intervals (0-based, half open, chromosome names of the BAM header; the names and lengths are checked against the header and a wrong naming or genome build is an error). With `--regionsMode restrict` (the default with intervals) only reads that overlap the intervals are used, a read once even if it overlaps two intervals, and only events inside an interval are reported; the support counts only the molecules in the intervals. With `--regionsMode relax` the search stays genome-wide (or limited by `--regions`) and the intervals only lower thresholds. `--regionMinSupport N` replaces `--minSupport`, `--minSingleSupport`, `--minAnchorSupport` and `--minJunctionSupport` inside an interval by the smaller of the value and N, so that the full evidence in a known hot spot is reported although it is below the genome-wide thresholds. The column `in_region` is 1 for events in an interval.

**Sequence mode.** A `--library` FASTA header can carry fields after the name, `key=value` separated by space: `class` (`vector`, `virus`, `transgene`, `tag`, `transposon`, `other`), `use=START-END` (1-based, inclusive: only this part of the record is matched, so reads of the plasmid backbone or of the flanks of a provirus have no hit; `element_start` and `element_end` stay the coordinates of the whole record), `species` and `source`. Records without fields behave as before. With classes the table gets the column `element_class`, and the library table the columns `class` and `use`. Two records with the same number of k-mers for an event are decided by the class: the transposon of the sample species, then vector, transgene, tag, virus, other, and the transposon of another species. `--species` gives the species of the sample (default: from the genome build, which is recognised by the length of chr1).

**Classification.** `--classify SET` labels the sequences of every reported event (consensus and the two junction sequences) against the sequences of resource names (or `all`) or FASTA files, without changing which events are called; the columns `inserted_class`, `inserted_element`, `inserted_species` and `inserted_kmers` are added. The transposons of the sample species have their own class `transposon`, so that an element of the host genome is not reported as a vector or transgene that contains it; a transposon of another species is `transposon_other_species`.

**Resources.** `--resources hg38:fusion_breakpoints,viruses` names entries of the manifest `manifest.tsv` of the resource folder (`data/sv_resources`, installed as `share/hicexplorer/sv_resources`; `--resourceDir` or the environment variable `HICX_SV_RESOURCES` select another folder). `BUILD:` sets the build for itself and the names after it; a region resource needs a build, the sequence resources do not. Region resources act as `--regionsFile`, sequence resources are added to the library. The checksum of every file that is used is verified against the manifest.

## Parallelism

The BAM must be coordinate sorted and indexed and contain the unmapped reads. The reference is cut into tasks of `--chunkSize` bases that are processed by `--threads` threads and merged in task order, so the output is byte-identical for every thread count and chunk size. The unmapped reads without position (the end of the file) are read in an additional task; `--regions` limits the reads and the anchors to the given regions, the unmapped tail is always read. The reads of all unplaced mates are kept in memory (name and sequence), about 200 bytes per read.

## Validation

*Library search.* The hit reads of 40,000 random reads (substrings of a library on both strands with substitutions, Ns and flanks) equal those of `bbduk` 39.01 (k = 25, `hdist=0`). On the MOLM-13 Arima library (1.4 billion records, masked lentiCRISPRv2 as library) the tool finds the 316 hit reads of the feasibility test and the same 291 anchors; of the hit reads 30 match the vector over 40 bases or more, all in the plasmid backbone (positions 10.9 to 14.3 kb) and none between the long terminal repeats. With the unmasked vector and the transposable element library on the same data no event has a vector sequence.

*Synthetic library.* In a 40 kb stretch of hg19 an AluY consensus with poly-A tail (heterozygous), an L1HS 3' end fragment in reverse orientation, a lentiviral vector segment (heterozygous) and 300 random bases were inserted, and 12,000 to 48,000 Hi-C read pairs with GATCGATC ligation junctions were simulated. Over 15 libraries (five seeds at each of three depths) with four insertions each, 56 of the 60 insertions were found (17 of 20, 19 of 20 and 20 of 20 for the shallow, medium and deep libraries). The library sequence and the orientation were right for all 56, the junction lay within 3 bp of the simulated position (within 1 bp for 53), and the target site duplication of the 26 events with both junctions was exact for 18 and within 3 bp for all. Nine libraries without insertions gave no event. Events without junction that lie in contact with a found insertion are marked in `linked`.

*Walk evidence.* The fixture of the ctest `hicFindInsertions_cli` (`make_walks.py`) holds 8 full span molecules with a 1,200 base lentiCRISPRv2 segment (5 bp target site duplication, two on the reverse strand), 7 partial AluY molecules, a stretch between flanks 3 kb apart and a stretch after a read gap. From the walks alone the tool reports the vector with position, target site duplication, library coordinates 3000 to 4200 and the 1,200 bases, and the AluY junction, and nothing at the two negative stretches; the output is identical at 1 and 4 threads, for several task sizes and from a gzip file.

*U-937 and ONT.* On chromosomes 1, 6 and 19 of the U-937 Arima library the tool reports 208 events with a junction and a transposable element sequence; 117 of them lie within 100 bp of an Alu or L1 insertion of at least 50 bp in the Sniffles2 calls of ONT reads of the same cell line (121 of 121 events matched to an ONT insertion with enough sequence have its orientation). The Hi-C events cover 129 of 261 ONT Alu and 3 of 31 ONT L1 insertions. Events with one junction and without library sequence are mostly not supported by the ONT calls and are best filtered by `support`.

## Differences to the feasibility test

The tool reads one BAM with all mates, `scripts/transgene.py` reads one BAM per mate; the hit reads of the two mates are reported together. The masking of the vector against the reference (minibwa tiles) is not part of the tool: a library with N in the shared regions is used as it is. The coverage table counts the first k-mer match of a read on the library sequence in bins of 500 bp, the script counted the alignment start of `bwa mem` in the same bins.

## Usage examples

The test files are in `cpp/tests/fixtures/sv_insert`. The BAM file `synthetic.bam` holds reads around a lentiviral vector and a LINE element. The file `library.fa` holds their sequences. The file `walks_insert.walks.tsv` is a walk table.

**Reads only.**

```bash
hicFindInsertions -b synthetic.bam -r ref.fa -o insertions.tsv --library library.fa
```

**With walk evidence.** `--walks` adds the unplaced stretches of the walk table of `hicMoleculeWalks --outWalks`. A stretch between two unique segments of one locus gives both junctions, and a stretch next to one segment gives one junction.

```bash
hicFindInsertions -b synthetic.bam -r ref.fa -o insertions_walks.tsv --library library.fa \
    --walks walks_insert.walks.tsv
```

The standard error stream reports the events: 13 confident events in this example. The table `insertions_walks.tsv` has the three extra columns `walk_full_span`, `walk_partial` and `walk_seq_len_max`. The walk table can be gzip compressed.
