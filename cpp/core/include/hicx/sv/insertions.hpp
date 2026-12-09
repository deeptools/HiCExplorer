// Non-reference insertions and integration sites (transposable elements,
// vectors, viruses, any sequence) from Hi-C reads (hicFindInsertions).
//
// A sequence that is not in the reference leaves three kinds of evidence in a
// Hi-C library:
//   (i)   a read pair with one mate that is not placed (unmapped, or, with
//         multimapUnplaced, MAPQ 0 without alternative hits and a library
//         hit) and the other mate mapped uniquely: the unplaced mate lies in
//         the inserted sequence, the anchor next to the insertion in the
//         spatial neighbourhood (Hi-C contact),
//   (ii)  a read with a soft clip of at least min_clip bases at a confidently
//         mapped position, whose clip is not placed by an SA piece, not found
//         near the clip point (local realignment) and not a Hi-C ligation
//         (no ligation motif at the clip): the read crosses the junction of
//         the insertion at base pair resolution,
//   (iii) with unplacedPairs, pairs of which neither mate is placed, counted
//         per library sequence only (no position).
// Evidence is clustered by position and orientation, molecules are collapsed by
// their outer read ends, the clusters of the two junctions are paired into one
// event (the target site duplication, or a short gap, between them is
// reported), the sequences of the event are compared with a k-mer index of the
// library (library_index.hpp) and assembled into a consensus (consensus.hpp).
//
// With a molecule walk table (walk_evidence.hpp, option walks) the unplaced read stretches between
// the unique segments of a walk are junction evidence of the kind (ii) at base pair resolution, with
// the inserted sequence itself: a stretch between two flanks of one locus (full span) gives both
// junctions of an insertion, a stretch next to one segment gives one junction. The junctions join the
// clip evidence (same clustering, consensus and library search), a molecule counts once.
//
// The BAM must be coordinate sorted and indexed; the two mates of a pair are
// found by read name, so the mates may be aligned independently (one record
// per mate with the same name, without pair flags) or as a proper pair. The
// work is cut into tasks of at most chunk_bp reference bases and merged in task
// order, so the output is byte-identical for every number of threads.

#ifndef HICX_SV_INSERTIONS_HPP
#define HICX_SV_INSERTIONS_HPP

#include <cstdint>
#include <map>
#include <string>
#include <vector>

#include "hicx/sv/resources.hpp"

namespace hicx::sv {

struct InsertionOptions {
    std::string bam;
    std::string reference;                // indexed FASTA
    std::vector<std::string> libraries;   // FASTA files; empty: no library search
    std::string enzyme = "arima";
    std::string walks;                    // molecule walk table (hicexplorer-walks); empty: no walk evidence
    std::vector<std::string> regions;     // samtools syntax; empty: every reference of the header
    std::int32_t kmer = 25;               // odd
    std::int32_t min_kmer_hits = 1;
    std::int32_t min_clip = 20;           // soft clip length of evidence (ii)
    std::int32_t clip_window = 20000;     // local realignment window; 0: off
    std::int32_t min_mapq = 30;           // mapping quality of a read with a clip
    std::int32_t anchor_mapq = 30;        // mapping quality of an anchor
    std::int32_t window = 500;            // anchor clustering distance
    std::int32_t cluster_distance = 10;   // clip junction clustering distance
    std::int32_t pair_distance = 50;      // largest target site duplication and gap between the junctions
    std::int32_t min_support = 3;         // distinct molecules of an event
    std::int32_t site_tolerance = 4;      // a junction within this many bp of a restriction site is a ligation; 0: off
    std::int32_t min_single_support = 6;  // distinct molecules of an event with only one junction
    std::int32_t min_consensus = 20;      // bases of the clip consensus of a junction cluster
    std::int32_t min_anchor_support = 10; // distinct molecules of an event without junction
    std::int32_t min_junction_support = 2;  // distinct molecules of a junction (clip) cluster
    std::int32_t link_distance = 100000;  // an event without junction is linked to an event with junction within this distance
    std::int32_t max_event_reads = 400;   // sequences per event that enter the assembly
    bool keep_low_confidence = true;      // collect the events that are neither paired nor have a library match
    bool multimap_unplaced = false;       // MAPQ 0 reads with a library hit and no XA tag are unplaced
    bool anchor_all_hits = false;         // every read with a library hit anchors its mate
    bool unplaced_pairs = false;          // evidence (iii)
    bool require_library = false;         // report only events with a library hit
    std::int32_t library_clip_min = 15;   // clip length of a library hit read in the clip table
    bool library_tables = false;          // fill the coverage table of InsertionResult
    bool detail_tables = false;           // and the per-read tables (hit reads, anchors, clips)
    unsigned int threads = 4;
    std::int64_t chunk_bp = 8'000'000;
    // Search modes and resources (docs/sv_resources_spec.md); all empty: the default search.
    SelectionRequest selection;           // --regionsFile, --resources, --resourceDir, --species, --classify
    std::string regions_mode = "restrict";  // restrict: only the intervals; relax: genome wide, thresholds lowered
    bool drop_problem_regions = false;    // events in problem regions are removed instead of marked
    std::int32_t region_min_support = 0;  // > 0: every support threshold is min(threshold, this) inside an interval
};

struct InsertionEvent {
    std::string chrom;
    std::int64_t pos = -1;        // 0-based position of the first base after the left junction, -1 when only the right junction is known
    std::int64_t right_pos = -1;  // 0-based first base after the insertion (right junction), -1 when only the left one is known
    std::int64_t tsd = 0;         // pos - right_pos: target site duplication (negative: gap); 0 when a junction is missing
    bool precise = false;         // at least one junction at base pair resolution
    char strand = '.';            // orientation of the library element relative to the reference
    std::string element;          // best library sequence, empty without a hit
    std::int32_t element_start = 0;
    std::int32_t element_end = 0;
    std::int32_t library_reads = 0;   // sequences of the event with a library hit
    std::int32_t support_left = 0;    // distinct molecules with a clip at the left junction
    std::int32_t support_right = 0;
    std::int32_t support_anchor = 0;  // distinct molecules with an unplaced mate
    std::string linked;               // chrom:pos of the event with junction this anchor-only event belongs to
    std::string left_seq;             // consensus of the clips at the left junction (inserted bases from the junction on)
    std::string right_seq;            // consensus of the clips at the right junction (inserted bases up to the junction)
    std::string consensus;            // assembly of the sequences of the event
    std::int32_t consensus_reads = 0;
    std::string element_class;        // class of the library sequence (library with classes or classification)
    std::string inserted_class;       // classification: label of the sequences of the event
    std::string inserted_element;
    std::string inserted_species;
    std::int32_t inserted_kmers = 0;
    bool in_region = false;           // the event lies in an interval of the regions
    bool in_problem_region = false;   // the event lies in a problem region
    // With a walk table (InsertionResult::walks):
    std::int32_t walk_full_span = 0;    // distinct molecules whose unplaced stretch lies between flanks of this locus
    std::int32_t walk_partial = 0;      // distinct molecules with an unplaced stretch next to one junction
    std::int32_t walk_seq_len_max = 0;  // longest inserted sequence from a walk
    std::int32_t walk_shared = 0;       // molecules counted at both junctions (full span), subtracted once in support
};

struct LibraryRow {
    std::string name;
    std::int64_t length = 0;
    std::int64_t reads = 0;            // primary reads whose best library hit is this sequence
    std::int64_t unmapped_reads = 0;   // of these unmapped
    std::int64_t anchored_molecules = 0;  // distinct molecules with an unplaced mate here and a unique mate
    std::int64_t unplaced_pairs = 0;   // unplacedPairs: pairs of which neither mate is placed
    std::int64_t events = 0;
    std::string cls;                  // class and use range of the record (columns only with metadata)
    std::string use;
};

struct InsertionResult {
    std::map<std::string, std::int64_t> counters;  // name order, zero counters absent
    std::vector<InsertionEvent> events;            // confident events (both junctions, or a library match), by chromosome name and position
    std::vector<InsertionEvent> low_confidence;    // the others (one junction or anchors only, no library sequence); empty without keep_low_confidence
    std::vector<LibraryRow> library;
    bool walks = false;                            // a walk table was used: the tables have three more columns
    // text with a header line each; coverage_text with library_tables, the others with detail_tables:
    std::string hit_reads_text;   // one line per read with a library hit
    std::string anchors_text;     // chrom, pos (1-based), read name of the mate with a unique alignment
    std::string clips_text;       // chrom, pos (1-based), left_clip / right_clip, reads: clips of library hit reads
    std::string coverage_text;    // element, 500 bp bin, reads
    // Columns that exist only when the mode that fills them is on.
    bool class_columns = false;   // element_class: the library has classes, or --classify
    bool label_columns = false;   // inserted_*: --classify
    bool region_column = false;   // in_region: intervals given
    bool problem_column = false;  // in_problem_region: problem regions given
    bool library_columns = false; // class and use of the library table: a record has metadata
    std::vector<std::string> messages;  // log lines of the resource selection
};

[[nodiscard]] InsertionResult find_insertions(const InsertionOptions& options);

// Header line and one tab separated line per event, preceded by the counters line.
[[nodiscard]] std::string format_insertion_table(const InsertionResult& result);
// Same format as format_insertion_table, for the low confidence events.
[[nodiscard]] std::string format_low_confidence_table(const InsertionResult& result);
[[nodiscard]] std::string format_library_table(const InsertionResult& result);

}  // namespace hicx::sv

#endif  // HICX_SV_INSERTIONS_HPP
