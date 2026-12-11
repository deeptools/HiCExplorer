// De novo genomic junction calling from Hi-C split reads (hicFindJunctions).
//
// Every primary read with an SA tag yields junctions between consecutive
// aligned pieces (in read order). A junction is a pair of breakends, see
// junction.hpp. Hi-C ligation junctions are removed by the two tests of
// enzyme.hpp. With clipWindow > 0, soft clips (>= 20 bp) of reads with MAPQ >=
// 20 whose clipped part has no confident SA piece are realigned locally
// (clip_realign.hpp) and pass through the same filters. The remaining
// junctions are clustered, PCR duplicates are collapsed (same outer molecule
// ends and junction), and reported with their read support.
//
// The BAM must be coordinate sorted and indexed. The work is cut into tasks of
// at most chunk_bp reference bases per region; the cut depends on nothing but
// the options, and the results are merged in region and position order, so the
// output is byte-identical for every number of threads.

#ifndef HICX_SV_JUNCTION_CALLER_HPP
#define HICX_SV_JUNCTION_CALLER_HPP

#include <cstdint>
#include <map>
#include <memory>
#include <string>
#include <vector>

#include "hicx/sv/chrom_table.hpp"
#include "hicx/sv/junction.hpp"
#include "hicx/sv/junction_annotation.hpp"
#include "hicx/sv/resources.hpp"

namespace hicx::sv {

struct JunctionCallOptions {
    std::string bam;
    std::string reference;                // indexed FASTA
    std::string enzyme = "arima";
    std::vector<std::string> regions;     // samtools syntax; empty: every reference of the header
    std::int32_t clip_window = 0;         // 0: no clip realignment
    std::int32_t cluster_distance = 10;
    std::int32_t min_support = 2;         // distinct molecules
    unsigned int threads = 4;
    std::int64_t chunk_bp = 8'000'000;
    // Extra columns (repeat context, uniqueness, panel of normals, confidence); off by
    // default, the table then has the twelve columns of the prototype.
    AnnotationOptions annotation;
    // Assay: "hic" (restriction enzyme Hi-C, default) or "microc" (Micro-C, Omni-C: no
    // ligation motif; ligations are told from genomic junctions by exact recurrence of
    // the split position over independent molecules, see microc.hpp). With "microc" the
    // enzyme is ignored and the table has the extra columns exact_molecules ...
    // assay_class.
    std::string assay = "hic";
    // --assay hic: count molecules by read pair (a pair whose two mates read one junction counts once).
    // false: the outer ends of one mate only (the counting of the first version of the tool).
    bool pair_count = true;
    // Junctions with a piece that is mostly G (or C on the other strand) are dropped: the two-colour
    // chemistry of NovaSeq calls G for a dark cycle, so poly-G tails of reads map to G-rich loci and
    // create junctions that recur in unrelated molecules. "auto": on for microc, off for hic.
    std::string poly_g_mask = "auto";
    std::int32_t min_exact_molecules = 3;
    double assay_fdr = 0.01;
    std::int32_t null_window = 1000;
    bool null_heldout = true;      // cross-fit the null over two halves of the chromosomes
    bool keep_ligation = false;    // also report calls classified as ligation
    // Contact matrix (cool or mcool URI) of the same library: scales the expected number of ligation molecules of a
    // call by the contact density of its pixel (the larger of the observed and the matrix based count).
    std::string matrix;
    // Search modes and resources (docs/sv_resources_spec.md); all empty: the default search.
    SelectionRequest selection;             // --regionsFile, --problemFile, --resources, --resourceDir, --species
    std::string regions_mode = "restrict";  // restrict: only the intervals; relax: genome wide, thresholds lowered
    bool drop_problem_regions = false;      // calls with a breakend in a problem region are removed instead of marked
    // > 0: --minSupport, --rescueSupport and (microc) --minExactMolecules of a call with a breakend in an interval
    // are replaced by the smaller of the threshold and this number.
    std::int32_t region_min_support = 0;
    // Sequence mode: the read pieces retained at the two breakends of a junction (the pieces of a split read, the
    // clip of a realigned clip) are matched against these FASTA files (header fields class, use, species), the
    // sequence resources of --resources and the records of --classify (SelectionRequest::classify). The table
    // then has the columns partner_class1, partner_element1, partner_reads1 and the same for 2. Not with
    // --assay microc.
    std::vector<std::string> libraries;
    std::int32_t kmer = 25;          // odd
    std::int32_t min_kmer_hits = 1;  // k-mers a piece must share with a record
};

struct JunctionCallResult {
    std::shared_ptr<ChromTable> chroms;
    std::map<std::string, std::int64_t> counters;  // name order, zero counters absent
    std::vector<JunctionCluster> calls;            // support filter applied, by decreasing support
    std::size_t clusters = 0;                      // before the support filter
    std::vector<std::string> extra_columns;        // names of the annotation columns
    std::vector<std::vector<std::string>> extra_values;  // per call, in the order of calls
    // --assay microc only: the null model curve (text) and the library summary (text, key=value lines)
    std::string null_curve_text;
    std::string summary_text;
    std::vector<std::string> messages;  // log lines of the resource selection
};

[[nodiscard]] JunctionCallResult call_junctions(const JunctionCallOptions& options);

// The text of the output file: "#name=value ..." counters line, header line, one
// tab separated line per call.
[[nodiscard]] std::string format_junction_table(const JunctionCallResult& result);

}  // namespace hicx::sv

#endif  // HICX_SV_JUNCTION_CALLER_HPP
