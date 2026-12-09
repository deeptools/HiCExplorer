// Multi-fragment molecule walks from Hi-C read pairs, long reads or Pore-C
// fragment tables (hicMoleculeWalks).
//
// Every ligation molecule becomes a walk (walk.hpp). Edges that are neither a
// ligation nor a gap are genomic junctions; they are clustered (single linkage,
// nanopore breakends scatter by more than the tolerance), counted per distinct
// molecule and reported with the number of molecules with three or more loci.
// For every called junction the other pieces of its molecules are binned
// (contacts of the rearranged allele, reached through side A or side B of the
// junction), and pairs of called junctions on one molecule are reported with
// the median piece count and span between them.
//
// Input is read in batches of molecules in file order; the batches are
// processed by several threads and merged in order, so the output does not
// depend on the number of threads.

#ifndef HICX_SV_MOLECULE_WALKS_HPP
#define HICX_SV_MOLECULE_WALKS_HPP

#include <cstdint>
#include <map>
#include <string>
#include <vector>

#include "hicx/sv/resources.hpp"

namespace hicx::sv {

enum class WalkInput {
    HicMates,   // two name-ordered BAMs of the mates (SA tags), files = {mate1, mate2}
    LongReads,  // one BAM, every primary record is a molecule
    PoreCTable  // HiPore-C fragment tables, files = tables (csv, optionally gzip)
};

struct MoleculeWalkOptions {
    WalkInput input = WalkInput::HicMates;
    std::vector<std::string> files;
    std::string out_prefix;              // PREFIX.walks.tsv.gz is written while running
    std::string reference;               // indexed FASTA, optional
    std::string enzyme = "arima";
    bool read_motif = false;             // long reads / tables: also test the ligation motif in the read (BAM only)
    std::int32_t min_mapq = 20;
    std::int32_t min_len = 20;
    std::int32_t min_event = 50;
    std::int32_t max_gap = 30;
    std::int32_t site_tolerance = 20;
    std::int32_t cluster_distance = 20;
    std::int32_t min_support = 2;
    std::int32_t resolution = 10000;
    std::int64_t max_molecules = 0;      // 0: all
    std::string out_walks;               // --outWalks: full walk table (walk_table.hpp), empty: none
    std::int32_t max_unplaced_seq = 10000;  // --maxUnplacedSeq: longest unplaced stretch written with its bases
    unsigned int threads = 4;
    std::int64_t batch_molecules = 2000; // molecules per task; the output does not depend on it
    // --assay microc (Micro-C, Omni-C; Hi-C mates and long read BAMs): there is no
    // ligation motif or restriction site, so an edge is genomic ('=') only when it matches a
    // junction of the table `junctions` (hicFindJunctions --assay microc; rows with
    // assay_class genomic, all rows when the column is absent) within cluster_distance
    // bp at both breakends, and a ligation ('~') otherwise.
    std::string assay = "hic";
    std::string junctions;
    // Search modes and resources (docs/sv_resources_spec.md section 6); all empty: the default run.
    // restrict: only walks with a locus in an interval are kept; relax: all walks, the intervals are
    // flagged (columns in_region) and lower the junction threshold (region_min_support).
    SelectionRequest selection;             // --regionsFile, --problemFile, --resources, --species, --classify
    std::string regions_mode = "restrict";
    std::int32_t region_min_support = 0;    // > 0: min_support of a junction with a breakend in an interval is min(min_support, this)
    // Sequence library for walk nodes (BAM input): an unaligned piece of a read (longer than
    // library_min_length and max_gap) that shares library_min_hits k-mers with a record becomes a
    // node of the walk (chromosome = the record name, edges '*' on both sides). `libraries` are FASTA
    // files with the header fields of docs/sv_resources_spec.md; sequence resources and the records
    // of --classify are added. Without any record the walks are those of a run without a library.
    std::vector<std::string> libraries;
    std::int32_t library_kmer = 25;         // odd
    std::int32_t library_min_hits = 3;
    std::int32_t library_min_length = 30;
};

struct MoleculeWalkResult {
    std::map<std::string, std::int64_t> counters;  // name order; zero counters absent
    std::map<std::int32_t, std::int64_t> loci_histogram;  // loci (10 = ten or more) -> molecules
    std::string junctions_text;  // PREFIX.junctions.tsv
    std::string contacts_text;   // PREFIX.junction_contacts.tsv
    std::string pairs_text;      // PREFIX.junction_pairs.tsv
    std::map<std::string, std::int64_t> walks_stats;  // --outWalks only: segments per status, edges, molecules
    std::size_t called = 0;
    std::size_t pair_count = 0;
    std::vector<std::string> messages;  // log lines of the resource selection
};

// Runs the analysis; writes PREFIX.walks.tsv.gz and returns the other tables as
// text. Throws std::runtime_error on bad input.
[[nodiscard]] MoleculeWalkResult run_molecule_walks(const MoleculeWalkOptions& options);

}  // namespace hicx::sv

#endif  // HICX_SV_MOLECULE_WALKS_HPP
