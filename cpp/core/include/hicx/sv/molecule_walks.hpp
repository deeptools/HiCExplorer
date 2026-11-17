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
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "hicx/sv/chrom_table.hpp"
#include "hicx/sv/walk.hpp"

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
    unsigned int threads = 4;
    std::int64_t batch_molecules = 2000; // molecules per task; the output does not depend on it
};

struct MoleculeWalkResult {
    std::map<std::string, std::int64_t> counters;  // name order; zero counters absent
    std::map<std::int32_t, std::int64_t> loci_histogram;  // loci (10 = ten or more) -> molecules
    std::string junctions_text;  // PREFIX.junctions.tsv
    std::string contacts_text;   // PREFIX.junction_contacts.tsv
    std::string pairs_text;      // PREFIX.junction_pairs.tsv
    std::size_t called = 0;
    std::size_t pair_count = 0;
};

// ---------------------------------------------------------------------------
// The walk stream. The reading of the input, the segment filters, the merging
// of contiguous segments and the edge classification are one pipeline that
// hands every molecule's walk to a consumer: hicMoleculeWalks (the junction
// tables) and hicBuildMatrixPoreC (the contact matrix) are consumers of it.

// The state a consumer keeps for one batch of molecules.
struct WalkBatchState {
    virtual ~WalkBatchState() = default;
};

// Batches of molecules are read in file order, processed by several threads and
// merged in order, so the sequence of merge_batch calls and the content of every
// batch do not depend on the number of threads (batch_molecules fixes the cut).
class WalkConsumer {
  public:
    virtual ~WalkConsumer() = default;
    // Worker thread: the state of a new batch.
    virtual std::unique_ptr<WalkBatchState> begin_batch() = 0;
    // Worker thread: one molecule of the batch, in file order, also one without a
    // walk (no segments). `names` is indexed by the provisional chromosome id of
    // the segments of the walk (a Pore-C table numbers the chromosomes in the
    // order of first appearance, a BAM uses the final ids).
    virtual void molecule(WalkBatchState& state, std::int64_t index, const std::string& name, const Walk& walk,
                          const std::vector<std::string>& names) = 0;
    // Worker thread: all molecules of the batch were given.
    virtual void end_batch(WalkBatchState&) {}
    // The thread of the caller: batches in file order.
    virtual void merge_batch(WalkBatchState& state) = 0;
};

struct WalkRun {
    std::vector<std::string> names;         // provisional chromosome id -> name
    std::vector<std::int64_t> lengths;      // by the same id, 0 where the input does not state it
    std::shared_ptr<const ChromTable> chroms;  // BAM input (final ids), null for tables
};

// Reads the input of `options` (files, input kind, filters; out_prefix, the
// junction settings and resolution are not used) and gives every molecule to the
// consumer. Throws std::runtime_error on bad input.
WalkRun run_walk_pipeline(const MoleculeWalkOptions& options, WalkConsumer& consumer);

// The chromosomes (name, length) of Pore-C tables as the first `molecules`
// molecules of the first table show them, in the order of first appearance. The
// length is 0 for a table without the column chrom_length.
[[nodiscard]] std::vector<std::pair<std::string, std::int64_t>> scan_table_chromosomes(
    const std::vector<std::string>& files, std::int64_t molecules);

// Runs the analysis; writes PREFIX.walks.tsv.gz and returns the other tables as
// text. Throws std::runtime_error on bad input.
[[nodiscard]] MoleculeWalkResult run_molecule_walks(const MoleculeWalkOptions& options);

}  // namespace hicx::sv

#endif  // HICX_SV_MOLECULE_WALKS_HPP
