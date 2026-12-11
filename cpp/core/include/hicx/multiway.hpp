// The multi-way extension of a cool file: the ligation molecules behind the
// pairwise matrix (hicBuildMatrixPoreC).
//
// A Pore-C molecule joins several fragments. The pixel table of a cool keeps
// only pairs. The extension keeps the molecules themselves, next to the pairs,
// in the same file, so that cooler, HiGlass and every HiCExplorer tool read the
// matrix as usual while the molecules can be queried through MoleculeStore.
//
// Layout (format "hicexplorer-multiway", version 1). The group is /molecules of
// a .cool and /resolutions/<resolution>/molecules of an .mcool; every dataset is
// gzip compressed with the HDF5 shuffle filter, chunked, readable with h5py.
//
//   molecules/offset            int64   n_molecules + 1, CSR offsets into fragments/*
//   molecules/n_fragments       int32   fragments of the molecule (offset differences)
//   molecules/mapq_min          uint8   smallest mapping quality of its fragments
//   molecules/read_name         string  only with --keepReadNames
//   molecules/fragments/bin_id  int32   bin of the fragment (midpoint) at this resolution,
//                                       walk order
//   molecules/fragments/chrom_id int32  index into the chroms of the cool
//   molecules/fragments/start   int32   0-based start on the chromosome
//   molecules/fragments/end     int32   end (exclusive)
//   molecules/fragments/strand  uint8   ASCII '+' or '-'
//   molecules/fragments/edge_type uint8 ASCII symbol of the edge to the NEXT fragment of
//                                       the walk: '~' ligation, '=' genomic, '|' mate
//                                       gap, '.' read gap, '^' fold-back; 0 for the last
//   molecules/bin_index/offset  int64   n_bins + 1
//   molecules/bin_index/molecule_id int32  molecules that touch the bin, each once,
//                                       ascending; the molecules of bin b are
//                                       molecule_id[offset[b] : offset[b + 1]]
//   molecules/triplets/{bin1_id,bin2_id,bin3_id,count}  int32, optional; bin1 <= bin2
//                                       <= bin3, sorted; triplets/bin1_offset int64 n_bins+1
//
// The molecules of all resolutions of one file are the same molecules with the
// same numbers. The positions (offset, n_fragments, mapq_min, read_name and the
// fragments/* datasets except bin_id) are stored once, in the finest
// resolution; the groups of the other resolutions hold HDF5 hard links to those
// datasets, so a group is complete by itself and costs no space. Only bin_id and
// bin_index differ.
//
// Attributes of the group: format, format-version, resolution (bp), n_molecules,
// n_fragments, n_bins, decomposition (the decomposition of pixels/count),
// enzyme, filters, positions_resolution, edge_codes.

#ifndef HICX_MULTIWAY_HPP
#define HICX_MULTIWAY_HPP

#include <condition_variable>
#include <cstdint>
#include <deque>
#include <memory>
#include <mutex>
#include <string>
#include <thread>
#include <utility>
#include <vector>

#include "hicx/hdf5_util.hpp"

namespace hicx::multiway {

inline constexpr const char* kFormatName = "hicexplorer-multiway";
inline constexpr std::int64_t kFormatVersion = 1;

// The molecules of one batch, in file order, fragments in walk order.
struct MoleculeBlock {
    std::vector<std::int32_t> n_fragments;
    std::vector<std::uint8_t> mapq_min;
    std::vector<std::string> read_names;  // empty unless the names are kept
    std::vector<std::int32_t> chrom_id;
    std::vector<std::int32_t> start;
    std::vector<std::int32_t> end;
    std::vector<std::uint8_t> strand;
    std::vector<std::uint8_t> edge_type;
    std::vector<std::vector<std::int32_t>> bin_id;  // [resolution][fragment]
};

struct StoreGroup {
    std::int64_t resolution = 0;
    std::string group;  // final place: "/molecules" or "/resolutions/<resolution>/molecules"
};

// The group the molecules of a resolution are written to while the file is built.
[[nodiscard]] std::string staging_group(std::int64_t resolution);

// Moves the staged groups to their final place (StoreGroup::group). Call after the
// pixel tables are written: the cooler writer replaces the group it writes into.
void publish_groups(const std::string& path, const std::vector<StoreGroup>& groups);

// Creates the file with the molecule datasets of every group and appends the
// blocks it is given in the order it gets them. The datasets are written by a
// thread of their own, so that the compression runs beside the walk threads.
class StoreWriter {
  public:
    // groups[0] is the finest resolution and holds the positions; the others link
    // to them. Truncates `path`.
    StoreWriter(const std::string& path, std::vector<StoreGroup> groups, bool keep_names);
    ~StoreWriter();
    StoreWriter(const StoreWriter&) = delete;
    StoreWriter& operator=(const StoreWriter&) = delete;

    // Hands a block to the writer thread; waits while three blocks are pending.
    void append(MoleculeBlock&& block);
    // Writes what is pending and closes the file. Returns the number of molecules.
    std::int64_t finish();
    [[nodiscard]] std::int64_t molecules() const noexcept { return molecules_; }
    [[nodiscard]] std::int64_t fragments() const noexcept { return fragments_; }

  private:
    struct Impl;
    void run();
    void write_block(const MoleculeBlock& block);

    std::string path_;
    std::vector<StoreGroup> groups_;
    bool keep_names_;
    std::unique_ptr<Impl> impl_;
    std::thread thread_;
    std::mutex mutex_;
    std::condition_variable wake_;
    std::condition_variable space_;
    std::deque<MoleculeBlock> queue_;
    bool done_ = false;
    bool failed_ = false;
    std::string error_;
    std::int64_t molecules_ = 0;
    std::int64_t fragments_ = 0;
};

// The reverse index of one group of a finished file: for every bin the molecules
// that touch it, each once.
void build_bin_index(const std::string& path, const std::string& group, std::int64_t n_bins);

// Sets the attributes of the group (see the header comment).
struct GroupAttributes {
    std::int64_t resolution = 0;
    std::int64_t n_bins = 0;
    std::int64_t positions_resolution = 0;
    std::string decomposition;
    std::string enzyme;
    std::string filters;
};
void write_group_attributes(const std::string& path, const std::string& group, const GroupAttributes& attributes);

// Distinct bin triples with their counts, added in ascending (bin1, bin2, bin3)
// order.
class TripletWriter {
  public:
    TripletWriter(const std::string& path, const std::string& group, std::int64_t n_bins);
    ~TripletWriter();
    void add(std::int32_t bin1, std::int32_t bin2, std::int32_t bin3, std::int32_t count);
    void finish();
    [[nodiscard]] std::int64_t written() const noexcept { return written_; }

  private:
    struct Impl;
    void flush();
    std::unique_ptr<Impl> impl_;
    std::int64_t n_bins_;
    std::int64_t written_ = 0;
    std::vector<std::int32_t> b1_, b2_, b3_, count_;
    std::vector<std::int64_t> bin1_counts_;
};

// ---------------------------------------------------------------------------
// Reading

struct FragmentRecord {
    std::int64_t bin_id = 0;
    std::int32_t chrom_id = 0;
    std::int32_t start = 0;
    std::int32_t end = 0;
    char strand = '+';
    char edge_type = 0;  // the edge to the next fragment; 0 for the last
};

struct TripletRecord {
    std::int32_t bin1 = 0, bin2 = 0, bin3 = 0;
    std::int32_t count = 0;
};

// The molecules of one resolution of a cool or mcool. `uri` is a file name
// ("m.cool", or an "m.mcool" with a single resolution) or "m.mcool::/resolutions/10000".
class MoleculeStore {
  public:
    explicit MoleculeStore(const std::string& uri);
    ~MoleculeStore();
    MoleculeStore(const MoleculeStore&) = delete;
    MoleculeStore& operator=(const MoleculeStore&) = delete;

    [[nodiscard]] std::int64_t molecule_count() const noexcept { return n_molecules_; }
    [[nodiscard]] std::int64_t fragment_count() const noexcept { return n_fragments_; }
    [[nodiscard]] std::int64_t bin_count() const noexcept { return n_bins_; }
    [[nodiscard]] std::int64_t resolution() const noexcept { return resolution_; }
    [[nodiscard]] const std::string& decomposition() const noexcept { return decomposition_; }
    [[nodiscard]] bool has_read_names() const noexcept { return has_names_; }
    [[nodiscard]] bool has_triplets() const noexcept { return has_triplets_; }

    // Molecules (ascending numbers) that touch the bin.
    [[nodiscard]] std::vector<std::int64_t> molecules_at_bin(std::int64_t bin) const;
    // Molecules that touch both bins: the intersection of the two lists of the
    // reverse index.
    [[nodiscard]] std::vector<std::int64_t> molecules_at_bins(std::int64_t bin_i, std::int64_t bin_j) const;
    // The fragments of a molecule in walk order.
    [[nodiscard]] std::vector<FragmentRecord> fragments(std::int64_t molecule) const;
    // Only the bins of the fragments, in walk order.
    [[nodiscard]] std::vector<std::int64_t> fragment_bins(std::int64_t molecule) const;
    [[nodiscard]] std::int32_t mapq_min(std::int64_t molecule) const;
    [[nodiscard]] std::string read_name(std::int64_t molecule) const;
    // The triplets whose smallest bin is `bin1`.
    [[nodiscard]] std::vector<TripletRecord> triplets_at_bin(std::int64_t bin1) const;

  private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
    std::int64_t n_molecules_ = 0;
    std::int64_t n_fragments_ = 0;
    std::int64_t n_bins_ = 0;
    std::int64_t resolution_ = 0;
    std::string decomposition_;
    bool has_names_ = false;
    bool has_triplets_ = false;
};

}  // namespace hicx::multiway

#endif  // HICX_MULTIWAY_HPP
