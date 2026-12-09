// The allocation model of mHi-C for multimapping Hi-C read pairs.
//
// Zheng, Ay and Keles, "Generative modeling of multi-mapping reads in Hi-C data
// analysis", eLife 2019 (software github.com/yezhengSTAT/mHiC, MIT licence). The
// model: every multimapping read pair has several candidate alignment pairs. Its
// bin pair candidates z are given a posterior from a contact probability pi per
// bin pair, which is estimated by EM from (i) the contact counts of uniquely
// mapped read pairs, (ii) a prior from the distance decay of the unique contacts
// (the null model of Fit-Hi-C: equal occupancy bins of the distance, a cubic
// smoothing spline, an isotonic fit; two passes, the second without the contacts
// that are outliers of the first) and (iii) the multi reads themselves.
//
// This file is the port of steps 4 (duplicates and binning), 5 (prior) and 6 (EM)
// of the mHi-C pipeline; the stage order, the quirks of the published code (for
// example which counts enter the weight of the prior) and the text formats of the
// intermediate files are kept so that the output equals that of the original on
// the same input. Extension (b) of hicAllocateMultimappers replaces the genomic
// distance by the distance along a derivative chromosome, see Rearrangement.

#ifndef HICX_MHIC_HPP
#define HICX_MHIC_HPP

#include <cstdint>
#include <functional>
#include <map>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

namespace hicx::mhic {

// One candidate alignment pair of a read pair: a line of mHi-C's .validPairs.
// Positions are doubled so that the half base of "start + aligned length / 2" is
// an integer. chrom1/chrom2 are BAM header ids; the first end is the one that
// comes first on the genome (ordered like get_ordered_reads).
struct PairRow {
    std::uint32_t read = 0;  // read pair ordinal
    std::int32_t chrom1 = 0;
    std::int32_t chrom2 = 0;
    std::int64_t pos1x2 = 0;
    std::int64_t pos2x2 = 0;
    std::int64_t bin1 = 0;  // bin midpoints
    std::int64_t bin2 = 0;
    std::uint16_t cand1 = 0;  // candidate of mate 1 (0: its primary alignment, i: the i-th XA hit)
    std::uint16_t cand2 = 0;  // candidate of mate 2
    char strand1 = '+';
    char strand2 = '+';
    bool uni = true;  // the read pair has exactly one valid candidate
};

struct BinPair {
    std::int32_t chrom1 = 0;
    std::int64_t bin1 = 0;
    std::int32_t chrom2 = 0;
    std::int64_t bin2 = 0;
    friend bool operator==(const BinPair& a, const BinPair& b) {
        return a.chrom1 == b.chrom1 && a.bin1 == b.bin1 && a.chrom2 == b.chrom2 && a.bin2 == b.bin2;
    }
};

struct BinPairCount {
    BinPair pair;
    std::int64_t count = 0;
};

// A multi read: its bin pair candidates in file order (a bin pair can repeat).
struct MultiRead {
    std::uint32_t read = 0;
    std::vector<BinPair> pairs;
    // Optional (hicAllocateMultimappers --walks): extra[k] are the bin pairs between candidate k and the further
    // unique segments of the same molecule. The weight of candidate k is then pi(pairs[k]) times the product of the
    // pi of extra[k]. Empty for every read: the model of mHi-C.
    std::vector<std::vector<BinPair>> extra;
};

// Output of step 4.
struct Tables {
    std::vector<BinPairCount> unique;  // binPairCount.uni, sorted by (chrom V, bin, chrom V, bin)
    std::vector<MultiRead> multi;      // .binPair.multi, in the order of the sort of mHi-C
    // Reads that step 4 reduced to one bin pair (read ordinal, bin pair): "uni binPair".
    std::vector<std::pair<std::uint32_t, BinPair>> reduced;
    std::vector<std::uint32_t> duplicate_of_unique;  // reads removed because a candidate equals a unique alignment
    std::int64_t unique_rows = 0;   // after duplicate removal
    std::int64_t multi_rows = 0;    // after duplicate removal and removal of reads that overlap unique alignments
};

struct TableInput {
    const std::vector<PairRow>* rows = nullptr;
    const std::vector<std::string>* chrom_names = nullptr;                    // by chromosome id
    const std::unordered_map<std::uint32_t, std::string>* read_names = nullptr;  // multi reads
    std::vector<std::int32_t> allowed_chroms;                                 // empty: all
};

[[nodiscard]] Tables build_tables(const TableInput& input);

// GNU "sort -V" style comparison (digit runs numerically).
[[nodiscard]] int version_compare(std::string_view a, std::string_view b);

// ---- prior (step 5) ------------------------------------------------------

struct PriorOptions {
    std::int64_t resolution = 10000;
    int bins = 150;                 // equal occupancy distance bins (-b)
    int passes = 2;                 // spline passes (-p)
    std::int64_t low = 10000;       // -L: intra contacts must be farther than this; -1: no limit
    std::int64_t up = -1;           // -U: and at most this far; -1: no limit
    double bias_low = 0.5;          // loci with a bias outside [low, high] are dropped
    double bias_high = 2.0;
};

struct ChromBins {
    std::int32_t chrom = 0;
    std::string name;
    std::int64_t length = 0;
};

// bias[chromosome id][bin midpoint]
using BiasTable = std::unordered_map<std::int32_t, std::unordered_map<std::int64_t, double>>;

struct Prior {
    std::vector<std::int64_t> distance;  // ascending
    std::vector<double> probability;     // 15 decimals as in the prior file
    double inter = 0.0;                  // min(probability) / 2
    std::int64_t outliers = 0;           // contacts removed before the last pass
    int pass_bins = 0;
};

// Fit-Hi-C spline prior of the unique contacts (s5_prior.py). Throws
// std::runtime_error when the contacts cannot be fitted (as the original exits).
[[nodiscard]] Prior fit_prior(const std::vector<BinPairCount>& unique, const std::vector<ChromBins>& chroms,
                              const BiasTable* bias, const PriorOptions& options, unsigned int threads);

// The text of the prior file: "distance<TAB>probability" with 15 decimals.
[[nodiscard]] std::string format_prior(const Prior& prior);
// Reads such a file (s5_prior.mhic).
[[nodiscard]] Prior read_prior(const std::string& path);

// ---- derivative chromosomes (extension of hicAllocateMultimappers) -----------

struct JunctionEnd {
    std::int32_t chrom = 0;
    std::int64_t pos = 0;
    char side = 'L';  // L: the retained sequence lies left of pos, R: right of pos
};

struct Junction {
    JunctionEnd a;
    JunctionEnd b;
    std::int64_t support = 0;
};

// Distance along the derivative chromosomes of a set of junctions. Two positions x, y
// that lie on the retained sides of the two breakends of one junction (the side of
// the breakend A, within `window` bp of it, and the side of B within `window` bp)
// are |x - A| + |y - B| + 1 bp apart on the derivative chromosome.
class Rearrangement {
  public:
    Rearrangement() = default;
    Rearrangement(std::vector<Junction> junctions, std::int64_t window);

    [[nodiscard]] bool empty() const noexcept { return junctions_.empty(); }
    [[nodiscard]] std::size_t size() const noexcept { return junctions_.size(); }
    // Smallest derivative distance of a junction between the two positions, -1 when there is none.
    [[nodiscard]] std::int64_t distance(std::int32_t chrom1, std::int64_t pos1, std::int32_t chrom2,
                                        std::int64_t pos2) const;

  private:
    struct End {
        std::int64_t pos;
        std::uint32_t junction;
        bool first;  // end A of the junction
    };
    std::vector<Junction> junctions_;
    std::int64_t window_ = 0;
    std::map<std::int32_t, std::vector<End>> by_chrom_;
};

// Loads junction tables of hicFindJunctions (chrom1 pos1 side1 chrom2 pos2 side2 type support ...).
// Calls with fewer than min_support deduplicated molecules, and hub breakends (more than 3
// partners, columns 11 and 12 when present) are skipped. Chromosome names are mapped by `ids`;
// calls on unknown chromosomes throw.
// With region_min_support > 0 and in_region, a junction with a breakend for which in_region(chromosome id,
// position) is true is used when it has at least min(min_support, region_min_support) molecules.
[[nodiscard]] std::vector<Junction> load_junctions(const std::vector<std::string>& paths,
                                                   const std::unordered_map<std::string, std::int32_t>& ids,
                                                   std::int64_t min_support, std::int64_t region_min_support = 0,
                                                   const std::function<bool(std::int32_t, std::int64_t)>& in_region = nullptr);

// ---- EM (step 6) ---------------------------------------------------------------

// The contact probability prior of a bin pair, by genomic distance of the bin midpoints.
class PriorLookup {
  public:
    PriorLookup(const Prior& prior, const Rearrangement* rearrangement);
    [[nodiscard]] double operator()(const BinPair& pair) const;

  private:
    const Prior* prior_;
    const Rearrangement* rearrangement_;
};

// The contact probability of a bin pair `dist` bp apart (the first prior distance that is not smaller than
// dist); dist < 0 is an inter-chromosomal pair.
[[nodiscard]] double prior_at_distance(const Prior& prior, std::int64_t dist);

struct EmOptions {
    double threshold = 0.5;      // posterior above this counts as a selection (-t)
    int max_iterations = 500;
    double diff_threshold = 0.01;
    int selection_change = 1;    // stop when fewer bin pair selections change
    unsigned int threads = 1;
};

struct EmResult {
    std::vector<std::vector<BinPair>> keys;       // per multi read: its distinct bin pairs in first-seen order
    std::vector<std::vector<double>> posterior;   // per multi read, same order
    int iterations = 0;
    double last_difference = 0.0;
    std::int64_t last_selection_changes = 0;
    std::int64_t total_read_number = 0;           // the weight of the prior, as computed by the original
};

[[nodiscard]] EmResult run_em(const std::vector<MultiRead>& reads, const std::vector<BinPairCount>& unique,
                              const std::vector<std::string>& chrom_names, const Prior& prior,
                              const Rearrangement* rearrangement, const EmOptions& options);

// Text of the posterior file (qname, chrom1, bin1, chrom2, bin2, posterior), the .mHiC format
// with the floats printed the way Python prints them.
[[nodiscard]] std::string python_repr(double value);

}  // namespace hicx::mhic

#endif  // HICX_MHIC_HPP
