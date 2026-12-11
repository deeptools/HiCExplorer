// Random access to an indexed reference FASTA (htslib faidx), and the
// restriction site test (b) of enzyme.hpp.

#ifndef HICX_SV_REFERENCE_HPP
#define HICX_SV_REFERENCE_HPP

#include <cstdint>
#include <string>
#include <string_view>
#include <vector>

#include "hicx/sv/enzyme.hpp"

namespace hicx::sv {

// One handle per thread: the underlying file position is not shared.
class ReferenceFasta {
  public:
    // Opens the FASTA and its .fai; the index is built next to the file when it
    // is missing (as pysam.FastaFile does). Throws std::runtime_error.
    explicit ReferenceFasta(const std::string& path);
    ~ReferenceFasta();
    ReferenceFasta(const ReferenceFasta&) = delete;
    ReferenceFasta& operator=(const ReferenceFasta&) = delete;

    [[nodiscard]] bool has(const std::string& name) const;
    // Length of a sequence, -1 when absent.
    [[nodiscard]] std::int64_t length(const std::string& name) const;
    // fasta.fetch(name, start, end).upper(): end is clipped to the sequence
    // length, an empty range gives an empty string. Throws for an unknown name.
    void fetch_upper(const std::string& name, std::int64_t start, std::int64_t end,
                     std::string& out) const;

    // The same text as fetch_upper (start clamped to 0, end to the length) as a
    // view into the cached block of block_containing: no copy, no per-call file
    // access for reads in coordinate order. Valid until the next call on this
    // handle. Throws for an unknown name.
    [[nodiscard]] std::string_view view_upper(const std::string& name, std::int64_t start, std::int64_t end);

    // A cached block of the uppercase chromosome that contains [start, end)
    // (end clipped to the length): 4 Mb from a 1 Mb boundary, or exactly the
    // range when it is wider than 3 Mb. For the many overlapping windows of
    // reads in coordinate order. text and the generation stay valid until the
    // next call on this handle; the generation changes whenever the block does.
    struct Block {
        std::string_view text;
        std::int64_t start = 0;  // chromosome position of text[0]
        std::uint64_t generation = 0;
    };
    [[nodiscard]] Block block_containing(const std::string& name, std::int64_t start, std::int64_t end);

  private:
    std::string block_name_;
    std::int64_t block_start_ = 0;
    std::string block_;
    std::uint64_t generation_ = 0;
    void* index_ = nullptr;  // htslib faidx_t*
    std::string path_;
};

// Test (b): is there a restriction site within `tolerance` bp (default
// kSiteTolerance) of `pos`? Without a reference (null) the test is off.
class SiteTest {
  public:
    SiteTest(ReferenceFasta& reference, const Enzyme& enzyme)
        : reference_(&reference), patterns_(&enzyme.site) {}
    SiteTest(ReferenceFasta* reference, const Enzyme& enzyme, std::int32_t tolerance)
        : reference_(reference), patterns_(&enzyme.site), tolerance_(tolerance) {}
    [[nodiscard]] bool enabled() const noexcept { return reference_ != nullptr && !patterns_->empty(); }
    [[nodiscard]] bool near(const std::string& chrom, std::int64_t pos);

  private:
    ReferenceFasta* reference_;
    const std::vector<std::string>* patterns_;
    std::int32_t tolerance_ = kSiteTolerance;
    std::string buffer_;
};

}  // namespace hicx::sv

#endif  // HICX_SV_REFERENCE_HPP
