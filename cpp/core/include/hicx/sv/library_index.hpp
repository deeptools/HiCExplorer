// A k-mer index of a sequence library (transposable element consensus
// sequences, vectors, viruses, any FASTA) and the search of reads in it
// (hicFindInsertions).
//
// The search is the k-mer match of the vector search of the MOLM-13 feasibility
// test (scripts/transgene.py of the Hi-C discarded reads work, which used bbduk
// with k=25 and no mismatches): a read hits the library when it shares at least
// min_hits k-mers with it on either strand. As in bbduk the middle base of a
// k-mer is a wildcard (so a mismatch at that base does not break the match),
// a k-mer of the library with an N is not indexed, and a k-mer of the read with
// an N is skipped unless the N is the middle base. k is odd so that the middle
// base is the same on both strands.
//
// Besides the yes/no answer the search reports where the read lies in the
// library: the k-mer matches are grouped by (element, strand, diagonal) and the
// group with most k-mers gives the element, the strand and the span of the read
// on the element.

#ifndef HICX_SV_LIBRARY_INDEX_HPP
#define HICX_SV_LIBRARY_INDEX_HPP

#include <cstdint>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace hicx::sv {

struct LibraryHit {
    std::int32_t element = -1;
    char strand = '+';             // '-': the reverse complement of the query lies on the element
    std::int32_t start = 0;        // span on the element, 0-based half open
    std::int32_t end = 0;
    std::int32_t query_start = 0;  // span of the matching k-mers on the query
    std::int32_t query_end = 0;
    std::int32_t kmers = 0;        // k-mers of the best group
    std::int32_t total_kmers = 0;  // k-mers of the query that hit the library
};

class LibraryIndex {
  public:
    // k odd, 5..31. Throws std::runtime_error otherwise.
    explicit LibraryIndex(int k);

    // Adds one library sequence (case insensitive; every letter but A, C, G, T is N).
    // Only the k-mers that lie completely in [use_begin, use_end) (0-based, half open; use_end < 0:
    // the end of the sequence) are indexed, the coordinates of a hit stay those of the whole sequence
    // (the `use=START-END` field of a library header). `priority` decides between two groups with the
    // same number of k-mers: the lower value wins (all records have 0 unless the caller sets classes).
    void add(const std::string& name, std::string_view sequence, std::int64_t use_begin = 0,
             std::int64_t use_end = -1, int priority = 0);
    // Builds the lookup table; call once after the last add().
    void finish();

    [[nodiscard]] int k() const noexcept { return k_; }
    [[nodiscard]] std::size_t elements() const noexcept { return names_.size(); }
    [[nodiscard]] const std::string& name(std::int32_t element) const {
        return names_[static_cast<std::size_t>(element)];
    }
    [[nodiscard]] std::int64_t length(std::int32_t element) const {
        return lengths_[static_cast<std::size_t>(element)];
    }

    // The best placement of `query` in the library when it has at least
    // min_hits k-mers in common with it, nothing otherwise. Ties between
    // groups go to the lowest (element, strand '+' before '-', diagonal).
    [[nodiscard]] std::optional<LibraryHit> search(std::string_view query, int min_hits = 1) const;

  private:
    struct Posting {
        std::uint32_t element;
        std::uint32_t position;  // 0-based start of the k-mer on the element
        bool canonical_forward;  // the element's k-mer is the canonical one
    };
    struct Window {
        std::uint64_t key;       // canonical key with the middle base cleared
        bool forward;            // the sequence's own k-mer is the canonical one
        std::int32_t offset;     // start of the window
    };
    // Calls visit(Window) for each indexable window of `text`; `query` selects
    // the read rule for an N (middle base allowed) over the library rule (none).
    template <class Visit>
    void for_each_window(std::string_view text, bool query, Visit&& visit) const;
    [[nodiscard]] std::int64_t slot_of(std::uint64_t key) const;

    int k_;
    std::vector<std::string> names_;
    std::vector<std::int64_t> lengths_;
    std::vector<int> priorities_;
    std::vector<std::pair<std::uint64_t, Posting>> pending_;
    std::vector<std::uint64_t> keys_;          // distinct keys, ascending
    std::vector<std::uint32_t> first_;         // postings_ range per key (size keys_ + 1)
    std::vector<Posting> postings_;
    std::vector<std::uint32_t> table_;         // open addressing: index into keys_ + 1, 0 = empty
    std::uint64_t mask_ = 0;
};

}  // namespace hicx::sv

#endif  // HICX_SV_LIBRARY_INDEX_HPP
