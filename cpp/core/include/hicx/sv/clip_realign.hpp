// Local realignment of soft clips.
//
// Short soft clips (20 bp and up) of confidently aligned reads are often not
// placed by the aligner genome-wide, so no SA piece reports the other side of
// the junction. The clipped bases are searched in a window of +-W bp around
// the clip point, ungapped, on both strands:
//
//   * candidates come from exact seeds (k = min(16, max(8, L / (m + 1))) bp,
//     m the mismatches allowed for the clip length L, so that one of m + 1
//     disjoint seeds is free of mismatches), a seed with more than 64 hits in
//     the window (repeat) abandons the clip,
//   * up to m = 2 mismatches for clips up to 40 bp, 5% of L above,
//   * the best placement must be unique: the second best has at least two more
//     mismatches.
//
// The result gives the breakends of the junction between the alignment of the
// read (the anchor) and the realigned clip.

#ifndef HICX_SV_CLIP_REALIGN_HPP
#define HICX_SV_CLIP_REALIGN_HPP

#include <algorithm>
#include <cstdint>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

#include "hicx/sv/junction.hpp"
#include "hicx/sv/reference.hpp"

namespace hicx::sv {

inline constexpr std::int32_t kMinMappingQuality = 20;
inline constexpr std::int32_t kMinPieceLength = 20;
inline constexpr int kSeedLength = 16;
inline constexpr int kMaxSeedOccurrences = 64;

// Mismatches allowed for a clip of `length` bases.
[[nodiscard]] int max_mismatches(std::size_t length);

struct ClipHit {
    bool forward = true;        // the clip matches the reference strand as given
    std::int64_t start = 0;     // 0-based leftmost reference base, window offset added
    int mismatches = 0;
};

// The start positions of a reference text grouped by their first 8 bases, so that the
// seeds of many clips in windows of one text (a block of a chromosome) are
// found without scanning. Built once per text.
class SeedIndex {
  public:
    void build(std::string_view text);
    [[nodiscard]] std::string_view text() const noexcept { return text_; }

    // Calls visit(position) for each occurrence of `seed` (length >= 8) inside
    // text[lo, hi), in increasing order, until visit returns false. Returns
    // false, without a call, when the first 8 bases of the seed are not all
    // A, C, G, T (the caller then scans the text).
    template <class Visit>
    bool for_each_occurrence(std::string_view seed, std::size_t lo, std::size_t hi, Visit&& visit) const;

  private:
    [[nodiscard]] static int base_code(char c);
    std::string_view text_;
    std::vector<std::int32_t> offsets_;    // per 8-mer: range in positions_
    std::vector<std::int32_t> positions_;  // start positions, increasing within an 8-mer
};

// Unique best ungapped placement of `clip` in text[lo, hi) of an indexed text;
// the start in the result is relative to the text.
[[nodiscard]] std::optional<ClipHit> realign_clip(const SeedIndex& index, std::size_t lo, std::size_t hi,
                                                  std::string_view clip);

// Unique best ungapped placement of `clip` in `window` (the reference bases
// [window_start, window_start + window.size()), uppercase) on either strand.
[[nodiscard]] std::optional<ClipHit> realign_clip(std::string_view window, std::int64_t window_start,
                                                  std::string_view clip);

// Breakends of the junction between the read's alignment and its realigned
// clip. right_clip: the read continues after the anchor's last base `anchor_pos`
// (anchor side L); otherwise the read begins with the clip and the anchor starts
// at `anchor_pos` (side R).
[[nodiscard]] BreakendPair clip_breakends(std::int32_t chrom, std::int64_t anchor_pos, bool right_clip,
                                          const ClipHit& hit, std::size_t clip_length);

// True when one of the confident SA pieces (query intervals [first, second))
// covers at least 80 % of the clipped query interval [qa, qb).
[[nodiscard]] inline bool clip_explained(const std::vector<std::pair<std::int32_t, std::int32_t>>& covered,
                                         std::int64_t qa, std::int64_t qb) {
    for (const auto& [s, e] : covered) {
        if (static_cast<double>(std::min<std::int64_t>(qb, e) - std::max<std::int64_t>(qa, s)) >=
            0.8 * static_cast<double>(qb - qa)) {
            return true;
        }
    }
    return false;
}

// The local search of a clip around its anchor on the reference of one handle:
// the block of the chromosome that holds the window is cached and its seed
// index rebuilt only when the block changes. One per thread.
class LocalRealigner {
  public:
    // The unique best placement of `clip` within `window` bp of `anchor` on
    // `chrom`; the start is a chromosome coordinate. Throws std::runtime_error
    // when the chromosome is not in the reference.
    [[nodiscard]] std::optional<ClipHit> realign(ReferenceFasta& reference, const std::string& chrom,
                                                 std::int64_t anchor, std::int64_t window,
                                                 std::string_view clip);
    // Forget the cached block (the reference handle was replaced).
    void reset() noexcept { generation_ = 0; }

  private:
    SeedIndex index_;
    std::uint64_t generation_ = 0;
};

template <class Visit>
bool SeedIndex::for_each_occurrence(std::string_view seed, std::size_t lo, std::size_t hi,
                                    Visit&& visit) const {
    std::uint32_t key = 0;
    for (std::size_t x = 0; x < 8; ++x) {
        const int code = base_code(seed[x]);
        if (code < 0) {
            return false;
        }
        key = (key << 2) | static_cast<std::uint32_t>(code);
    }
    const auto first = positions_.begin() + offsets_[key];
    const auto last = positions_.begin() + offsets_[key + 1];
    for (auto it = std::lower_bound(first, last, static_cast<std::int32_t>(lo)); it != last; ++it) {
        const std::size_t at = static_cast<std::size_t>(*it);
        if (at + seed.size() > hi) {
            break;  // increasing: nothing later fits either
        }
        if (text_.compare(at + 8, seed.size() - 8, seed.substr(8)) == 0) {
            if (!visit(at)) {
                break;
            }
        }
    }
    return true;
}

}  // namespace hicx::sv

#endif  // HICX_SV_CLIP_REALIGN_HPP
