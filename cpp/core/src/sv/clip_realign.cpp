#include "hicx/sv/clip_realign.hpp"

#include <algorithm>
#include <cstring>
#include <stdexcept>
#include <vector>

#include "hicx/sv/alignment.hpp"

namespace hicx::sv {

int SeedIndex::base_code(char c) {
    switch (c) {
        case 'A': return 0;
        case 'C': return 1;
        case 'G': return 2;
        case 'T': return 3;
        default: return -1;
    }
}

void SeedIndex::build(std::string_view text) {
    text_ = text;
    offsets_.assign((std::size_t{1} << 16) + 1, 0);
    // counting sort of the start positions by their 8-mer
    const std::size_t n = text.size();
    std::vector<std::int32_t>& keys = positions_;  // reused as scratch, then replaced
    keys.assign(n, -1);
    std::uint32_t key = 0;
    std::size_t valid = 0;
    for (std::size_t i = 0; i < n; ++i) {
        const int code = base_code(text[i]);
        if (code < 0) {
            valid = 0;
            key = 0;
        } else {
            key = ((key << 2) | static_cast<std::uint32_t>(code)) & 0xFFFFU;
            ++valid;
        }
        if (valid >= 8) {
            keys[i - 7] = static_cast<std::int32_t>(key);  // the 8-mer starting at i - 7
            ++offsets_[key + 1];
        }
    }
    for (std::size_t k = 0; k < (std::size_t{1} << 16); ++k) {
        offsets_[k + 1] += offsets_[k];
    }
    std::vector<std::int32_t> sorted(static_cast<std::size_t>(offsets_[std::size_t{1} << 16]));
    std::vector<std::int32_t> fill(offsets_.begin(), offsets_.end() - 1);
    for (std::size_t i = 0; i < n; ++i) {
        if (keys[i] >= 0) {
            sorted[static_cast<std::size_t>(fill[static_cast<std::size_t>(keys[i])]++)] = static_cast<std::int32_t>(i);
        }
    }
    positions_ = std::move(sorted);
}

int max_mismatches(std::size_t length) {
    return length <= 40 ? 2 : std::max(2, static_cast<int>(0.05 * static_cast<double>(length)));
}

std::optional<ClipHit> realign_clip(std::string_view window, std::int64_t window_start,
                                    std::string_view clip) {
    SeedIndex index;
    index.build(window);
    std::optional<ClipHit> hit = realign_clip(index, 0, window.size(), clip);
    if (hit) {
        hit->start += window_start;
    }
    return hit;
}

std::optional<ClipHit> realign_clip(const SeedIndex& index, std::size_t wlo, std::size_t whi,
                                    std::string_view clip) {
    const std::string_view text = index.text();
    const std::size_t length = clip.size();
    const int allowed = max_mismatches(length);
    const std::size_t k = std::min<std::size_t>(
        kSeedLength, std::max<std::size_t>(8, length / (static_cast<std::size_t>(allowed) + 1)));
    if (length < k) {
        // shorter than one seed (--minClip below 8): no seed fits, so the clip cannot be placed
        return std::nullopt;
    }
    // seed offsets: 0, k, 2k, ... and the last possible one, sorted, distinct
    std::vector<std::size_t> offsets;
    for (std::size_t off = 0; off + k <= length; off += k) {
        offsets.push_back(off);
    }
    offsets.push_back(length - k);
    std::sort(offsets.begin(), offsets.end());
    offsets.erase(std::unique(offsets.begin(), offsets.end()), offsets.end());

    struct Seen {
        bool forward;
        std::int64_t start;
    };
    std::vector<Seen> seen;
    // best and second best mismatch counts among distinct placements
    int best = -1;
    int second = -1;
    bool best_forward = true;
    std::int64_t best_start = 0;
    const std::string reverse = reverse_complement_acgtn(clip);
    for (int strand = 0; strand < 2; ++strand) {
        const bool forward = strand == 0;
        const std::string_view q = forward ? clip : std::string_view(reverse);
        for (const std::size_t off : offsets) {
            const std::string_view seed = q.substr(off, k);
            if (seed.find('N') != std::string_view::npos) {
                continue;
            }
            // overlapping occurrences; a seed with more than kMaxSeedOccurrences
            // occurrences in the window abandons the clip
            bool abandoned = false;
            int occurrences = 0;
            const auto handle = [&](std::size_t i) {
                // s: start of the whole clip relative to the window start
                const std::int64_t s = static_cast<std::int64_t>(i) - static_cast<std::int64_t>(wlo) -
                                       static_cast<std::int64_t>(off);
                if (s >= 0 && static_cast<std::size_t>(s) + length <= whi - wlo) {
                    const bool known = std::any_of(seen.begin(), seen.end(), [&](const Seen& e) {
                        return e.forward == forward && e.start == s;
                    });
                    if (!known) {
                        seen.push_back(Seen{forward, s});
                        int mismatches = 0;
                        const char* w = text.data() + wlo + s;
                        for (std::size_t x = 0; x < length; ++x) {
                            mismatches += q[x] != w[x];
                        }
                        if (best < 0 || mismatches < best) {
                            second = best;
                            best = mismatches;
                            best_forward = forward;
                            best_start = s;
                        } else if (second < 0 || mismatches < second) {
                            second = mismatches;
                        }
                    }
                }
            };
            const bool indexed = index.for_each_occurrence(seed, wlo, whi, [&](std::size_t i) {
                if (++occurrences > kMaxSeedOccurrences) {
                    abandoned = true;
                    return false;
                }
                handle(i);
                return true;
            });
            if (!indexed) {
                std::size_t from = 0;
                while (wlo + from + k <= whi) {
                    const void* found = ::memmem(text.data() + wlo + from, whi - wlo - from, seed.data(), k);
                    if (found == nullptr) {
                        break;
                    }
                    const std::size_t i = static_cast<std::size_t>(static_cast<const char*>(found) - text.data());
                    if (++occurrences > kMaxSeedOccurrences) {
                        abandoned = true;
                        break;
                    }
                    handle(i);
                    from = i + 1 - wlo;
                }
            }
            if (abandoned) {
                return std::nullopt;
            }
        }
    }
    if (best < 0 || best > allowed) {
        return std::nullopt;
    }
    if (second >= 0 && second < best + 2) {
        return std::nullopt;  // not unique
    }
    return ClipHit{best_forward, static_cast<std::int64_t>(wlo) + best_start, best};
}

BreakendPair clip_breakends(std::int32_t chrom, std::int64_t anchor_pos, bool right_clip,
                            const ClipHit& hit, std::size_t clip_length) {
    const auto pos = [](std::int64_t v) { return static_cast<std::int32_t>(v); };
    const std::int64_t last = hit.start + static_cast<std::int64_t>(clip_length) - 1;
    Breakend anchor;
    Breakend partner;
    if (right_clip) {
        anchor = Breakend{chrom, pos(anchor_pos), 'L'};
        partner = hit.forward ? Breakend{chrom, pos(hit.start), 'R'} : Breakend{chrom, pos(last), 'L'};
    } else {
        anchor = Breakend{chrom, pos(anchor_pos), 'R'};
        partner = hit.forward ? Breakend{chrom, pos(last), 'L'} : Breakend{chrom, pos(hit.start), 'R'};
    }
    return BreakendPair{anchor, partner};  // not sorted: anchor first, as the caller needs both
}

std::optional<ClipHit> LocalRealigner::realign(ReferenceFasta& reference, const std::string& chrom,
                                               std::int64_t anchor, std::int64_t window,
                                               std::string_view clip) {
    const std::int64_t length = reference.length(chrom);
    if (length < 0) {
        throw std::runtime_error("reference sequence '" + chrom + "' is not in the reference FASTA");
    }
    const std::int64_t lo = std::max<std::int64_t>(0, anchor - window);
    const std::int64_t hi = std::min(length, anchor + window);
    const ReferenceFasta::Block block = reference.block_containing(chrom, lo, hi);
    if (block.generation != generation_) {
        index_.build(block.text);
        generation_ = block.generation;
    }
    if (hi <= lo) {
        return std::nullopt;
    }
    auto hit = realign_clip(index_, static_cast<std::size_t>(lo - block.start),
                            static_cast<std::size_t>(hi - block.start), clip);
    if (hit) {
        hit->start += block.start;
    }
    return hit;
}

}  // namespace hicx::sv
