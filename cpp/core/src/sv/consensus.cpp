#include "hicx/sv/consensus.hpp"

#include <algorithm>
#include <array>
#include <unordered_map>

#include "hicx/sv/alignment.hpp"

namespace hicx::sv {
namespace {

int base_index(char c) {
    switch (c) {
        case 'A': return 0;
        case 'C': return 1;
        case 'G': return 2;
        case 'T': return 3;
        default: return -1;
    }
}

constexpr char kBases[4] = {'A', 'C', 'G', 'T'};
constexpr int kSeedLength = 12;

using Column = std::array<std::uint16_t, 4>;

struct Contig {
    std::string text;            // current consensus
    std::vector<Column> counts;  // per column
    std::int32_t reads = 0;

    void rebuild_text() {
        for (std::size_t i = 0; i < counts.size(); ++i) {
            int best = 0;
            for (int b = 1; b < 4; ++b) {
                if (counts[i][static_cast<std::size_t>(b)] > counts[i][static_cast<std::size_t>(best)]) {
                    best = b;
                }
            }
            text[i] = kBases[best];
        }
    }
    // Places `read` so that read[0] sits at contig column `offset` (may be negative or extend the end).
    void place(std::string_view read, std::int64_t offset) {
        if (offset < 0) {
            counts.insert(counts.begin(), static_cast<std::size_t>(-offset), Column{0, 0, 0, 0});
            text.insert(0, static_cast<std::size_t>(-offset), 'N');
            offset = 0;
        }
        const std::size_t need = static_cast<std::size_t>(offset) + read.size();
        if (need > counts.size()) {
            counts.resize(need, Column{0, 0, 0, 0});
            text.resize(need, 'N');
        }
        for (std::size_t i = 0; i < read.size(); ++i) {
            const int b = base_index(read[i]);
            if (b >= 0) {
                ++counts[static_cast<std::size_t>(offset) + i][static_cast<std::size_t>(b)];
            }
        }
        ++reads;
        rebuild_text();
    }
};

struct Placement {
    std::int64_t overlap = 0;
    std::int64_t offset = 0;
    bool reverse = false;
};

// Identity of read[from..] against the contig at `offset`; the overlap in bases.
bool check_overlap(const std::string& contig, std::string_view read, std::int64_t offset, int min_overlap,
                   double min_identity, std::int64_t& overlap) {
    const std::int64_t c_begin = std::max<std::int64_t>(0, offset);
    const std::int64_t c_end = std::min<std::int64_t>(static_cast<std::int64_t>(contig.size()),
                                                      offset + static_cast<std::int64_t>(read.size()));
    overlap = c_end - c_begin;
    if (overlap < min_overlap) {
        return false;
    }
    std::int64_t mismatches = 0;
    const std::int64_t allowed = static_cast<std::int64_t>((1.0 - min_identity) * static_cast<double>(overlap));
    for (std::int64_t c = c_begin; c < c_end; ++c) {
        if (contig[static_cast<std::size_t>(c)] != read[static_cast<std::size_t>(c - offset)] &&
            ++mismatches > allowed) {
            return false;
        }
    }
    return true;
}

}  // namespace

std::string pileup_consensus(const std::vector<std::string_view>& sequences, bool from_end, int min_depth,
                             double min_fraction) {
    std::string out;
    for (std::size_t i = 0;; ++i) {
        Column column{0, 0, 0, 0};
        int depth = 0;
        for (const std::string_view s : sequences) {
            if (i >= s.size()) {
                continue;
            }
            ++depth;
            const int b = base_index(from_end ? s[s.size() - 1 - i] : s[i]);
            if (b >= 0) {
                ++column[static_cast<std::size_t>(b)];
            }
        }
        if (depth < std::max(1, min_depth)) {
            break;
        }
        int best = 0;
        for (int b = 1; b < 4; ++b) {
            if (column[static_cast<std::size_t>(b)] > column[static_cast<std::size_t>(best)]) {
                best = b;
            }
        }
        if (column[static_cast<std::size_t>(best)] == 0 ||
            static_cast<double>(column[static_cast<std::size_t>(best)]) < min_fraction * static_cast<double>(depth)) {
            break;
        }
        out.push_back(kBases[best]);
    }
    if (from_end) {
        std::reverse(out.begin(), out.end());
    }
    return out;
}

Assembly assemble_around(std::string_view seed, const std::vector<std::string_view>& sequences, int min_overlap,
                         double min_identity) {
    Contig contig;
    contig.counts.assign(seed.size(), Column{0, 0, 0, 0});
    contig.text.assign(seed.size(), 'N');
    contig.place(seed, 0);
    std::vector<std::string> forward(sequences.size());
    std::vector<std::string> reverse(sequences.size());
    for (std::size_t i = 0; i < sequences.size(); ++i) {
        forward[i] = std::string(sequences[i]);
        reverse[i] = reverse_complement_acgtn(sequences[i]);
    }
    std::vector<char> used(sequences.size(), 0);
    while (true) {
        // Seed k-mers of the contig.
        std::unordered_map<std::string_view, std::vector<std::int32_t>> index;
        const std::string_view text(contig.text);
        for (std::int64_t p = 0; p + kSeedLength <= static_cast<std::int64_t>(text.size()); ++p) {
            index[text.substr(static_cast<std::size_t>(p), kSeedLength)].push_back(static_cast<std::int32_t>(p));
        }
        Placement best;
        std::int64_t best_read = -1;
        for (std::size_t r = 0; r < sequences.size(); ++r) {
            if (used[r]) {
                continue;
            }
            for (int strand = 0; strand < 2; ++strand) {
                const std::string& read = strand == 0 ? forward[r] : reverse[r];
                std::vector<std::int64_t> offsets;
                for (std::int64_t q = 0; q + kSeedLength <= static_cast<std::int64_t>(read.size()); q += 4) {
                    const auto found = index.find(std::string_view(read).substr(static_cast<std::size_t>(q), kSeedLength));
                    if (found == index.end()) {
                        continue;
                    }
                    for (const std::int32_t p : found->second) {
                        offsets.push_back(p - q);
                    }
                }
                std::sort(offsets.begin(), offsets.end());
                offsets.erase(std::unique(offsets.begin(), offsets.end()), offsets.end());
                for (const std::int64_t offset : offsets) {
                    std::int64_t overlap = 0;
                    if (!check_overlap(contig.text, read, offset, min_overlap, min_identity, overlap)) {
                        continue;
                    }
                    if (overlap > best.overlap) {
                        best = Placement{overlap, offset, strand == 1};
                        best_read = static_cast<std::int64_t>(r);
                    }
                }
            }
        }
        if (best_read < 0) {
            break;
        }
        used[static_cast<std::size_t>(best_read)] = 1;
        contig.place(best.reverse ? reverse[static_cast<std::size_t>(best_read)]
                                  : forward[static_cast<std::size_t>(best_read)],
                     best.offset);
    }
    Assembly out;
    out.sequence = contig.text;
    out.reads = contig.reads;
    return out;
}

}  // namespace hicx::sv
