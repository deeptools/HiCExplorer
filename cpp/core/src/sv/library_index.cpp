#include "hicx/sv/library_index.hpp"

#include <algorithm>
#include <stdexcept>
#include <tuple>

namespace hicx::sv {
namespace {

constexpr int kNoBase = -1;

int base_value(char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return kNoBase;
    }
}

std::uint64_t hash_key(std::uint64_t x) {
    x ^= x >> 33;
    x *= 0xff51afd7ed558ccdULL;
    x ^= x >> 33;
    x *= 0xc4ceb9fe1a85ec53ULL;
    x ^= x >> 33;
    return x;
}

}  // namespace

LibraryIndex::LibraryIndex(int k) : k_(k) {
    if (k < 5 || k > 31 || k % 2 == 0) {
        throw std::runtime_error("the k-mer size must be odd and between 5 and 31");
    }
}

// The windows of a text as bbduk (k, no mismatches, middle base masked) sees them. A library
// sequence contributes the windows without an N. A read is scanned as bbduk scans it, with its
// quirk for an N: the rolling k-mer takes N as A, the rolling reverse complement is cleared at an
// N, and a window is looked up as soon as k/2 bases follow the last N. A window with an N in its
// first k/2 + 1 bases is therefore looked up with that base as A and its reverse complement
// clipped; it matches only where the canonical (larger) strand is the forward one, which is the
// behaviour of bbduk 39 verified against the program (tests/equiv_cpp_insertions.py).
template <class Visit>
void LibraryIndex::for_each_window(std::string_view text, bool query, Visit&& visit) const {
    const int k = k_;
    const int middle = k / 2;
    const std::uint64_t full = (std::uint64_t{1} << (2 * k)) - 1;
    const std::uint64_t clear = ~(std::uint64_t{3} << (2 * (k - 1 - middle)));
    std::uint64_t fwd = 0;
    std::uint64_t rev = 0;
    int run = 0;  // bases since the last N
    for (std::size_t i = 0; i < text.size(); ++i) {
        const int value = base_value(text[i]);
        const bool is_n = value == kNoBase;
        fwd = ((fwd << 2) | static_cast<std::uint64_t>(is_n ? 0 : value)) & full;
        rev = (rev >> 2) | (static_cast<std::uint64_t>(is_n ? 0 : 3 - value) << (2 * (k - 1)));
        if (is_n) {
            run = 0;
            rev = 0;
        } else {
            ++run;
        }
        if (i + 1 < static_cast<std::size_t>(k) || run < (query ? middle : k)) {
            continue;
        }
        const bool forward = fwd >= rev;
        visit(Window{(forward ? fwd : rev) & clear, forward, static_cast<std::int32_t>(i) + 1 - k});
    }
}

void LibraryIndex::add(const std::string& name, std::string_view sequence, std::int64_t use_begin,
                       std::int64_t use_end, int priority) {
    const auto element = static_cast<std::uint32_t>(names_.size());
    names_.push_back(name);
    lengths_.push_back(static_cast<std::int64_t>(sequence.size()));
    priorities_.push_back(priority);
    if (use_end < 0) {
        use_end = static_cast<std::int64_t>(sequence.size());
    }
    const bool restricted = use_begin > 0 || use_end < static_cast<std::int64_t>(sequence.size());
    for_each_window(sequence, false, [&](const Window& w) {
        if (restricted && (w.offset < use_begin || static_cast<std::int64_t>(w.offset) + k_ > use_end)) {
            return;
        }
        pending_.emplace_back(w.key, Posting{element, static_cast<std::uint32_t>(w.offset), w.forward});
    });
}

void LibraryIndex::finish() {
    std::sort(pending_.begin(), pending_.end(), [](const auto& a, const auto& b) {
        return std::tie(a.first, a.second.element, a.second.position) <
               std::tie(b.first, b.second.element, b.second.position);
    });
    keys_.clear();
    first_.clear();
    postings_.clear();
    postings_.reserve(pending_.size());
    for (const auto& [key, posting] : pending_) {
        if (keys_.empty() || keys_.back() != key) {
            keys_.push_back(key);
            first_.push_back(static_cast<std::uint32_t>(postings_.size()));
        }
        postings_.push_back(posting);
    }
    first_.push_back(static_cast<std::uint32_t>(postings_.size()));
    std::vector<std::pair<std::uint64_t, Posting>>().swap(pending_);
    std::size_t size = 16;
    while (size < keys_.size() * 2 + 2) {
        size <<= 1;
    }
    table_.assign(size, 0);
    mask_ = size - 1;
    for (std::size_t i = 0; i < keys_.size(); ++i) {
        std::uint64_t slot = hash_key(keys_[i]) & mask_;
        while (table_[slot] != 0) {
            slot = (slot + 1) & mask_;
        }
        table_[slot] = static_cast<std::uint32_t>(i + 1);
    }
}

std::int64_t LibraryIndex::slot_of(std::uint64_t key) const {
    if (table_.empty()) {
        return -1;
    }
    std::uint64_t slot = hash_key(key) & mask_;
    while (table_[slot] != 0) {
        if (keys_[table_[slot] - 1] == key) {
            return static_cast<std::int64_t>(table_[slot] - 1);
        }
        slot = (slot + 1) & mask_;
    }
    return -1;
}

std::optional<LibraryHit> LibraryIndex::search(std::string_view query, int min_hits) const {
    struct Vote {
        std::uint32_t element;
        char strand;
        std::int64_t diagonal;  // '+': element - query position; '-': element + query position + k - 1
        std::int32_t query_pos;
        std::uint32_t element_pos;
    };
    std::vector<Vote> votes;
    std::int32_t total = 0;
    constexpr std::size_t kMaxPostings = 64;  // a k-mer repeated more often is not informative
    for_each_window(query, true, [&](const Window& w) {
        const std::int64_t slot = slot_of(w.key);
        if (slot < 0) {
            return;
        }
        ++total;
        const std::uint32_t begin = first_[static_cast<std::size_t>(slot)];
        const std::uint32_t end = std::min<std::uint32_t>(first_[static_cast<std::size_t>(slot) + 1],
                                                          begin + static_cast<std::uint32_t>(kMaxPostings));
        for (std::uint32_t p = begin; p < end; ++p) {
            const Posting& posting = postings_[p];
            if (w.forward == posting.canonical_forward) {
                votes.push_back(Vote{posting.element, '+',
                                     static_cast<std::int64_t>(posting.position) - w.offset, w.offset,
                                     posting.position});
            } else {
                votes.push_back(Vote{posting.element, '-',
                                     static_cast<std::int64_t>(posting.position) + w.offset + k_ - 1, w.offset,
                                     posting.position});
            }
        }
    });
    if (total < std::max(1, min_hits)) {
        return std::nullopt;
    }
    std::sort(votes.begin(), votes.end(), [](const Vote& a, const Vote& b) {
        const int sa = a.strand == '+' ? 0 : 1;
        const int sb = b.strand == '+' ? 0 : 1;
        return std::tie(a.element, sa, a.diagonal, a.query_pos) < std::tie(b.element, sb, b.diagonal, b.query_pos);
    });
    LibraryHit best;
    std::int32_t best_count = 0;
    for (std::size_t i = 0; i < votes.size();) {
        std::size_t j = i;
        std::int32_t lo_q = votes[i].query_pos;
        std::int32_t hi_q = votes[i].query_pos;
        std::uint32_t lo_e = votes[i].element_pos;
        std::uint32_t hi_e = votes[i].element_pos;
        while (j < votes.size() && votes[j].element == votes[i].element && votes[j].strand == votes[i].strand &&
               votes[j].diagonal == votes[i].diagonal) {
            lo_q = std::min(lo_q, votes[j].query_pos);
            hi_q = std::max(hi_q, votes[j].query_pos);
            lo_e = std::min(lo_e, votes[j].element_pos);
            hi_e = std::max(hi_e, votes[j].element_pos);
            ++j;
        }
        const auto count = static_cast<std::int32_t>(j - i);
        if (count > best_count ||
            (count == best_count && count > 0 && priorities_[votes[i].element] < priorities_[best.element])) {
            best_count = count;
            best.element = static_cast<std::int32_t>(votes[i].element);
            best.strand = votes[i].strand;
            best.start = static_cast<std::int32_t>(lo_e);
            best.end = static_cast<std::int32_t>(hi_e) + k_;
            best.query_start = lo_q;
            best.query_end = hi_q + k_;
            best.kmers = count;
        }
        i = j;
    }
    if (best_count == 0) {
        return std::nullopt;
    }
    best.total_kmers = total;
    return best;
}

}  // namespace hicx::sv
