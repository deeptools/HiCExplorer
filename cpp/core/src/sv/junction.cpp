#include "hicx/sv/junction.hpp"

#include <algorithm>
#include <cstdlib>
#include <unordered_map>

namespace hicx::sv {

Breakend leaving_breakend(const Segment& a) {
    return a.same_strand ? Breakend{a.chrom, static_cast<std::int32_t>(a.re - 1), 'L'}
                         : Breakend{a.chrom, static_cast<std::int32_t>(a.rs), 'R'};
}

Breakend entering_breakend(const Segment& b) {
    return b.same_strand ? Breakend{b.chrom, static_cast<std::int32_t>(b.rs), 'R'}
                         : Breakend{b.chrom, static_cast<std::int32_t>(b.re - 1), 'L'};
}

BreakendPair canonical_pair(const Breakend& a, const Breakend& b) {
    return b < a ? BreakendPair{b, a} : BreakendPair{a, b};
}

JunctionType classify(const BreakendPair& j) {
    if (j.first.chrom != j.second.chrom) {
        return JunctionType::Interchromosomal;
    }
    if (j.first.side == 'L' && j.second.side == 'R') {
        return JunctionType::DeletionLike;
    }
    if (j.first.side == 'R' && j.second.side == 'L') {
        return JunctionType::DuplicationLike;
    }
    return JunctionType::InversionLike;
}

const char* junction_type_name(JunctionType type) {
    switch (type) {
        case JunctionType::Interchromosomal: return "interchromosomal";
        case JunctionType::DeletionLike: return "deletion-like";
        case JunctionType::DuplicationLike: return "duplication-like";
        case JunctionType::InversionLike: return "inversion-like";
    }
    return "";
}

DedupKey molecule_ends(const std::vector<Segment>& segments) {
    const Segment& first = segments.front();
    const Segment& last = segments.back();
    return DedupKey{first.chrom, first.same_strand ? first.rs : first.re, last.chrom,
                    last.same_strand ? last.re : last.rs};
}

namespace {

struct GroupKey {
    std::int32_t c1, c2;
    char s1, s2;
    bool operator==(const GroupKey& o) const {
        return c1 == o.c1 && c2 == o.c2 && s1 == o.s1 && s2 == o.s2;
    }
};
struct GroupKeyHash {
    std::size_t operator()(const GroupKey& k) const noexcept {
        std::uint64_t h = static_cast<std::uint32_t>(k.c1);
        h = h * 1000003ULL + static_cast<std::uint32_t>(k.c2);
        h = h * 1000003ULL + static_cast<unsigned char>(k.s1);
        h = h * 1000003ULL + static_cast<unsigned char>(k.s2);
        return static_cast<std::size_t>(h);
    }
};

struct Entry {
    std::int32_t group;
    std::int32_t p1, p2;
    DedupKey dedup;
    std::int32_t gap;
    std::int32_t index = 0;  // position in the observations (single linkage order)
    std::uint8_t mapq_min = 0, xa_count = 0, dust3 = 0;
    std::uint64_t name = 0;
    std::int32_t label1 = -1, label2 = -1;
    // (group, p1, p2, dedup, gap, name): the sort order of the items of a group.
    friend bool operator<(const Entry& a, const Entry& b) {
        return std::tie(a.group, a.p1, a.p2, a.dedup, a.gap, a.name) <
               std::tie(b.group, b.p1, b.p2, b.dedup, b.gap, b.name);
    }
};

// The most frequent value; among equal counts the one seen first.
template <class Get>
std::int32_t most_common(const std::vector<const Entry*>& group, Get get) {
    std::vector<std::pair<std::int32_t, std::int32_t>> counts;  // value, count; first seen first
    for (const Entry* e : group) {
        const std::int32_t value = get(*e);
        auto found = std::find_if(counts.begin(), counts.end(),
                                  [value](const auto& c) { return c.first == value; });
        if (found == counts.end()) {
            counts.emplace_back(value, 1);
        } else {
            ++found->second;
        }
    }
    std::int32_t best = counts.front().first;
    std::int32_t best_count = counts.front().second;
    for (const auto& c : counts) {
        if (c.second > best_count) {
            best = c.first;
            best_count = c.second;
        }
    }
    return best;
}

}  // namespace

std::vector<JunctionCluster> cluster_junctions(const std::vector<JunctionObservation>& observations,
                                               std::int32_t tolerance, std::int32_t unique_mapq) {
    std::unordered_map<GroupKey, std::int32_t, GroupKeyHash> group_of;
    std::vector<GroupKey> keys;
    std::vector<Entry> entries;
    entries.reserve(observations.size());
    for (const JunctionObservation& o : observations) {
        const GroupKey key{o.junction.first.chrom, o.junction.second.chrom, o.junction.first.side,
                           o.junction.second.side};
        auto found = group_of.find(key);
        if (found == group_of.end()) {
            found = group_of.emplace(key, static_cast<std::int32_t>(keys.size())).first;
            keys.push_back(key);
        }
        Entry entry{found->second, o.junction.first.pos, o.junction.second.pos, o.dedup, o.gap};
        entry.mapq_min = o.mapq_min;
        entry.xa_count = o.xa_count;
        entry.dust3 = o.dust3;
        entry.name = o.name_hash;
        entry.label1 = o.label1;
        entry.label2 = o.label2;
        entries.push_back(entry);
    }
    // Items equal in every compared field are interchangeable, so an unstable
    // sort gives the same clusters (the uniqueness fields are summed over the
    // members, so the order of members does not matter either).
    std::sort(entries.begin(), entries.end());

    std::vector<JunctionCluster> out;
    std::size_t begin = 0;
    // Groups are emitted in order of first occurrence, which is the group id.
    while (begin < entries.size()) {
        std::size_t end = begin;
        while (end < entries.size() && entries[end].group == entries[begin].group) {
            ++end;
        }
        const GroupKey& key = keys[static_cast<std::size_t>(entries[begin].group)];
        std::vector<bool> used(end - begin, false);
        for (std::size_t i = begin; i < end; ++i) {
            if (used[i - begin]) {
                continue;
            }
            const Entry& head = entries[i];
            std::vector<const Entry*> members{&head};
            used[i - begin] = true;
            for (std::size_t k = i + 1; k < end; ++k) {
                if (entries[k].p1 - head.p1 > tolerance) {
                    break;
                }
                if (!used[k - begin] && std::abs(entries[k].p2 - head.p2) <= tolerance) {
                    members.push_back(&entries[k]);
                    used[k - begin] = true;
                }
            }
            struct Molecule {
                DedupKey dedup;
                std::int32_t p1, p2;
                std::uint64_t name;
                bool operator<(const Molecule& o) const {
                    return std::tie(dedup, p1, p2) < std::tie(o.dedup, o.p1, o.p2);
                }
                bool operator==(const Molecule& o) const {
                    return dedup == o.dedup && p1 == o.p1 && p2 == o.p2;
                }
            };
            std::vector<Molecule> molecules;
            molecules.reserve(members.size());
            for (const Entry* e : members) {
                molecules.push_back(Molecule{e->dedup, e->p1, e->p2, e->name});
            }
            std::sort(molecules.begin(), molecules.end());
            const auto unique_end = std::unique(molecules.begin(), molecules.end());
            // A read pair whose two mates read the junction is one molecule (observations with a read name only).
            std::int32_t support = static_cast<std::int32_t>(unique_end - molecules.begin());
            {
                std::vector<std::uint64_t> names;
                for (auto it = molecules.begin(); it != unique_end; ++it) {
                    if (it->name != 0) {
                        names.push_back(it->name);
                    }
                }
                if (names.size() > 1) {
                    const std::size_t before = names.size();
                    std::sort(names.begin(), names.end());
                    names.erase(std::unique(names.begin(), names.end()), names.end());
                    support -= static_cast<std::int32_t>(before - names.size());
                }
            }
            JunctionCluster c;
            c.junction.first = Breakend{key.c1, most_common(members, [](const Entry& e) { return e.p1; }), key.s1};
            c.junction.second = Breakend{key.c2, most_common(members, [](const Entry& e) { return e.p2; }), key.s2};
            c.support_dedup = support;
            c.support_reads = static_cast<std::int32_t>(members.size());
            c.gap = most_common(members, [](const Entry& e) { return e.gap; });
            for (const Entry* e : members) {
                c.mapq_best = std::max<std::int32_t>(c.mapq_best, e->mapq_min);
                c.xa_reads += e->xa_count > 0 ? 1 : 0;
                c.dust3_sum += e->dust3;
                c.unique_reads += (e->xa_count == 0 && e->mapq_min >= unique_mapq) ? 1 : 0;
            }
            for (int side = 0; side < 2; ++side) {
                std::vector<std::pair<std::int32_t, std::int32_t>> counts;  // label, members; sorted by label
                for (const Entry* e : members) {
                    const std::int32_t label = side == 0 ? e->label1 : e->label2;
                    if (label < 0) {
                        continue;
                    }
                    auto at = std::lower_bound(counts.begin(), counts.end(), std::make_pair(label, std::int32_t{0}));
                    if (at != counts.end() && at->first == label) {
                        ++at->second;
                    } else {
                        counts.insert(at, {label, 1});
                    }
                }
                for (const auto& [label, count] : counts) {
                    std::int32_t& best = side == 0 ? c.label1_reads : c.label2_reads;
                    if (count > best) {  // the lowest label wins a tie
                        best = count;
                        (side == 0 ? c.label1 : c.label2) = label;
                    }
                }
            }
            out.push_back(c);
        }
        begin = end;
    }
    return out;
}

LinkedClusters cluster_junctions_single_linkage(const std::vector<JunctionObservation>& observations,
                                               std::int32_t tolerance) {
    std::unordered_map<GroupKey, std::int32_t, GroupKeyHash> group_of;
    std::vector<GroupKey> keys;
    std::vector<Entry> entries;
    entries.reserve(observations.size());
    for (std::size_t n = 0; n < observations.size(); ++n) {
        const JunctionObservation& o = observations[n];
        const GroupKey key{o.junction.first.chrom, o.junction.second.chrom, o.junction.first.side,
                           o.junction.second.side};
        auto found = group_of.find(key);
        if (found == group_of.end()) {
            found = group_of.emplace(key, static_cast<std::int32_t>(keys.size())).first;
            keys.push_back(key);
        }
        Entry e{found->second, o.junction.first.pos, o.junction.second.pos, o.dedup, o.gap};
        e.index = static_cast<std::int32_t>(n);
        entries.push_back(e);
    }
    std::sort(entries.begin(), entries.end(), [](const Entry& a, const Entry& b) {
        return std::tie(a.group, a.p1, a.p2, a.index) < std::tie(b.group, b.p1, b.p2, b.index);
    });

    LinkedClusters out;
    std::size_t begin = 0;
    while (begin < entries.size()) {
        std::size_t end = begin;
        while (end < entries.size() && entries[end].group == entries[begin].group) {
            ++end;
        }
        const GroupKey& key = keys[static_cast<std::size_t>(entries[begin].group)];
        std::vector<bool> used(end - begin, false);
        for (std::size_t i = begin; i < end; ++i) {
            if (used[i - begin]) {
                continue;
            }
            std::vector<const Entry*> members{&entries[i]};
            used[i - begin] = true;
            std::int32_t last = entries[i].p1;
            std::int32_t lo = entries[i].p2;
            std::int32_t hi = entries[i].p2;
            for (std::size_t m = i + 1; m < end; ++m) {
                if (entries[m].p1 - last > tolerance) {
                    break;
                }
                if (!used[m - begin] && lo - tolerance <= entries[m].p2 && entries[m].p2 <= hi + tolerance) {
                    members.push_back(&entries[m]);
                    used[m - begin] = true;
                    last = entries[m].p1;
                    lo = std::min(lo, entries[m].p2);
                    hi = std::max(hi, entries[m].p2);
                }
            }
            std::vector<DedupKey> molecules;
            molecules.reserve(members.size());
            std::vector<std::int32_t> indices;
            indices.reserve(members.size());
            for (const Entry* e : members) {
                molecules.push_back(e->dedup);
                indices.push_back(e->index);
            }
            std::sort(molecules.begin(), molecules.end());
            const auto unique_end = std::unique(molecules.begin(), molecules.end());
            JunctionCluster c;
            c.junction.first = Breakend{key.c1, most_common(members, [](const Entry& e) { return e.p1; }), key.s1};
            c.junction.second = Breakend{key.c2, most_common(members, [](const Entry& e) { return e.p2; }), key.s2};
            c.support_dedup = static_cast<std::int32_t>(unique_end - molecules.begin());
            c.support_reads = static_cast<std::int32_t>(members.size());
            c.gap = most_common(members, [](const Entry& e) { return e.gap; });
            out.clusters.push_back(c);
            out.members.push_back(std::move(indices));
        }
        begin = end;
    }
    return out;
}

void count_partners(std::vector<JunctionCluster>& clusters) {
    struct Key {
        std::int32_t chrom;
        std::int64_t bin;
        bool operator==(const Key& o) const { return chrom == o.chrom && bin == o.bin; }
    };
    struct Hash {
        std::size_t operator()(const Key& k) const noexcept {
            return static_cast<std::size_t>(static_cast<std::uint64_t>(k.bin) * 1000003ULL +
                                            static_cast<std::uint32_t>(k.chrom));
        }
    };
    std::unordered_map<Key, std::int32_t, Hash> hub;
    hub.reserve(clusters.size() * 2);
    for (const JunctionCluster& c : clusters) {
        ++hub[Key{c.junction.first.chrom, c.junction.first.pos / 50}];
        ++hub[Key{c.junction.second.chrom, c.junction.second.pos / 50}];
    }
    for (JunctionCluster& c : clusters) {
        c.partners_first = hub[Key{c.junction.first.chrom, c.junction.first.pos / 50}];
        c.partners_second = hub[Key{c.junction.second.chrom, c.junction.second.pos / 50}];
    }
}

}  // namespace hicx::sv
