#include "hicx/sv/microc.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <numeric>
#include <tuple>
#include <unordered_map>
#include <unordered_set>

namespace hicx::sv {

std::uint64_t read_name_hash(const char* qname) noexcept {
    std::uint64_t h = 1469598103934665603ULL;  // FNV-1a over the name up to '/', then a finaliser
    for (const char* p = qname; *p != '\0' && *p != '/'; ++p) {
        h ^= static_cast<unsigned char>(*p);
        h *= 1099511628211ULL;
    }
    h ^= h >> 33;
    h *= 0xff51afd7ed558ccdULL;
    h ^= h >> 33;
    return h;
}

const char* assay_class_name(AssayClass c) noexcept {
    switch (c) {
        case AssayClass::Ligation: return "ligation";
        case AssayClass::Uncertain: return "uncertain";
        case AssayClass::Genomic: return "genomic";
    }
    return "";
}

int null_bin_of(bool trans, std::int64_t distance) noexcept {
    if (trans) {
        return 0;
    }
    const double d = static_cast<double>(std::max<std::int64_t>(distance, 0)) + 1.0;
    const int bin = 1 + static_cast<int>(std::floor(2.0 * std::log2(d)));
    return std::min(bin, kNullBins - 1);
}

double null_bin_lower_distance(int bin) noexcept {
    if (bin <= 0) {
        return -1;
    }
    return std::exp2(static_cast<double>(bin - 1) / 2.0) - 1.0;
}

double poisson_upper_tail(std::int64_t m, double lambda) noexcept {
    if (m <= 0) {
        return 1.0;
    }
    if (lambda <= 0) {
        return 0.0;
    }
    const double log_lambda = std::log(lambda);
    const auto log_pmf = [&](std::int64_t i) {
        return -lambda + static_cast<double>(i) * log_lambda - std::lgamma(static_cast<double>(i) + 1.0);
    };
    if (static_cast<double>(m) <= lambda) {
        double lower = 0;
        for (std::int64_t i = 0; i < m; ++i) {
            lower += std::exp(log_pmf(i));
        }
        return std::max(0.0, 1.0 - lower);
    }
    double sum = 0;
    double term = std::exp(log_pmf(m));
    for (std::int64_t i = m; i < m + 100000; ++i) {
        sum += term;
        term *= lambda / static_cast<double>(i + 1);
        if (term < sum * 1e-17) {
            break;
        }
    }
    return std::min(1.0, sum);
}

namespace {

struct Dsu {
    std::vector<std::int32_t> parent;
    explicit Dsu(std::size_t n) : parent(n) { std::iota(parent.begin(), parent.end(), 0); }
    std::int32_t find(std::int32_t x) {
        while (parent[static_cast<std::size_t>(x)] != x) {
            parent[static_cast<std::size_t>(x)] = parent[static_cast<std::size_t>(parent[static_cast<std::size_t>(x)])];
            x = parent[static_cast<std::size_t>(x)];
        }
        return x;
    }
    void unite(std::int32_t a, std::int32_t b) {
        a = find(a);
        b = find(b);
        if (a != b) {
            parent[static_cast<std::size_t>(std::max(a, b))] = std::min(a, b);
        }
    }
};

struct Entry {
    std::int32_t group;
    std::int32_t p1, p2;
    std::uint32_t index;
    friend bool operator<(const Entry& a, const Entry& b) {
        return std::tie(a.group, a.p1, a.p2, a.index) < std::tie(b.group, b.p1, b.p2, b.index);
    }
};

struct Point {
    std::int32_t group;
    std::int32_t p1, p2;
    std::int32_t k;  // molecules at this exact position
};

struct GroupInfo {
    std::int32_t c1, c2;
    char s1, s2;
};

std::uint64_t group_key(const BreakendPair& j) {
    return (static_cast<std::uint64_t>(static_cast<std::uint32_t>(j.first.chrom)) << 40) |
           (static_cast<std::uint64_t>(static_cast<std::uint32_t>(j.second.chrom)) << 16) |
           (static_cast<std::uint64_t>(static_cast<unsigned char>(j.first.side)) << 8) |
           static_cast<std::uint64_t>(static_cast<unsigned char>(j.second.side));
}

// Molecule count of the observations of one exact position, without a vector for a single one.
std::int32_t molecules_of(const std::vector<Entry>& entries, std::size_t begin, std::size_t end,
                          const std::vector<JunctionObservation>& obs, const std::vector<MicrocExtra>& extras) {
    if (end - begin == 1) {
        return 1;
    }
    std::vector<std::uint32_t> members;
    members.reserve(end - begin);
    for (std::size_t i = begin; i < end; ++i) {
        members.push_back(entries[i].index);
    }
    return count_molecules(members, obs, extras, nullptr);
}

double median_abs_deviation(std::vector<std::int32_t>& values) {
    if (values.empty()) {
        return 0;
    }
    std::sort(values.begin(), values.end());
    const auto median_of = [](std::vector<double>& v) {
        std::sort(v.begin(), v.end());
        const std::size_t n = v.size();
        return n % 2 == 1 ? v[n / 2] : 0.5 * (v[n / 2 - 1] + v[n / 2]);
    };
    std::vector<double> as_double(values.begin(), values.end());
    const double median = median_of(as_double);
    std::vector<double> dev;
    dev.reserve(values.size());
    for (std::int32_t v : values) {
        dev.push_back(std::abs(static_cast<double>(v) - median));
    }
    return median_of(dev);
}

struct CellRec {
    std::int32_t group;
    std::int32_t c1, c2;
    std::int32_t k;
    std::int32_t p1, p2;
    std::uint8_t bin;
    std::uint8_t half;
    friend bool operator<(const CellRec& a, const CellRec& b) {
        return std::tie(a.group, a.c1, a.c2, a.bin) < std::tie(b.group, b.c1, b.c2, b.bin);
    }
};

}  // namespace

std::int32_t count_molecules(const std::vector<std::uint32_t>& members,
                             const std::vector<JunctionObservation>& observations,
                             const std::vector<MicrocExtra>& extras, std::vector<std::int32_t>* component) {
    const std::size_t m = members.size();
    if (m == 0) {
        if (component != nullptr) {
            component->clear();
        }
        return 0;
    }
    if (m == 1) {
        if (component != nullptr) {
            component->assign(1, 0);
        }
        return 1;
    }
    Dsu dsu(m);
    std::vector<std::int32_t> order(m);
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](std::int32_t a, std::int32_t b) {
        const std::uint64_t ha = extras[members[static_cast<std::size_t>(a)]].name_hash;
        const std::uint64_t hb = extras[members[static_cast<std::size_t>(b)]].name_hash;
        return std::tie(ha, a) < std::tie(hb, b);
    });
    for (std::size_t i = 1; i < m; ++i) {
        if (extras[members[static_cast<std::size_t>(order[i])]].name_hash ==
            extras[members[static_cast<std::size_t>(order[i - 1])]].name_hash) {
            dsu.unite(order[i], order[i - 1]);
        }
    }
    std::sort(order.begin(), order.end(), [&](std::int32_t a, std::int32_t b) {
        const DedupKey& da = observations[members[static_cast<std::size_t>(a)]].dedup;
        const DedupKey& db = observations[members[static_cast<std::size_t>(b)]].dedup;
        return std::tie(da, a) < std::tie(db, b);
    });
    for (std::size_t i = 1; i < m; ++i) {
        if (observations[members[static_cast<std::size_t>(order[i])]].dedup ==
            observations[members[static_cast<std::size_t>(order[i - 1])]].dedup) {
            dsu.unite(order[i], order[i - 1]);
        }
    }
    // reads that start at the same reference position on the same strand (the molecules of one junction
    // position share the other end of the read, so this is a duplicate of one cluster)
    std::sort(order.begin(), order.end(), [&](std::int32_t a, std::int32_t b) {
        const MicrocExtra& ea = extras[members[static_cast<std::size_t>(a)]];
        const MicrocExtra& eb = extras[members[static_cast<std::size_t>(b)]];
        return std::tie(ea.start_chrom, ea.start_pos, ea.start_reverse, a) <
               std::tie(eb.start_chrom, eb.start_pos, eb.start_reverse, b);
    });
    for (std::size_t i = 1; i < m; ++i) {
        const MicrocExtra& ea = extras[members[static_cast<std::size_t>(order[i])]];
        const MicrocExtra& eb = extras[members[static_cast<std::size_t>(order[i - 1])]];
        if (ea.start_chrom >= 0 && ea.start_chrom == eb.start_chrom && ea.start_pos == eb.start_pos &&
            ea.start_reverse == eb.start_reverse) {
            dsu.unite(order[i], order[i - 1]);
        }
    }
    std::int32_t roots = 0;
    if (component != nullptr) {
        component->assign(m, -1);
    }
    std::vector<std::int32_t> id_of_root(m, -1);
    for (std::size_t i = 0; i < m; ++i) {
        const std::int32_t r = dsu.find(static_cast<std::int32_t>(i));
        if (id_of_root[static_cast<std::size_t>(r)] < 0) {
            id_of_root[static_cast<std::size_t>(r)] = roots++;
        }
        if (component != nullptr) {
            (*component)[i] = id_of_root[static_cast<std::size_t>(r)];
        }
    }
    return roots;
}

MicrocStage1 microc_stage1(const std::vector<JunctionObservation>& observations,
                           const std::vector<MicrocExtra>& extras, const MicrocOptions& options) {
    MicrocStage1 stage;
    const std::size_t n = observations.size();
    stage.null_curve.assign(kNullBins, NullBin{});
    for (int b = 0; b < kNullBins; ++b) {
        stage.null_curve[static_cast<std::size_t>(b)].index = b;
    }
    if (n == 0) {
        return stage;
    }

    // Groups (chromosome pair and sides) in order of first occurrence.
    std::unordered_map<std::uint64_t, std::int32_t> group_of;
    std::vector<GroupInfo> groups;
    std::vector<Entry> entries;
    entries.reserve(n);
    for (std::size_t i = 0; i < n; ++i) {
        const BreakendPair& j = observations[i].junction;
        const std::uint64_t key = group_key(j);
        auto found = group_of.find(key);
        if (found == group_of.end()) {
            found = group_of.emplace(key, static_cast<std::int32_t>(groups.size())).first;
            groups.push_back(GroupInfo{j.first.chrom, j.second.chrom, j.first.side, j.second.side});
        }
        entries.push_back(Entry{found->second, j.first.pos, j.second.pos, static_cast<std::uint32_t>(i)});
    }
    std::sort(entries.begin(), entries.end());

    // Distinct exact positions with their molecule counts.
    std::vector<Point> points;
    std::vector<std::uint32_t> point_of_entry(n);
    std::vector<std::uint32_t> point_begin;  // first entry of each point
    for (std::size_t i = 0; i < n;) {
        std::size_t e = i + 1;
        while (e < n && entries[e].group == entries[i].group && entries[e].p1 == entries[i].p1 &&
               entries[e].p2 == entries[i].p2) {
            ++e;
        }
        const std::int32_t k = molecules_of(entries, i, e, observations, extras);
        for (std::size_t t = i; t < e; ++t) {
            point_of_entry[t] = static_cast<std::uint32_t>(points.size());
        }
        point_begin.push_back(static_cast<std::uint32_t>(i));
        points.push_back(Point{entries[i].group, entries[i].p1, entries[i].p2, k});
        stage.molecules += k;
        i = e;
    }
    point_begin.push_back(static_cast<std::uint32_t>(n));
    stage.points = static_cast<std::int64_t>(points.size());

    // Clusters from the lowest position: the observations of one group whose
    // positions are within the tolerance of the first one.
    struct Retained {
        MicrocCall call;
        std::int32_t group;
    };
    std::vector<Retained> retained;
    struct BinKey {
        std::int32_t chrom;
        std::int64_t bin;
        bool operator==(const BinKey& o) const { return chrom == o.chrom && bin == o.bin; }
    };
    struct BinHash {
        std::size_t operator()(const BinKey& k) const noexcept {
            return static_cast<std::size_t>(static_cast<std::uint64_t>(k.bin) * 1000003ULL +
                                            static_cast<std::uint32_t>(k.chrom));
        }
    };
    std::unordered_map<BinKey, std::int32_t, BinHash> hub;
    const std::int32_t tolerance = options.cluster_distance;
    std::vector<std::uint32_t> mem;
    std::vector<bool> used;
    for (std::size_t gb = 0; gb < n;) {
        std::size_t ge = gb;
        while (ge < n && entries[ge].group == entries[gb].group) {
            ++ge;
        }
        const GroupInfo& g = groups[static_cast<std::size_t>(entries[gb].group)];
        used.assign(ge - gb, false);
        for (std::size_t i = gb; i < ge; ++i) {
            if (used[i - gb]) {
                continue;
            }
            const Entry& head = entries[i];
            mem.clear();
            mem.push_back(static_cast<std::uint32_t>(i));
            used[i - gb] = true;
            for (std::size_t k = i + 1; k < ge; ++k) {
                if (entries[k].p1 - head.p1 > tolerance) {
                    break;
                }
                if (!used[k - gb] && std::abs(entries[k].p2 - head.p2) <= tolerance) {
                    mem.push_back(static_cast<std::uint32_t>(k));
                    used[k - gb] = true;
                }
            }
            ++stage.clusters;
            // modal point: most molecules, first (lowest position) among equals
            std::int32_t best_k = -1;
            std::uint32_t best_point = 0;
            for (std::uint32_t e : mem) {
                const std::uint32_t pt = point_of_entry[e];
                if (points[pt].k > best_k) {
                    best_k = points[pt].k;
                    best_point = pt;
                }
            }
            const Point& modal = points[best_point];
            ++hub[BinKey{g.c1, modal.p1 / 50}];
            ++hub[BinKey{g.c2, modal.p2 / 50}];
            if (best_k >= 2) {
                ++stage.exact2_clusters;
            }
            // support of the cluster: distinct (outer ends, positions), as in the other assay
            std::vector<std::tuple<DedupKey, std::int32_t, std::int32_t>> keyed;
            keyed.reserve(mem.size());
            for (std::uint32_t e : mem) {
                keyed.emplace_back(observations[entries[e].index].dedup, entries[e].p1, entries[e].p2);
            }
            std::sort(keyed.begin(), keyed.end());
            const std::int32_t support_dedup =
                static_cast<std::int32_t>(std::unique(keyed.begin(), keyed.end()) - keyed.begin());
            const std::int32_t support_needed =
                options.lower ? options.lower(options.min_support, Breakend{g.c1, modal.p1, g.s1}, Breakend{g.c2, modal.p2, g.s2})
                              : options.min_support;
            const bool keep = best_k >= 2 || (options.keep_ligation && support_dedup >= support_needed);
            if (!keep) {
                continue;
            }
            Retained r;
            r.group = entries[gb].group;
            MicrocCall& c = r.call;
            c.cluster.junction.first = Breakend{g.c1, modal.p1, g.s1};
            c.cluster.junction.second = Breakend{g.c2, modal.p2, g.s2};
            c.cluster.support_dedup = support_dedup;
            c.cluster.support_reads = static_cast<std::int32_t>(mem.size());
            c.exact_molecules = best_k;
            {
                std::vector<std::uint32_t> all;
                all.reserve(mem.size());
                for (std::uint32_t e : mem) {
                    all.push_back(entries[e].index);
                }
                c.cluster_molecules = count_molecules(all, observations, extras, nullptr);
            }
            // gap: most frequent among the modal point's observations (first seen on ties)
            std::vector<std::pair<std::int32_t, std::int32_t>> gaps;
            for (std::uint32_t e = point_begin[best_point]; e < point_begin[best_point + 1]; ++e) {
                c.point_members.push_back(entries[e].index);
                const std::int32_t gap = observations[entries[e].index].gap;
                auto f = std::find_if(gaps.begin(), gaps.end(), [gap](const auto& x) { return x.first == gap; });
                if (f == gaps.end()) {
                    gaps.emplace_back(gap, 1);
                } else {
                    ++f->second;
                }
            }
            std::int32_t best_gap = gaps.front().first;
            std::int32_t best_count = gaps.front().second;
            for (const auto& x : gaps) {
                if (x.second > best_count) {
                    best_gap = x.first;
                    best_count = x.second;
                }
            }
            c.cluster.gap = best_gap;
            std::vector<std::int32_t> v1, v2;
            for (std::uint32_t e : mem) {
                v1.push_back(entries[e].p1);
                v2.push_back(entries[e].p2);
            }
            c.position_spread = std::max(median_abs_deviation(v1), median_abs_deviation(v2));
            retained.push_back(std::move(r));
        }
        gb = ge;
    }
    for (Retained& r : retained) {
        const GroupInfo& g = groups[static_cast<std::size_t>(r.group)];
        r.call.cluster.partners_first = hub[BinKey{g.c1, r.call.cluster.junction.first.pos / 50}];
        r.call.cluster.partners_second = hub[BinKey{g.c2, r.call.cluster.junction.second.pos / 50}];
    }

    // Marginal frequencies of each breakend position (any partner): a ligation joins two independent ends.
    struct Marginal {
        std::uint64_t group;  // chromosome and side
        std::int32_t pos;
        std::int64_t count;   // molecules with a breakend here
    };
    std::vector<Marginal> marginal;
    marginal.reserve(points.size() * 2);
    for (const Point& p : points) {
        const GroupInfo& g = groups[static_cast<std::size_t>(p.group)];
        marginal.push_back(Marginal{(static_cast<std::uint64_t>(static_cast<std::uint32_t>(g.c1)) << 8) |
                                        static_cast<unsigned char>(g.s1), p.p1, p.k});
        marginal.push_back(Marginal{(static_cast<std::uint64_t>(static_cast<std::uint32_t>(g.c2)) << 8) |
                                        static_cast<unsigned char>(g.s2), p.p2, p.k});
    }
    std::sort(marginal.begin(), marginal.end(), [](const Marginal& a, const Marginal& b) {
        return std::tie(a.group, a.pos) < std::tie(b.group, b.pos);
    });
    {
        std::size_t out = 0;
        for (std::size_t i = 0; i < marginal.size(); ++i) {
            if (out > 0 && marginal[out - 1].group == marginal[i].group && marginal[out - 1].pos == marginal[i].pos) {
                marginal[out - 1].count += marginal[i].count;
            } else {
                marginal[out++] = marginal[i];
            }
        }
        marginal.resize(out);
    }
    const std::int32_t cell = std::max<std::int32_t>(2, options.window);
    const std::int32_t half_width = cell / 2;
    // frequency with which a new molecule of the window has its breakend exactly at pos, own molecules left out.
    // wide: also the chance that two molecules of a window of +-kWideWindow share a breakend position (the
    // size biased frequency): the exact positions that coincide in several molecules are the frequent ones, and
    // other molecules at a position that has just been selected for its coincidence say little about how
    // frequent it is.
    constexpr std::int32_t kWideWindow = 5000;
    const auto frequency = [&](std::int32_t chrom, char side, std::int32_t pos, std::int64_t own, bool wide) {
        const std::uint64_t key = (static_cast<std::uint64_t>(static_cast<std::uint32_t>(chrom)) << 8) |
                                  static_cast<unsigned char>(side);
        const auto lower = std::lower_bound(marginal.begin(), marginal.end(), std::make_pair(key, pos - half_width),
                                            [](const Marginal& m, const std::pair<std::uint64_t, std::int32_t>& v) {
                                                return std::tie(m.group, m.pos) < std::tie(v.first, v.second);
                                            });
        std::int64_t window = 0, here = 0;
        for (auto it = lower; it != marginal.end() && it->group == key && it->pos <= pos + half_width; ++it) {
            window += it->count;
            if (it->pos == pos) {
                here = it->count;
            }
        }
        double size_biased = 0;
        if (wide) {
            std::int64_t n = 0;
            double pairs = 0;
            for (auto it = std::lower_bound(marginal.begin(), marginal.end(), std::make_pair(key, pos - kWideWindow),
                                            [](const Marginal& m, const std::pair<std::uint64_t, std::int32_t>& v) {
                                                return std::tie(m.group, m.pos) < std::tie(v.first, v.second);
                                            });
                 it != marginal.end() && it->group == key && it->pos <= pos + kWideWindow; ++it) {
                const std::int64_t c = it->pos == pos ? std::max<std::int64_t>(0, it->count - own) : it->count;
                n += c;
                pairs += static_cast<double>(c) * static_cast<double>(c - 1);
            }
            if (n >= 2) {
                size_biased = pairs / (static_cast<double>(n) * static_cast<double>(n - 1));
            }
        }
        const double hit = static_cast<double>(std::max<std::int64_t>(0, here - own)) + 1.0;
        // at least as many effective positions as the window is wide: a window without other splits
        // says nothing against a recurrence, it does not make every position equally likely to be hit
        const double total = static_cast<double>(std::max<std::int64_t>(window - own, cell)) + 1.0;
        return std::min(1.0, std::max(hit / total, size_biased));
    };

    // The empirical null: collisions of molecule pairs that share a window pair, per distance bin.
    {
        std::vector<CellRec> cells;
        cells.reserve(points.size());
        for (const Point& p : points) {
            const GroupInfo& g = groups[static_cast<std::size_t>(p.group)];
            const bool trans = g.c1 != g.c2;
            const int bin = null_bin_of(trans, std::abs(static_cast<std::int64_t>(p.p2) - p.p1));
            cells.push_back(CellRec{p.group, p.p1 / cell, p.p2 / cell, p.k, p.p1, p.p2,
                                    static_cast<std::uint8_t>(bin),
                                    static_cast<std::uint8_t>(g.c1 & 1)});
        }
        std::sort(cells.begin(), cells.end());
        for (std::size_t i = 0; i < cells.size();) {
            std::size_t e = i + 1;
            double total = cells[i].k;
            while (e < cells.size() && cells[e].group == cells[i].group && cells[e].c1 == cells[i].c1 &&
                   cells[e].c2 == cells[i].c2) {
                total += cells[e].k;
                ++e;
            }
            for (std::size_t t = i; t < e; ++t) {
                NullBin& nb = stage.null_curve[cells[t].bin];
                const double k = cells[t].k;
                const double pairs = k * (total - 1.0) / 2.0;
                const double coll = k * (k - 1.0) / 2.0;
                if (e - i > 1 || k > 1) {
                    const GroupInfo& g = groups[static_cast<std::size_t>(cells[t].group)];
                    nb.independent += pairs * frequency(g.c1, g.s1, cells[t].p1, cells[t].k, false) *
                                      frequency(g.c2, g.s2, cells[t].p2, cells[t].k, false);
                }
                nb.pairs[cells[t].half] += pairs;
                nb.collisions[cells[t].half] += coll;
                nb.pairs[2] += pairs;
                nb.collisions[2] += coll;
            }
            i = e;
        }
    }
    const auto rho_of = [&](int bin, int half) {
        constexpr double kMinPairs = 5000;
        const int first = bin == 0 ? 0 : 1;
        const int last = bin == 0 ? 0 : kNullBins - 1;
        const auto sums = [&](int which, int radius, double& pairs, double& coll) {
            pairs = coll = 0;
            for (int b = std::max(first, bin - radius); b <= std::min(last, bin + radius); ++b) {
                pairs += stage.null_curve[static_cast<std::size_t>(b)].pairs[which];
                coll += stage.null_curve[static_cast<std::size_t>(b)].collisions[which];
            }
        };
        double pairs = 0, coll = 0;
        // the other half of the chromosomes first, then all of them; the bin is widened until it has enough pairs
        for (int which : {1 - half, 2}) {
            if (which != 2 && !options.heldout) {
                continue;
            }
            const int max_radius = bin == 0 ? 0 : 8;
            for (int radius = 0; radius <= max_radius; ++radius) {
                sums(which, radius, pairs, coll);
                if (pairs >= kMinPairs) {
                    return (coll + 1.0) / (pairs + 1.0);
                }
            }
        }
        return (coll + 1.0) / (pairs + 1.0);
    };

    // Window counts and the tests.
    std::vector<MicrocCall*> tested;
    for (Retained& r : retained) {
        MicrocCall& c = r.call;
        const GroupInfo& g = groups[static_cast<std::size_t>(r.group)];
        const std::int32_t x1 = c.cluster.junction.first.pos;
        const std::int32_t x2 = c.cluster.junction.second.pos;
        const auto lo = std::lower_bound(points.begin(), points.end(), Point{r.group, x1 - half_width, INT32_MIN, 0},
                                         [](const Point& a, const Point& b) {
                                             return std::tie(a.group, a.p1, a.p2) < std::tie(b.group, b.p1, b.p2);
                                         });
        std::int32_t molecules = 0, distinct = 0;
        for (auto it = lo; it != points.end() && it->group == r.group && it->p1 <= x1 + half_width; ++it) {
            if (std::abs(it->p2 - x2) <= half_width) {
                molecules += it->k;
                ++distinct;
            }
        }
        if (options.density) {
            const double hint = options.density(g.c1, x1, g.c2, x2);
            if (hint > static_cast<double>(molecules)) {
                molecules = static_cast<std::int32_t>(std::min(hint, 1e9));
            }
        }
        c.window_molecules = molecules;
        c.window_points = distinct;
        const bool trans = g.c1 != g.c2;
        const int bin = null_bin_of(trans, std::abs(static_cast<std::int64_t>(x2) - x1));
        // beyond the window the two ends of a ligation are independent: product of the position frequencies
        const bool independent = trans || std::abs(static_cast<std::int64_t>(x2) - x1) >= cell;
        const double rho = independent ? frequency(g.c1, g.s1, x1, c.exact_molecules, true) *
                                             frequency(g.c2, g.s2, x2, c.exact_molecules, true)
                                       : rho_of(bin, g.c1 & 1);
        c.expected = std::max(0.0, static_cast<double>(molecules - 1)) * rho;
        if (c.exact_molecules >= 2) {
            c.p = std::min(1.0, static_cast<double>(distinct) * poisson_upper_tail(c.exact_molecules - 1, c.expected));
            tested.push_back(&c);
        }
    }
    // Benjamini-Hochberg over the calls with at least two exact molecules.
    std::stable_sort(tested.begin(), tested.end(), [](const MicrocCall* a, const MicrocCall* b) { return a->p < b->p; });
    const double m = static_cast<double>(tested.size());
    double running = 1.0;
    for (std::size_t i = tested.size(); i-- > 0;) {
        running = std::min(running, tested[i]->p * m / static_cast<double>(i + 1));
        tested[i]->q = running;
    }
    for (Retained& r : retained) {
        MicrocCall& c = r.call;
        const std::int32_t exact_needed =
            options.lower ? options.lower(options.min_exact, c.cluster.junction.first, c.cluster.junction.second)
                          : options.min_exact;
        if (c.exact_molecules >= exact_needed && c.q <= options.fdr) {
            c.klass = AssayClass::Genomic;
        } else if (c.exact_molecules >= 2) {
            c.klass = AssayClass::Uncertain;
        } else {
            c.klass = AssayClass::Ligation;
        }
    }
    stage.calls.reserve(retained.size());
    for (Retained& r : retained) {
        stage.calls.push_back(std::move(r.call));
    }
    std::stable_sort(stage.calls.begin(), stage.calls.end(), [](const MicrocCall& a, const MicrocCall& b) {
        return std::make_tuple(-a.exact_molecules, a.q, a.cluster.junction.first.chrom, a.cluster.junction.first.pos,
                               a.cluster.junction.second.chrom, a.cluster.junction.second.pos,
                               a.cluster.junction.first.side, a.cluster.junction.second.side) <
               std::make_tuple(-b.exact_molecules, b.q, b.cluster.junction.first.chrom, b.cluster.junction.first.pos,
                               b.cluster.junction.second.chrom, b.cluster.junction.second.pos,
                               b.cluster.junction.first.side, b.cluster.junction.second.side);
    });
    return stage;
}

namespace {
bool reported(const MicrocCall& c, const MicrocOptions& options) {
    const std::int32_t support_needed =
        options.lower ? options.lower(options.min_support, c.cluster.junction.first, c.cluster.junction.second)
                      : options.min_support;
    return c.cluster.support_dedup >= support_needed &&
           (c.klass != AssayClass::Ligation || options.keep_ligation);
}
}  // namespace

std::vector<std::uint64_t> microc_mate_names(const MicrocStage1& stage, const std::vector<MicrocExtra>& extras,
                                             const MicrocOptions& options) {
    std::vector<std::uint64_t> names;
    for (const MicrocCall& c : stage.calls) {
        if (!reported(c, options)) {
            continue;
        }
        for (std::uint32_t i : c.point_members) {
            names.push_back(extras[i].name_hash);
        }
    }
    std::sort(names.begin(), names.end());
    names.erase(std::unique(names.begin(), names.end()), names.end());
    return names;
}

void microc_stage2(MicrocStage1& stage, const std::vector<JunctionObservation>& observations,
                   const std::vector<MicrocExtra>& extras, const std::vector<MateHit>& hits,
                   const MicrocOptions& options) {
    for (MicrocCall& c : stage.calls) {
        if (!reported(c, options)) {
            continue;
        }
        std::vector<std::int32_t> component;
        const std::int32_t molecules = count_molecules(c.point_members, observations, extras, &component);
        struct Record {
            std::int32_t chrom, pos;
            std::uint8_t reverse, joints;
        };
        std::vector<std::vector<Record>> records(static_cast<std::size_t>(molecules));
        std::vector<std::vector<std::uint64_t>> names(static_cast<std::size_t>(molecules));
        std::vector<std::uint64_t> loci;
        for (std::size_t i = 0; i < c.point_members.size(); ++i) {
            const MicrocExtra& ex = extras[c.point_members[i]];
            auto& recs = records[static_cast<std::size_t>(component[i])];
            const bool known = std::any_of(recs.begin(), recs.end(), [&](const Record& r) {
                return r.chrom == ex.own_chrom && r.pos == ex.own_pos && r.reverse == ex.own_reverse;
            });
            if (!known) {
                recs.push_back(Record{ex.own_chrom, ex.own_pos, ex.own_reverse, ex.joints});
            }
            names[static_cast<std::size_t>(component[i])].push_back(ex.name_hash);
            for (std::uint64_t l : ex.other) {
                if (l != 0) {
                    loci.push_back(l);
                }
            }
        }
        std::int32_t multi = 0;
        for (std::size_t m = 0; m < records.size(); ++m) {
            std::sort(names[m].begin(), names[m].end());
            names[m].erase(std::unique(names[m].begin(), names[m].end()), names[m].end());
            std::int32_t joints = 0;
            for (const Record& r : records[m]) {
                joints += r.joints;
            }
            for (std::uint64_t name : names[m]) {
                auto range = std::equal_range(hits.begin(), hits.end(), MateHit{name, 0, 0, 0, 0, {}},
                                              [](const MateHit& a, const MateHit& b) { return a.name_hash < b.name_hash; });
                for (auto it = range.first; it != range.second; ++it) {
                    const bool known = std::any_of(records[m].begin(), records[m].end(), [&](const Record& r) {
                        return r.chrom == it->chrom && r.pos == it->pos && r.reverse == it->reverse;
                    });
                    if (known) {
                        continue;
                    }
                    joints += it->joints;
                    for (std::uint64_t l : it->loci) {
                        if (l != 0) {
                            loci.push_back(l);
                        }
                    }
                }
            }
            if (joints >= 2) {
                ++multi;
            }
        }
        std::sort(loci.begin(), loci.end());
        loci.erase(std::unique(loci.begin(), loci.end()), loci.end());
        c.partner_loci = static_cast<std::int32_t>(loci.size());
        c.multi_joint_molecules = multi;
    }
}

MultiJointRate multi_joint_rate(std::vector<ReadJoints> reads, const std::vector<std::uint64_t>& excluded) {
    std::sort(reads.begin(), reads.end(), [](const ReadJoints& a, const ReadJoints& b) { return a.name_hash < b.name_hash; });
    MultiJointRate out;
    for (std::size_t i = 0; i < reads.size();) {
        std::size_t e = i;
        std::int32_t joints = 0;
        while (e < reads.size() && reads[e].name_hash == reads[i].name_hash) {
            joints += reads[e].joints;
            ++e;
        }
        const bool inside = std::binary_search(excluded.begin(), excluded.end(), reads[i].name_hash);
        ++out.split_pairs;
        out.multi_pairs += joints >= 2 ? 1 : 0;
        if (!inside) {
            ++out.split_pairs_outside;
            out.multi_pairs_outside += joints >= 2 ? 1 : 0;
        }
        i = e;
    }
    return out;
}

std::string format_null_curve(const std::vector<NullBin>& curve) {
    std::string out = "bin\tlower_distance\tpairs_half0\tcollisions_half0\tpairs_half1\tcollisions_half1\tpairs_all\t"
                      "collisions_all\trho_all\tcollisions_independent\trho_independent\n";
    char buf[512];
    for (const NullBin& b : curve) {
        if (b.pairs[2] <= 0 && b.collisions[2] <= 0) {
            continue;
        }
        std::snprintf(buf, sizeof buf, "%d\t%.0f\t%.1f\t%.0f\t%.1f\t%.0f\t%.1f\t%.0f\t%.6g\t%.4g\t%.6g\n", b.index,
                      null_bin_lower_distance(b.index), b.pairs[0], b.collisions[0], b.pairs[1], b.collisions[1],
                      b.pairs[2], b.collisions[2], b.collisions[2] / std::max(b.pairs[2], 1e-9), b.independent,
                      b.independent / std::max(b.pairs[2], 1e-9));
        out += buf;
    }
    return out;
}

}  // namespace hicx::sv
