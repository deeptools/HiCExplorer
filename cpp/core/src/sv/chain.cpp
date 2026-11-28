#include "hicx/sv/chain.hpp"

#include <algorithm>
#include <cctype>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <set>
#include <stdexcept>
#include <tuple>
#include <unordered_map>

#include "hicx/bam_file.hpp"
#include "hicx/gz_text.hpp"
#include "hicx/parallel.hpp"
#include "hicx/sv/phase.hpp"

namespace hicx::sv {
namespace {

constexpr std::int64_t kWin = 50'000;
constexpr int kShifts[6] = {-4, -3, -2, 2, 3, 4};
constexpr std::int32_t kContactMapq = 30;

struct Breakend {
    std::string chrom;
    std::int64_t pos = 0;
    char side = 'L';
    friend bool operator<(const Breakend& a, const Breakend& b) {
        return std::tie(a.chrom, a.pos, a.side) < std::tie(b.chrom, b.pos, b.side);
    }
    friend bool operator==(const Breakend& a, const Breakend& b) {
        return a.chrom == b.chrom && a.pos == b.pos && a.side == b.side;
    }
};

struct Junction {
    Breakend a;
    Breakend b;
    std::int64_t support = 0;
    [[nodiscard]] const Breakend& end(int e) const { return e == 0 ? a : b; }
};

using EndRef = std::pair<std::size_t, int>;  // (junction, end)

struct End {
    std::int64_t pos;
    char side;
    std::size_t junction;
    int end;
    friend bool operator<(const End& a, const End& b) {
        return std::tie(a.pos, a.side, a.junction, a.end) < std::tie(b.pos, b.side, b.junction, b.end);
    }
};

struct Candidate {
    std::string chrom;
    std::int64_t pr = 0;
    std::int64_t pl = 0;
    EndRef je1;
    EndRef je2;
    Breakend A;
    Breakend B;
};

struct Scored {
    double enrich = 0;
    std::int64_t rr = 0;
    double ctrl = 0;
    Candidate c;
    std::int64_t expected = 0;
};

std::vector<std::string> split_tab(const std::string& line) {
    std::vector<std::string> f;
    std::size_t start = 0;
    for (;;) {
        const std::size_t at = line.find('\t', start);
        if (at == std::string::npos) {
            f.push_back(line.substr(start));
            return f;
        }
        f.push_back(line.substr(start, at - start));
        start = at + 1;
    }
}

std::int64_t to_int(const std::string& text, const std::string& path) {
    try {
        std::size_t used = 0;
        const std::int64_t v = std::stoll(text, &used);
        if (used != text.size()) {
            throw std::invalid_argument("trailing");
        }
        return v;
    } catch (const std::exception&) {
        throw std::runtime_error("not an integer: '" + text + "' in " + path);
    }
}

bool all_digits(const std::string& s) {
    return !s.empty() && std::all_of(s.begin(), s.end(), [](unsigned char c) { return std::isdigit(c) != 0; });
}

std::vector<Junction> load_calls(const std::vector<std::string>& paths, std::int32_t min_support,
                                 const RegionSet* regions = nullptr, std::int32_t lowered_support = 0) {
    std::vector<Junction> js;
    for (const std::string& path : paths) {
        text::LineReader lines(path);
        std::string line;
        while (lines.next(line)) {
            if (line.empty() || line[0] == '#' || line.rfind("chrom1", 0) == 0) {
                continue;
            }
            const std::vector<std::string> f = split_tab(line);
            if (f.size() < 8) {
                throw std::runtime_error("junction table '" + path + "': a line has fewer than 8 columns");
            }
            std::int32_t threshold = min_support;
            if (regions != nullptr && lowered_support > 0 &&
                (regions->contains(f[0], to_int(f[1], path)) || regions->contains(f[3], to_int(f[4], path)))) {
                threshold = std::min(threshold, lowered_support);
            }
            if (to_int(f[7], path) < threshold) {
                continue;
            }
            if (f.size() > 11 && all_digits(f[10]) && (to_int(f[10], path) > 3 || to_int(f[11], path) > 3)) {
                continue;  // hub breakend (ligation / repeat)
            }
            Junction j;
            j.a = Breakend{f[0], to_int(f[1], path), f[2].empty() ? 'L' : f[2][0]};
            j.b = Breakend{f[3], to_int(f[4], path), f[5].empty() ? 'L' : f[5][0]};
            j.support = to_int(f[7], path);
            bool duplicate = false;
            const std::size_t from = js.size() > 50 ? js.size() - 50 : 0;
            for (std::size_t k = from; k < js.size() && !duplicate; ++k) {
                const Junction& x = js[k];
                duplicate = std::llabs(j.a.pos - x.a.pos) < 20 && std::llabs(j.b.pos - x.b.pos) < 20 &&
                            j.a.chrom == x.a.chrom && j.b.chrom == x.b.chrom;
            }
            if (!duplicate) {
                js.push_back(std::move(j));
            }
        }
    }
    return js;
}

// Mate positions of the reads in one window, per mate chromosome, sorted.
struct Mates {
    std::vector<std::vector<std::int64_t>> pos;  // by tid

    [[nodiscard]] std::int64_t count(std::int32_t tid, std::int64_t lo, std::int64_t hi) const {
        if (tid < 0) {
            return 0;
        }
        const auto& v = pos[static_cast<std::size_t>(tid)];
        return std::lower_bound(v.begin(), v.end(), hi) - std::lower_bound(v.begin(), v.end(), lo);
    }
};

std::pair<std::int64_t, std::int64_t> retained(std::int64_t pos, char side) {
    return side == 'L' ? std::make_pair(pos - kWin, pos + 1) : std::make_pair(pos, pos + kWin);
}

bool informative(const Candidate& c) {
    return !(c.A.chrom == c.B.chrom && std::llabs(c.A.pos - c.B.pos) < 4 * kWin);
}

}  // namespace

ChainResult chain_junctions(const ChainOptions& options) {
    // The header of the contact BAM: the references and lengths for the intervals.
    std::string bam_path = options.contact_bam;
    std::vector<std::string> references;
    SelectedResources selected;
    {
        BamReader header(bam_path);
        header.load_index();
        references = header.references();
        const SelectionRequest& wanted = options.selection;
        if (!wanted.region_files.empty() || !wanted.problem_files.empty() || !wanted.resources.empty() ||
            !wanted.species.empty()) {
            selected = select_resources(wanted, header.references(), header.lengths());
        }
    }
    if (options.region_min_support > 0 && !selected.has_regions) {
        throw std::runtime_error("--regionMinSupport needs intervals (--regionsFile or a region resource)");
    }
    if (!selected.sequences.empty() || !selected.classification.empty()) {
        throw std::runtime_error("hicChainStructuralVariants takes region resources only; a sequence resource was given");
    }
    const RegionSet* region_set = selected.has_regions ? &selected.regions : nullptr;
    const RegionSet* problem_set = selected.has_problem ? &selected.problem : nullptr;
    const std::vector<Junction> js = load_calls(options.calls, options.min_support, region_set, options.region_min_support);
    const auto touches = [](const RegionSet* set, const Junction& j) {
        return set != nullptr && (set->contains(j.a.chrom, j.a.pos) || set->contains(j.b.chrom, j.b.pos));
    };
    std::vector<char> junction_in_region(js.size(), 0);
    std::vector<char> junction_in_problem(js.size(), 0);
    for (std::size_t i = 0; i < js.size(); ++i) {
        junction_in_region[i] = touches(region_set, js[i]) ? 1 : 0;
        junction_in_problem[i] = touches(problem_set, js[i]) ? 1 : 0;
    }

    // Breakends per chromosome (in order of first appearance), sorted.
    std::vector<std::string> chrom_order;
    std::map<std::string, std::vector<End>> ends;
    for (std::size_t i = 0; i < js.size(); ++i) {
        for (int e = 0; e < 2; ++e) {
            const Breakend& b = js[i].end(e);
            if (ends.find(b.chrom) == ends.end()) {
                chrom_order.push_back(b.chrom);
            }
            ends[b.chrom].push_back(End{b.pos, b.side, i, e});
        }
    }
    std::vector<Candidate> cands;
    for (const std::string& chrom : chrom_order) {
        std::vector<End>& v = ends[chrom];
        std::sort(v.begin(), v.end());
        std::vector<End> rs;
        std::vector<End> ls;
        for (const End& e : v) {
            (e.side == 'R' ? rs : ls).push_back(e);
        }
        for (const End& r : rs) {
            std::size_t k = static_cast<std::size_t>(
                std::upper_bound(ls.begin(), ls.end(), r.pos, [](std::int64_t p, const End& e) { return p < e.pos; }) -
                ls.begin());
            while (k < ls.size() && ls[k].pos - r.pos <= options.max_segment) {
                const End& l = ls[k];
                if (l.junction != r.junction) {
                    Candidate c;
                    c.chrom = chrom;
                    c.pr = r.pos;
                    c.pl = l.pos;
                    c.je1 = {r.junction, r.end};
                    c.je2 = {l.junction, l.end};
                    c.A = js[r.junction].end(1 - r.end);
                    c.B = js[l.junction].end(1 - l.end);
                    cands.push_back(std::move(c));
                }
                ++k;
            }
        }
    }

    // Candidates grouped by their outer breakend A, in order of first appearance.
    std::vector<std::vector<std::size_t>> groups;
    {
        std::map<Breakend, std::size_t> group_of;
        for (std::size_t i = 0; i < cands.size(); ++i) {
            const auto [it, added] = group_of.try_emplace(cands[i].A, groups.size());
            if (added) {
                groups.emplace_back();
            }
            groups[it->second].push_back(i);
        }
    }
    std::vector<std::vector<Scored>> scored_groups(groups.size());
    std::unordered_map<std::string, std::int32_t> tid_of;
    for (std::size_t i = 0; i < references.size(); ++i) {
        tid_of.emplace(references[i], static_cast<std::int32_t>(i));
    }
    const auto tid_for = [&](const std::string& name) {
        const auto it = tid_of.find(name);
        return it == tid_of.end() ? -1 : it->second;
    };
    parallel_for(groups.size(), std::max(1U, options.threads), [&](std::size_t g) {
        BamReader& bam = thread_bam_reader(bam_path);
        const Breakend& A = cands[groups[g].front()].A;
        const std::int32_t a_tid = tid_for(A.chrom);
        if (a_tid < 0) {
            throw std::runtime_error("'" + A.chrom + "' is not a reference of " + bam_path);
        }
        const auto [lo, hi] = retained(A.pos, A.side);
        Mates m;
        m.pos.resize(references.size());
        bam.fetch(a_tid, std::max<std::int64_t>(0, lo), hi);
        BamRecord record;
        while (bam.read(record)) {
            const std::uint16_t flag = record.flag();
            if ((flag & (0x100 | 0x800 | 0x400)) != 0 || record.mapq() < kContactMapq || (flag & 0x1) == 0 ||
                (flag & 0x8) != 0 || record.pos() < lo) {
                continue;
            }
            std::int64_t mq = 0;
            if (record.tag_int("MQ", mq) && mq < kContactMapq) {
                continue;
            }
            if (record.mate_tid() < 0) {
                continue;
            }
            m.pos[static_cast<std::size_t>(record.mate_tid())].push_back(record.mate_pos());
        }
        for (auto& v : m.pos) {
            std::sort(v.begin(), v.end());
        }
        for (const std::size_t ci : groups[g]) {
            const Candidate& c = cands[ci];
            const std::int32_t b_tid = tid_for(c.B.chrom);
            const auto [blo, bhi] = retained(c.B.pos, c.B.side);
            Scored s;
            s.c = c;
            s.rr = m.count(b_tid, blo, bhi);
            std::int64_t shifted = 0;
            for (const int k : kShifts) {
                shifted += m.count(b_tid, blo + k * kWin, bhi + k * kWin);
            }
            s.ctrl = static_cast<double>(shifted) / 6.0;
            s.enrich = (static_cast<double>(s.rr) + 1.0) / (s.ctrl + 1.0);
            const std::int64_t seg = c.pl - c.pr;
            s.expected = A.side == 'L' ? m.count(a_tid, A.pos + seg, A.pos + seg + kWin)
                                       : m.count(a_tid, A.pos - seg - kWin, A.pos - seg);
            scored_groups[g].push_back(std::move(s));
        }
    });
    release_thread_bam_reader();

    std::vector<Scored> scored;
    for (auto& g : scored_groups) {
        for (Scored& s : g) {
            scored.push_back(std::move(s));
        }
    }
    std::stable_sort(scored.begin(), scored.end(), [](const Scored& x, const Scored& y) {
        const bool ix = informative(x.c);
        const bool iy = informative(y.c);
        if (ix != iy) {
            return ix;
        }
        return x.enrich > y.enrich;
    });

    std::set<EndRef> used;
    std::vector<const Scored*> links;
    for (const Scored& s : scored) {
        const Candidate& c = s.c;
        if (used.count(c.je1) != 0 || used.count(c.je2) != 0) {
            continue;
        }
        std::int64_t min_contacts = options.min_contacts;
        if (options.region_min_support > 0 && (junction_in_region[c.je1.first] != 0 || junction_in_region[c.je2.first] != 0)) {
            min_contacts = std::min<std::int64_t>(min_contacts, options.region_min_support);
        }
        if (informative(c)) {
            if (s.enrich < options.min_enrich || s.rr < min_contacts ||
                static_cast<double>(s.rr) < options.min_expected * static_cast<double>(s.expected)) {
                continue;
            }
        } else if (c.pl - c.pr < 50) {  // reciprocal overlap, not a segment
            continue;
        }
        used.insert(c.je1);
        used.insert(c.je2);
        links.push_back(&s);
    }

    ChainResult result;
    result.junctions = js.size();
    result.candidates = cands.size();
    std::string& lt = result.links_table;
    lt = "outer_A\tsegment\tsegment_len\touter_B\tclass\tsupport_A\tsupport_B\trr\tctrl\tenrich\texpected";
    if (selected.has_regions) {
        lt += "\tin_region";
    }
    if (selected.has_problem) {
        lt += "\tin_problem_region";
    }
    lt += "\n";
    std::vector<std::string> link_rows;  // one per link, in order; the flags and the choice of the chains come later
    for (const Scored* sp : links) {
        const Scored& s = *sp;
        const Candidate& c = s.c;
        std::string cls;
        if (c.A.chrom == c.chrom && c.chrom == c.B.chrom && c.A.pos < c.pr && c.B.pos > c.pl && c.A.side == 'L' &&
            c.B.side == 'R') {
            cls = "adjacent_deletions";
        } else {
            cls = c.pl - c.pr <= options.templated ? "templated_insertion" : "segment_link";
        }
        if (c.A.chrom == c.B.chrom && std::llabs(c.A.pos - c.B.pos) < 4 * kWin) {
            cls += "(contacts_uninformative)";
        }
        char num[64];
        std::string ctrl;
        std::snprintf(num, sizeof num, "%.1f", s.ctrl);
        ctrl = num;
        std::snprintf(num, sizeof num, "%.2f", s.enrich);
        const std::string enrich = num;
        std::string row = c.A.chrom + ":" + std::to_string(c.A.pos) + c.A.side + "\t" + c.chrom + ":" + std::to_string(c.pr) + "-" +
              std::to_string(c.pl) + "\t" + std::to_string(c.pl - c.pr) + "\t" + c.B.chrom + ":" +
              std::to_string(c.B.pos) + c.B.side + "\t" + cls + "\t" + std::to_string(js[c.je1.first].support) + "\t" +
              std::to_string(js[c.je2.first].support) + "\t" + std::to_string(s.rr) + "\t" + ctrl + "\t" + enrich +
              "\t" + std::to_string(s.expected);
        link_rows.push_back(std::move(row));
    }

    // Chains: junctions are nodes, links are edges.
    std::vector<std::size_t> adj_order;
    std::map<std::size_t, std::vector<std::pair<std::size_t, std::string>>> adj;
    const auto add = [&](std::size_t from, std::size_t to, const std::string& seg) {
        if (adj.find(from) == adj.end()) {
            adj_order.push_back(from);
        }
        adj[from].emplace_back(to, seg);
    };
    for (const Scored* sp : links) {
        const Candidate& c = sp->c;
        const std::string seg = c.chrom + ":" + std::to_string(c.pr) + "-" + std::to_string(c.pl);
        add(c.je1.first, c.je2.first, seg);
        add(c.je2.first, c.je1.first, seg);
    }
    std::set<std::size_t> seen;
    std::vector<std::pair<std::vector<std::size_t>, std::vector<std::string>>> chains;
    const auto walk = [&](std::size_t start) {
        std::vector<std::size_t> path{start};
        std::vector<std::string> segs;
        std::size_t cur = start;
        bool has_prev = false;
        std::size_t prev = 0;
        seen.insert(start);
        for (;;) {
            const std::pair<std::size_t, std::string>* next = nullptr;
            for (const auto& edge : adj[cur]) {
                if ((!has_prev || edge.first != prev) && seen.count(edge.first) == 0) {
                    next = &edge;
                    break;
                }
            }
            if (next == nullptr) {
                break;
            }
            segs.push_back(next->second);
            path.push_back(next->first);
            seen.insert(next->first);
            prev = cur;
            has_prev = true;
            cur = next->first;
        }
        chains.emplace_back(std::move(path), std::move(segs));
    };
    std::vector<std::size_t> by_degree = adj_order;
    std::stable_sort(by_degree.begin(), by_degree.end(),
                     [&](std::size_t x, std::size_t y) { return adj[x].size() < adj[y].size(); });
    for (const std::size_t start : by_degree) {
        if (seen.count(start) != 0 || adj[start].size() > 1) {
            continue;
        }
        walk(start);
    }
    for (const std::size_t i : adj_order) {  // cycles
        if (seen.count(i) == 0) {
            walk(i);
        }
    }
    std::stable_sort(chains.begin(), chains.end(),
                     [](const auto& x, const auto& y) { return x.first.size() > y.first.size(); });
    // Chains and links of the intervals: in restrict mode a chain is kept, with its links, when one of
    // its junctions has a breakend in an interval.
    const bool restrict_chains = selected.has_regions && options.regions_mode != "relax";
    std::vector<char> keep_chain(chains.size(), 1);
    std::vector<std::size_t> chain_of(js.size(), 0);
    for (std::size_t k = 0; k < chains.size(); ++k) {
        bool any = false;
        for (const std::size_t j : chains[k].first) {
            chain_of[j] = k;
            any = any || junction_in_region[j] != 0;
        }
        if (restrict_chains && !any) {
            keep_chain[k] = 0;
            ++result.chains_outside;
        }
    }
    for (std::size_t i = 0; i < links.size(); ++i) {
        const Candidate& c = links[i]->c;
        if (keep_chain[chain_of[c.je1.first]] == 0) {
            continue;
        }
        lt += link_rows[i];
        if (selected.has_regions) {
            lt += (junction_in_region[c.je1.first] != 0 || junction_in_region[c.je2.first] != 0) ? "\t1" : "\t0";
        }
        if (selected.has_problem) {
            lt += (junction_in_problem[c.je1.first] != 0 || junction_in_problem[c.je2.first] != 0) ? "\t1" : "\t0";
        }
        lt += "\n";
        ++result.links;
    }
    result.region_column = selected.has_regions;
    result.problem_column = selected.has_problem;
    result.messages = selected.messages;
    result.chains = chains.size() - result.chains_outside;
    std::string& ct = result.chains_table;
    ct = "chain\tn_junctions\tjunctions\tsegments";
    if (selected.has_regions) {
        ct += "\tin_region";
    }
    if (selected.has_problem) {
        ct += "\tin_problem_region";
    }
    ct += "\n";
    for (std::size_t k = 0; k < chains.size(); ++k) {
        if (keep_chain[k] == 0) {
            continue;
        }
        std::string jt;
        for (std::size_t n = 0; n < chains[k].first.size(); ++n) {
            const Junction& j = js[chains[k].first[n]];
            if (n != 0) {
                jt += ';';
            }
            jt += j.a.chrom + ":" + std::to_string(j.a.pos) + j.a.side + "|" + j.b.chrom + ":" +
                  std::to_string(j.b.pos) + j.b.side;
        }
        std::string segs;
        for (std::size_t n = 0; n < chains[k].second.size(); ++n) {
            if (n != 0) {
                segs += ';';
            }
            segs += chains[k].second[n];
        }
        ct += "C" + std::to_string(k + 1) + "\t" + std::to_string(chains[k].first.size()) + "\t" + jt + "\t" + segs;
        const auto any_of = [&](const std::vector<char>& flags) {
            return std::any_of(chains[k].first.begin(), chains[k].first.end(),
                               [&](std::size_t j) { return flags[j] != 0; });
        };
        if (selected.has_regions) {
            ct += any_of(junction_in_region) ? "\t1" : "\t0";
        }
        if (selected.has_problem) {
            ct += any_of(junction_in_problem) ? "\t1" : "\t0";
        }
        ct += "\n";
    }
    return result;
}

}  // namespace hicx::sv
