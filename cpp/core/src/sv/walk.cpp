#include "hicx/sv/walk.hpp"

#include <algorithm>

namespace hicx::sv {

void to_read_frame(std::vector<Segment>& segments, std::int32_t read_length, bool primary_reverse) {
    if (!primary_reverse) {
        return;
    }
    for (Segment& s : segments) {
        const std::int32_t qs = read_length - s.qe;
        const std::int32_t qe = read_length - s.qs;
        s.qs = qs;
        s.qe = qe;
        s.same_strand = !s.same_strand;
    }
}

void filter_pieces(std::vector<Segment>& segments, std::int32_t min_mapq, std::int32_t min_len) {
    segments.erase(std::remove_if(segments.begin(), segments.end(),
                                  [&](const Segment& s) { return s.mapq < min_mapq || s.query_length() < min_len; }),
                   segments.end());
}

void sort_by_query_start(std::vector<Segment>& segments) {
    std::stable_sort(segments.begin(), segments.end(),
                     [](const Segment& a, const Segment& b) { return a.qs < b.qs; });
}

Segment flipped(const Segment& s) {
    Segment out = s;
    out.same_strand = !s.same_strand;
    out.qs = -s.qe;
    out.qe = -s.qs;
    return out;
}

void merge_contiguous(std::vector<Segment>& segments, std::int32_t min_event, std::vector<char>* edge_values) {
    std::vector<Segment> out;
    out.reserve(segments.size());
    std::vector<char> kept_values;
    for (std::size_t i = 0; i < segments.size(); ++i) {
        const Segment& s = segments[i];
        if (!out.empty()) {
            Segment& p = out.back();
            if (p.chrom == s.chrom && p.same_strand == s.same_strand) {
                const std::int64_t d = s.same_strand ? s.rs - p.re : p.rs - s.re;
                if (-static_cast<std::int64_t>(min_event) < d && d < static_cast<std::int64_t>(min_event)) {
                    p.rs = std::min(p.rs, s.rs);
                    p.re = std::max(p.re, s.re);
                    p.qe = s.qe;
                    continue;
                }
            }
            if (edge_values != nullptr) {
                kept_values.push_back((*edge_values)[i - 1]);
            }
        }
        out.push_back(s);
    }
    segments = std::move(out);
    if (edge_values != nullptr) {
        *edge_values = std::move(kept_values);
    }
}

std::int32_t count_loci(const std::vector<Segment>& segments) {
    std::vector<std::pair<std::int32_t, std::int64_t>> loci;
    for (const Segment& s : segments) {
        const bool known = std::any_of(loci.begin(), loci.end(), [&](const auto& l) {
            return l.first == s.chrom && std::llabs(s.rs - l.second) < 1000;
        });
        if (!known) {
            loci.emplace_back(s.chrom, s.rs);
        }
    }
    return static_cast<std::int32_t>(loci.size());
}

bool is_fold_back(const Segment& a, const Segment& b) {
    return a.chrom == b.chrom && a.same_strand != b.same_strand && a.rs < b.re && b.rs < a.re;
}

Walk join_mates(const Walk& read1, const Walk& read2, std::int32_t min_event) {
    Walk walk;
    walk.segments = read1.segments;
    for (auto it = read2.segments.rbegin(); it != read2.segments.rend(); ++it) {
        walk.segments.push_back(flipped(*it));
    }
    walk.edges = read1.edges;
    const bool both = !read1.segments.empty() && !read2.segments.empty();
    if (both) {
        walk.edges.push_back(kEdgeMateGap);
    }
    walk.edges.append(read2.edges.rbegin(), read2.edges.rend());
    if (both) {
        const std::size_t n1 = read1.segments.size();
        Segment& x = walk.segments[n1 - 1];
        const Segment& y = walk.segments[n1];
        if (x.chrom == y.chrom && x.same_strand == y.same_strand && x.rs < y.re + min_event &&
            y.rs < x.re + min_event) {
            x.rs = std::min(x.rs, y.rs);
            x.re = std::max(x.re, y.re);
            x.qe = y.qe;
            walk.segments.erase(walk.segments.begin() + static_cast<std::ptrdiff_t>(n1));
            walk.edges.erase(n1 - 1, 1);
        }
    }
    return walk;
}

void append_segment_text(std::string& out, const Segment& s, const std::string& chrom_name) {
    out += chrom_name;
    out.push_back(':');
    out += std::to_string(s.rs);
    out.push_back('-');
    out += std::to_string(s.re);
    out.push_back(':');
    out.push_back(s.same_strand ? '+' : '-');
}

void append_walk_text(std::string& out, const Walk& walk, const std::vector<std::string>& chrom_names) {
    append_segment_text(out, walk.segments[0], chrom_names[static_cast<std::size_t>(walk.segments[0].chrom)]);
    for (std::size_t i = 1; i < walk.segments.size(); ++i) {
        out.push_back(walk.edges[i - 1]);
        append_segment_text(out, walk.segments[i], chrom_names[static_cast<std::size_t>(walk.segments[i].chrom)]);
    }
}

bool genomic_edge_observation(const std::vector<Segment>& segments, std::size_t i, std::int32_t min_event,
                              JunctionObservation& out) {
    const Breakend x = leaving_breakend(segments[i]);
    const Breakend y = entering_breakend(segments[i + 1]);
    if (x.chrom == y.chrom && std::abs(x.pos - y.pos) < min_event) {
        return false;
    }
    out.junction = BreakendPair{x, y};
    out.dedup = molecule_ends(segments);
    out.gap = 0;
    return true;
}

}  // namespace hicx::sv
