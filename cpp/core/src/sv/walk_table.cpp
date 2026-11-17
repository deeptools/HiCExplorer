#include "hicx/sv/walk_table.hpp"

#include <algorithm>
#include <cstdlib>
#include <stdexcept>

#include "hicx/sv/alignment.hpp"

namespace hicx::sv {

void make_walk_items(const std::vector<Segment>& pieces, const std::vector<std::string>& alts,
                     std::size_t walk_uniques, std::int32_t read_length, const std::string* sequenced,
                     const WalkTableOptions& options, std::vector<WalkItem>& items) {
    items.clear();
    const auto alt_of = [&](std::size_t j) { return j < alts.size() ? alts[j] : std::string(); };
    std::vector<std::pair<std::int32_t, std::int32_t>> covered;
    std::vector<std::size_t> unique_order;
    for (std::size_t j = 0; j < pieces.size(); ++j) {
        const Segment& p = pieces[j];
        if (p.query_length() < options.min_len) {
            continue;
        }
        if (p.mapq >= options.min_mapq) {
            unique_order.push_back(j);
            continue;
        }
        WalkItem item;
        item.seg = p;
        item.status = SegmentStatus::Multi;
        item.alt = alt_of(j);
        covered.emplace_back(p.qs, p.qe);
        items.push_back(std::move(item));
    }
    // Same order as the walk: stable by query start, then the merge of
    // merge_contiguous (same chromosome and strand, gap strictly inside +-min_event).
    std::stable_sort(unique_order.begin(), unique_order.end(),
                     [&](std::size_t a, std::size_t b) { return pieces[a].qs < pieces[b].qs; });
    std::int32_t group = -1;
    Segment merged;
    for (std::size_t j : unique_order) {
        const Segment& s = pieces[j];
        bool joins = false;
        if (group >= 0 && merged.chrom == s.chrom && merged.same_strand == s.same_strand) {
            const std::int64_t d = s.same_strand ? s.rs - merged.re : merged.rs - s.re;
            joins = -static_cast<std::int64_t>(options.min_event) < d && d < static_cast<std::int64_t>(options.min_event);
        }
        if (joins) {
            merged.rs = std::min(merged.rs, s.rs);
            merged.re = std::max(merged.re, s.re);
        } else {
            ++group;
            merged = s;
        }
        WalkItem item;
        item.seg = s;
        item.status = SegmentStatus::Unique;
        item.unique_index = group;
        item.alt = alt_of(j);
        covered.emplace_back(s.qs, s.qe);
        items.push_back(std::move(item));
    }
    if (static_cast<std::size_t>(group + 1) != walk_uniques) {
        throw std::runtime_error("internal error: walk table and walk disagree on the number of segments");
    }
    const auto add_unplaced = [&](std::int32_t begin, std::int32_t end) {
        if (end - begin < options.min_len) {
            return;
        }
        WalkItem item;
        item.status = SegmentStatus::Unplaced;
        item.seg.qs = begin;
        item.seg.qe = end;
        item.seg.chrom = -1;
        if (sequenced != nullptr && end - begin <= options.max_unplaced_seq && begin >= 0 &&
            static_cast<std::size_t>(end) <= sequenced->size()) {
            item.seq = sequenced->substr(static_cast<std::size_t>(begin), static_cast<std::size_t>(end - begin));
        }
        items.push_back(std::move(item));
    };
    std::sort(covered.begin(), covered.end());
    if (covered.empty()) {
        if (read_length >= 0) {
            add_unplaced(0, read_length);
        }
    } else {
        std::int32_t position = read_length >= 0 ? 0 : covered.front().first;
        for (const auto& [qs, qe] : covered) {
            add_unplaced(position, qs);
            position = std::max(position, qe);
        }
        if (read_length >= 0) {
            add_unplaced(position, read_length);
        }
    }
    // Read order; unique before multi before unplaced at equal start. The unique
    // pieces keep the order of the walk.
    std::stable_sort(items.begin(), items.end(), [](const WalkItem& a, const WalkItem& b) {
        if (a.seg.qs != b.seg.qs) {
            return a.seg.qs < b.seg.qs;
        }
        return static_cast<int>(a.status) < static_cast<int>(b.status);
    });
}

namespace {

struct Row {
    const WalkItem* item;
    bool second;       // item of mate 2 (walk orientation is the reverse of the read)
    std::int32_t w;    // index of the segment in the walk, -1 for multi and unplaced
};

}  // namespace

void append_walk_rows(std::string& out, std::int64_t molecule, const std::string& read_name,
                      const std::vector<WalkItem>& first, const std::vector<WalkItem>* second, const Walk& walk,
                      const std::vector<std::int32_t>& edge_obs, const std::vector<std::string>& chrom_names,
                      const WalkTableOptions& options) {
    // Number of segments of the walk per read (merged pieces count once).
    std::int32_t n1 = 0;
    std::int32_t n2 = 0;
    for (const WalkItem& it : first) {
        n1 = std::max(n1, it.unique_index + 1);
    }
    if (second != nullptr) {
        for (const WalkItem& it : *second) {
            n2 = std::max(n2, it.unique_index + 1);
        }
    }
    // join_mates merged the last segment of mate 1 and the first of mate 2: both
    // keep their rows here, with the index of the merged segment.
    const bool merged = n1 > 0 && n2 > 0 && static_cast<std::int32_t>(walk.segments.size()) == n1 + n2 - 1;
    std::vector<Row> rows;
    for (const WalkItem& it : first) {
        rows.push_back(Row{&it, false, it.status == SegmentStatus::Unique ? it.unique_index : -1});
    }
    if (second != nullptr) {
        for (auto it = second->rbegin(); it != second->rend(); ++it) {
            std::int32_t w = -1;
            if (it->status == SegmentStatus::Unique) {
                w = n1 + (n2 - 1 - it->unique_index) - (merged ? 1 : 0);
            }
            rows.push_back(Row{&*it, true, w});
        }
    }
    if (rows.empty()) {
        return;
    }
    // The last row of each walk segment carries its outgoing edge and junction.
    std::vector<char> last_of_segment(rows.size(), 0);
    for (std::size_t i = 0; i < rows.size(); ++i) {
        if (rows[i].w < 0) {
            continue;
        }
        bool later = false;
        for (std::size_t k = i + 1; k < rows.size() && !later; ++k) {
            later = rows[k].w == rows[i].w;
        }
        last_of_segment[i] = later ? 0 : 1;
    }
    const auto walk_frame = [](const Row& r) { return r.second ? flipped(r.item->seg) : r.item->seg; };
    for (std::size_t i = 0; i < rows.size(); ++i) {
        const Row& r = rows[i];
        const WalkItem& item = *r.item;
        out += std::to_string(molecule);
        out.push_back('\t');
        out += read_name;
        out.push_back('\t');
        out += std::to_string(i);
        out.push_back('\t');
        out += second == nullptr ? "read" : (r.second ? "m2" : "m1");
        out.push_back('\t');
        if (item.status == SegmentStatus::Unplaced) {
            out += "unplaced\t.\t-1\t-1\t.\t";
            out += std::to_string(item.seg.qs);
            out.push_back('\t');
            out += std::to_string(item.seg.qe);
            out += "\t-1\t.\t";
        } else {
            const Segment geometry = walk_frame(r);
            out += item.status == SegmentStatus::Unique ? "unique" : "multi";
            out.push_back('\t');
            out += chrom_names[static_cast<std::size_t>(geometry.chrom)];
            out.push_back('\t');
            out += std::to_string(geometry.rs);
            out.push_back('\t');
            out += std::to_string(geometry.re);
            out.push_back('\t');
            out.push_back(geometry.same_strand ? '+' : '-');
            out.push_back('\t');
            out += std::to_string(item.seg.qs);
            out.push_back('\t');
            out += std::to_string(item.seg.qe);
            out.push_back('\t');
            out += std::to_string(geometry.mapq);
            out.push_back('\t');
            out += item.alt.empty() ? "." : item.alt;
            out.push_back('\t');
        }
        // edge to the next row
        char edge = '-';
        std::string junction = ".";
        if (i + 1 < rows.size()) {
            const Row& n = rows[i + 1];
            if (last_of_segment[i] != 0 && n.w >= 0 && n.w == r.w + 1) {
                edge = walk.edges[static_cast<std::size_t>(r.w)];
            } else if (r.second != n.second) {
                edge = kEdgeMateGap;
            } else {
                const std::int32_t gap = walk_frame(n).qs - walk_frame(r).qe;
                edge = std::abs(gap) <= options.max_gap ? kEdgeGenomic : kEdgeReadGap;
            }
        }
        if (last_of_segment[i] != 0 && static_cast<std::size_t>(r.w) < edge_obs.size() && edge_obs[static_cast<std::size_t>(r.w)] >= 0) {
            junction = "\x01" + std::to_string(edge_obs[static_cast<std::size_t>(r.w)]);
        }
        out.push_back(edge);
        out.push_back('\t');
        out += junction;
        out.push_back('\t');
        if (item.status == SegmentStatus::Unplaced && !item.seq.empty()) {
            out += r.second ? reverse_complement_acgtn(item.seq) : item.seq;
        } else {
            out.push_back('.');
        }
        out.push_back('\n');
    }
}

}  // namespace hicx::sv
