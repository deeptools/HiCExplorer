// See hicx/sv/segments.hpp.

#include "hicx/sv/segments.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <map>
#include <stdexcept>
#include <tuple>

#include "hicx/gz_text.hpp"

namespace hicx::sv {

namespace {

std::vector<std::string> split_tabs(const std::string& line) {
    std::vector<std::string> f;
    std::size_t start = 0;
    for (;;) {
        const std::size_t at = line.find('\t', start);
        if (at == std::string::npos) {
            f.push_back(line.substr(start));
            break;
        }
        f.push_back(line.substr(start, at - start));
        start = at + 1;
    }
    return f;
}

std::int64_t to_int(const std::string& s, const std::string& what) {
    char* end = nullptr;
    const long long v = std::strtoll(s.c_str(), &end, 10);
    if (s.empty() || *end != '\0') {
        throw std::runtime_error("segment table: " + what + " is not an integer: '" + s + "'");
    }
    return static_cast<std::int64_t>(v);
}

SegmentCopy original_copy(const DuplicatedSegment& s, const std::vector<std::string>* names) {
    SegmentCopy c;
    c.original = true;
    c.tid = s.tid;
    c.cut = s.start;
    c.label = names != nullptr ? (*names)[static_cast<std::size_t>(s.tid)] + ":" + std::to_string(s.start) + "-" + std::to_string(s.end) + " original"
                               : std::string("original");
    return c;
}

}  // namespace

SegmentTable load_segments(const std::string& path, const std::unordered_map<std::string, std::int32_t>& ids) {
    SegmentTable table;
    std::map<std::string, std::size_t> by_name;
    std::vector<std::string> names_by_id;
    text::LineReader lines(path);
    std::string line;
    while (lines.next(line)) {
        if (line.empty() || line[0] == '#' || line.rfind("segment\t", 0) == 0) {
            continue;
        }
        const std::vector<std::string> f = split_tabs(line);
        if (f.size() < 7) {
            throw std::runtime_error("segment table '" + path + "': a line has fewer than 7 columns (segment, chrom, start, end, siteChrom, sitePos, orientation)");
        }
        const auto chrom = ids.find(f[1]);
        const auto site = ids.find(f[4]);
        if (chrom == ids.end() || site == ids.end()) {
            throw std::runtime_error("segment table '" + path + "': the chromosome '" + (chrom == ids.end() ? f[1] : f[4]) +
                                     "' is not in the BAM header");
        }
        const std::int64_t start = to_int(f[2], "start");
        const std::int64_t end = to_int(f[3], "end");
        if (end <= start || start < 0) {
            throw std::runtime_error("segment table '" + path + "': the segment '" + f[0] + "' has no positive length");
        }
        if (f[6] != "+" && f[6] != "-") {
            throw std::runtime_error("segment table '" + path + "': the orientation has to be + or -, not '" + f[6] + "'");
        }
        auto it = by_name.find(f[0]);
        if (it == by_name.end()) {
            DuplicatedSegment s;
            s.name = f[0];
            s.tid = chrom->second;
            s.start = start;
            s.end = end;
            s.copies.push_back(original_copy(s, nullptr));
            table.segments.push_back(std::move(s));
            it = by_name.emplace(f[0], table.segments.size() - 1).first;
        }
        DuplicatedSegment& s = table.segments[it->second];
        if (s.tid != chrom->second || s.start != start || s.end != end) {
            throw std::runtime_error("segment table '" + path + "': the lines of the segment '" + f[0] + "' give different coordinates");
        }
        SegmentCopy c;
        c.tid = site->second;
        c.cut = to_int(f[5], "sitePos");
        c.reverse = f[6] == "-";
        c.label = f.size() > 7 && !f[7].empty() ? f[7] : f[4] + ":" + f[5] + f[6];
        s.copies.push_back(std::move(c));
    }
    return table;
}

namespace {

struct Candidate {
    std::int32_t tid;
    std::int64_t start, end;
    SegmentCopy copy;
    std::int64_t support;
};

}  // namespace

SegmentTable derive_segments(const std::vector<mhic::Junction>& junctions, const std::vector<std::string>& chrom_names,
                             const DeriveOptions& opt) {
    std::vector<Candidate> found;
    const auto length_ok = [&](std::int64_t s, std::int64_t e) { return e - s >= opt.min_length && e - s <= opt.max_length; };
    const auto label_of = [&](std::int32_t tid, std::int64_t cut, bool reverse) {
        return chrom_names[static_cast<std::size_t>(tid)] + ":" + std::to_string(cut) + (reverse ? "-" : "+");
    };
    std::vector<bool> used(junctions.size(), false);
    // dispersed insertions: two junctions
    for (std::size_t i = 0; i < junctions.size(); ++i) {
        for (std::size_t k = i + 1; k < junctions.size(); ++k) {
            const mhic::Junction* pair[2] = {&junctions[i], &junctions[k]};
            bool done = false;
            for (int flip1 = 0; flip1 < 2 && !done; ++flip1) {
                for (int flip2 = 0; flip2 < 2 && !done; ++flip2) {
                    const mhic::JunctionEnd& h1 = flip1 == 0 ? pair[0]->a : pair[0]->b;
                    const mhic::JunctionEnd& g1 = flip1 == 0 ? pair[0]->b : pair[0]->a;
                    const mhic::JunctionEnd& h2 = flip2 == 0 ? pair[1]->a : pair[1]->b;
                    const mhic::JunctionEnd& g2 = flip2 == 0 ? pair[1]->b : pair[1]->a;
                    if (h1.chrom != h2.chrom || g1.chrom != g2.chrom || h1.side == h2.side || g1.side == g2.side ||
                        std::llabs(h1.pos - h2.pos) > opt.site_tolerance) {
                        continue;
                    }
                    const mhic::JunctionEnd& g_start = g1.side == 'R' ? g1 : g2;
                    const mhic::JunctionEnd& g_end = g1.side == 'R' ? g2 : g1;
                    if (g_start.pos >= g_end.pos || !length_ok(g_start.pos, g_end.pos)) {
                        continue;
                    }
                    if (h1.chrom == g1.chrom && h1.pos >= g_start.pos - opt.site_tolerance && h1.pos <= g_end.pos + opt.site_tolerance) {
                        continue;  // the site lies in the segment: not an insertion
                    }
                    const mhic::JunctionEnd& host_left = h1.side == 'L' ? h1 : h2;
                    const mhic::JunctionEnd& joined_to_left = h1.side == 'L' ? g1 : g2;
                    SegmentCopy c;
                    c.tid = h1.chrom;
                    c.cut = (h1.pos + h2.pos) / 2;
                    c.reverse = joined_to_left.side == 'L';  // the left flank joins the end of the segment
                    (void)host_left;
                    c.label = label_of(c.tid, c.cut, c.reverse);
                    found.push_back({g1.chrom, g_start.pos, g_end.pos, std::move(c), std::min(pair[0]->support, pair[1]->support)});
                    done = true;
                    used[i] = true;
                    used[k] = true;
                }
            }
        }
    }
    // tandem duplications: a junction that is one of the two junctions of an insertion is not one
    for (std::size_t ji = 0; ji < junctions.size(); ++ji) {
        const mhic::Junction& j = junctions[ji];
        if (used[ji] || j.a.chrom != j.b.chrom) {
            continue;
        }
        const mhic::JunctionEnd* right = j.a.side == 'R' ? &j.a : (j.b.side == 'R' ? &j.b : nullptr);
        const mhic::JunctionEnd* left = j.a.side == 'L' ? &j.a : (j.b.side == 'L' ? &j.b : nullptr);
        if (right == nullptr || left == nullptr || right == left || right->pos >= left->pos || !length_ok(right->pos, left->pos)) {
            continue;
        }
        SegmentCopy c;
        c.tid = j.a.chrom;
        c.cut = left->pos;
        c.reverse = false;
        c.label = label_of(c.tid, c.cut, false) + " tandem";
        found.push_back({j.a.chrom, right->pos, left->pos, std::move(c), j.support});
    }
    std::stable_sort(found.begin(), found.end(), [](const Candidate& a, const Candidate& b) { return a.support > b.support; });
    SegmentTable table;
    for (Candidate& c : found) {
        DuplicatedSegment* match = nullptr;
        for (DuplicatedSegment& s : table.segments) {
            if (s.tid == c.tid && std::llabs(s.start - c.start) <= opt.site_tolerance && std::llabs(s.end - c.end) <= opt.site_tolerance) {
                match = &s;
                break;
            }
        }
        if (match == nullptr) {
            DuplicatedSegment s;
            s.tid = c.tid;
            s.start = c.start;
            s.end = c.end;
            s.name = chrom_names[static_cast<std::size_t>(c.tid)] + ":" + std::to_string(c.start) + "-" + std::to_string(c.end);
            s.copies.push_back(original_copy(s, &chrom_names));
            table.segments.push_back(std::move(s));
            match = &table.segments.back();
        }
        bool known = false;
        for (const SegmentCopy& other : match->copies) {
            if (!other.original && other.tid == c.copy.tid && std::llabs(other.cut - c.copy.cut) <= opt.site_tolerance &&
                other.reverse == c.copy.reverse) {
                known = true;
            }
        }
        if (!known) {
            match->copies.push_back(std::move(c.copy));
        }
    }
    return table;
}

std::string format_segments(const SegmentTable& table, const std::vector<std::string>& chrom_names) {
    std::string out = "segment\tchrom\tstart\tend\tsiteChrom\tsitePos\torientation\tlabel\n";
    for (const DuplicatedSegment& s : table.segments) {
        for (const SegmentCopy& c : s.copies) {
            if (c.original) {
                continue;
            }
            out += s.name + '\t' + chrom_names[static_cast<std::size_t>(s.tid)] + '\t' + std::to_string(s.start) + '\t' +
                   std::to_string(s.end) + '\t' + chrom_names[static_cast<std::size_t>(c.tid)] + '\t' + std::to_string(c.cut) +
                   '\t' + (c.reverse ? "-" : "+") + '\t' + c.label + '\n';
        }
    }
    return out;
}

// ---- derivative frame ------------------------------------------------------------------------------------

DerivativeFrame::DerivativeFrame(const SegmentTable& table) : table_(&table) {
    for (std::size_t g = 0; g < table.segments.size(); ++g) {
        const DuplicatedSegment& s = table.segments[g];
        for (std::size_t c = 1; c < s.copies.size(); ++c) {
            Insertion ins;
            ins.cut = s.copies[c].cut;
            ins.length = s.length();
            ins.segment = g;
            ins.copy = c;
            by_chrom_[s.copies[c].tid].push_back(ins);
        }
    }
    lookup_.resize(table.segments.size());
    for (std::size_t g = 0; g < table.segments.size(); ++g) {
        lookup_[g].assign(table.segments[g].copies.size(), nullptr);
    }
    for (auto& kv : by_chrom_) {
        std::vector<Insertion>& v = kv.second;
        std::stable_sort(v.begin(), v.end(), [](const Insertion& a, const Insertion& b) {
            return std::tie(a.cut, a.segment, a.copy) < std::tie(b.cut, b.segment, b.copy);
        });
        std::int64_t sum = 0;
        for (Insertion& ins : v) {
            ins.before = sum;
            sum += ins.length;
        }
        for (const Insertion& ins : v) {
            lookup_[ins.segment][ins.copy] = &ins;
        }
    }
}

std::int64_t DerivativeFrame::shift(std::int32_t tid, std::int64_t pos) const {
    const auto it = by_chrom_.find(tid);
    if (it == by_chrom_.end()) {
        return 0;
    }
    std::int64_t sum = 0;
    for (const Insertion& ins : it->second) {
        if (ins.cut > pos) {
            break;
        }
        sum = ins.before + ins.length;
    }
    return sum;
}

std::int64_t DerivativeFrame::place(std::size_t segment, std::size_t copy, std::int64_t center, std::int32_t* tid) const {
    const DuplicatedSegment& s = table_->segments[segment];
    if (copy == 0) {
        if (tid != nullptr) {
            *tid = s.tid;
        }
        return center + shift(s.tid, center);
    }
    const Insertion& ins = *lookup_[segment][copy];
    if (tid != nullptr) {
        *tid = s.copies[copy].tid;
    }
    const std::int64_t offset = s.copies[copy].reverse ? (s.end - 1 - center) : (center - s.start);
    return ins.cut + ins.before + offset;
}

std::int64_t DerivativeFrame::place_interval(std::size_t segment, std::size_t copy, std::int64_t pos, std::int64_t length,
                                             std::int32_t* tid) const {
    const DuplicatedSegment& s = table_->segments[segment];
    if (copy == 0) {
        if (tid != nullptr) {
            *tid = s.tid;
        }
        return pos + shift(s.tid, pos);
    }
    const Insertion& ins = *lookup_[segment][copy];
    if (tid != nullptr) {
        *tid = s.copies[copy].tid;
    }
    const std::int64_t offset = s.copies[copy].reverse ? (s.end - (pos + length)) : (pos - s.start);
    return ins.cut + ins.before + offset;
}

std::int64_t DerivativeFrame::site_shift(std::size_t segment, std::size_t copy) const {
    if (copy == 0) {
        return 0;
    }
    return lookup_[segment][copy]->before;
}

std::int64_t DerivativeFrame::distance(std::size_t segment, std::size_t copy, std::int64_t center, std::int32_t other_tid,
                                       std::int64_t other_center) const {
    std::int32_t tid = -1;
    const std::int64_t d = place(segment, copy, center, &tid);
    if (tid != other_tid) {
        return -1;
    }
    return std::llabs(d - (other_center + shift(other_tid, other_center)));
}

SegmentIndex::SegmentIndex(const SegmentTable& table) {
    for (std::size_t g = 0; g < table.segments.size(); ++g) {
        by_chrom_[table.segments[g].tid].push_back({table.segments[g].start, table.segments[g].end, static_cast<int>(g)});
    }
    for (auto& kv : by_chrom_) {
        std::sort(kv.second.begin(), kv.second.end(), [](const Interval& a, const Interval& b) {
            return std::tie(a.start, a.segment) < std::tie(b.start, b.segment);
        });
    }
}

int SegmentIndex::find(std::int32_t tid, std::int64_t center) const {
    const auto it = by_chrom_.find(tid);
    if (it == by_chrom_.end()) {
        return -1;
    }
    for (const Interval& iv : it->second) {
        if (iv.start > center) {
            break;
        }
        if (center < iv.end) {
            return iv.segment;
        }
    }
    return -1;
}

// ---- EM -------------------------------------------------------------------------------------------------------

SegmentEmResult segment_em(const std::vector<SegmentPairData>& pairs, const SegmentTable& table, bool uniform, int max_iterations,
                           double tolerance) {
    SegmentEmResult result;
    result.weights.resize(table.segments.size());
    for (std::size_t g = 0; g < table.segments.size(); ++g) {
        const std::size_t k = table.segments[g].copies.size();
        result.weights[g].assign(k, 1.0 / static_cast<double>(k));
    }
    result.posterior.resize(pairs.size());
    for (std::size_t r = 0; r < pairs.size(); ++r) {
        result.posterior[r].assign(pairs[r].likelihood.size(), 0.0);
    }
    for (int iter = 0; iter < max_iterations; ++iter) {
        std::vector<std::vector<double>> mass(table.segments.size());
        std::vector<double> count(table.segments.size(), 0.0);
        for (std::size_t g = 0; g < mass.size(); ++g) {
            mass[g].assign(result.weights[g].size(), 0.0);
        }
        for (std::size_t r = 0; r < pairs.size(); ++r) {
            const SegmentPairData& p = pairs[r];
            std::vector<double>& post = result.posterior[r];
            const std::vector<double>& w = result.weights[p.segment];
            if (p.anchored >= 0) {
                std::fill(post.begin(), post.end(), 0.0);
                post[static_cast<std::size_t>(p.anchored)] = 1.0;
            } else {
                double sum = 0.0;
                for (std::size_t c = 0; c < post.size(); ++c) {
                    post[c] = w[c] * p.likelihood[c];
                    sum += post[c];
                }
                if (sum <= 0.0) {
                    for (double& v : post) {
                        v = 1.0 / static_cast<double>(post.size());
                    }
                } else {
                    for (double& v : post) {
                        v /= sum;
                    }
                }
            }
            for (std::size_t c = 0; c < post.size(); ++c) {
                mass[p.segment][c] += post[c];
            }
            count[p.segment] += 1.0;
        }
        double change = 0.0;
        for (std::size_t g = 0; g < mass.size(); ++g) {
            if (uniform || count[g] <= 0.0) {
                continue;
            }
            for (std::size_t c = 0; c < mass[g].size(); ++c) {
                const double updated = mass[g][c] / count[g];
                change = std::max(change, std::fabs(updated - result.weights[g][c]));
                result.weights[g][c] = updated;
            }
        }
        result.iterations = iter + 1;
        if (uniform || change < tolerance) {
            break;
        }
    }
    // posteriors under the final weights
    for (std::size_t r = 0; r < pairs.size(); ++r) {
        const SegmentPairData& p = pairs[r];
        std::vector<double>& post = result.posterior[r];
        const std::vector<double>& w = result.weights[p.segment];
        if (p.anchored >= 0) {
            std::fill(post.begin(), post.end(), 0.0);
            post[static_cast<std::size_t>(p.anchored)] = 1.0;
            continue;
        }
        double sum = 0.0;
        for (std::size_t c = 0; c < post.size(); ++c) {
            post[c] = w[c] * p.likelihood[c];
            sum += post[c];
        }
        for (double& v : post) {
            v = sum > 0.0 ? v / sum : 1.0 / static_cast<double>(post.size());
        }
    }
    return result;
}

double poisson_log10_upper_tail(std::int64_t observed, double mean) {
    if (observed <= 0) {
        return 0.0;
    }
    if (mean <= 0.0) {
        return -300.0;
    }
    const double ln10 = std::log(10.0);
    const auto log_pmf = [&](std::int64_t k) {
        return static_cast<double>(k) * std::log(mean) - mean - std::lgamma(static_cast<double>(k) + 1.0);
    };
    if (static_cast<double>(observed) <= mean) {
        double cdf = 0.0;
        for (std::int64_t k = 0; k < observed; ++k) {
            cdf += std::exp(log_pmf(k));
        }
        const double tail = std::max(1.0 - cdf, 1e-300);
        return std::log10(std::min(tail, 1.0));
    }
    // sum the tail in log space: terms fall off geometrically beyond the mean
    double max_log = log_pmf(observed);
    double sum = 1.0;
    double term = 1.0;
    for (std::int64_t k = observed + 1; k < observed + 100000; ++k) {
        term *= mean / static_cast<double>(k);
        sum += term;
        if (term < 1e-18 * sum) {
            break;
        }
    }
    const double log_tail = max_log + std::log(sum);
    return std::max(log_tail / ln10, -300.0);
}

}  // namespace hicx::sv
