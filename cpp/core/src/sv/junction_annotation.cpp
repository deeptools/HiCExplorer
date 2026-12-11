#include "hicx/sv/junction_annotation.hpp"

#include <algorithm>
#include <cctype>
#include <cstdio>
#include <cstdlib>
#include <set>
#include <stdexcept>
#include <tuple>
#include <unordered_map>

#include "hicx/gz_text.hpp"

namespace hicx::sv {
namespace {

std::string lower(std::string text) {
    std::transform(text.begin(), text.end(), text.begin(),
                   [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    return text;
}

std::vector<std::string> split_tab(const std::string& line) {
    std::vector<std::string> out;
    std::size_t begin = 0;
    while (true) {
        const std::size_t end = line.find('\t', begin);
        if (end == std::string::npos) {
            out.push_back(line.substr(begin));
            return out;
        }
        out.push_back(line.substr(begin, end - begin));
        begin = end + 1;
    }
}

struct Element {
    std::int64_t start, end;
    std::int32_t label;
};

struct ChromRepeats {
    std::vector<Element> elements;           // by (start, end)
    std::vector<std::int64_t> max_end_upto;  // running maximum of end
};

struct PanelEntry {
    std::int64_t p1, p2;
    std::int32_t library;
    bool operator<(const PanelEntry& o) const { return std::tie(p1, p2, library) < std::tie(o.p1, o.p2, o.library); }
};

bool name_before(const std::string& c1, std::int64_t p1, char s1, const std::string& c2, std::int64_t p2, char s2) {
    return std::tie(c1, p1, s1) < std::tie(c2, p2, s2);
}

std::string two_decimals(double value) {
    char buf[32];
    std::snprintf(buf, sizeof buf, "%.2f", value);
    return buf;
}

}  // namespace

struct JunctionAnnotator::Impl {
    AnnotationOptions options;
    std::vector<std::string> labels;
    std::unordered_map<std::string, ChromRepeats> repeats;
    std::size_t n_elements = 0;
    std::unordered_map<std::string, std::vector<PanelEntry>> panel;
    std::size_t n_panel = 0;

    void load_repeats() {
        std::vector<std::string> tokens;
        for (const std::string& t : options.repeat_classes) {
            tokens.push_back(lower(t));
            labels.push_back(t);
        }
        text::LineReader reader(options.repeat_bed);
        std::string line;
        while (reader.next(line)) {
            if (line.empty() || line[0] == '#' || line.compare(0, 5, "track") == 0 || line.compare(0, 7, "browser") == 0) {
                continue;
            }
            const std::vector<std::string> f = split_tab(line);
            if (f.size() < 6) {
                throw std::runtime_error(options.repeat_bed + ": a repeat line needs chrom, start, end, name, class, family");
            }
            const std::string klass = lower(f[4]);
            const std::string family = lower(f[5]);
            std::int32_t label = -1;
            for (std::size_t k = 0; k < tokens.size(); ++k) {
                if (tokens[k] == family || tokens[k] == klass) {
                    label = static_cast<std::int32_t>(k);
                    break;
                }
            }
            if (label < 0) {
                continue;
            }
            repeats[f[0]].elements.push_back(
                Element{std::atoll(f[1].c_str()), std::atoll(f[2].c_str()), label});
            ++n_elements;
        }
        for (auto& [chrom, r] : repeats) {
            std::sort(r.elements.begin(), r.elements.end(), [](const Element& a, const Element& b) {
                return std::tie(a.start, a.end, a.label) < std::tie(b.start, b.end, b.label);
            });
            std::int64_t running = 0;
            for (const Element& e : r.elements) {
                running = std::max(running, e.end);
                r.max_end_upto.push_back(running);
            }
        }
    }

    // Label index of the nearest selected element within the window, -1 when none.
    std::int32_t nearest(const std::string& chrom, std::int64_t pos) const {
        const auto found = repeats.find(chrom);
        if (found == repeats.end()) {
            return -1;
        }
        const ChromRepeats& r = found->second;
        const std::int64_t lo = pos - options.repeat_window;
        const std::int64_t hi = pos + options.repeat_window;
        // elements with start <= hi
        std::size_t i = static_cast<std::size_t>(
            std::upper_bound(r.elements.begin(), r.elements.end(), hi,
                             [](std::int64_t v, const Element& e) { return v < e.start; }) -
            r.elements.begin());
        std::int32_t best = -1;
        std::int64_t best_distance = 0;
        while (i > 0 && r.max_end_upto[i - 1] > lo) {
            --i;
            const Element& e = r.elements[i];
            if (e.end <= lo) {
                continue;
            }
            const std::int64_t distance = pos < e.start ? e.start - pos : (pos >= e.end ? pos - e.end + 1 : 0);
            if (best < 0 || distance < best_distance ||
                (distance == best_distance && e.label < best)) {
                best = e.label;
                best_distance = distance;
            }
        }
        return best;
    }

    void load_panel() {
        for (std::size_t lib = 0; lib < options.panel.size(); ++lib) {
            text::LineReader reader(options.panel[lib]);
            std::string line;
            std::unordered_map<std::string, std::size_t> col;
            while (reader.next(line)) {
                if (line.empty() || line[0] == '#') {
                    continue;
                }
                const std::vector<std::string> f = split_tab(line);
                if (f[0] == "chrom1") {
                    for (std::size_t k = 0; k < f.size(); ++k) {
                        col[f[k]] = k;
                    }
                    continue;
                }
                if (f.size() < 8) {
                    throw std::runtime_error(options.panel[lib] + ": a junction line needs at least 8 columns");
                }
                if (std::atoi(f[7].c_str()) < options.pon_min_support) {
                    continue;
                }
                std::string c1 = f[0], c2 = f[3];
                std::int64_t p1 = std::atoll(f[1].c_str()), p2 = std::atoll(f[4].c_str());
                char s1 = f[2][0], s2 = f[5][0];
                if (name_before(c2, p2, s2, c1, p1, s1)) {
                    std::swap(c1, c2);
                    std::swap(p1, p2);
                    std::swap(s1, s2);
                }
                panel[c1 + '\t' + c2 + s1 + s2].push_back(PanelEntry{p1, p2, static_cast<std::int32_t>(lib)});
                ++n_panel;
            }
        }
        for (auto& [key, entries] : panel) {
            std::sort(entries.begin(), entries.end());
        }
    }

    std::size_t panel_libraries(const CallView& c) const {
        std::string c1 = c.chrom1, c2 = c.chrom2;
        std::int64_t p1 = c.pos1, p2 = c.pos2;
        char s1 = c.side1, s2 = c.side2;
        if (name_before(c2, p2, s2, c1, p1, s1)) {
            std::swap(c1, c2);
            std::swap(p1, p2);
            std::swap(s1, s2);
        }
        const auto found = panel.find(c1 + '\t' + c2 + s1 + s2);
        if (found == panel.end()) {
            return 0;
        }
        const std::vector<PanelEntry>& entries = found->second;
        std::set<std::int32_t> libs;
        auto it = std::lower_bound(entries.begin(), entries.end(), p1 - options.pon_tolerance,
                                   [](const PanelEntry& e, std::int64_t v) { return e.p1 < v; });
        for (; it != entries.end() && it->p1 <= p1 + options.pon_tolerance; ++it) {
            if (std::llabs(it->p2 - p2) <= options.pon_tolerance) {
                libs.insert(it->library);
            }
        }
        return libs.size();
    }
};

JunctionAnnotator::JunctionAnnotator(const AnnotationOptions& options) : impl_(new Impl) {
    impl_->options = options;
    try {
        if (!options.repeat_bed.empty()) {
            impl_->load_repeats();
        }
        impl_->load_panel();
    } catch (...) {
        delete impl_;
        throw;
    }
}

JunctionAnnotator::~JunctionAnnotator() { delete impl_; }

std::size_t JunctionAnnotator::repeat_elements() const { return impl_->n_elements; }
std::size_t JunctionAnnotator::panel_junctions() const { return impl_->n_panel; }

std::vector<std::string> JunctionAnnotator::columns() const {
    const AnnotationOptions& o = impl_->options;
    std::vector<std::string> out;
    if (o.uniqueness) {
        out.insert(out.end(), {"mapq_best", "xa_frac", "unique_reads", "dust"});
    }
    if (!o.repeat_bed.empty()) {
        out.insert(out.end(), {"repeat1", "repeat2", "repeat_context"});
    }
    if (!o.panel.empty()) {
        out.insert(out.end(), {"pon_libs", "pon_recurrent"});
    }
    if (!o.repeat_bed.empty() || !o.panel.empty()) {
        out.insert(out.end(), {"confidence", "filter_reason"});
    }
    return out;
}

std::vector<std::string> JunctionAnnotator::annotate(const CallView& c) const {
    const AnnotationOptions& o = impl_->options;
    std::vector<std::string> out;
    if (o.uniqueness) {
        if (c.has_uniqueness && c.support_reads > 0) {
            const double reads = c.support_reads;
            out.push_back(std::to_string(c.mapq_best));
            out.push_back(two_decimals(c.xa_reads / reads));
            out.push_back(std::to_string(c.unique_reads));
            out.push_back(two_decimals(c.dust3_sum / 3.0 / reads));
        } else {
            out.insert(out.end(), {"NA", "NA", "NA", "NA"});
        }
    }
    int repeat_count = 0;
    if (!o.repeat_bed.empty()) {
        const std::int32_t r1 = impl_->nearest(c.chrom1, c.pos1);
        const std::int32_t r2 = impl_->nearest(c.chrom2, c.pos2);
        repeat_count = (r1 >= 0) + (r2 >= 0);
        out.push_back(r1 >= 0 ? impl_->labels[static_cast<std::size_t>(r1)] : ".");
        out.push_back(r2 >= 0 ? impl_->labels[static_cast<std::size_t>(r2)] : ".");
        out.push_back(repeat_count == 2 ? "both" : (repeat_count == 1 ? "one" : "none"));
    }
    bool recurrent = false;
    if (!o.panel.empty()) {
        const std::size_t libs = impl_->panel_libraries(c);
        recurrent = libs >= static_cast<std::size_t>(std::max(1, o.pon_min_libraries));
        out.push_back(std::to_string(libs));
        out.push_back(recurrent ? "yes" : "no");
    }
    if (o.repeat_bed.empty() && o.panel.empty()) {
        return out;
    }
    const bool large = c.chrom1 != c.chrom2 || std::llabs(c.pos2 - c.pos1) >= o.large_bp;
    if (!large) {
        out.insert(out.end(), {".", "."});
        return out;
    }
    std::string reason;
    if (o.pon_low && recurrent) {
        reason = "pon";
    }
    if (repeat_count > 0) {
        const bool anchors = c.has_anchor_evidence && c.mapq_best >= o.anchor_mapq && c.unique_reads >= o.anchor_reads;
        const std::int32_t rescue = c.rescue_support >= 0 ? c.rescue_support : o.rescue_support;
        const bool rescued = rescue > 0 && c.support >= rescue;
        if (!anchors && !rescued) {
            const char* name = repeat_count == 2 ? "repeat_both" : "repeat_one";
            reason += reason.empty() ? name : std::string(";") + name;
        }
    }
    out.push_back(reason.empty() ? "high" : "low");
    out.push_back(reason.empty() ? "." : reason);
    return out;
}

std::string annotate_junction_table(const std::string& path, const AnnotationOptions& options) {
    AnnotationOptions no_reads = options;
    no_reads.uniqueness = false;
    const JunctionAnnotator annotator(no_reads);
    text::LineReader reader(path);
    std::string line, out;
    bool header_seen = false;
    int col_mapq = -1, col_unique = -1;
    while (reader.next(line)) {
        if (line.empty()) {
            continue;
        }
        if (line[0] == '#') {
            out += line + '\n';
            continue;
        }
        const std::vector<std::string> f = split_tab(line);
        if (!header_seen) {
            if (f[0] != "chrom1") {
                throw std::runtime_error(path + ": the header line (chrom1, pos1, ...) is missing");
            }
            for (std::size_t k = 0; k < f.size(); ++k) {
                if (f[k] == "mapq_best") col_mapq = static_cast<int>(k);
                if (f[k] == "unique_reads") col_unique = static_cast<int>(k);
            }
            if (std::find(f.begin(), f.end(), "confidence") != f.end()) {
                throw std::runtime_error(path + " is annotated already");
            }
            header_seen = true;
            out += line;
            for (const std::string& name : annotator.columns()) {
                out += '\t' + name;
            }
            out += '\n';
            continue;
        }
        if (f.size() < 8) {
            throw std::runtime_error(path + ": a junction line needs at least 8 columns");
        }
        CallView c;
        c.chrom1 = f[0];
        c.pos1 = std::atoll(f[1].c_str());
        c.side1 = f[2][0];
        c.chrom2 = f[3];
        c.pos2 = std::atoll(f[4].c_str());
        c.side2 = f[5][0];
        c.support = std::atoi(f[7].c_str());
        if (col_mapq >= 0 && col_unique >= 0 && f.size() > static_cast<std::size_t>(std::max(col_mapq, col_unique)) &&
            f[static_cast<std::size_t>(col_mapq)] != "NA") {
            c.has_anchor_evidence = true;
            c.mapq_best = std::atoi(f[static_cast<std::size_t>(col_mapq)].c_str());
            c.unique_reads = std::atoi(f[static_cast<std::size_t>(col_unique)].c_str());
        }
        out += line;
        for (const std::string& value : annotator.annotate(c)) {
            out += '\t' + value;
        }
        out += '\n';
    }
    return out;
}

double dust_score(const char* seq, std::size_t length) {
    if (length < 4) {
        return 0.0;
    }
    int counts[64] = {0};
    int triplets = 0;
    auto code = [](char ch) {
        switch (ch) {
            case 'A': case 'a': return 0;
            case 'C': case 'c': return 1;
            case 'G': case 'g': return 2;
            case 'T': case 't': return 3;
            default: return -1;
        }
    };
    for (std::size_t i = 0; i + 2 < length; ++i) {
        const int a = code(seq[i]), b = code(seq[i + 1]), d = code(seq[i + 2]);
        if (a < 0 || b < 0 || d < 0) {
            continue;
        }
        ++counts[a * 16 + b * 4 + d];
        ++triplets;
    }
    if (triplets < 2) {
        return 0.0;
    }
    long sum = 0;
    for (const int n : counts) {
        sum += static_cast<long>(n) * (n - 1) / 2;
    }
    return static_cast<double>(sum) / (triplets - 1);
}

}  // namespace hicx::sv
