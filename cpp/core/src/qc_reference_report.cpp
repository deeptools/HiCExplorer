// The reference-based cards of hicQC_report.html, see
// hicx/qc_reference_report.hpp. The reference (hicexplorer/qc_reference.tsv)
// and the diagnosis texts (hicexplorer/qc_diagnosis.json) are compiled in.
//
// The judgement is written twice on purpose: here, so that the report is
// complete without JavaScript, and in the inline script, which recomputes it
// when the reader selects another reference. Both use the same rules and the
// same rounded numbers (reference values with three decimals, sample values
// with six), and the integer comparisons below, so they agree on every
// verdict.

#include "hicx/qc_reference_report.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "hicx/json_lite.hpp"
#include "qc_diagnosis_json.inc"  // k_qc_diagnosis_json
#include "qc_reference_tsv.inc"   // k_qc_reference_tsv

namespace hicx::qc_reference {
namespace {

constexpr int kMetricCount = 12;
// Constants of the random-ligation lower bound: the trans share of a library
// without random ligation (t0) and of one in which every pair is random
// (t_uniform), both in percent of the valid contacts.
constexpr double kTransZero = 9.8;
constexpr double kTransUniform = 94.9;

struct MetricDef {
    const char* key;
    const char* label;
    const char* basis;
    bool worst_high;  // a high value is the worse one
    bool sub;         // a component of the metric above it
    bool excess;      // percentage points above the 25 % expected
};

const MetricDef kMetrics[kMetricCount] = {
    {"valid", "Valid contacts", "% of sequenced pairs", false, false, false},
    {"loss", "Mapping loss", "% of sequenced pairs", true, false, false},
    {"unmapped", "One mate unmapped", "% of sequenced pairs", true, true, false},
    {"not_unique", "One mate not unique", "% of sequenced pairs", true, true, false},
    {"low_mapq", "Low mapping quality", "% of sequenced pairs", true, true, false},
    {"same_fragment", "Same fragment", "% of mappable pairs", true, false, false},
    {"duplicated", "Duplicated pairs", "% of mappable pairs", true, false, false},
    {"trans", "Inter-chromosomal contacts (trans)", "% of valid contacts", true, false, false},
    {"short", "Cis contacts below 20 kb", "% of valid contacts", true, false, false},
    {"long", "Cis contacts of 20 kb or more", "% of sequenced pairs", false, false, false},
    {"inward", "Inward excess", "percentage points above 25 % of the cis read pairs", true, false, true},
    {"outward", "Outward excess", "percentage points above 25 % of the cis read pairs", true, false, true},
};

enum Metric {
    kValid, kLoss, kUnmapped, kNotUnique, kLowMapq, kSameFragment, kDuplicated, kTrans, kShort, kLong,
    kInward, kOutward
};

// Published absolute thresholds, from the evidence texts of qc_diagnosis.json
// (all Rao et al. 2014); the text is shown, the sample is judged by the
// reference only.
struct Published {
    int metric;
    const char* text;
    const char* ref;
};
const Published kPublished[] = {
    {kSameFragment, "above 20 % indicates a failure of restriction, fill-in or ligation; good libraries 1-5 %", "rao2014"},
    {kUnmapped, "above 10 % suggests a sequencing problem or contamination", "rao2014"},
    {kLong, "at least 15 % of unique reads for a successful library", "rao2014"},
};

bool is_nuclease(const std::string& protocol) {
    return protocol == "micro-c" || protocol == "omni-c" || protocol == "dnase-hic";
}

std::string lower(std::string text) {
    for (char& c : text) {
        c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    }
    return text;
}

std::string html_escape(const std::string& text) {
    std::string out;
    out.reserve(text.size());
    for (const char c : text) {
        switch (c) {
            case '&': out += "&amp;"; break;
            case '<': out += "&lt;"; break;
            case '>': out += "&gt;"; break;
            case '"': out += "&quot;"; break;
            default: out += c;
        }
    }
    return out;
}

// A JSON string that is also safe inside an HTML comment wrapped script.
std::string json_string(const std::string& text) {
    std::string out = "\"";
    for (const char c : text) {
        switch (c) {
            case '"': out += "\\\""; break;
            case '\\': out += "\\\\"; break;
            case '\n': out += "\\n"; break;
            case '\r': out += "\\r"; break;
            case '\t': out += "\\t"; break;
            case '<': out += "\\u003c"; break;
            case '>': out += "\\u003e"; break;
            case '&': out += "\\u0026"; break;
            default: out += c;
        }
    }
    return out + "\"";
}

// A number as the script reads it back: the double of its decimal text.
double canon(double value, int decimals) {
    if (!std::isfinite(value)) {
        return kNaN;
    }
    char buffer[48];
    std::snprintf(buffer, sizeof(buffer), "%.*f", decimals, value);
    return std::strtod(buffer, nullptr);
}

std::string number_text(double value, int decimals) {
    if (!std::isfinite(value)) {
        return "null";
    }
    char buffer[48];
    std::snprintf(buffer, sizeof(buffer), "%.*f", decimals, value);
    std::string text = buffer;
    if (text.find('.') != std::string::npos) {
        while (text.back() == '0') {
            text.pop_back();
        }
        if (text.back() == '.') {
            text.pop_back();
        }
    }
    return text == "-0" ? "0" : text;
}

std::string grouped(double value) {
    if (!std::isfinite(value)) {
        return "n/a";
    }
    const auto whole = static_cast<long long>(value + (value >= 0 ? 0.5 : -0.5));
    std::string digits = std::to_string(whole < 0 ? -whole : whole);
    std::string out;
    int since = 0;
    for (auto it = digits.rbegin(); it != digits.rend(); ++it) {
        if (since == 3) {
            out += ',';
            since = 0;
        }
        out += *it;
        ++since;
    }
    std::reverse(out.begin(), out.end());
    return (whole < 0 ? "-" : "") + out;
}

double share(double part, double whole) {
    return (std::isfinite(part) && std::isfinite(whole) && whole > 0) ? 100.0 * part / whole : kNaN;
}

// ---------------------------------------------------------------------------
// The reference

struct RefRow {
    int genome = 0;
    int protocol = 0;
    int cell = 0;
    double v[kMetricCount];
};

struct Reference {
    std::vector<std::string> genomes;
    std::vector<std::string> protocols;
    std::vector<std::string> cells;      // the first spelling of each cell type
    std::vector<std::string> cells_low;  // lower case, for the match
    std::vector<RefRow> rows;
};

// The twelve metrics of a library from the percentages of the reference file
// or from the counts of a QC log, both computed in the same way.
void derive(double sequenced_unmapped, double not_unique, double low_mapq, double contacts_pct,
            double same_fragment, double duplicated, double trans, double short_range, double long_range,
            double inward, double outward, double left, double right, double* v) {
    v[kValid] = contacts_pct;
    v[kUnmapped] = sequenced_unmapped;
    v[kNotUnique] = not_unique;
    v[kLowMapq] = low_mapq;
    v[kLoss] = sequenced_unmapped + not_unique + low_mapq;
    v[kSameFragment] = same_fragment;
    v[kDuplicated] = duplicated;
    v[kTrans] = trans;
    v[kShort] = short_range;
    v[kLong] = long_range * contacts_pct / 100.0;
    const double orientation = inward + outward + left + right;
    v[kInward] = orientation > 0 ? 100.0 * inward / orientation - 25.0 : kNaN;
    v[kOutward] = orientation > 0 ? 100.0 * outward / orientation - 25.0 : kNaN;
}

const Reference& reference() {
    static const Reference ref = [] {
        Reference out;
        const std::string text(reinterpret_cast<const char*>(k_qc_reference_tsv), sizeof(k_qc_reference_tsv));
        std::vector<std::string> header;
        std::map<std::string, int> column;
        std::vector<std::vector<std::string>> table;
        std::istringstream lines(text);
        std::string line;
        while (std::getline(lines, line)) {
            if (line.empty() || line[0] == '#') {
                continue;
            }
            std::vector<std::string> fields;
            std::size_t start = 0;
            while (true) {
                const std::size_t tab = line.find('\t', start);
                fields.push_back(line.substr(start, tab == std::string::npos ? tab : tab - start));
                if (tab == std::string::npos) {
                    break;
                }
                start = tab + 1;
            }
            if (header.empty()) {
                header = fields;
                for (std::size_t i = 0; i < header.size(); ++i) {
                    column[header[i]] = static_cast<int>(i);
                }
            } else if (fields.size() == header.size()) {
                table.push_back(std::move(fields));
            }
        }
        for (const char* name : {"genome", "protocol", "cell_type", "contacts_pct", "unmapped_pct",
                                 "not_unique_pct", "low_mapq_pct", "same_fragment_pct", "duplicated_pct",
                                 "inter_chrom_pct", "intra_short_pct", "intra_long_pct", "inward_pct",
                                 "outward_pct", "left_pct", "right_pct"}) {
            if (column.find(name) == column.end()) {
                throw std::runtime_error(std::string("the compiled QC reference has no column ") + name);
            }
        }
        for (const auto& fields : table) {
            for (int kind = 0; kind < 2; ++kind) {
                auto& list = kind == 0 ? out.genomes : out.protocols;
                const std::string& value = fields[column[kind == 0 ? "genome" : "protocol"]];
                if (std::find(list.begin(), list.end(), value) == list.end()) {
                    list.push_back(value);
                }
            }
        }
        std::sort(out.genomes.begin(), out.genomes.end());
        std::sort(out.protocols.begin(), out.protocols.end());
        std::map<std::string, int> cell_index;
        for (const auto& fields : table) {
            RefRow row;
            row.genome = static_cast<int>(
                std::find(out.genomes.begin(), out.genomes.end(), fields[column["genome"]]) - out.genomes.begin());
            row.protocol = static_cast<int>(std::find(out.protocols.begin(), out.protocols.end(),
                                                      fields[column["protocol"]]) -
                                            out.protocols.begin());
            const std::string& cell = fields[column["cell_type"]];
            const std::string key = lower(cell);
            const auto found = cell_index.find(key);
            if (found == cell_index.end()) {
                row.cell = static_cast<int>(out.cells.size());
                cell_index[key] = row.cell;
                out.cells.push_back(cell);
                out.cells_low.push_back(key);
            } else {
                row.cell = found->second;
            }
            auto num = [&](const char* name) { return std::strtod(fields[column[name]].c_str(), nullptr); };
            derive(num("unmapped_pct"), num("not_unique_pct"), num("low_mapq_pct"), num("contacts_pct"),
                   num("same_fragment_pct"), num("duplicated_pct"), num("inter_chrom_pct"),
                   num("intra_short_pct"), num("intra_long_pct"), num("inward_pct"), num("outward_pct"),
                   num("left_pct"), num("right_pct"), row.v);
            for (double& value : row.v) {
                value = canon(value, 3);
            }
            out.rows.push_back(row);
        }
        return out;
    }();
    return ref;
}

struct Diagnosis {
    std::string id, trigger, title, evidence;
    std::vector<std::string> causes, actions, refs;
};

struct Diagnoses {
    std::vector<Diagnosis> list;
    std::vector<std::pair<std::string, std::pair<std::string, std::string>>> refs;  // id, label, url
    std::string label_of(const std::string& id) const {
        for (const auto& r : refs) {
            if (r.first == id) {
                return r.second.first;
            }
        }
        return id;
    }
    std::string url_of(const std::string& id) const {
        for (const auto& r : refs) {
            if (r.first == id) {
                return r.second.second;
            }
        }
        return "";
    }
};

const Diagnoses& diagnoses() {
    static const Diagnoses out = [] {
        Diagnoses d;
        const std::string text(reinterpret_cast<const char*>(k_qc_diagnosis_json), sizeof(k_qc_diagnosis_json));
        const auto root = hicx::json::parse(text);
        if (!root || !root->is_object()) {
            throw std::runtime_error("the compiled QC diagnosis texts are not valid JSON");
        }
        auto strings = [](const hicx::json::Value* value) {
            std::vector<std::string> list;
            if (value != nullptr) {
                for (const auto& item : value->as_array()) {
                    list.push_back(item.as_string());
                }
            }
            return list;
        };
        for (const auto& [id, entry] : root->find("references")->as_object()) {
            d.refs.push_back({id, {entry.find("label")->as_string(), entry.find("url")->as_string()}});
        }
        for (const auto& entry : root->find("diagnoses")->as_array()) {
            Diagnosis item;
            item.id = entry.find("id")->as_string();
            item.trigger = entry.find("trigger")->as_string();
            item.title = entry.find("title")->as_string();
            item.evidence = entry.find("evidence")->as_string();
            item.causes = strings(entry.find("causes"));
            item.actions = strings(entry.find("actions"));
            item.refs = strings(entry.find("refs"));
            d.list.push_back(std::move(item));
        }
        return d;
    }();
    return out;
}

// ---------------------------------------------------------------------------
// Judgement

struct Judgement {
    bool judged = false;
    int percentile = 0;  // percent of the reference libraries with a value at or below the sample's
    Verdict verdict = Verdict::NotJudged;
};

constexpr std::size_t kMinReference = 5;

Judgement judge(const std::vector<double>& reference_values, double value, bool worst_high) {
    Judgement j;
    const std::size_t n = reference_values.size();
    if (!std::isfinite(value) || n < kMinReference) {
        return j;
    }
    std::size_t at_or_below = 0, at_least_as_bad = 0;
    for (const double x : reference_values) {
        if (x <= value) {
            ++at_or_below;
        }
        if (worst_high ? x >= value : x <= value) {
            ++at_least_as_bad;
        }
    }
    j.judged = true;
    j.percentile = static_cast<int>(std::floor(100.0 * static_cast<double>(at_or_below) / static_cast<double>(n) + 0.5));
    // At least as bad as the sample: the worst tenth is at most 10 % of the
    // reference, the worst quarter at most 25 % (integer comparisons).
    if (at_least_as_bad * 10 <= n) {
        j.verdict = Verdict::Poor;
    } else if (at_least_as_bad * 4 <= n) {
        j.verdict = Verdict::Borderline;
    } else {
        j.verdict = Verdict::Good;
    }
    return j;
}

double median(std::vector<double> values) {
    if (values.empty()) {
        return kNaN;
    }
    std::sort(values.begin(), values.end());
    const std::size_t n = values.size();
    return n % 2 == 1 ? values[n / 2] : (values[n / 2 - 1] + values[n / 2]) / 2.0;
}

const char* verdict_word(Verdict v) {
    switch (v) {
        case Verdict::Good: return "GOOD";
        case Verdict::Borderline: return "BORDERLINE";
        case Verdict::Poor: return "POOR";
        default: return "N/A";
    }
}

const char* verdict_class(Verdict v) {
    switch (v) {
        case Verdict::Good: return "qc-pass";
        case Verdict::Borderline: return "qc-warn";
        case Verdict::Poor: return "qc-fail";
        default: return "qc-unknown";
    }
}

int rank(Verdict v) { return static_cast<int>(v); }

std::string format_value(const MetricDef& def, double value) {
    if (!std::isfinite(value)) {
        return "n/a";
    }
    char buffer[48];
    if (def.excess) {
        std::snprintf(buffer, sizeof(buffer), "%+.1f pp", value);
    } else {
        std::snprintf(buffer, sizeof(buffer), "%.1f%%", value);
    }
    return buffer;
}

std::string cell_html(const MetricDef& def, double value, const Judgement& j) {
    std::string out = "<span class=\"qc-val\">" + format_value(def, value) + "</span> <span class=\"qc-badge " +
                      verdict_class(j.verdict) + "\">" + verdict_word(j.verdict) + "</span>";
    if (j.judged) {
        out += "<span class=\"qc-pctl\">percentile " + std::to_string(j.percentile) + "</span>";
    }
    return out;
}

// ---------------------------------------------------------------------------
// The library model

struct Complexity {
    bool estimable = false;
    double c = kNaN;
    double saturation = kNaN;
    double gain = kNaN;
};

// C (1 - exp(-N / C)) = U, solved for C by bisection (Picard, Lander and
// Waterman). N are the mappable pairs, U the unique ones.
Complexity complexity(double n, double u) {
    Complexity out;
    if (!(n > 0) || !(u > 0) || !(u < n)) {
        return out;
    }
    auto f = [n](double c) { return c * -std::expm1(-n / c); };
    double lo = u, hi = 2 * u;
    while (f(hi) < u && hi < 1e18) {
        lo = hi;
        hi *= 2;
    }
    if (hi >= 1e18) {
        return out;
    }
    for (int i = 0; i < 200; ++i) {
        const double mid = 0.5 * (lo + hi);
        (f(mid) < u ? lo : hi) = mid;
    }
    out.estimable = true;
    out.c = 0.5 * (lo + hi);
    out.saturation = u / out.c;
    out.gain = (out.c * -std::expm1(-2 * n / out.c) - u) / u;
    return out;
}

double random_ligation_bound(double trans) {
    if (!std::isfinite(trans)) {
        return kNaN;
    }
    return std::min(1.0, std::max(0.0, (trans - kTransZero) / (kTransUniform - kTransZero)));
}

// ---------------------------------------------------------------------------
// The state of one rendering: the sample metrics and the chosen reference

struct Sample {
    std::string label;
    double v[kMetricCount];
    double mappable = kNaN;
    double unique = kNaN;
};

Sample sample_of(const SampleCounts& c) {
    Sample s;
    s.label = c.label;
    // The same arithmetic as the reference file: percentages of the QC log's
    // denominators. A line the log lacks leaves its metrics NaN.
    const double contacts_pct = share(c.contacts, c.sequenced);
    const double nan = kNaN;
    double inter = share(c.inter, c.contacts), shortr = share(c.intra_short, c.contacts),
           longr = share(c.intra_long, c.contacts);
    derive(share(c.unmapped, c.sequenced), share(c.not_unique, c.sequenced), share(c.low_mapq, c.sequenced),
           contacts_pct, share(c.same_fragment, c.mappable), share(c.duplicated, c.mappable), inter, shortr, longr,
           std::isfinite(c.inward) ? c.inward : nan, std::isfinite(c.outward) ? c.outward : nan,
           std::isfinite(c.left) ? c.left : nan, std::isfinite(c.right) ? c.right : nan, s.v);
    for (double& value : s.v) {
        value = canon(value, 6);
    }
    s.mappable = c.mappable;
    s.unique = (std::isfinite(c.duplicated) && std::isfinite(c.mappable)) ? c.mappable - c.duplicated : kNaN;
    return s;
}

struct Selection {
    int protocol = -1;  // index into Reference::protocols, -1 for all
    int genome = -1;    // index into Reference::genomes, -1 for any
    int cell = -1;      // index into Reference::cells, -1 for none
    std::string protocol_name;
    std::vector<std::size_t> in_reference;  // protocol and genome
    std::vector<std::size_t> in_cell;       // cell type and genome, any protocol
};

std::vector<double> column(const std::vector<std::size_t>& rows, int metric) {
    std::vector<double> out;
    for (const std::size_t r : rows) {
        const double value = reference().rows[r].v[metric];
        if (std::isfinite(value)) {
            out.push_back(value);
        }
    }
    return out;
}

bool worst_quarter(const Judgement& j) { return j.verdict == Verdict::Borderline || j.verdict == Verdict::Poor; }

// The triggers of qc_diagnosis.json, as written in each entry's "trigger".
// "Worst quarter" is the verdict BORDERLINE or POOR; an inward or outward
// excess counts from 5 percentage points (the threshold of the outward entry,
// applied to the inward entry too).
bool diagnosis_applies(const std::string& id, const Sample& s, const std::vector<Judgement>& j,
                       const std::string& protocol) {
    const bool nuclease = is_nuclease(protocol);
    const auto& v = s.v;
    if (id == "random_ligation") {
        return worst_quarter(j[kTrans]);
    }
    if (id == "digestion_ligation") {
        return worst_quarter(j[kSameFragment]) || (!nuclease && v[kSameFragment] > 20.0) ||
               v[kInward] >= 5.0;
    }
    if (id == "self_circles") {
        return v[kOutward] >= 5.0;
    }
    if (id == "low_complexity") {
        return worst_quarter(j[kDuplicated]) || v[kDuplicated] > 35.0;
    }
    if (id == "insert_or_reads") {
        return v[kUnmapped] > 10.0 || worst_quarter(j[kUnmapped]);
    }
    if (id == "short_range") {
        return worst_quarter(j[kShort]) && !nuclease;
    }
    if (id == "long_range_low") {
        return worst_quarter(j[kLong]) || v[kLong] < 15.0;
    }
    if (id == "nuclease_notes") {
        return nuclease;
    }
    return false;
}

std::string list_html(const std::vector<std::string>& items) {
    std::string out = "<ul>";
    for (const std::string& item : items) {
        out += "<li>" + html_escape(item) + "</li>";
    }
    return out + "</ul>";
}

// One diagnosis block. The script builds the same markup.
std::string diagnosis_html(const Diagnosis& d) {
    const Diagnoses& all = diagnoses();
    std::string out = "<div class=\"qc-diag\" data-d=\"" + html_escape(d.id) + "\"><h4>" + html_escape(d.title) +
                      "</h4><p class=\"qc-rule\">Rule: " + html_escape(d.trigger) + "</p>";
    out += "<p class=\"qc-h\">Likely causes</p>" + list_html(d.causes);
    out += "<p class=\"qc-h\">Actions</p>" + list_html(d.actions);
    out += "<p class=\"qc-h\">Evidence</p><p>" + html_escape(d.evidence) + "</p>";
    out += "<p class=\"qc-h\">Sources</p><ul class=\"qc-refs\">";
    for (const std::string& ref : d.refs) {
        out += "<li><a href=\"" + html_escape(all.url_of(ref)) + "\" target=\"_blank\" rel=\"noopener\">" +
               html_escape(all.label_of(ref)) + "</a></li>";
    }
    return out + "</ul></div>";
}

std::string sample_key(std::size_t index) {
    return "<span class=\"qc-key c" + std::to_string(index % 6) + "\"></span>";
}

std::string selection_text(const Reference& ref, const Selection& sel, const QcReportOptions& options) {
    std::ostringstream out;
    out << sel.in_reference.size() << " libraries, protocol "
        << (sel.protocol < 0 ? "all" : ref.protocols[static_cast<std::size_t>(sel.protocol)]) << ", genome "
        << (sel.genome < 0 ? "any" : ref.genomes[static_cast<std::size_t>(sel.genome)]);
    if (!options.cell_type.empty()) {
        out << "; cell type " << options.cell_type << ": ";
        if (sel.cell < 0) {
            out << "no library of this name";
        } else {
            out << sel.in_cell.size() << " libraries";
            if (sel.in_cell.size() < kMinReference) {
                out << " (fewer than " << kMinReference << ", no cell-type median)";
            }
        }
    }
    return out.str();
}

#include "qc_reference_assets.inc"  // kReferenceCss, kReferenceScript (hand written)

}  // namespace

const std::vector<std::string>& cli_protocols() {
    static const std::vector<std::string> list = {"arima", "hic-4cutter", "hic-6cutter", "hic-unspecified",
                                                  "micro-c", "omni-c", "dnase-hic"};
    return list;
}

Rendered render(const std::vector<SampleCounts>& counts, const QcReportOptions& options) {
    const Reference& ref = reference();
    const Diagnoses& dg = diagnoses();
    Selection sel;
    sel.protocol_name = options.protocol;
    if (options.protocol != "any") {
        const auto it = std::find(ref.protocols.begin(), ref.protocols.end(), options.protocol);
        if (it == ref.protocols.end()) {
            throw std::runtime_error("unknown QC reference protocol " + options.protocol);
        }
        sel.protocol = static_cast<int>(it - ref.protocols.begin());
    }
    if (options.genome != "any") {
        const auto it = std::find(ref.genomes.begin(), ref.genomes.end(), options.genome);
        if (it == ref.genomes.end()) {
            throw std::runtime_error("unknown QC reference genome " + options.genome);
        }
        sel.genome = static_cast<int>(it - ref.genomes.begin());
    }
    if (!options.cell_type.empty()) {
        const std::string key = lower(options.cell_type);
        const auto it = std::find(ref.cells_low.begin(), ref.cells_low.end(), key);
        if (it != ref.cells_low.end()) {
            sel.cell = static_cast<int>(it - ref.cells_low.begin());
        }
    }
    std::vector<std::size_t> everything;
    for (std::size_t r = 0; r < ref.rows.size(); ++r) {
        everything.push_back(r);
        const RefRow& row = ref.rows[r];
        const bool genome_ok = sel.genome < 0 || row.genome == sel.genome;
        if (genome_ok && (sel.protocol < 0 || row.protocol == sel.protocol)) {
            sel.in_reference.push_back(r);
        }
        if (genome_ok && sel.cell >= 0 && row.cell == sel.cell) {
            sel.in_cell.push_back(r);
        }
    }
    const bool show_cell = sel.in_cell.size() >= kMinReference;

    std::vector<Sample> samples;
    for (const SampleCounts& c : counts) {
        samples.push_back(sample_of(c));
    }
    const std::size_t ns = samples.size();

    // The reference columns, medians and the judgements.
    std::vector<std::vector<double>> in_ref(kMetricCount);
    double med_all[kMetricCount], med_ref[kMetricCount], med_cell[kMetricCount];
    for (int m = 0; m < kMetricCount; ++m) {
        in_ref[m] = column(sel.in_reference, m);
        med_all[m] = median(column(everything, m));
        med_ref[m] = median(in_ref[m]);
        med_cell[m] = show_cell ? median(column(sel.in_cell, m)) : kNaN;
    }
    std::vector<std::vector<Judgement>> judged(ns, std::vector<Judgement>(kMetricCount));
    Rendered out;
    for (std::size_t s = 0; s < ns; ++s) {
        for (int m = 0; m < kMetricCount; ++m) {
            judged[s][m] = judge(in_ref[m], samples[s].v[m], kMetrics[m].worst_high);
            if (rank(judged[s][m].verdict) > rank(out.reference_verdict)) {
                out.reference_verdict = judged[s][m].verdict;
            }
        }
    }

    // --- Reference comparison card -----------------------------------------
    std::ostringstream card;
    card << "<p class=\"qc-note\" id=\"qc-refinfo\">Reference: " << html_escape(selection_text(ref, sel, options))
         << ".</p>\n";
    card << "<div class=\"qc-ctl\" id=\"qc-ctl\" hidden>"
         << "<label>Protocol<select id=\"qc-sel-protocol\"></select></label>"
         << "<label>Genome<select id=\"qc-sel-genome\"></select></label>"
         << "<label>Cell type<span class=\"qc-cellpick\"><input type=\"search\" id=\"qc-cell-search\" "
            "placeholder=\"Search cell types\" autocomplete=\"off\"><select id=\"qc-sel-cell\"></select></span></label>"
         << "<span class=\"qc-counts\" id=\"qc-counts\"></span></div>\n";
    card << "<div class=\"qc-table-wrap\"><table class=\"qc-reftable\" id=\"reference-table\"><thead><tr>"
         << "<th>Metric</th><th>Better when</th><th>Published threshold</th>"
         << "<th class=\"qc-num\">Global median<span class=\"qc-n\" data-n=\"all\">" << everything.size()
         << " libraries</span></th>"
         << "<th class=\"qc-num\">Protocol median<span class=\"qc-n\" data-n=\"ref\">" << sel.in_reference.size()
         << " libraries</span></th>"
         << "<th class=\"qc-num\" data-col=\"cell\"" << (show_cell ? "" : " hidden") << ">Cell type median<span "
         << "class=\"qc-n\" data-n=\"cell\">" << sel.in_cell.size() << " libraries</span></th>";
    for (std::size_t s = 0; s < ns; ++s) {
        card << "<th class=\"qc-num\">" << sample_key(s) << html_escape(samples[s].label) << "</th>";
    }
    card << "</tr></thead><tbody>\n";
    for (int m = 0; m < kMetricCount; ++m) {
        const MetricDef& def = kMetrics[m];
        card << "<tr" << (def.sub ? " class=\"qc-subrow\"" : "") << " data-m=\"" << def.key << "\"><td class=\"qc-mlabel\">"
             << html_escape(def.label) << "<span class=\"qc-basis\">" << html_escape(def.basis) << "</span></td><td>"
             << (def.worst_high ? "lower" : "higher") << " is better</td><td class=\"qc-pub\">";
        for (const Published& p : kPublished) {
            if (p.metric == m) {
                card << html_escape(p.text) << " (<a href=\"" << html_escape(dg.url_of(p.ref))
                     << "\" target=\"_blank\" rel=\"noopener\">Rao et al. 2014</a>)";
            }
        }
        card << "</td><td class=\"qc-num\" data-ref=\"all\">" << format_value(def, med_all[m])
             << "</td><td class=\"qc-num\" data-ref=\"ref\">" << format_value(def, med_ref[m])
             << "</td><td class=\"qc-num\" data-ref=\"cell\" data-col=\"cell\"" << (show_cell ? "" : " hidden") << ">"
             << format_value(def, med_cell[m]) << "</td>";
        for (std::size_t s = 0; s < ns; ++s) {
            card << "<td class=\"qc-num\" data-s=\"" << s << "\">" << cell_html(def, samples[s].v[m], judged[s][m])
                 << "</td>";
        }
        card << "</tr>\n";
    }
    card << "</tbody></table></div>\n";
    card << "<p class=\"qc-note\">The percentile is the share of reference libraries with a value at or below the "
            "sample's. The verdict compares the sample with the same reference: <span class=\"qc-badge qc-badge-sm "
            "qc-pass\">GOOD</span> if it is not in the worst quarter, <span class=\"qc-badge qc-badge-sm qc-warn\">"
            "BORDERLINE</span> if it is in the worst quarter but not in the worst tenth, <span class=\"qc-badge "
            "qc-badge-sm qc-fail\">POOR</span> if it is in the worst tenth. A high value is the worse one for the "
            "losses, the inter-chromosomal contacts, the duplicates, the cis contacts below 20 kb, and the "
            "orientation excess. A low value is the worse one for the valid contacts and the cis contacts of 20 kb "
            "or more. With fewer than "
         << kMinReference
         << " reference libraries no verdict is given.</p>\n"
            "<p class=\"qc-note\">The judgement is relative to 4,998 public libraries that were all processed with "
            "one pipeline (minimum mapping quality 30). It is not an absolute standard, and a sample mapped with "
            "another quality cutoff has a different mapping loss. The published thresholds are shown for "
            "orientation. They do not enter the verdict, and they use the denominators of their sources, whereas "
            "the metric here is a share of the sequenced pairs. The orientation excess is 100 times the pairs of one "
            "orientation divided by the four orientations together, minus 25. The global median covers all "
            "libraries. The protocol median covers the libraries of the chosen protocol and genome. The cell-type "
            "median covers the libraries of the chosen cell type in the chosen genome, over all protocols. It is "
            "shown when at least "
         << kMinReference << " libraries match.</p>\n";
    out.reference_body = card.str();

    // --- Library model card -------------------------------------------------
    std::ostringstream lib;
    lib << "<div class=\"qc-table-wrap\"><table class=\"qc-reftable\" id=\"library-table\"><thead><tr>"
        << "<th>Quantity</th><th>Better when</th>";
    for (std::size_t s = 0; s < ns; ++s) {
        lib << "<th class=\"qc-num\">" << sample_key(s) << html_escape(samples[s].label) << "</th>";
    }
    lib << "</tr></thead><tbody>\n";
    struct LibRow {
        const char* label;
        const char* basis;
        const char* direction;
    };
    const LibRow rows[] = {
        {"Random ligation, lower bound of the share", "% of valid contacts", "lower is better"},
        {"Mappable pairs, N", "pairs", "higher is better"},
        {"Unique pairs, U", "pairs after removing duplicates", "higher is better"},
        {"Library complexity, C", "distinct pairs in the library", "higher is better"},
        {"Saturation, U / C", "share of the library already observed", "lower is better"},
        {"Gain from sequencing twice as deep", "additional unique pairs relative to U", "higher is better"},
    };
    std::vector<Complexity> cx;
    for (const Sample& s : samples) {
        cx.push_back(complexity(s.mappable, s.unique));
    }
    for (int r = 0; r < 6; ++r) {
        lib << "<tr><td class=\"qc-mlabel\">" << rows[r].label << "<span class=\"qc-basis\">" << rows[r].basis
            << "</span></td><td>" << rows[r].direction << "</td>";
        for (std::size_t s = 0; s < ns; ++s) {
            std::string text = "n/a";
            const Sample& sm = samples[s];
            char buffer[48];
            switch (r) {
                case 0:
                    if (std::isfinite(sm.v[kTrans])) {
                        std::snprintf(buffer, sizeof(buffer), "%.1f%%", 100.0 * random_ligation_bound(sm.v[kTrans]));
                        text = buffer;
                    }
                    break;
                case 1: text = grouped(sm.mappable); break;
                case 2: text = grouped(sm.unique); break;
                case 3:
                    if (cx[s].estimable) {
                        text = cx[s].c > 1e15 ? "above 10^15" : grouped(cx[s].c);
                    } else if (std::isfinite(sm.unique)) {
                        text = "not estimable (no duplicates)";
                    }
                    break;
                case 4:
                    if (cx[s].estimable) {
                        std::snprintf(buffer, sizeof(buffer), "%.1f%%", 100.0 * cx[s].saturation);
                        text = buffer;
                    }
                    break;
                default:
                    if (cx[s].estimable) {
                        std::snprintf(buffer, sizeof(buffer), "%.1f%%", 100.0 * cx[s].gain);
                        text = buffer;
                    }
            }
            lib << "<td class=\"qc-num\">" << html_escape(text) << "</td>";
        }
        lib << "</tr>\n";
    }
    lib << "</tbody></table></div>\n";
    lib << "<p class=\"qc-note\">Random ligation. The share of the valid contacts that stem from random ligation is "
           "at least clamp((trans - t0) / (t_uniform - t0), 0, 1), with trans the inter-chromosomal share of the "
           "valid contacts, t0 = 9.8 % and t_uniform = 94.9 %. It is a lower bound: it counts "
           "only the trans share above that of an undisturbed library, and random ligation within a chromosome "
           "is not counted.</p>\n"
           "<p class=\"qc-note\">Library complexity. Let N be the mappable pairs, and U = N (1 - duplicated share) the "
           "unique pairs. The complexity C of the Picard model (Lander-Waterman) solves C (1 - exp(-N / C)) = U, "
           "which the report finds by bisection. The saturation is U / C. Sequencing twice as deep gives "
           "C (1 - exp(-2N / C)) unique pairs, and the gain is this number minus U, relative to U. A saturation "
           "close to 100 % means that deeper sequencing adds mostly duplicates. Without duplicates C cannot be "
           "estimated.</p>\n";
    out.library_body = lib.str();

    // --- Diagnosis card ------------------------------------------------------
    std::ostringstream dgn;
    for (std::size_t s = 0; s < ns; ++s) {
        dgn << "<h3 class=\"qc-diag-sample\">" << sample_key(s) << html_escape(samples[s].label) << "</h3>\n"
            << "<div class=\"qc-diaglist\" data-s=\"" << s << "\">\n";
        int shown = 0;
        for (const Diagnosis& d : dg.list) {
            if (diagnosis_applies(d.id, samples[s], judged[s], sel.protocol_name)) {
                dgn << diagnosis_html(d) << "\n";
                ++shown;
                if (d.id != "nuclease_notes") {
                    out.any_diagnosis = true;
                }
            }
        }
        if (shown == 0) {
            dgn << "<p class=\"qc-nodiag\">No diagnosis applies to this sample against the selected reference.</p>\n";
        }
        dgn << "</div>\n";
    }
    dgn << "<p class=\"qc-note\">Each entry names the rule that selects it, in the words of its source file. A "
           "metric in the worst quarter is one with the verdict BORDERLINE or POOR above. An inward or outward "
           "excess counts from 5 percentage points. Restriction-enzyme Hi-C means every protocol except micro-c, "
           "omni-c and dnase-hic. The causes and actions are likely explanations from the cited sources, not "
           "findings about this library; the evidence level is given in each entry (CE controlled experiment with "
           "numbers, OBS observation, PA protocol advice without data).</p>\n";
    out.diagnosis_body = dgn.str();

    // --- Stylesheet and script -----------------------------------------------
    out.css = kReferenceCss;

    std::ostringstream js;
    js << "<script><!--\n(function () {\n";
    js << "var D={\"g\":[";
    for (std::size_t i = 0; i < ref.genomes.size(); ++i) {
        js << (i ? "," : "") << json_string(ref.genomes[i]);
    }
    js << "],\"p\":[";
    for (std::size_t i = 0; i < ref.protocols.size(); ++i) {
        js << (i ? "," : "") << json_string(ref.protocols[i]);
    }
    js << "],\"c\":[";
    for (std::size_t i = 0; i < ref.cells.size(); ++i) {
        js << (i ? "," : "") << json_string(ref.cells[i]);
    }
    js << "],\"r\":[\n";
    for (std::size_t r = 0; r < ref.rows.size(); ++r) {
        const RefRow& row = ref.rows[r];
        js << (r ? ",\n" : "") << "[" << row.genome << "," << row.protocol << "," << row.cell;
        for (const double value : row.v) {
            js << "," << number_text(value, 3);
        }
        js << "]";
    }
    js << "]};\nvar MET=[";
    for (int m = 0; m < kMetricCount; ++m) {
        const MetricDef& def = kMetrics[m];
        js << (m ? "," : "") << "{\"k\":" << json_string(def.key) << ",\"l\":" << json_string(def.label)
           << ",\"h\":" << (def.worst_high ? 1 : 0) << ",\"x\":" << (def.excess ? 1 : 0) << "}";
    }
    js << "];\nvar S=[";
    for (std::size_t s = 0; s < ns; ++s) {
        js << (s ? "," : "") << "{\"l\":" << json_string(samples[s].label) << ",\"v\":[";
        for (int m = 0; m < kMetricCount; ++m) {
            js << (m ? "," : "") << number_text(samples[s].v[m], 6);
        }
        js << "]}";
    }
    js << "];\nvar DG=[";
    for (std::size_t i = 0; i < dg.list.size(); ++i) {
        const Diagnosis& d = dg.list[i];
        auto array = [](const std::vector<std::string>& items) {
            std::string text = "[";
            for (std::size_t k = 0; k < items.size(); ++k) {
                text += (k ? "," : "") + json_string(items[k]);
            }
            return text + "]";
        };
        js << (i ? ",\n" : "") << "{\"id\":" << json_string(d.id) << ",\"trigger\":" << json_string(d.trigger)
           << ",\"title\":" << json_string(d.title) << ",\"causes\":" << array(d.causes)
           << ",\"actions\":" << array(d.actions) << ",\"evidence\":" << json_string(d.evidence)
           << ",\"refs\":" << array(d.refs) << "}";
    }
    js << "];\nvar RF={";
    for (std::size_t i = 0; i < dg.refs.size(); ++i) {
        js << (i ? "," : "") << json_string(dg.refs[i].first) << ":{\"l\":" << json_string(dg.refs[i].second.first)
           << ",\"u\":" << json_string(dg.refs[i].second.second) << "}";
    }
    js << "};\nvar OPT={\"protocol\":" << json_string(options.protocol) << ",\"genome\":" << json_string(options.genome)
       << ",\"cell\":" << json_string(options.cell_type) << "};\n"
       << kReferenceScript << "\n})();\n//--></script>\n";
    out.script = js.str();
    return out;
}

}  // namespace hicx::qc_reference
