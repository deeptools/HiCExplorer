// The random-ligation QC panel of hicMatrixQC and hicQuickQC (new in
// HiCExplorer 4.1).
//
// Inter-chromosomal (trans) contacts are a mixture of true trans contacts and
// random ligation, which joins fragments independently of their position in
// the nucleus. A survey of public Hi-C and Micro-C libraries (about 4,000
// libraries from 950 studies, 10M read pairs each, prototypes/random_ligation
// /survey) showed that random ligation differs mostly between laboratories and
// protocols and that it comes with a second loss: noisy libraries also lose
// short-range contacts relative to long-range ones. The panel collects the
// statistics that separate a noisy library from a clean one:
//
//   * the trans share, compared with libraries of the same protocol;
//   * phi, the fraction of contacts from random ligation
//     (hicx/random_ligation.hpp), or, without a matrix, its upper bound
//     trans share / q, q the probability that a uniformly placed pair of
//     bins lies on two chromosomes;
//   * the effective contacts (1 - phi) * contacts, the contacts that carry
//     structure;
//   * the short-range share of the cis contacts (< 20 kb), compared with the
//     libraries of the same protocol;
//   * the outward share of the cis read pairs: a library in which more than
//     40% of the cis pairs face outward has a digestion or ligation problem.
//
// The long-range share of the cis contacts is not part of the panel: it rises
// with random ligation (Spearman 0.46 in the survey), so a threshold on it
// favours noisy libraries.

#ifndef HICX_RANDOM_LIGATION_QC_HPP
#define HICX_RANDOM_LIGATION_QC_HPP

#include <array>
#include <cstdint>
#include <limits>
#include <string>
#include <vector>

namespace hicx::random_ligation {

enum class QcStatus { Pass, Warn, Fail, NotAssessed };

[[nodiscard]] const char* status_name(QcStatus status);  // "pass", "warn", "fail", "n/a"

// Percentiles of the survey libraries of one protocol. The statistics are
// those of QC.log (read pairs, exact distances); phi was estimated at 1 Mb
// with 5 Mb estimation bins. Percentages are of the valid pairs (trans), of
// the cis pairs (short range) and of the cis pairs with an orientation
// (outward).
struct ProtocolReference {
    std::string name;   // the value of --protocol
    std::string label;  // for the report
    int libraries = 0;
    int studies = 0;
    double trans_p50 = 0, trans_p75 = 0, trans_p90 = 0;
    double short_of_cis_p10 = 0, short_of_cis_p50 = 0;
    double outward_p90 = 0;
    double phi_p50 = 0;
};

// "any" first, then one entry per protocol.
[[nodiscard]] const std::vector<ProtocolReference>& protocol_references();
// nullptr for an unknown name.
[[nodiscard]] const ProtocolReference* find_protocol(const std::string& name);
// "any, arima, ..." for messages and help texts.
[[nodiscard]] std::string protocol_names();

struct QcThresholds {
    double phi_warn = 0.3;
    double phi_fail = 0.5;
    double outward_warn = 40.0;  // percent of the cis pairs with an orientation
    // phi from fewer contacts is biased upward (prototypes/random_ligation
    // REGISTRY.md, section 8); the panel says so.
    double phi_min_contacts = 5e6;
};

inline constexpr double kQcNaN = std::numeric_limits<double>::quiet_NaN();

// What the panel is computed from. Counts, not shares; NaN when not known.
struct QcInput {
    double contacts = kQcNaN;  // valid pairs or matrix contacts
    double trans = kQcNaN;
    double cis_short = kQcNaN;
    double cis_long = kQcNaN;
    std::int64_t short_range_cutoff = 20000;
    // True for read-level distances (QC.log); a matrix gives distances between
    // bin starts, and the short-range share is then not compared with the
    // survey.
    bool exact_distances = false;
    // inward, outward, left, right (cis pairs); NaN when not known.
    std::array<double, 4> orientation{kQcNaN, kQcNaN, kQcNaN, kQcNaN};
    double phi = kQcNaN;      // estimated from the matrix
    double phi_cap = kQcNaN;  // upper bound from the trans share
};

struct QcItem {
    std::string key;        // table key, e.g. "trans_pct"
    std::string label;      // report label
    double value = kQcNaN;
    std::string text;       // value as text
    std::string reference;  // the comparison, as text
    QcStatus status = QcStatus::NotAssessed;
};

struct QcPanel {
    std::string protocol;
    std::vector<QcItem> items;
    QcStatus overall = QcStatus::NotAssessed;  // the worst assessed status
    std::vector<std::string> notes;
};

[[nodiscard]] QcPanel assess(const QcInput& input, const ProtocolReference& reference,
                             const QcThresholds& thresholds);

// q = 1 - sum_a (n_a / N)^2 for chromosome sizes n_a (bins or bp).
[[nodiscard]] double random_trans_probability(const std::vector<double>& sizes);

// The counts of a QC.log of hicBuildMatrix or hicQuickQC: inter
// chromosomal, intra short and long range (the cut-off from the label,
// "< 20kb"), and the four read pair types. Missing lines stay NaN.
[[nodiscard]] QcInput qc_input_from_log(const std::string& qc_log);

// The panel as a tab-separated table: metric, value, status, reference.
[[nodiscard]] std::string panel_table(const QcPanel& panel);

}  // namespace hicx::random_ligation

#endif  // HICX_RANDOM_LIGATION_QC_HPP
