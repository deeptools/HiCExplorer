// The reference-based part of hicQC_report.html (new in HiCExplorer 4.1).
//
// Each sample of a QC log is compared with 4,998 public Hi-C, Micro-C and
// related libraries that were all processed with one pipeline
// (hicexplorer/qc_reference.tsv, compiled in). The values are the quantities
// and denominators of the hicBuildMatrix QC log, so the comparison is relative
// to that reference and not an absolute standard. The report holds three
// cards:
//
//   * the reference comparison: per metric the value, its percentile in the
//     reference of the chosen protocol (and genome), the verdict GOOD (not in
//     the worst quarter), BORDERLINE (worst quarter, not worst tenth) or POOR
//     (worst tenth), and the global, protocol and cell-type medians;
//   * the library model: a lower bound of the random-ligation share and the
//     library complexity of the Picard (Lander-Waterman) model;
//   * the diagnosis: the entries of hicexplorer/qc_diagnosis.json whose
//     trigger applies, with causes, actions, evidence and linked sources.
//
// Everything is written as plain HTML tables and lists, readable without
// JavaScript. The inline script (the data are embedded as compact JSON) lets
// the reader change the protocol, genome and cell type and recomputes the
// medians, percentiles, verdicts and diagnoses, and draws one histogram per
// metric.

#ifndef HICX_QC_REFERENCE_REPORT_HPP
#define HICX_QC_REFERENCE_REPORT_HPP

#include <limits>
#include <string>
#include <vector>

namespace hicx {

// What the reader chose to compare with.
struct QcReportOptions {
    bool pretty_report = false;                // --prettyReport
    std::string protocol = "hic-unspecified";  // --qcProtocol
    std::string genome = "any";                // --qcGenome: hg19, mm10 or any
    std::string cell_type;                     // --qcCellType, empty for none
};

namespace qc_reference {

inline constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();

// The counts of one QC log (NaN where the log has no such line).
struct SampleCounts {
    std::string label;
    double sequenced = kNaN;     // Sequenced reads
    double mappable = kNaN;      // Pairs mappable, unique and high quality
    double contacts = kNaN;      // Hi-C contacts
    double unmapped = kNaN;      // One mate unmapped
    double not_unique = kNaN;    // One mate not unique
    double low_mapq = kNaN;      // Low mapping quality
    double same_fragment = kNaN;
    double duplicated = kNaN;
    double inter = kNaN;         // inter chromosomal
    double intra_short = kNaN;   // Intra short range (< 20kb)
    double intra_long = kNaN;    // Intra long range (>= 20kb)
    double inward = kNaN;
    double outward = kNaN;
    double left = kNaN;
    double right = kNaN;
};

// The worst verdict is the one with the highest rank.
enum class Verdict { NotJudged, Good, Borderline, Poor };

struct Rendered {
    std::string reference_body;   // HTML of the reference comparison card
    std::string library_body;     // HTML of the library model card
    std::string diagnosis_body;   // HTML of the diagnosis card
    Verdict reference_verdict = Verdict::NotJudged;  // worst verdict of any sample and metric
    bool any_diagnosis = false;   // a diagnosis other than the nuclease notes applies
    std::string css;              // rules to add to the report's stylesheet
    std::string script;           // a complete <script> element
};

// The protocols of the reference, in the order of the option help.
[[nodiscard]] const std::vector<std::string>& cli_protocols();

// Throws std::runtime_error for a protocol or genome the reference does not hold.
[[nodiscard]] Rendered render(const std::vector<SampleCounts>& samples, const QcReportOptions& options);

}  // namespace qc_reference
}  // namespace hicx

#endif  // HICX_QC_REFERENCE_REPORT_HPP
