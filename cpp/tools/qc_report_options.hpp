// The options shared by hicBuildMatrix, hicBuildMatrixMicroC, hicQuickQC and
// hicPrepareQCreport (hicQC) for the reference-based QC report
// OUTPUTFOLDER/hicQC_report.html (new in HiCExplorer 4.1, C++ only):
// --prettyReport, --qcProtocol, --qcGenome and --qcCellType.

#ifndef HICX_TOOLS_QC_REPORT_OPTIONS_HPP
#define HICX_TOOLS_QC_REPORT_OPTIONS_HPP

#include <string>

#include "hicx/argparse.hpp"
#include "hicx/qc_reference_report.hpp"

namespace {

// Registers the four options on `group`. `default_protocol` is the default of
// --qcProtocol: hic-unspecified, or micro-c for hicBuildMatrixMicroC.
[[maybe_unused]] void add_qc_report_options(hicx::cli::ArgumentGroup& group, const char* default_protocol) {
    namespace cli = hicx::cli;
    group.add({"--prettyReport"})
        .action(cli::Action::StoreTrue)
        .cpp_only("Writes the interactive, reference-based QC report next to the unchanged hicQC.html.")
        .help("Also write hicQC_report.html next to hicQC.html, a self-contained report that compares each sample "
              "with 4,998 public libraries (uniformly processed). It lists likely wet-lab causes of poor "
              "values. The verdicts GOOD, BORDERLINE and POOR are relative to that reference.");
    group.add({"--qcProtocol"})
        .default_value(default_protocol)
        .choices({"arima", "hic-4cutter", "hic-6cutter", "hic-unspecified", "micro-c", "omni-c", "dnase-hic"})
        .cpp_only("Only read with --prettyReport.")
        .help("Protocol of the reference libraries the report compares the sample with.");
    group.add({"--qcGenome"})
        .default_value("any")
        .choices({"hg19", "mm10", "any"})
        .cpp_only("Only read with --prettyReport.")
        .help("Genome of the reference libraries the report compares the sample with.");
    group.add({"--qcCellType"})
        .metavar("NAME")
        .cpp_only("Only read with --prettyReport.")
        .help("Cell type of the reference libraries (exact match, case-insensitive). With at least five "
              "matching libraries the report adds the cell-type median.");
}

[[maybe_unused]] hicx::QcReportOptions read_qc_report_options(const hicx::cli::Namespace& ns) {
    hicx::QcReportOptions options;
    options.pretty_report = ns.flag("prettyReport");
    options.protocol = ns.str("qcProtocol");
    options.genome = ns.str("qcGenome");
    options.cell_type = ns.opt_str("qcCellType").value_or("");
    return options;
}

// The help text of the four options, for the tools' --help.
#define HICX_QC_REPORT_HELP(DEFAULT_PROTOCOL) \
    "  --prettyReport        New in HiCExplorer 4.1. Also write hicQC_report.html next to\n" \
    "                        hicQC.html, a self-contained, interactive report that\n" \
    "                        compares each sample with 4,998 public libraries (Hi-C,\n" \
    "                        Micro-C and related protocols) processed in one way. It\n" \
    "                        gives a percentile and a verdict (GOOD, BORDERLINE, POOR)\n" \
    "                        per metric, relative to that reference. It also estimates\n" \
    "                        the library complexity, and it lists likely wet-lab causes\n" \
    "                        of poor values. hicQC.html is unchanged.\n" \
    "  --qcProtocol {arima,hic-4cutter,hic-6cutter,hic-unspecified,micro-c,omni-c,dnase-hic}\n" \
    "                        Protocol of the reference libraries the sample is\n" \
    "                        compared with. Read with --prettyReport. (Default:\n" \
    "                        " DEFAULT_PROTOCOL ").\n" \
    "  --qcGenome {hg19,mm10,any}\n" \
    "                        Genome of the reference libraries. Read with\n" \
    "                        --prettyReport. (Default: any).\n" \
    "  --qcCellType NAME     Cell type of the reference libraries, an exact match\n" \
    "                        without regard to case. With at least five matching\n" \
    "                        libraries the report shows the cell-type median. Read\n" \
    "                        with --prettyReport.\n"

}  // namespace

#endif  // HICX_TOOLS_QC_REPORT_OPTIONS_HPP
