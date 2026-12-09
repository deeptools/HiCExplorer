// hicPlotStructuralVariants: figures and a PDF report for structural variants (HiCExplorer
// 4.2 candidate, no Python counterpart).
//
// Input: the table of hicMatrixStructuralVariants (--svs), an mcool (--matrix) and optionally
// the small variant table of call_small_indels.py (--smallVariants). The C++
// side does all the work that is not drawing: it reads the tables by header
// name, selects and orders the events, chooses the resolution of every panel,
// reads the 80 x 80 crops of balanced values through the matrix layer
// (hicx::read_cool_block), takes the logarithm, finds the colour limits, builds
// the genome wide 1 Mb matrix and the geometry of the circos plot and of the
// karyogram, formats the evidence text and writes events.tsv. The drawing
// module plot/hicexplorer_plot/hicPlotStructuralVariants.py only lays this out with matplotlib
// (cpp/PLAN.md tier 7).
//
// Pages of report.pdf: 1 title, 2 circos, 3 genome matrix, 4 karyogram,
// 5 summary, then one page per selected event (events.tsv gives the number).
// The PDF is an overview: the genome pages show at most --genomeMaxEvents
// structural events and --genomeMaxSmall small variants. The complete lists
// are written as events.tsv, small_variants.tsv, events.bedpe,
// small_variants.vcf and as the interactive report.html (hicPlotStructuralVariants_report.hpp).
//
// Reading the matrix is serialised by the HDF5 library, so --threads is
// accepted and validated but changes nothing; the output does not depend on it.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <regex>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

#include "hicPlotStructuralVariants_report.hpp"
#include "hicx/argparse.hpp"
#include "hicx/cool_adapter.hpp"
#include "hicx/gz_text.hpp"
#include "hicx/hdf5_util.hpp"
#include "hicx/plot_bridge.hpp"
#include "hicx/plot_tiles.hpp"
#include "hicx/resource_usage.hpp"
#include "hicx/sv/resource_options.hpp"
#include "hicx/version.hpp"

namespace {

namespace fs = std::filesystem;
namespace plot = hicx::plot;

constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr int kWindow = 80;                       // bins per side of a panel
constexpr std::int64_t kFocusResolution = 25000;  // panel A of a distant event
constexpr std::int64_t kContextResolution = 100000;
constexpr std::int64_t kMinDiagonalResolution = 5000;
constexpr std::int64_t kDiagonalLimit = 2000000;  // cis events below: diagonal window
constexpr std::int64_t kSmallLimit = 1000;        // below: small variant
constexpr std::int64_t kCircosChordLimit = 1000000;
constexpr int kFirstEventPage = 6;

const std::array<const char*, 3> kLayers = {"matrix_only", "both", "read_only"};
const std::array<const char*, 6> kTypeClasses = {"interchromosomal", "deletion", "duplication",
                                                 "inversion", "insertion", "other"};
const std::array<const char*, 6> kSizeClasses = {"interchromosomal", "< 1 kb", "1 kb - 100 kb",
                                                 "100 kb - 1 Mb", "1 Mb - 10 Mb", ">= 10 Mb"};

const char* const kUsageHead =
    "usage: hicPlotStructuralVariants --matrix MATRIX --svs SVS --outFolder OUTFOLDER\n"
    "                 [--smallVariants SMALLVARIANTS] [--genomeMatrix GENOMEMATRIX]\n"
    "                 [--sampleName SAMPLENAME] [--maxEvents MAXEVENTS]\n"
    "                 [--minSupport MINSUPPORT] [--genomeMinSupport N]\n"
    "                 [--genomeMaxPartners N] [--genomeMaxEvents N] [--hideLowConfidence]\n"
    "                 [--maxSmallEvents N] [--smallMinSupport N] [--genomeMaxSmall N]\n"
    "                 [--genes GTF_OR_BED] [--noHtml]\n"
    "                 [--itdMinLength N] [--excludeRegions BED_OR_NAME [BED_OR_NAME ...]]\n";

const char* const kUsageTail =
    "                 [--dpi DPI] [--threads THREADS]\n"
    "                 [--help] [--version]\n";

const char* const kHelpHead =
    "\n"
    "Draws the structural variants of a sample: one page per event with the contact matrix\n"
    "around its breakpoints, and genome wide circos, matrix, karyogram and summary pages,\n"
    "all collected in report.pdf. The table of hicMatrixStructuralVariants is read by column name.\n"
    "\n"
    "Three kinds of output are written. report.pdf is an overview and shows a limited\n"
    "number of events (see --genomeMaxEvents and --genomeMaxSmall). report.html is an\n"
    "interactive, self-contained page with the complete tables and a genome browser.\n"
    "events.tsv, events.bedpe, small_variants.tsv and small_variants.vcf hold every event\n"
    "for further processing.\n"
    "\n"
    "Required arguments:\n"
    "  --matrix MATRIX, -m MATRIX\n"
    "                        Balanced mcool (or cool) file. Pixels are read as balanced\n"
    "                        values.\n"
    "  --svs SVS             Table of hicMatrixStructuralVariants. Columns are read by name; missing\n"
    "                        resolution columns and extra columns are tolerated.\n"
    "  --outFolder OUTFOLDER, -o OUTFOLDER\n"
    "                        Folder for events/<id>.pdf, genome_circos.pdf,\n"
    "                        genome_matrix.pdf, karyogram.pdf, summary.pdf, report.pdf,\n"
    "                        report.html, events.tsv, events.bedpe, small_variants.tsv and\n"
    "                        small_variants.vcf.\n"
    "\n"
    "Optional arguments:\n"
    "  --smallVariants SMALLVARIANTS\n"
    "                        Table of small variants (call_small_indels.py) with the\n"
    "                        columns chrom, pos (or start0), type, length, support and af.\n"
    "                        Genome wide tables are fine: only rows with at least\n"
    "                        --smallMinSupport are kept. All of them are listed in\n"
    "                        small_variants.tsv, small_variants.vcf and report.html; the\n"
    "                        PDF shows a limited number (--genomeMaxSmall, --maxSmallEvents).\n"
    "  --genomeMatrix GENOMEMATRIX\n"
    "                        Cool file for the genome wide matrix page, for example a 1 Mb\n"
    "                        cool. Default: the coarsest resolution of --matrix <= 1 Mb,\n"
    "                        aggregated to 1 Mb.\n"
    "  --sampleName SAMPLENAME\n"
    "                        Name of the sample, for the title page.\n"
    "  --maxEvents MAXEVENTS\n"
    "                        Largest number of event pages, taken in the order of the\n"
    "                        report (default: 200).\n"
    "  --minSupport MINSUPPORT\n"
    "                        Event pages for every event with at least this read support\n"
    "                        (unique molecules), layers both and matrix_only always. Default:\n"
    "                        the pages follow the genome page filter.\n"
    "  --genomeMinSupport N  Genome wide pages (and, by default, event pages) show read_only\n"
    "                        events with at least this read support (default: 10). Layers\n"
    "                        both and matrix_only are always included.\n"
    "  --genomeMaxPartners N\n"
    "                        Genome wide pages show read_only events with at most this\n"
    "                        number of partners at either breakend (default: 3).\n"
    "  --hideLowConfidence   Do not show read_only events whose confidence column (hicFindJunctions\n"
    "                        --repeatBed) is 'low': repeat junctions without unique anchors.\n"
    "  --genomeMaxEvents N   Largest number of events drawn on the genome wide pages, by\n"
    "                        priority: layer both (by q and score, then support),\n"
    "                        matrix_only (by score, else o/e), read_only (by support)\n"
    "                        (default: 100).\n"
    "  --maxSmallEvents N    Largest number of event pages for small variants, a quota of its\n"
    "                        own: ITD and DUP first, then by support (default: 50).\n"
    "  --genomeMaxSmall N    Largest number of small variants drawn on the genome wide pages\n"
    "                        and listed on the title page, in the priority below\n"
    "                        (default: 40). Event pages follow --maxSmallEvents. Variants on\n"
    "                        chromosomes that the genome pages do not draw (unplaced contigs,\n"
    "                        chrM) are only in the tables and rank after all others.\n"
    "  --smallMinSupport N   Small variants with at least this support are listed in\n"
    "                        small_variants.tsv, small_variants.vcf and report.html and are\n"
    "                        candidates for the PDF (default: 10).\n"
    "  --itdMinLength N      A DUP of at least this length with an allele fraction above 0\n"
    "                        ranks first among the small variants (default: 15). Then come\n"
    "                        other variants with AF > 0 by support x AF; AF = 0 or a flag\n"
    "                        set: last, marked low_confidence.\n"
    "  --excludeRegions BED_OR_NAME [BED_OR_NAME ...]\n"
    "                        Regions to hide; events with a breakend inside are hidden from\n"
    "                        the genome wide pages, get no event page and are flagged in\n"
    "                        events.tsv. An entry is a BED file or, when no such file exists,\n"
    "                        a resource name of the manifest ([BUILD:]NAME, see --resources),\n"
    "                        which counts as a file of its own in the caption.\n";

const char* const kHelpTail =
    "  --genes GTF_OR_BED    Gene annotation: a GTF (gene records, gz allowed) or a BED6/BED12\n"
    "                        file. The genes overlapping each breakend or small variant (else\n"
    "                        the nearest gene within 50 kb, with its distance) are written to the\n"
    "                        gene columns of the tables, the VCF, the evidence text of the event\n"
    "                        pages and report.html, which also shows a gene track.\n"
    "  --noHtml              Do not write report.html.\n"
    "  --dpi DPI             Resolution of the raster parts of the figures (default: 200).\n"
    "  --threads THREADS, -t THREADS\n"
    "                        Accepted for compatibility; the output does not depend on it\n"
    "                        (default: 4).\n"
    "  --help, -h            show this help message and exit\n"
    "  --version             show program's version number and exit\n"
    "\n"
    "The figures are drawn with matplotlib, which needs a Python interpreter with\n"
    "matplotlib (HICX_PLOT_PYTHON selects it). The option --plotData FILE (new in\n"
    "HiCExplorer 4) writes the data of the figures as JSON to FILE instead of drawing\n"
    "them.\n"
    "\n"
    "Search modes and resources: with intervals (--regionsFile, region resources) only the\n"
    "events with a breakend in an interval are drawn (--regionsMode restrict, default; the others\n"
    "get the status outside_regions in events.tsv); with --regionsMode relax all events are drawn\n"
    "and the column in_region of events.tsv marks those in an interval. Problem regions\n"
    "(--problemFile, resources of the role problem) hide events like --excludeRegions, as a file\n"
    "of their own. The column in_region exists only with intervals. The chromosome names and\n"
    "lengths for the checks of these files are those of --matrix.\n";

struct Arguments {
    std::string matrix;
    std::string svs;
    std::optional<std::string> small_variants;
    std::optional<std::string> genome_matrix;
    std::string out_folder;
    std::string sample_name;
    std::int64_t max_events = 200;
    std::optional<double> min_support;
    double genome_min_support = 10;
    bool hide_low_confidence = false;
    double genome_max_partners = 3;
    std::vector<std::string> exclude_regions;
    hicx::sv::ResourceOptions resource;
    std::int64_t itd_min_length = 15;
    std::int64_t genome_max_events = 100;
    std::int64_t max_small_events = 50;
    double small_min_support = 10;
    std::int64_t genome_max_small = 40;
    std::optional<std::string> genes;
    bool no_html = false;
    std::int64_t dpi = 200;
    std::int64_t threads = 4;
    std::optional<std::string> plot_data;
};

Arguments parse_arguments(int argc, char** argv) {
    namespace cli = hicx::cli;
    cli::Parser parser("hicPlotStructuralVariants",
                       "Figures and a PDF report of structural variants: one page per event with "
                       "the contact matrix around its breakpoints, genome wide circos, matrix, "
                       "karyogram and summary pages.");
    const std::string usage = std::string(kUsageHead) + hicx::sv::resource_usage_text(false) + kUsageTail;
    const std::string help_text = std::string(kHelpHead) + hicx::sv::resource_help_text(false) + kHelpTail;
    parser.set_usage(usage).set_help(help_text).set_version_string(hicx::kVersion);
    cli::ArgumentGroup& required = parser.group("Required arguments");
    required.add({"--matrix", "-m"})
        .required()
        .input({"mcool", "cool"})
        .help("Balanced mcool (or cool) file. Pixels are read as balanced values.");
    required.add({"--svs"})
        .required()
        .input({"tsv"})
        .help("Table of hicMatrixStructuralVariants. Columns are read by name; missing resolution columns and "
              "extra columns are tolerated.");
    required.add({"--outFolder", "-o"}).required().output({}, "folder").help(
        "Folder for events/<id>.pdf, genome_circos.pdf, genome_matrix.pdf, karyogram.pdf, "
        "summary.pdf, report.pdf, report.html, events.tsv, events.bedpe, small_variants.tsv and "
        "small_variants.vcf.");

    cli::ArgumentGroup& optional = parser.group("Optional arguments");
    optional.add({"--smallVariants"})
        .input({"tsv"})
        .help("Table of small variants (call_small_indels.py) with the columns chrom, pos (or "
              "start0), type, length, support and af. Rows with at least --smallMinSupport are listed "
              "in small_variants.tsv, small_variants.vcf and report.html; the PDF shows a limited "
              "number of them.");
    optional.add({"--genomeMatrix"})
        .input({"mcool", "cool"})
        .help("Cool file for the genome wide matrix page, for example a 1 Mb cool. Default: the "
              "coarsest resolution of --matrix, aggregated to 1 Mb.");
    optional.add({"--sampleName"}).default_value("").help("Name of the sample, for the title page.");
    optional.add({"--maxEvents"}).type("int").default_value(200).help(
        "Largest number of event pages. Events are taken in the order of the report.");
    optional.add({"--minSupport"}).type("float").help(
        "Event pages for every event with at least this read support (unique molecules), "
        "layers both and matrix_only always. Default: the pages follow the genome page filter.");
    optional.add({"--hideLowConfidence"}).action(cli::Action::StoreTrue).help(
        "Do not show read_only events with confidence 'low' (repeat junctions without unique anchors).");
    optional.add({"--genomeMinSupport"}).type("float").default_value(10.0).help(
        "Genome wide pages (and, by default, event pages) show read_only events with at least this "
        "read support. Layers both and matrix_only are always included.");
    optional.add({"--genomeMaxPartners"}).type("float").default_value(3.0).help(
        "Genome wide pages show read_only events with at most this number of partners at either "
        "breakend.");
    optional.add({"--genomeMaxEvents"}).type("int").default_value(100).help(
        "Largest number of events drawn on the genome wide pages, taken by priority: layer both "
        "(by q and score, then support), matrix_only (by score, else o/e), read_only (by support).");
    optional.add({"--maxSmallEvents"}).type("int").default_value(50).help(
        "Largest number of event pages for small variants (--smallVariants), a quota of its own: "
        "ITD and DUP first, then by support.");
    optional.add({"--smallMinSupport"}).type("float").default_value(10.0).help(
        "Small variants with at least this support (molecules) are listed in small_variants.tsv, "
        "small_variants.vcf and report.html and are candidates for the PDF.");
    optional.add({"--genomeMaxSmall"}).type("int").default_value(40).help(
        "Largest number of small variants drawn on the genome wide pages and listed on the title page, "
        "taken in the priority of the small variants. Event pages follow --maxSmallEvents.");
    optional.add({"--genes"}).input({"gtf", "bed"}).metavar("GTF_OR_BED").help(
        "Gene annotation, a GTF (gene records, gz allowed) or a BED6/BED12 file. Genes overlapping each "
        "breakend or small variant, else the nearest gene within 50 kb, go to the gene columns of the "
        "tables, the VCF, the event pages and report.html.");
    optional.add({"--noHtml"}).action(cli::Action::StoreTrue).help("Do not write report.html.");
    optional.add({"--itdMinLength"}).type("int").default_value(15).help(
        "A DUP of at least this length with an allele fraction above 0 ranks first among the small "
        "variants (ITD-like).");
    optional.add({"--excludeRegions"}).nargs("+").input({"bed"}).help(
        "BED files of regions to hide; events with a breakend inside a region of any file are hidden "
        "from the genome wide pages and get no event page, and are flagged in events.tsv. The caption "
        "lists the number of hidden events per file.");
    hicx::sv::add_resource_options(optional, false);
    optional.add({"--dpi"}).type("int").default_value(200).help(
        "Resolution of the raster parts of the figures.");
    optional.add({"--threads", "-t"}).type("int").default_value(4).help(
        "Number of threads. Accepted for compatibility; the output does not depend on it.");
    optional.add({"--help", "-h"}).action(cli::Action::Help).help("show this help message and exit");
    optional.add({"--version"}).version(std::string("%(prog)s ") + hicx::kVersion);
    optional.add({"--plotData"})
        .metavar("FILE")
        .output({"json"})
        .cpp_only("The data of all figures as JSON, without drawing them.")
        .help("Write the data the figures are drawn from as JSON to this file and do not draw.");

    const cli::Namespace ns = parser.parse(argc, argv);
    Arguments a;
    a.matrix = ns.str("matrix");
    a.svs = ns.str("svs");
    a.small_variants = ns.opt_str("smallVariants");
    a.genome_matrix = ns.opt_str("genomeMatrix");
    a.out_folder = ns.str("outFolder");
    a.sample_name = ns.str("sampleName");
    a.max_events = ns.integer("maxEvents");
    a.min_support = ns.opt_real("minSupport");
    a.genome_min_support = ns.real("genomeMinSupport");
    a.hide_low_confidence = ns.flag("hideLowConfidence");
    a.genome_max_partners = ns.real("genomeMaxPartners");
    if (ns.given("excludeRegions")) a.exclude_regions = ns.strs("excludeRegions");
    a.resource = hicx::sv::read_resource_options(ns, false);
    a.itd_min_length = ns.integer("itdMinLength");
    a.genome_max_events = ns.integer("genomeMaxEvents");
    a.max_small_events = ns.integer("maxSmallEvents");
    a.small_min_support = ns.real("smallMinSupport");
    a.genome_max_small = ns.integer("genomeMaxSmall");
    a.genes = ns.opt_str("genes");
    a.no_html = ns.flag("noHtml");
    a.dpi = ns.integer("dpi");
    a.threads = ns.integer("threads");
    a.plot_data = ns.opt_str("plotData");
    return a;
}

// ---------------------------------------------------------------------------
// Small helpers.

std::string fmt_int(std::int64_t value) {
    std::string digits = std::to_string(value < 0 ? -value : value);
    std::string out;
    for (std::size_t i = 0; i < digits.size(); ++i) {
        if (i > 0 && (digits.size() - i) % 3 == 0) {
            out += ',';
        }
        out += digits[i];
    }
    return (value < 0 ? "-" : "") + out;
}

std::string fmt_double(double value, const char* format) {
    char buffer[64];
    std::snprintf(buffer, sizeof buffer, format, value);
    return buffer;
}

std::optional<double> to_number(const std::string& text) {
    if (text.empty() || text == "NA" || text == "nan" || text == "NaN" || text == ".") {
        return std::nullopt;
    }
    char* end = nullptr;
    const double value = std::strtod(text.c_str(), &end);
    if (end == text.c_str() || *end != '\0' || !std::isfinite(value)) {
        return std::nullopt;
    }
    return value;
}

// A table cell for display: numbers with three significant digits, text as is.
std::string display_cell(const std::string& raw) {
    if (const auto number = to_number(raw)) {
        return fmt_double(*number, "%.3g");
    }
    return raw.empty() ? "NA" : raw;
}

std::string resolution_label(std::int64_t r) {
    if (r % 1000000 == 0) {
        return std::to_string(r / 1000000) + " Mb";
    }
    if (r % 1000 == 0) {
        return std::to_string(r / 1000) + " kb";
    }
    return std::to_string(r) + " bp";
}

std::string sanitize(const std::string& text) {
    std::string out;
    for (const char c : text) {
        out += (std::isalnum(static_cast<unsigned char>(c)) || c == '.' || c == '_' || c == '-') ? c : '_';
    }
    return out.empty() ? std::string("event") : out;
}

std::string strip_chr(const std::string& name) { return name.rfind("chr", 0) == 0 ? name.substr(3) : name; }

std::vector<std::string> split_tab(const std::string& line) {
    std::vector<std::string> fields;
    std::string field;
    std::stringstream stream(line);
    while (std::getline(stream, field, '\t')) {
        if (!field.empty() && field.back() == '\r') {
            field.pop_back();
        }
        fields.push_back(field);
    }
    if (!line.empty() && line.back() == '\t') {
        fields.emplace_back();
    }
    return fields;
}

struct Table {
    std::map<std::string, std::size_t> column;
    std::vector<std::vector<std::string>> rows;

    [[nodiscard]] bool has(const std::string& name) const { return column.count(name) > 0; }
    [[nodiscard]] std::string get(const std::vector<std::string>& row, const std::string& name) const {
        const auto it = column.find(name);
        if (it == column.end() || it->second >= row.size()) {
            return "";
        }
        return row[it->second];
    }
};

Table read_table(const std::string& path, const std::string& first_header_column_hint) {
    std::ifstream in(path);
    if (!in) {
        throw std::runtime_error("cannot open " + path);
    }
    Table table;
    std::string line;
    bool have_header = false;
    while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r') {
            line.pop_back();
        }
        if (line.empty() || line[0] == '#') {
            continue;
        }
        const std::vector<std::string> fields = split_tab(line);
        if (!have_header) {
            for (std::size_t i = 0; i < fields.size(); ++i) {
                table.column.emplace(fields[i], i);
            }
            if (!table.has(first_header_column_hint)) {
                throw std::runtime_error(path + ": the header line has no column '" +
                                         first_header_column_hint + "'");
            }
            have_header = true;
            continue;
        }
        table.rows.push_back(fields);
    }
    if (!have_header) {
        throw std::runtime_error(path + ": no header line");
    }
    return table;
}

// ---------------------------------------------------------------------------
// Events.

struct Stat {
    std::int64_t resolution = 0;
    std::string oe_pred, oe_adj, oe_opp, z, rho, status;
};

struct Event {
    std::string id, chrom1, chrom2;
    std::int64_t pos1 = 0, pos2 = 0;
    char side1 = '?', side2 = '?';
    std::string type_raw;
    int type_class = 5;
    std::optional<std::int64_t> size;  // bp; cis events: |pos2 - pos1| when the table has none
    double support = kNaN;
    std::string partners1, partners2;
    std::string layer = "read_only";
    std::string precision;
    bool low_confidence = false;  // read junction flagged low by hicFindJunctions
    std::string nearest;
    std::vector<Stat> stats;
    bool small_table = false;  // from the small variant table
    double length = kNaN;      // small variants
    double af = kNaN;
    bool itd = false;
    int tier = 1;           // small variants: 0 ITD-like, 1 AF > 0, 2 AF = 0 or flagged
    bool low_conf = false;  // small variants of tier 2
    std::string source = "sv";
    double partners_max = kNaN;
    std::map<std::string, std::string> extra;  // pass-through columns shown on the page
    double score = kNaN, qbest = kNaN, oe_fine = kNaN;  // hicMatrixStructuralVariants columns, when present
    int rank = 0;                                       // position in the genome page priority
    bool genome = false;                       // shown on the genome pages
    bool page_ok = false;                      // may get an event page
    bool excluded = false;
    bool in_region = false;  // a breakend lies in an interval (--regionsFile, region resources)
    // set by the selection
    std::string status = "page";
    int page = 0;
    std::string file;
    // the complete outputs
    bool shown = false;       // drawn on the genome pages
    std::string hidden;       // why it is not shown on the genome pages ("" when shown)
    int small_rank = 0;       // small variants: position in the priority, 1 = first (0: not ranked)
    std::string raw_line;     // small variants: the input row
    std::string gene1, gene2; // genes at the breakends (small variants: gene1 for the whole variant)
    std::int64_t gdist1 = -1, gdist2 = -1;  // 0 overlapping, else distance in bp, -1 no gene
};

bool is_trans(const Event& e) { return e.chrom1 != e.chrom2; }
bool is_small(const Event& e) {
    return !is_trans(e) && (e.small_table || (e.size && *e.size < kSmallLimit));
}

int classify_type(const std::string& raw, bool trans) {
    if (trans) {
        return 0;
    }
    std::string t;
    for (const char c : raw) {
        t += static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    }
    const auto has = [&](const char* s) { return t.find(s) != std::string::npos; };
    if (has("inter") || has("trans")) {
        return 0;
    }
    if (has("del")) {
        return 1;
    }
    if (has("dup") || has("itd")) {
        return 2;
    }
    if (has("inv")) {
        return 3;
    }
    if (has("ins")) {
        return 4;
    }
    return 5;
}

int size_class(const Event& e) {
    if (is_trans(e)) {
        return 0;
    }
    const std::int64_t s = e.size.value_or(std::llabs(e.pos2 - e.pos1));
    if (s < 1000) return 1;
    if (s < 100000) return 2;
    if (s < 1000000) return 3;
    if (s < 10000000) return 4;
    return 5;
}

int layer_rank(const std::string& layer) {
    if (layer == "matrix_only") return 0;
    if (layer == "both") return 1;
    return 2;
}

std::string layer_name(const Event& e) { return kLayers[static_cast<std::size_t>(layer_rank(e.layer))]; }

std::string coordinate(const std::string& chrom, std::int64_t pos) { return chrom + ":" + fmt_int(pos); }

std::string event_title_coordinates(const Event& e) {
    if (e.small_table) {
        return coordinate(e.chrom1, e.pos1) + " (" + fmt_int(static_cast<std::int64_t>(e.length)) + " bp)";
    }
    return coordinate(e.chrom1, e.pos1) + " " + e.side1 + " - " + coordinate(e.chrom2, e.pos2) + " " +
           e.side2;
}

std::vector<Event> read_sv_events(const std::string& path) {
    const Table table = read_table(path, "chrom1");
    for (const char* name : {"pos1", "chrom2", "pos2"}) {
        if (!table.has(name)) {
            throw std::runtime_error(path + ": the header line has no column '" + name + "'");
        }
    }
    // The resolution columns present, by name.
    std::map<std::int64_t, Stat> stats_shape;
    const std::regex pattern("^(oe_pred|oe_adj_max|oe_opp|z|rho|status)_([0-9]+)$");
    for (const auto& [name, index] : table.column) {
        std::smatch match;
        if (std::regex_match(name, match, pattern)) {
            stats_shape[std::stoll(match[2].str())].resolution = std::stoll(match[2].str());
        }
    }
    std::vector<Event> events;
    for (const auto& row : table.rows) {
        Event e;
        e.chrom1 = table.get(row, "chrom1");
        e.chrom2 = table.get(row, "chrom2");
        const auto p1 = to_number(table.get(row, "pos1"));
        const auto p2 = to_number(table.get(row, "pos2"));
        if (e.chrom1.empty() || e.chrom2.empty() || !p1 || !p2) {
            continue;
        }
        e.pos1 = static_cast<std::int64_t>(*p1);
        e.pos2 = static_cast<std::int64_t>(*p2);
        const std::string s1 = table.get(row, "side1"), s2 = table.get(row, "side2");
        e.side1 = s1.empty() ? '?' : s1[0];
        e.side2 = s2.empty() ? '?' : s2[0];
        e.type_raw = table.get(row, "type");
        e.id = table.get(row, "id");
        if (const auto size = to_number(table.get(row, "size"))) {
            e.size = static_cast<std::int64_t>(*size);
        }
        if (const auto support = to_number(table.get(row, "support_dedup"))) {
            e.support = *support;
        }
        e.partners1 = table.get(row, "partners1");
        e.partners2 = table.get(row, "partners2");
        for (const std::string& p : {e.partners1, e.partners2}) {
            if (const auto v = to_number(p)) e.partners_max = std::isnan(e.partners_max) ? *v : std::max(e.partners_max, *v);
        }
        if (const auto v = to_number(table.get(row, "score"))) e.score = *v;
        for (const auto& [name, index] : table.column) {
            std::smatch qm;
            if (std::regex_match(name, qm, std::regex("^q_([0-9]+)$"))) {
                if (const auto v = to_number(index < row.size() ? row[index] : "")) {
                    e.qbest = std::isnan(e.qbest) ? *v : std::min(e.qbest, *v);
                }
            }
        }
        for (const char* name : {"nearby_junctions", "chain_id", "haplotype1", "haplotype2"}) {
            const std::string v = table.get(row, name);
            if (!v.empty() && v != "NA" && v != ".") e.extra[name] = v;
        }
        const std::string layer = table.get(row, "layer");
        if (layer == "matrix_secondary" || layer == "matrix_subtelomeric") continue;  // not events
        // matrix_cnv rows (proposed by the copy-number layer) are matrix-only events
        e.layer = (layer == "both" || layer == "matrix_only") ? layer : (layer == "matrix_cnv" ? "matrix_only" : "read_only");
        e.precision = table.get(row, "position_precision");
        e.low_confidence = table.get(row, "confidence") == "low";
        e.nearest = table.get(row, "nearest_read_junction");
        for (const auto& [res, shape] : stats_shape) {
            Stat s;
            s.resolution = res;
            const std::string r = "_" + std::to_string(res);
            s.oe_pred = table.get(row, "oe_pred" + r);
            s.oe_adj = table.get(row, "oe_adj_max" + r);
            s.oe_opp = table.get(row, "oe_opp" + r);
            s.z = table.get(row, "z" + r);
            s.rho = table.get(row, "rho" + r);
            s.status = table.get(row, "status" + r);
            e.stats.push_back(s);
            if (std::isnan(e.oe_fine)) {
                if (const auto v = to_number(s.oe_pred)) e.oe_fine = *v;
            }
        }
        events.push_back(std::move(e));
    }
    return events;
}

struct SmallInput {
    std::vector<std::string> header;     // the columns of the input, in order
    std::int64_t total = 0;              // rows of the input with a usable position and length
    std::int64_t passing = 0;            // rows with at least the minimum support
};

// Reads the small variant table line by line (it can have millions of rows) and keeps the rows with at
// least `min_support`; the other rows are only counted.
std::vector<Event> read_small_events(const std::string& path, std::int64_t itd_min_length, double min_support,
                                     SmallInput& input) {
    hicx::text::LineReader reader(path);
    std::string line;
    std::map<std::string, std::size_t> column;
    bool have_header = false;
    std::size_t c_chrom = 0, c_pos = 0, c_type = 0, c_length = 0, c_support = SIZE_MAX, c_af = SIZE_MAX,
                c_flag = SIZE_MAX, c_ins = SIZE_MAX;
    std::vector<Event> events;
    std::vector<std::string_view> fields;
    while (reader.next(line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty() || line[0] == '#') continue;
        fields.clear();
        for (std::size_t from = 0;;) {
            const std::size_t t = line.find('\t', from);
            if (t == std::string::npos) {
                fields.emplace_back(line.data() + from, line.size() - from);
                break;
            }
            fields.emplace_back(line.data() + from, t - from);
            from = t + 1;
        }
        if (!have_header) {
            for (std::size_t i = 0; i < fields.size(); ++i) {
                input.header.emplace_back(fields[i]);
                column.emplace(std::string(fields[i]), i);
            }
            const auto need = [&](const char* name) -> std::size_t {
                const auto it = column.find(name);
                if (it == column.end()) {
                    throw std::runtime_error(path + ": the header line has no column '" + name + "'");
                }
                return it->second;
            };
            c_chrom = need("chrom");
            c_type = need("type");
            c_length = need("length");
            if (column.count("pos")) {
                c_pos = column.at("pos");
            } else if (column.count("start0")) {
                c_pos = column.at("start0");
            } else {
                throw std::runtime_error(path + ": the header line has no column 'pos' (or 'start0')");
            }
            const auto optional = [&](const char* name) {
                const auto it = column.find(name);
                return it == column.end() ? SIZE_MAX : it->second;
            };
            c_support = optional("support");
            c_af = optional("af");
            c_flag = optional("flag");
            c_ins = optional("ins_seq");
            have_header = true;
            continue;
        }
        const auto cell = [&](std::size_t index) -> std::string {
            return index < fields.size() ? std::string(fields[index]) : std::string();
        };
        const auto pos = to_number(cell(c_pos));
        const auto length = to_number(cell(c_length));
        const std::string chrom = cell(c_chrom);
        if (chrom.empty() || !pos || !length) continue;
        ++input.total;
        const auto support = c_support == SIZE_MAX ? std::nullopt : to_number(cell(c_support));
        if (support && *support < min_support) continue;
        ++input.passing;
        Event e;
        e.chrom1 = e.chrom2 = chrom;
        e.small_table = true;
        e.source = "small";
        e.pos1 = static_cast<std::int64_t>(*pos);
        e.length = *length;
        e.pos2 = e.pos1 + static_cast<std::int64_t>(*length);
        e.size = static_cast<std::int64_t>(*length);
        e.side1 = 'L';
        e.side2 = 'R';
        e.type_raw = cell(c_type);
        std::string upper;
        for (const char c : e.type_raw) {
            upper += static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
        }
        const bool dup_like = upper.find("ITD") != std::string::npos || upper.find("DUP") != std::string::npos;
        if (support) e.support = *support;
        if (c_af != SIZE_MAX) {
            if (const auto af = to_number(cell(c_af))) e.af = *af;
        }
        const std::string flag = c_flag == SIZE_MAX ? std::string() : cell(c_flag);
        const bool flagged = !flag.empty() && flag != "NA" && flag != "." && flag != "0";
        if (flagged) e.extra["flag"] = flag;
        const bool af_zero = !std::isnan(e.af) && e.af <= 0.0;
        e.itd = dup_like && e.length >= static_cast<double>(itd_min_length) && !af_zero && !flagged;
        e.low_conf = af_zero || flagged;
        e.tier = e.itd ? 0 : (e.low_conf ? 2 : 1);
        e.layer = "read_only";
        e.precision = "bp";
        if (c_ins != SIZE_MAX) {
            const std::string ins = cell(c_ins);
            if (!ins.empty() && ins != "NA" && ins != ".") e.extra["ins_seq"] = ins;
        }
        e.raw_line = line;
        events.push_back(std::move(e));
    }
    if (!have_header) throw std::runtime_error(path + ": no header line");
    return events;
}

// ---------------------------------------------------------------------------
// The matrix.

struct Level {
    std::int64_t resolution = 0;
    std::string uri;
    std::unique_ptr<hicx::CoolFile> cool;
    std::optional<hicx::CoolCorrection> correction;
    std::map<std::string, std::pair<std::int64_t, std::int64_t>> extents;
};

class Matrix {
  public:
    explicit Matrix(const std::string& path) {
        bool multi = false;
        std::vector<std::int64_t> found;
        if (path.find("::") == std::string::npos) {
            try {
                const hicx::h5::File file(path);
                if (file.exists("/resolutions")) {
                    multi = true;
                    for (const std::string& name : file.children("/resolutions")) {
                        found.push_back(std::stoll(name));
                    }
                }
            } catch (const std::exception&) {
                multi = false;
            }
        }
        if (multi) {
            std::sort(found.begin(), found.end());
            for (const std::int64_t r : found) {
                add_level(r, path + "::/resolutions/" + std::to_string(r));
            }
        } else {
            hicx::CoolFile probe(path);
            const hicx::json::Value* bin = probe.info_value("bin-size");
            const std::int64_t r = bin != nullptr ? static_cast<std::int64_t>(bin->as_double()) : 0;
            if (r <= 0) {
                throw std::runtime_error(path + ": variable bin sizes are not supported");
            }
            add_level(r, path);
        }
        if (levels_.empty()) {
            throw std::runtime_error(path + ": no resolutions");
        }
        const hicx::CoolFile& first = *levels_.begin()->second.cool;
        // Chromosomes shorter than the bin size can be missing at coarse
        // resolutions of an mcool; only chromosomes of every resolution are used.
        for (std::size_t i = 0; i < first.chrom_names().size(); ++i) {
            bool everywhere = true;
            for (const auto& [r, level] : levels_) {
                const auto& n = level.cool->chrom_names();
                everywhere = everywhere && std::find(n.begin(), n.end(), first.chrom_names()[i]) != n.end();
            }
            if (everywhere) {
                names_.push_back(first.chrom_names()[i]);
                lengths_.push_back(first.chrom_lengths()[i]);
            }
        }
    }

    [[nodiscard]] std::vector<std::int64_t> resolutions() const {
        std::vector<std::int64_t> out;
        for (const auto& [r, level] : levels_) out.push_back(r);
        return out;
    }
    [[nodiscard]] const std::vector<std::string>& chroms() const { return names_; }
    [[nodiscard]] const std::vector<std::int64_t>& lengths() const { return lengths_; }

    [[nodiscard]] std::optional<std::string> resolve(const std::string& name) const {
        const auto has = [&](const std::string& n) {
            return std::find(names_.begin(), names_.end(), n) != names_.end();
        };
        if (has(name)) return name;
        if (name.rfind("chr", 0) == 0 && has(name.substr(3))) return name.substr(3);
        if (has("chr" + name)) return "chr" + name;
        return std::nullopt;
    }

    [[nodiscard]] std::int64_t nearest(std::int64_t target) const {
        std::int64_t best = 0;
        double best_distance = 1e300;
        for (const auto& [r, level] : levels_) {
            const double d = std::fabs(std::log(static_cast<double>(r) / static_cast<double>(target)));
            if (d < best_distance - 1e-12) {
                best = r;
                best_distance = d;
            }
        }
        return best;
    }

    // The smallest resolution of at least 5 kb whose window of 80 bins is at
    // least 1.25 times `span`; the largest one when none is.
    [[nodiscard]] std::int64_t diagonal_resolution(std::int64_t span) const {
        std::vector<std::int64_t> candidates;
        for (const auto& [r, level] : levels_) {
            if (r >= kMinDiagonalResolution) candidates.push_back(r);
        }
        if (candidates.empty()) candidates = resolutions();
        for (const std::int64_t r : candidates) {
            if (static_cast<double>(kWindow) * static_cast<double>(r) >= 1.25 * static_cast<double>(span)) {
                return r;
            }
        }
        return candidates.back();
    }

    Level& level(std::int64_t r) { return levels_.at(r); }

    // The bin range [first, last) of a chromosome at a resolution.
    std::pair<std::int64_t, std::int64_t> extent(std::int64_t r, const std::string& chrom) {
        Level& l = levels_.at(r);
        auto it = l.extents.find(chrom);
        if (it == l.extents.end()) {
            it = l.extents.emplace(chrom, l.cool->extent(chrom)).first;
        }
        return it->second;
    }

    // An 80 x 80 crop of balanced values: rows = chrom_rows from bin
    // `row_start` (relative to the chromosome, may be negative), columns
    // likewise. Outside the chromosomes the values are NaN.
    std::vector<double> crop(std::int64_t r, const std::string& chrom_rows, std::int64_t row_start,
                             const std::string& chrom_cols, std::int64_t col_start) {
        Level& l = levels_.at(r);
        const auto [rg, rl] = extent(r, chrom_rows);
        const auto [cg, cl] = extent(r, chrom_cols);
        std::vector<double> out(static_cast<std::size_t>(kWindow * kWindow), kNaN);
        const std::int64_t r0 = std::max<std::int64_t>(row_start, 0);
        const std::int64_t r1 = std::min<std::int64_t>(row_start + kWindow, rl - rg);
        const std::int64_t c0 = std::max<std::int64_t>(col_start, 0);
        const std::int64_t c1 = std::min<std::int64_t>(col_start + kWindow, cl - cg);
        if (r0 >= r1 || c0 >= c1) {
            return out;
        }
        const std::vector<double> block =
            hicx::read_cool_block(*l.cool, l.correction, rg + r0, rg + r1, cg + c0, cg + c1);
        const std::int64_t width = c1 - c0;
        for (std::int64_t i = r0; i < r1; ++i) {
            for (std::int64_t j = c0; j < c1; ++j) {
                out[static_cast<std::size_t>((i - row_start) * kWindow + (j - col_start))] =
                    block[static_cast<std::size_t>((i - r0) * width + (j - c0))];
            }
        }
        return out;
    }

  private:
    void add_level(std::int64_t r, const std::string& uri) {
        Level l;
        l.resolution = r;
        l.uri = uri;
        l.cool = std::make_unique<hicx::CoolFile>(uri);
        l.correction = hicx::cool_correction(*l.cool, hicx::CoolLoadOptions());
        levels_.emplace(r, std::move(l));
    }

    std::map<std::int64_t, Level> levels_;
    std::vector<std::string> names_;
    std::vector<std::int64_t> lengths_;
};

// ---------------------------------------------------------------------------
// Preparing, ordering and selecting the events.

struct Canonical {
    std::string name;
    std::int64_t length = 0;
};

bool canonical_name(const std::string& name) {
    static const std::regex pattern("^(chr)?([0-9]+|X|Y)$");
    return std::regex_match(name, pattern);
}

int natural_rank(const std::string& name) {
    std::string t = name.rfind("chr", 0) == 0 ? name.substr(3) : name;
    if (t == "X") return 100;
    if (t == "Y") return 101;
    return std::atoi(t.c_str());
}

std::vector<Canonical> canonical_chromosomes(const Matrix& m) {
    std::vector<Canonical> out;
    for (std::size_t i = 0; i < m.chroms().size(); ++i) {
        if (canonical_name(m.chroms()[i])) {
            out.push_back({m.chroms()[i], m.lengths()[i]});
        }
    }
    std::sort(out.begin(), out.end(), [](const Canonical& a, const Canonical& b) {
        return natural_rank(a.name) < natural_rank(b.name);
    });
    return out;
}

// Prepares one event: chromosome names of the matrix, cis events with
// pos1 <= pos2, the type class. False when a chromosome is not in the matrix.
bool prepare(Event& e, const Matrix& matrix) {
    const auto c1 = matrix.resolve(e.chrom1);
    const auto c2 = matrix.resolve(e.chrom2);
    if (!c1 || !c2) {
        return false;
    }
    e.chrom1 = *c1;
    e.chrom2 = *c2;
    if (!is_trans(e) && e.pos1 > e.pos2) {
        std::swap(e.pos1, e.pos2);
        std::swap(e.side1, e.side2);
    }
    if (!e.size && !is_trans(e)) {
        e.size = e.pos2 - e.pos1;
    }
    if (is_trans(e)) {
        e.size.reset();
    }
    e.type_class = classify_type(e.type_raw, is_trans(e));
    return true;
}

// The order of the report: layer (matrix_only, both, read_only); inside it
// interchromosomal events, cis events by size descending, small variants with
// ITDs first. Ties by support and coordinates, so the order is total.
struct OrderKey {
    int layer, group;
    double a, b;
    int itd;
};

bool small_before(const Event& x, const Event& y);

bool before(const Event& x, const Event& y) {
    const auto group = [](const Event& e) { return is_trans(e) ? 0 : (is_small(e) ? 2 : 1); };
    if (layer_rank(x.layer) != layer_rank(y.layer)) return layer_rank(x.layer) < layer_rank(y.layer);
    if (group(x) != group(y)) return group(x) < group(y);
    const auto sup = [](const Event& e) { return std::isnan(e.support) ? -1.0 : e.support; };
    if (group(x) == 1 && x.size.value_or(0) != y.size.value_or(0)) return x.size.value_or(0) > y.size.value_or(0);
    if (group(x) == 2) {
        if (x.small_table != y.small_table) return x.small_table;
        if (x.small_table) return small_before(x, y);
        if (x.size.value_or(0) != y.size.value_or(0)) return x.size.value_or(0) > y.size.value_or(0);
    }
    if (sup(x) != sup(y)) return sup(x) > sup(y);
    if (x.chrom1 != y.chrom1) return x.chrom1 < y.chrom1;
    if (x.pos1 != y.pos1) return x.pos1 < y.pos1;
    if (x.chrom2 != y.chrom2) return x.chrom2 < y.chrom2;
    if (x.pos2 != y.pos2) return x.pos2 < y.pos2;
    return x.id < y.id;
}

// Priority of the pages and of the genome pages: layer both first (by q, then
// score, then support), then matrix_only (by score, else o/e at the finest
// resolution, then support), then read_only (by support). Missing values last.
bool priority_before(const Event& x, const Event& y) {
    const auto rank = [](const Event& e) { return e.layer == "both" ? 0 : (e.layer == "matrix_only" ? 1 : 2); };
    if (rank(x) != rank(y)) return rank(x) < rank(y);
    const auto less_nan_last = [](double a, double b, bool& decided) {
        decided = false;
        if (std::isnan(a) && std::isnan(b)) return false;
        if (a == b) return false;
        decided = true;
        if (std::isnan(a)) return false;
        if (std::isnan(b)) return true;
        return a < b;
    };
    bool decided = false;
    if (x.layer == "both") {
        const bool r = less_nan_last(x.qbest, y.qbest, decided);
        if (decided) return r;
        const bool s = less_nan_last(-x.score, -y.score, decided);
        if (decided) return s;
    } else if (x.layer == "matrix_only") {
        const double a = std::isnan(x.score) ? x.oe_fine : x.score, b = std::isnan(y.score) ? y.oe_fine : y.score;
        const bool r = less_nan_last(-a, -b, decided);
        if (decided) return r;
    }
    const bool t = less_nan_last(-x.support, -y.support, decided);
    if (decided) return t;
    if (x.chrom1 != y.chrom1) return x.chrom1 < y.chrom1;
    if (x.pos1 != y.pos1) return x.pos1 < y.pos1;
    if (x.chrom2 != y.chrom2) return x.chrom2 < y.chrom2;
    return x.pos2 < y.pos2;
}

// Small variants: ITD-like first (by support), then other variants with AF > 0 (by support x AF),
// then AF = 0 or flagged ones (by support).
bool small_before(const Event& x, const Event& y) {
    if (x.tier != y.tier) return x.tier < y.tier;
    const auto key = [](const Event& e) {
        const double sup = std::isnan(e.support) ? -1.0 : e.support;
        return e.tier == 1 && !std::isnan(e.af) ? sup * e.af : sup;
    };
    if (key(x) != key(y)) return key(x) > key(y);
    if (x.chrom1 != y.chrom1) return x.chrom1 < y.chrom1;
    return x.pos1 < y.pos1;
}

double percentile(std::vector<double> values, double p) {
    if (values.empty()) {
        return kNaN;
    }
    std::sort(values.begin(), values.end());
    return values[static_cast<std::size_t>(std::floor(p * static_cast<double>(values.size() - 1)))];
}

// log10 of a set of arrays with one zero replacement and one pair of colour
// limits for all of them (the zero cells take the smallest positive value).
struct LogScale {
    double vmin = 0, vmax = 1;
};
LogScale log_transform(std::vector<std::vector<double>*> arrays, double low, double high) {
    plot::MaskStats stats;
    for (const auto* a : arrays) {
        for (const double v : *a) {
            if (!std::isnan(v)) stats.add(v);
        }
    }
    plot::MaskParams params;
    params.replace_zero = true;
    params.zero_value = stats.has_finite_nonzero ? stats.finite_nonzero_min : 1.0;
    std::vector<double> finite;
    for (auto* a : arrays) {
        for (double& v : *a) {
            if (std::isnan(v)) continue;
            v = std::log10(params.apply(v));
            if (std::isfinite(v)) finite.push_back(v);
        }
    }
    LogScale scale;
    if (!finite.empty()) {
        scale.vmin = percentile(finite, low);
        scale.vmax = percentile(finite, high);
        if (!(scale.vmax > scale.vmin)) scale.vmax = scale.vmin + 1e-6;
    }
    return scale;
}

// ---------------------------------------------------------------------------
// Genes.

constexpr std::int64_t kGeneFlank = 50000;  // nearest gene within this distance

struct Gene {
    std::int64_t start = 0, end = 0;  // 0-based, end exclusive
    char strand = '.';
    std::string name;
};

class GeneSet {
  public:
    struct Hit {
        std::string label;        // names of the overlapping genes, else of the nearest one
        std::int64_t dist = -1;   // 0 overlapping, else bp to the nearest gene, -1 no gene within the flank
    };

    // GTF (gene records), GTF.gz, BED6 or BED12; the format is recognised per line.
    void load(const std::string& path) {
        hicx::text::LineReader reader(path);
        std::string line;
        std::int64_t n = 0;
        while (reader.next(line)) {
            if (!line.empty() && line.back() == '\r') line.pop_back();
            if (line.empty() || line[0] == '#' || line.rfind("track", 0) == 0 || line.rfind("browser", 0) == 0) continue;
            const std::vector<std::string> f = split_tab(line);
            Gene g;
            std::string chrom;
            const auto start = f.size() > 4 ? to_number(f[3]) : std::nullopt;
            const auto end = f.size() > 4 ? to_number(f[4]) : std::nullopt;
            if (f.size() >= 9 && start && end && !to_number(f[2])) {  // GTF
                if (f[2] != "gene") continue;
                chrom = f[0];
                g.start = static_cast<std::int64_t>(*start) - 1;
                g.end = static_cast<std::int64_t>(*end);
                g.strand = f[6].empty() ? '.' : f[6][0];
                g.name = attribute(f[8], "gene_name");
                if (g.name.empty()) g.name = attribute(f[8], "gene_id");
            } else if (f.size() >= 3) {  // BED
                const auto b = to_number(f[1]);
                const auto e = to_number(f[2]);
                if (!b || !e) continue;
                chrom = f[0];
                g.start = static_cast<std::int64_t>(*b);
                g.end = static_cast<std::int64_t>(*e);
                g.name = f.size() > 3 ? f[3] : std::string();
                g.strand = f.size() > 5 && !f[5].empty() ? f[5][0] : '.';
            } else {
                continue;
            }
            if (g.name.empty() || g.name == ".") g.name = chrom + ":" + std::to_string(g.start + 1);
            if (g.end <= g.start) g.end = g.start + 1;
            by_chrom_[strip_chr(chrom)].genes.push_back(std::move(g));
            ++n;
        }
        for (auto& [name, set] : by_chrom_) {
            std::stable_sort(set.genes.begin(), set.genes.end(), [](const Gene& a, const Gene& b) {
                return a.start != b.start ? a.start < b.start : (a.end != b.end ? a.end < b.end : a.name < b.name);
            });
            std::int64_t running = 0;
            for (const Gene& g : set.genes) {
                running = std::max(running, g.end);
                set.max_end.push_back(running);
            }
        }
        count_ = n;
    }

    [[nodiscard]] bool loaded() const { return count_ > 0; }
    [[nodiscard]] std::int64_t count() const { return count_; }

    // Genes of one chromosome in the order of their start.
    [[nodiscard]] const std::vector<Gene>* genes_of(const std::string& chrom) const {
        const auto it = by_chrom_.find(strip_chr(chrom));
        return it == by_chrom_.end() ? nullptr : &it->second.genes;
    }

    // Genes overlapping [start, end); else the nearest gene within kGeneFlank.
    [[nodiscard]] Hit annotate(const std::string& chrom, std::int64_t start, std::int64_t end) const {
        Hit hit;
        const auto it = by_chrom_.find(strip_chr(chrom));
        if (it == by_chrom_.end()) return hit;
        const std::vector<Gene>& g = it->second.genes;
        const std::vector<std::int64_t>& max_end = it->second.max_end;
        const auto upper = std::partition_point(g.begin(), g.end(), [&](const Gene& x) { return x.start < end + kGeneFlank; });
        std::vector<const Gene*> over;
        const Gene* nearest = nullptr;
        std::int64_t nearest_distance = std::numeric_limits<std::int64_t>::max();
        for (std::ptrdiff_t i = (upper - g.begin()) - 1; i >= 0; --i) {
            if (max_end[static_cast<std::size_t>(i)] <= start - kGeneFlank) break;
            const Gene& x = g[static_cast<std::size_t>(i)];
            if (x.end <= start - kGeneFlank) continue;
            if (x.start < end && x.end > start) {
                over.push_back(&x);
            } else {
                const std::int64_t d = x.end <= start ? start - x.end + 1 : x.start - end + 1;
                if (d < nearest_distance) {
                    nearest_distance = d;
                    nearest = &x;
                }
            }
        }
        if (!over.empty()) {
            std::reverse(over.begin(), over.end());
            std::vector<std::string> names;
            for (const Gene* x : over) {
                if (std::find(names.begin(), names.end(), x->name) == names.end()) names.push_back(x->name);
            }
            for (std::size_t k = 0; k < names.size() && k < 4; ++k) hit.label += (k ? "," : "") + names[k];
            if (names.size() > 4) hit.label += ",+" + std::to_string(names.size() - 4);
            hit.dist = 0;
        } else if (nearest != nullptr && nearest_distance <= kGeneFlank) {
            hit.label = nearest->name;
            hit.dist = nearest_distance;
        }
        return hit;
    }

  private:
    struct PerChrom {
        std::vector<Gene> genes;
        std::vector<std::int64_t> max_end;
    };

    static std::string attribute(const std::string& text, const std::string& key) {
        const std::size_t at = text.find(key + " ");
        if (at == std::string::npos) return "";
        std::size_t from = at + key.size() + 1;
        if (from < text.size() && text[from] == '"') {
            const std::size_t close = text.find('"', from + 1);
            return close == std::string::npos ? "" : text.substr(from + 1, close - from - 1);
        }
        const std::size_t close = text.find(';', from);
        return text.substr(from, close == std::string::npos ? std::string::npos : close - from);
    }

    std::map<std::string, PerChrom> by_chrom_;
    std::int64_t count_ = 0;
};

// The genes at the breakends of a structural event, or over a small variant.
void annotate_event(const GeneSet& genes, Event& e) {
    if (e.small_table) {
        const std::int64_t end = e.type_class == 4 ? e.pos1 + 1 : e.pos1 + std::max<std::int64_t>(1, static_cast<std::int64_t>(e.length));
        const GeneSet::Hit h = genes.annotate(e.chrom1, e.pos1, end);
        e.gene1 = h.label;
        e.gdist1 = h.dist;
        return;
    }
    const GeneSet::Hit h1 = genes.annotate(e.chrom1, e.pos1, e.pos1 + 1);
    const GeneSet::Hit h2 = genes.annotate(e.chrom2, e.pos2, e.pos2 + 1);
    e.gene1 = h1.label;
    e.gdist1 = h1.dist;
    e.gene2 = h2.label;
    e.gdist2 = h2.dist;
}

std::string gene_text(const std::string& label, std::int64_t dist) {
    if (label.empty()) return "none within 50 kb";
    return dist == 0 ? label : label + " (nearest, " + fmt_int(dist) + " bp away)";
}

// The gene column of an event: the genes at its breakends, without repeats.
std::string gene_summary(const Event& e) {
    if (e.gene1.empty() && e.gene2.empty()) return ".";
    if (e.gene2.empty() || e.gene1 == e.gene2) return e.gene1;
    if (e.gene1.empty()) return e.gene2;
    return e.gene1 + ";" + e.gene2;
}

std::string dist_text(std::int64_t d) { return d < 0 ? "." : std::to_string(d); }

// ---------------------------------------------------------------------------
// The per event panels.

std::string panel_json(Matrix& matrix, const Event& e, std::int64_t r, bool diagonal, int slot_index,
                       std::vector<double>& out_values) {
    const std::int64_t centre1 = diagonal ? (e.pos1 + e.pos2) / 2 : e.pos1;
    const std::int64_t centre2 = diagonal ? (e.pos1 + e.pos2) / 2 : e.pos2;
    const std::int64_t row_start = centre1 / r - kWindow / 2;
    const std::int64_t col_start = centre2 / r - kWindow / 2;
    out_values = matrix.crop(r, e.chrom1, row_start, e.chrom2, col_start);
    const double mb = 1e-6 * static_cast<double>(r);
    plot::JsonObject panel;
    panel.add("slot", plot::json_int(slot_index));
    panel.add("resolution", plot::json_string(resolution_label(r)));
    panel.add("extent", plot::json_numbers({static_cast<double>(col_start) * mb,
                                            static_cast<double>(col_start + kWindow) * mb,
                                            static_cast<double>(row_start) * mb,
                                            static_cast<double>(row_start + kWindow) * mb}));
    const double cx = (static_cast<double>(e.pos2 / r) + 0.5) * mb;
    const double cy = (static_cast<double>(e.pos1 / r) + 0.5) * mb;
    panel.add("circle", plot::json_numbers({cx, cy, 3.0 * mb}));
    if (!is_small(e) && (e.side1 == 'L' || e.side1 == 'R') && (e.side2 == 'L' || e.side2 == 'R')) {
        const std::int64_t n = r <= kFocusResolution ? 10 : 5;
        const auto range = [&](std::int64_t pos, char side) {
            const std::int64_t b = pos / r;
            return side == 'L' ? std::make_pair(b - n + 1, b + 1) : std::make_pair(b, b + n);
        };
        const auto rows = range(e.pos1, e.side1);
        const auto cols = range(e.pos2, e.side2);
        panel.add("rect", plot::json_numbers({static_cast<double>(cols.first) * mb,
                                              static_cast<double>(rows.first) * mb,
                                              static_cast<double>(cols.second - cols.first) * mb,
                                              static_cast<double>(rows.second - rows.first) * mb}));
    } else {
        panel.add("rect", "null");
    }
    panel.add("xlabel", plot::json_string(e.chrom2 + " (Mb)"));
    panel.add("ylabel", plot::json_string(e.chrom1 + " (Mb)"));
    panel.add("diagonal", plot::json_bool(diagonal));
    return panel.str();
}

std::string type_kind(const Event& e) {
    switch (e.type_class) {
        case 1: return "deletion";
        case 2: return "duplication";
        case 3: return "inversion";
        case 4: return "insertion";
        default: return "other";
    }
}

std::string schematic_json(const Event& e) {
    const std::int64_t seg_start = e.pos1;
    const std::int64_t seg_len = e.small_table ? static_cast<std::int64_t>(e.length)
                                               : std::max<std::int64_t>(1, e.pos2 - e.pos1);
    const std::int64_t flank = std::max<std::int64_t>(30, seg_len);
    const auto block = [](std::int64_t len, const char* kind) {
        plot::JsonObject b;
        b.add("length", plot::json_int(len));
        b.add("kind", plot::json_string(kind));
        return b.str();
    };
    std::vector<std::string> ref = {block(flank, "flank"), block(seg_len, "segment"), block(flank, "flank")};
    std::vector<std::string> alt;
    const std::string kind = type_kind(e);
    if (kind == "deletion") {
        alt = {block(flank, "flank"), block(flank, "flank")};
    } else if (kind == "duplication") {
        alt = {block(flank, "flank"), block(seg_len, "segment"), block(seg_len, "copy"), block(flank, "flank")};
    } else if (kind == "inversion") {
        alt = {block(flank, "flank"), block(seg_len, "inverted"), block(flank, "flank")};
    } else if (kind == "insertion") {
        alt = {block(flank, "flank"), block(seg_len, "inserted"), block(flank, "flank")};
    } else {
        alt = {block(flank, "flank"), block(seg_len, "segment"), block(flank, "flank")};
    }
    plot::JsonObject s;
    s.add("kind", plot::json_string(kind));
    s.add("reference", plot::json_list(ref));
    s.add("sample", plot::json_list(alt));
    s.add("start_label", plot::json_string(coordinate(e.chrom1, seg_start - flank)));
    s.add("segment_start_label", plot::json_string(fmt_int(seg_start)));
    s.add("segment_end_label", plot::json_string(fmt_int(seg_start + seg_len)));
    s.add("end_label", plot::json_string(fmt_int(seg_start + seg_len + flank)));
    s.add("segment_length_label", plot::json_string(fmt_int(seg_len) + " bp"));
    s.add("note", plot::json_string("The event is below the bin size of the matrix; the matrix panels show its "
                                    "location only."));
    return s.str();
}

std::string evidence_json(const Event& e, std::int64_t focus_res, bool genes_given) {
    std::vector<std::string> rows;
    const auto row = [&](const std::string& label, const std::string& value) {
        rows.push_back(plot::json_list({plot::json_string(label), plot::json_string(value)}));
    };
    row("Event", e.id);
    row("Type", e.type_raw.empty() ? "NA" : e.type_raw);
    row("Breakpoint 1", coordinate(e.chrom1, e.pos1) + (e.side1 == '?' ? "" : std::string(" (side ") + e.side1 + ")"));
    row("Breakpoint 2", e.small_table ? coordinate(e.chrom2, e.pos2) + " (end of the event)"
                                      : coordinate(e.chrom2, e.pos2) +
                                            (e.side2 == '?' ? "" : std::string(" (side ") + e.side2 + ")"));
    row("Size", e.size ? fmt_int(*e.size) + " bp" : "interchromosomal");
    row("Layer", layer_name(e));
    if (!std::isnan(e.support)) {
        std::string value = fmt_int(static_cast<std::int64_t>(e.support)) + " molecules";
        if (!e.partners1.empty() && !e.partners2.empty() && e.partners1 != "NA") {
            value += "; partners " + e.partners1 + " / " + e.partners2;
        }
        row("Read support", value);
    } else {
        row("Read support", "none (matrix only)");
    }
    if (e.small_table) {
        row("Length", fmt_int(static_cast<std::int64_t>(e.length)) + " bp");
        row("Molecules", std::isnan(e.support) ? "NA" : fmt_int(static_cast<std::int64_t>(e.support)));
        row("Allele fraction", std::isnan(e.af) ? "NA" : fmt_double(e.af, "%.2f"));
    }
    row("Precision", e.precision.empty() ? "NA" : e.precision);
    if (genes_given) {
        if (e.small_table) {
            row("Gene", gene_text(e.gene1, e.gdist1));
        } else {
            row("Gene, breakend 1", gene_text(e.gene1, e.gdist1));
            row("Gene, breakend 2", gene_text(e.gene2, e.gdist2));
        }
    }
    if (!e.nearest.empty() && e.nearest != "NA") {
        row("Nearest read junction", e.nearest);
    }
    (void)focus_res;
    return plot::json_list(rows);
}

std::string stats_json(const Event& e) {
    plot::JsonObject t;
    t.add("header", plot::json_strings({"Resolution", "o/e predicted", "o/e adjacent max", "o/e opposite", "z",
                                        "rho", "status"}));
    std::vector<std::string> rows;
    for (const Stat& s : e.stats) {
        const auto blank = [](const std::string& v) { return v.empty() || v == "NA"; };
        if (blank(s.oe_pred) && blank(s.oe_adj) && blank(s.oe_opp) && blank(s.z) && blank(s.rho) &&
            blank(s.status)) {
            continue;
        }
        rows.push_back(plot::json_strings({resolution_label(s.resolution), display_cell(s.oe_pred),
                                           display_cell(s.oe_adj), display_cell(s.oe_opp), display_cell(s.z),
                                           display_cell(s.rho), s.status.empty() ? "NA" : s.status}));
    }
    if (rows.empty()) {
        return "null";
    }
    t.add("rows", plot::json_list(rows));
    return t.str();
}

// ---------------------------------------------------------------------------
// Contacts across the breakpoint (D) and the derivative (E) of an event page.

struct Region {
    std::string chrom;
    std::int64_t start = 0, end = 0;
};

// Regions sorted by chromosome and start and merged, so that a lookup is a binary search.
void merge_regions(std::vector<Region>& regions) {
    for (Region& r : regions) r.chrom = strip_chr(r.chrom);
    std::sort(regions.begin(), regions.end(), [](const Region& a, const Region& b) {
        return a.chrom != b.chrom ? a.chrom < b.chrom : a.start < b.start;
    });
    std::vector<Region> merged;
    for (const Region& r : regions) {
        if (!merged.empty() && merged.back().chrom == r.chrom && r.start <= merged.back().end) {
            merged.back().end = std::max(merged.back().end, r.end);
        } else {
            merged.push_back(r);
        }
    }
    regions = std::move(merged);
}

std::vector<Region> read_regions(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot open " + path);
    std::vector<Region> regions;
    std::string line;
    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '#' || line.rfind("track", 0) == 0 || line.rfind("browser", 0) == 0) continue;
        std::stringstream stream(line);
        Region r;
        if (stream >> r.chrom >> r.start >> r.end) regions.push_back(r);
    }
    merge_regions(regions);
    return regions;
}

bool in_regions(const std::vector<Region>& regions, const std::string& chrom, std::int64_t pos) {
    const std::string name = strip_chr(chrom);
    const auto it = std::upper_bound(regions.begin(), regions.end(), std::make_pair(name, pos),
                                     [](const std::pair<std::string, std::int64_t>& key, const Region& r) {
                                         return key.first != r.chrom ? key.first < r.chrom : key.second < r.start;
                                     });
    if (it == regions.begin()) return false;
    const Region& r = *(it - 1);
    return r.chrom == name && pos >= r.start && pos < r.end;
}

// The window starts of panel A (the same as panel_json).
std::pair<std::int64_t, std::int64_t> window_starts(const Event& e, std::int64_t r, bool diagonal) {
    const std::int64_t c1 = diagonal ? (e.pos1 + e.pos2) / 2 : e.pos1;
    const std::int64_t c2 = diagonal ? (e.pos1 + e.pos2) / 2 : e.pos2;
    return {c1 / r - kWindow / 2, c2 / r - kWindow / 2};
}

// Summed balanced contacts of a window of `n` bins around a breakend, on its
// kept side and on the other side, with every bin of the partner window.
// `crop` is panel A (rows chrom1, columns chrom2) before the logarithm.
std::string profile_json(const Event& e, std::int64_t r, bool diagonal, const std::vector<double>& crop) {
    const std::int64_t n = r <= kFocusResolution ? 10 : 5;
    const auto [row_start, col_start] = window_starts(e, r, diagonal);
    const double mb = 1e-6 * static_cast<double>(r);
    const auto one = [&](bool breakend1) {
        const std::int64_t index = (breakend1 ? e.pos1 / r - row_start : e.pos2 / r - col_start);
        const char side = breakend1 ? e.side1 : e.side2;
        const bool kept_left = side != 'R';
        const std::int64_t k0 = kept_left ? index - n + 1 : index;
        const std::int64_t o0 = kept_left ? index + 1 : index - n;
        const auto sum = [&](std::int64_t first, std::int64_t along) {
            double total = 0;
            bool any = false;
            for (std::int64_t k = first; k < first + n; ++k) {
                if (k < 0 || k >= kWindow) continue;
                const double v = breakend1 ? crop[static_cast<std::size_t>(k * kWindow + along)]
                                           : crop[static_cast<std::size_t>(along * kWindow + k)];
                if (std::isfinite(v)) {
                    total += v;
                    any = true;
                }
            }
            return any ? total : kNaN;
        };
        std::vector<double> x, kept, other;
        for (std::int64_t j = 0; j < kWindow; ++j) {
            x.push_back((static_cast<double>(breakend1 ? col_start : row_start) + static_cast<double>(j) + 0.5) * mb);
            kept.push_back(sum(k0, j));
            other.push_back(sum(o0, j));
        }
        plot::JsonObject p;
        p.add("x", plot::json_numbers(x));
        p.add("kept", plot::json_numbers(kept));
        p.add("other", plot::json_numbers(other));
        p.add("marker", plot::json_number(static_cast<double>(breakend1 ? e.pos2 : e.pos1) * 1e-6));
        p.add("xlabel", plot::json_string((breakend1 ? e.chrom2 : e.chrom1) + " (Mb)"));
        p.add("title", plot::json_string(std::string("Breakend ") + (breakend1 ? "1" : "2") + " (" +
                                         (breakend1 ? e.chrom1 : e.chrom2) + ") against " +
                                         (breakend1 ? e.chrom2 : e.chrom1)));
        p.add("kept_label", plot::json_string(std::string("kept side (") + (kept_left ? "left" : "right") + "), " +
                                              std::to_string(n) + " bins"));
        p.add("other_label", plot::json_string(std::string("other side (") + (kept_left ? "right" : "left") + ")"));
        return p.str();
    };
    plot::JsonObject out;
    out.add("resolution", plot::json_string(resolution_label(r)));
    out.add("first", one(true));
    out.add("second", one(false));
    return out.str();
}

// The joined sequence: chrom1 on its kept side, the junction, chrom2 on its
// kept side. A block points right when its sequence is read forward into the
// junction (breakend 1 side L, breakend 2 side R), left otherwise.
std::string derivative_json(const Event& e) {
    const auto block = [](const std::string& chrom, std::int64_t pos, char side, bool first) {
        plot::JsonObject b;
        const bool forward = first ? side != 'R' : side == 'R';
        b.add("label", plot::json_string(chrom));
        b.add("direction", plot::json_int(forward ? 1 : -1));
        b.add("coordinate", plot::json_string(fmt_int(pos)));
        b.add("kept", plot::json_string(std::string(side == 'R' ? ">= " : "<= ") + fmt_int(pos)));
        return b.str();
    };
    std::vector<std::string> lines;
    lines.push_back("Junction " + coordinate(e.chrom1, e.pos1) + " (" + std::string(1, e.side1) + ") to " +
                    coordinate(e.chrom2, e.pos2) + " (" + std::string(1, e.side2) + ")");
    if (!std::isnan(e.support)) {
        std::string t = "Read support: " + fmt_int(static_cast<std::int64_t>(e.support)) + " molecules";
        if (!e.partners1.empty() && e.partners1 != "NA" && !e.partners2.empty()) {
            t += "; partners " + e.partners1 + " / " + e.partners2;
        }
        lines.push_back(t);
    }
    const std::pair<const char*, const char*> labels[] = {{"nearby_junctions", "Nearby junctions"},
                                                          {"chain_id", "Chain"},
                                                          {"haplotype1", "Haplotype 1"},
                                                          {"haplotype2", "Haplotype 2"}};
    for (const auto& [key, label] : labels) {
        const auto it = e.extra.find(key);
        if (it != e.extra.end()) lines.push_back(std::string(label) + ": " + it->second);
    }
    plot::JsonObject d;
    d.add("first", block(e.chrom1, e.pos1, e.side1, true));
    d.add("second", block(e.chrom2, e.pos2, e.side2, false));
    d.add("lines", plot::json_strings(lines));
    return d.str();
}

// ---------------------------------------------------------------------------
// Genome wide data.

struct GenomeMatrix {
    std::string json;
    std::string temp_file;
    std::vector<std::int64_t> sb_offset;  // first super bin of every canonical chromosome
    std::int64_t sb_bp = 0;
};

GenomeMatrix build_genome_matrix(const Arguments& args, Matrix& matrix,
                                 const std::vector<Canonical>& canon,
                                 const std::vector<Event>& kept) {
    std::unique_ptr<hicx::CoolFile> own;
    const hicx::CoolFile* cool = nullptr;
    std::int64_t res = 0;
    if (args.genome_matrix) {
        own = std::make_unique<hicx::CoolFile>(*args.genome_matrix);
        const hicx::json::Value* bin = own->info_value("bin-size");
        res = bin != nullptr ? static_cast<std::int64_t>(bin->as_double()) : 0;
        if (res <= 0) throw std::runtime_error("--genomeMatrix needs a fixed bin size");
        cool = own.get();
    } else {
        for (const std::int64_t r : matrix.resolutions()) {
            if (r <= 1000000) res = r;
        }
        if (res == 0) res = matrix.resolutions().front();
        cool = matrix.level(res).cool.get();
    }
    const std::int64_t k = std::max<std::int64_t>(1, std::llround(1e6 / static_cast<double>(res)));
    GenomeMatrix g;
    g.sb_bp = res * k;
    const std::int64_t nbins = cool->nbins();
    std::vector<std::int32_t> super(static_cast<std::size_t>(nbins), -1);
    std::int64_t n = 0;
    std::vector<std::int64_t> nominal;
    for (const Canonical& c : canon) {
        const auto [first, last] = cool->extent(c.name);
        g.sb_offset.push_back(n);
        const std::int64_t count = (last - first + k - 1) / k;
        for (std::int64_t i = first; i < last; ++i) {
            super[static_cast<std::size_t>(i)] = static_cast<std::int32_t>(n + (i - first) / k);
        }
        for (std::int64_t s = 0; s < count; ++s) {
            nominal.push_back(std::min<std::int64_t>(k, last - first - s * k));
        }
        n += count;
    }
    const auto correction = hicx::cool_correction(*cool, hicx::CoolLoadOptions());
    const auto valid = [&](std::int64_t bin) {
        if (!correction) return true;
        const double f = correction->factors[static_cast<std::size_t>(bin)];
        return std::isfinite(f) && f > 0.0;
    };
    std::vector<std::int64_t> valid_bins(static_cast<std::size_t>(n), 0);
    for (std::int64_t i = 0; i < nbins; ++i) {
        if (super[static_cast<std::size_t>(i)] >= 0 && valid(i)) {
            ++valid_bins[static_cast<std::size_t>(super[static_cast<std::size_t>(i)])];
        }
    }
    std::vector<double> sum(static_cast<std::size_t>(n * n), 0.0);
    const bool divide = correction && correction->op == '/';
    cool->for_each_pixel_chunk(0, nbins, 0, nbins, [&](const hicx::PixelChunk& chunk) {
        for (std::size_t q = 0; q < chunk.bin1.size(); ++q) {
            const std::int64_t b1 = chunk.bin1[q], b2 = chunk.bin2[q];
            const std::int32_t i = super[static_cast<std::size_t>(b1)], j = super[static_cast<std::size_t>(b2)];
            if (i < 0 || j < 0) continue;
            double v = chunk.count[q];
            if (correction) {
                if (!valid(b1) || !valid(b2)) continue;
                const double f = correction->factors[static_cast<std::size_t>(b1)] *
                                 correction->factors[static_cast<std::size_t>(b2)];
                v = divide ? v / f : v * f;
            }
            if (std::isnan(v)) continue;
            sum[static_cast<std::size_t>(i * n + j)] += v;
            if (b1 != b2) sum[static_cast<std::size_t>(j * n + i)] += v;
        }
    });
    std::vector<double> value(static_cast<std::size_t>(n * n), kNaN);
    for (std::int64_t i = 0; i < n; ++i) {
        for (std::int64_t j = 0; j < n; ++j) {
            const double vi = static_cast<double>(valid_bins[static_cast<std::size_t>(i)]);
            const double vj = static_cast<double>(valid_bins[static_cast<std::size_t>(j)]);
            if (2 * vi < static_cast<double>(nominal[static_cast<std::size_t>(i)]) ||
                2 * vj < static_cast<double>(nominal[static_cast<std::size_t>(j)]) || vi * vj == 0) {
                continue;
            }
            value[static_cast<std::size_t>(i * n + j)] =
                sum[static_cast<std::size_t>(i * n + j)] / (vi * vj) * static_cast<double>(k);
        }
    }
    sum.clear();
    sum.shrink_to_fit();
    std::vector<double>* ptr = &value;
    const LogScale scale = log_transform({ptr}, 0.01, 0.995);
    std::vector<float> narrow(value.size());
    for (std::size_t q = 0; q < value.size(); ++q) narrow[q] = static_cast<float>(value[q]);
    g.temp_file = plot::temporary_file();
    plot::write_npy_raw(g.temp_file, "<f4", {n, n}, narrow.data(), narrow.size() * sizeof(float));

    // x/y edges in super bins, chromosome ticks, event marks.
    std::vector<double> edges;
    for (std::int64_t i = 0; i <= n; ++i) edges.push_back(static_cast<double>(i));
    plot::JsonObject tile;
    tile.add("file", plot::json_string(g.temp_file));
    tile.add("r0", plot::json_int(0));
    tile.add("r1", plot::json_int(n));
    tile.add("c0", plot::json_int(0));
    tile.add("c1", plot::json_int(n));
    plot::JsonObject spec;
    spec.add("x_edges", plot::json_numbers(edges));
    spec.add("y_edges", plot::json_numbers(edges));
    spec.add("tiles", plot::json_list({tile.str()}));
    spec.add("vmin", plot::json_number(scale.vmin));
    spec.add("vmax", plot::json_number(scale.vmax));
    std::vector<std::string> chrom_json;
    for (std::size_t c = 0; c < canon.size(); ++c) {
        const std::int64_t end = c + 1 < canon.size() ? g.sb_offset[c + 1] : n;
        plot::JsonObject o;
        o.add("name", plot::json_string(canon[c].name));
        o.add("start", plot::json_int(g.sb_offset[c]));
        o.add("end", plot::json_int(end));
        chrom_json.push_back(o.str());
    }
    std::vector<std::string> marks;
    const auto index_of = [&](const std::string& name) -> int {
        for (std::size_t c = 0; c < canon.size(); ++c) if (canon[c].name == name) return static_cast<int>(c);
        return -1;
    };
    for (const Event& e : kept) {
        if (!(is_trans(e) || e.size.value_or(0) >= kCircosChordLimit)) continue;
        const int c1 = index_of(e.chrom1), c2 = index_of(e.chrom2);
        if (c1 < 0 || c2 < 0) continue;
        const double x = static_cast<double>(g.sb_offset[static_cast<std::size_t>(c2)]) +
                         static_cast<double>(e.pos2) / static_cast<double>(g.sb_bp);
        const double y = static_cast<double>(g.sb_offset[static_cast<std::size_t>(c1)]) +
                         static_cast<double>(e.pos1) / static_cast<double>(g.sb_bp);
        plot::JsonObject m;
        m.add("x", plot::json_number(x));
        m.add("y", plot::json_number(y));
        m.add("layer", plot::json_string(layer_name(e)));
        m.add("size", plot::json_number(1.0 - 0.5 * static_cast<double>(e.rank) / std::max<double>(1.0, static_cast<double>(kept.size()))));
        marks.push_back(m.str());
    }
    plot::JsonObject out;
    out.add("tile_spec", spec.str());
    out.add("resolution", plot::json_string(resolution_label(g.sb_bp)));
    out.add("size", plot::json_int(n));
    out.add("chromosomes", plot::json_list(chrom_json));
    out.add("marks", plot::json_list(marks));
    out.add("mark_radius", plot::json_number(static_cast<double>(n) / 110.0));
    g.json = out.str();
    return g;
}

std::string circos_json(const std::vector<Canonical>& canon, const std::vector<Event>& kept) {
    const double gap = 1.5;
    double total = 0;
    for (const Canonical& c : canon) total += static_cast<double>(c.length);
    const double span = 360.0 - gap * static_cast<double>(canon.size());
    std::map<std::string, double> start_angle;  // clockwise degrees from the top
    std::vector<std::string> arcs, ticks, labels;
    double angle = 0;
    for (const Canonical& c : canon) {
        start_angle[c.name] = angle;
        const double width = span * static_cast<double>(c.length) / total;
        plot::JsonObject arc;
        arc.add("name", plot::json_string(c.name));
        arc.add("theta1", plot::json_number(90.0 - (angle + width)));
        arc.add("theta2", plot::json_number(90.0 - angle));
        arcs.push_back(arc.str());
        plot::JsonObject label;
        label.add("name", plot::json_string(c.name));
        label.add("angle", plot::json_number(90.0 - (angle + width / 2)));
        labels.push_back(label.str());
        for (std::int64_t mb = 0; mb * 1000000 <= c.length; mb += 25) {
            plot::JsonObject t;
            t.add("angle", plot::json_number(90.0 - (angle + span * static_cast<double>(mb) * 1e6 / total)));
            t.add("label", plot::json_string(mb % 50 == 0 && mb > 0 ? std::to_string(mb) : ""));
            ticks.push_back(t.str());
        }
        angle += width + gap;
    }
    const auto theta = [&](const std::string& chrom, std::int64_t pos) {
        return (90.0 - (start_angle.at(chrom) + span * static_cast<double>(pos) / total)) * M_PI / 180.0;
    };
    const double radius = 0.9;
    std::vector<std::string> chords, inner, dots;
    std::vector<double> dot_angles;
    std::vector<std::string> dot_labels;
    for (const Event& e : kept) {
        if (!start_angle.count(e.chrom1) || !start_angle.count(e.chrom2)) continue;
        if (is_trans(e) || e.size.value_or(0) >= kCircosChordLimit) {
            const double a0 = theta(e.chrom1, e.pos1), a1 = theta(e.chrom2, e.pos2);
            const double x0 = radius * std::cos(a0), y0 = radius * std::sin(a0);
            const double x1 = radius * std::cos(a1), y1 = radius * std::sin(a1);
            plot::JsonObject c;
            c.add("points", plot::json_numbers({x0, y0, 0.12 * (x0 + x1), 0.12 * (y0 + y1), x1, y1}));
            c.add("layer", plot::json_string(layer_name(e)));
            c.add("width", plot::json_number(std::isnan(e.support) ? 1.0
                                                                   : std::min(2.2, 0.4 + 0.25 * std::log2(1.0 + e.support))));
            chords.push_back(c.str());
        } else if (!e.small_table) {
            plot::JsonObject t;
            t.add("angle", plot::json_number(theta(e.chrom1, (e.pos1 + e.pos2) / 2) * 180.0 / M_PI));
            t.add("type", plot::json_string(kTypeClasses[static_cast<std::size_t>(e.type_class)]));
            inner.push_back(t.str());
        }
        if (e.small_table) {
            dot_angles.push_back(theta(e.chrom1, e.pos1) * 180.0 / M_PI);
            dot_labels.push_back(e.chrom1 + " " + e.type_raw + " " + fmt_int(static_cast<std::int64_t>(e.length)) + " bp");
        }
    }
    // The first kLabelled small variants (the list is in priority order) are labelled; their labels are
    // spread to at least kMinSeparation degrees apart (greedy, then centred on the dots).
    const std::size_t labelled = std::min<std::size_t>(5, dot_angles.size());
    std::vector<std::size_t> order(labelled);
    for (std::size_t i = 0; i < labelled; ++i) order[i] = i;
    std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return dot_angles[a] < dot_angles[b]; });
    std::vector<double> label_angle(dot_angles);
    const double kMinSeparation = 13.0;
    double shift = 0;
    for (std::size_t k = 0; k < labelled; ++k) {
        if (k > 0) label_angle[order[k]] = std::max(label_angle[order[k]], label_angle[order[k - 1]] + kMinSeparation);
        shift += dot_angles[order[k]] - label_angle[order[k]];
    }
    if (labelled > 0) {
        shift /= static_cast<double>(labelled);
        for (std::size_t k = 0; k < labelled; ++k) label_angle[order[k]] += shift;
    }
    for (std::size_t i = 0; i < dot_angles.size(); ++i) {
        plot::JsonObject d;
        d.add("angle", plot::json_number(dot_angles[i]));
        d.add("label_angle", plot::json_number(label_angle[i]));
        d.add("label", plot::json_string(i < labelled ? dot_labels[i] : ""));
        dots.push_back(d.str());
    }
    plot::JsonObject o;
    o.add("arcs", plot::json_list(arcs));
    o.add("ticks", plot::json_list(ticks));
    o.add("labels", plot::json_list(labels));
    o.add("chords", plot::json_list(chords));
    o.add("inner", plot::json_list(inner));
    o.add("dots", plot::json_list(dots));
    return o.str();
}

std::string karyogram_json(const std::vector<Canonical>& canon, const std::vector<Event>& kept) {
    std::vector<std::string> chroms, ticks, dots;
    std::set<std::string> labelled_chroms;
    std::set<std::string> names;
    for (const Canonical& c : canon) {
        names.insert(c.name);
        plot::JsonObject o;
        o.add("name", plot::json_string(c.name));
        o.add("length", plot::json_number(static_cast<double>(c.length) / 1e6));
        chroms.push_back(o.str());
    }
    const auto tick = [&](const std::string& chrom, std::int64_t pos, const Event& e) {
        plot::JsonObject t;
        t.add("chrom", plot::json_string(chrom));
        t.add("position", plot::json_number(static_cast<double>(pos) / 1e6));
        t.add("type", plot::json_string(kTypeClasses[static_cast<std::size_t>(e.type_class)]));
        t.add("size_class", plot::json_int(size_class(e)));
        t.add("layer", plot::json_string(layer_name(e)));
        return t.str();
    };
    for (const Event& e : kept) {
        if (e.small_table) {
            if (!names.count(e.chrom1)) continue;
            plot::JsonObject d;
            d.add("chrom", plot::json_string(e.chrom1));
            d.add("position", plot::json_number(static_cast<double>(e.pos1) / 1e6));
            d.add("label", plot::json_string((dots.size() < 5 && labelled_chroms.insert(e.chrom1).second) ? e.type_raw + " " + fmt_int(static_cast<std::int64_t>(e.length)) + " bp" : ""));
            dots.push_back(d.str());
            continue;
        }
        if (names.count(e.chrom1)) ticks.push_back(tick(e.chrom1, e.pos1, e));
        if (names.count(e.chrom2)) ticks.push_back(tick(e.chrom2, e.pos2, e));
    }
    plot::JsonObject o;
    o.add("chromosomes", plot::json_list(chroms));
    o.add("ticks", plot::json_list(ticks));
    o.add("dots", plot::json_list(dots));
    o.add("size_classes", plot::json_strings(std::vector<std::string>(kSizeClasses.begin(), kSizeClasses.end())));
    o.add("types", plot::json_strings(std::vector<std::string>(kTypeClasses.begin(), kTypeClasses.end())));
    return o.str();
}

// ---------------------------------------------------------------------------
// The complete outputs: tables, BEDPE, VCF and the data of report.html.

std::string na(const std::string& text) { return text.empty() ? "NA" : text; }

std::string tier_name(int tier) { return tier == 0 ? "itd_like" : (tier == 1 ? "af_positive" : "low_confidence"); }

std::string size_class_name(const Event& e) { return kSizeClasses[static_cast<std::size_t>(size_class(e))]; }

std::string support_text(const Event& e) {
    return std::isnan(e.support) ? "NA" : std::to_string(static_cast<std::int64_t>(e.support));
}

std::string shown_text(const Event& e) { return e.shown ? "yes" : "no"; }

std::string hidden_text(const Event& e) {
    if (e.shown) return ".";
    return e.hidden.empty() ? "not_shown" : e.hidden;
}

std::string page_text(const Event& e) { return e.page > 0 ? std::to_string(e.page) : "."; }

std::string number_text(double v, const char* format = "%.6g") { return std::isnan(v) ? "NA" : fmt_double(v, format); }

constexpr const char* kEventsHeader =
    "page\tid\tfile\tchrom1\tpos1\tside1\tchrom2\tpos2\tside2\ttype\tsize\tlayer\tsupport\tsource\tstatus\t"
    "genome_page\tflag\tsize_class\tpartners1\tpartners2\tscore\tq_best\toe_finest\tprecision\tlow_confidence\t"
    "gene\tgene1\tgene_distance1\tgene2\tgene_distance2\tshown_genome\tevent_page\thidden_reason\n";

// events.tsv has the column in_region (last) when intervals are given.
std::string kEventsHeader_region(bool in_region_column) {
    std::string header = kEventsHeader;
    if (in_region_column) {
        header.pop_back();
        header += "\tin_region\n";
    }
    return header;
}

void write_event_row(std::ostream& out, const Event& e, bool in_region_column) {
    out << (e.page > 0 ? std::to_string(e.page) : "NA") << '\t' << (e.id.empty() ? "NA" : e.id) << '\t'
        << (e.page > 0 ? "events/" + e.file : "NA") << '\t' << e.chrom1 << '\t' << e.pos1 << '\t' << e.side1 << '\t'
        << e.chrom2 << '\t' << e.pos2 << '\t' << e.side2 << '\t' << na(e.type_raw) << '\t'
        << (e.size ? std::to_string(*e.size) : "NA") << '\t' << layer_name(e) << '\t' << support_text(e) << '\t'
        << e.source << '\t' << e.status << '\t' << (e.genome ? "yes" : "no") << '\t'
        << (e.excluded ? "excluded_region" : ((e.genome && !e.low_conf) ? "NA" : "low_confidence")) << '\t'
        << size_class_name(e) << '\t' << na(e.partners1) << '\t' << na(e.partners2) << '\t' << number_text(e.score)
        << '\t' << number_text(e.qbest) << '\t' << number_text(e.oe_fine) << '\t' << na(e.precision) << '\t'
        << (e.low_confidence ? "yes" : "no") << '\t' << gene_summary(e) << '\t'
        << (e.gene1.empty() ? "." : e.gene1) << '\t' << dist_text(e.gdist1) << '\t'
        << (e.gene2.empty() ? "." : e.gene2) << '\t' << dist_text(e.gdist2) << '\t' << shown_text(e) << '\t'
        << page_text(e) << '\t' << hidden_text(e);
    if (in_region_column) out << (e.in_region ? "\t1" : "\t0");
    out << '\n';
}

// small_variants.tsv: rank and tier, the columns of the input, then what hicPlotStructuralVariants adds.
void write_small_tsv(const fs::path& path, const std::vector<const Event*>& rows, const SmallInput& input) {
    std::ofstream out(path);
    out << "rank\ttier";
    for (const std::string& name : input.header) out << '\t' << name;
    out << "\tshown_genome\tevent_page\thidden_reason\tgene\tgene_distance\n";
    for (const Event* e : rows) {
        std::size_t tabs = 0;
        for (const char c : e->raw_line) tabs += c == '\t' ? 1 : 0;
        out << (e->small_rank > 0 ? std::to_string(e->small_rank) : "NA") << '\t' << tier_name(e->tier) << '\t'
            << e->raw_line;
        for (std::size_t k = tabs + 1; k < input.header.size(); ++k) out << '\t';
        out << '\t' << shown_text(*e) << '\t' << page_text(*e) << '\t' << hidden_text(*e) << '\t'
            << (e->gene1.empty() ? "." : e->gene1) << '\t' << dist_text(e->gdist1) << '\n';
    }
    if (!out) throw std::runtime_error("cannot write small_variants.tsv");
}

// BEDPE: the ten standard columns (0-based starts, one base per breakend), then named columns.
void write_bedpe(const fs::path& path, const std::vector<const Event*>& rows) {
    std::ofstream out(path);
    out << "#chrom1\tstart1\tend1\tchrom2\tstart2\tend2\tname\tscore\tstrand1\tstrand2\ttype\tsize\tlayer\tsupport\t"
           "partners1\tpartners2\tgene\tshown_genome\tevent_page\thidden_reason\n";
    const auto strand = [](char side) { return side == 'L' ? '+' : (side == 'R' ? '-' : '.'); };
    for (const Event* e : rows) {
        out << e->chrom1 << '\t' << e->pos1 << '\t' << e->pos1 + 1 << '\t' << e->chrom2 << '\t' << e->pos2 << '\t'
            << e->pos2 + 1 << '\t' << e->id << '\t' << (std::isnan(e->support) ? "0" : support_text(*e)) << '\t'
            << strand(e->side1) << '\t' << strand(e->side2) << '\t' << na(e->type_raw) << '\t'
            << (e->size ? std::to_string(*e->size) : ".") << '\t' << layer_name(*e) << '\t' << support_text(*e)
            << '\t' << na(e->partners1) << '\t' << na(e->partners2) << '\t' << gene_summary(*e) << '\t'
            << shown_text(*e) << '\t' << page_text(*e) << '\t' << hidden_text(*e) << '\n';
    }
    if (!out) throw std::runtime_error("cannot write events.bedpe");
}

std::string vcf_text(std::string text) {
    for (char& c : text) {
        if (c == ';' || c == '=' || c == ' ' || c == '\t') c = '_';
    }
    return text;
}

// VCF 4.3 with symbolic alleles. POS is 1-based (the input start is 0-based); the reference base is
// unknown to hicPlotStructuralVariants and written as N. Types other than DEL, DUP, INV and INS are not written.
void write_vcf(const fs::path& path, const std::vector<const Event*>& rows, const Matrix& matrix,
               const std::map<std::string, int>& chrom_order, std::int64_t& written) {
    std::ofstream out(path);
    out << "##fileformat=VCFv4.3\n"
        << "##source=hicPlotStructuralVariants " << hicx::kVersion << "\n"
        << "##ALT=<ID=DEL,Description=\"Deletion\">\n"
        << "##ALT=<ID=DUP,Description=\"Duplication\">\n"
        << "##ALT=<ID=INV,Description=\"Inversion\">\n"
        << "##ALT=<ID=INS,Description=\"Insertion\">\n"
        << "##FILTER=<ID=LowConf,Description=\"Allele fraction 0 or flagged by the caller\">\n"
        << "##FILTER=<ID=ExcludedRegion,Description=\"Inside a region of --excludeRegions\">\n"
        << "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type of the variant\">\n"
        << "##INFO=<ID=SVLEN,Number=1,Type=Integer,Description=\"Length of the variant, negative for a deletion\">\n"
        << "##INFO=<ID=END,Number=1,Type=Integer,Description=\"1-based end position\">\n"
        << "##INFO=<ID=SUPPORT,Number=1,Type=Integer,Description=\"Supporting molecules\">\n"
        << "##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele fraction\">\n"
        << "##INFO=<ID=RANK,Number=1,Type=Integer,Description=\"Position in the priority of hicPlotStructuralVariants (1 first)\">\n"
        << "##INFO=<ID=TIER,Number=1,Type=String,Description=\"itd_like, af_positive or low_confidence\">\n"
        << "##INFO=<ID=GENE,Number=.,Type=String,Description=\"Overlapping genes, else the nearest gene within 50 kb\">\n"
        << "##INFO=<ID=GENEDIST,Number=1,Type=Integer,Description=\"0 when overlapping, else distance to the gene\">\n"
        << "##INFO=<ID=CALLERFLAG,Number=1,Type=String,Description=\"Flag column of the small variant table\">\n"
        << "##INFO=<ID=INSSEQ,Number=1,Type=String,Description=\"Inserted sequence\">\n";
    std::set<std::string> declared;
    for (std::size_t i = 0; i < matrix.chroms().size(); ++i) {
        out << "##contig=<ID=" << matrix.chroms()[i] << ",length=" << matrix.lengths()[i] << ">\n";
        declared.insert(matrix.chroms()[i]);
    }
    for (const Event* e : rows) {
        if (declared.insert(e->chrom1).second) out << "##contig=<ID=" << vcf_text(e->chrom1) << ">\n";
    }
    out << "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    std::vector<const Event*> order(rows);
    const auto rank_of = [&](const Event* e) {
        const auto it = chrom_order.find(e->chrom1);
        return it == chrom_order.end() ? 1000000 : it->second;
    };
    std::stable_sort(order.begin(), order.end(), [&](const Event* a, const Event* b) {
        if (rank_of(a) != rank_of(b)) return rank_of(a) < rank_of(b);
        if (rank_of(a) == 1000000 && a->chrom1 != b->chrom1) return a->chrom1 < b->chrom1;
        return a->pos1 < b->pos1;
    });
    written = 0;
    for (const Event* e : order) {
        const char* alt = e->type_class == 1 ? "DEL" : (e->type_class == 2 ? "DUP" : (e->type_class == 3 ? "INV" : (e->type_class == 4 ? "INS" : nullptr)));
        if (alt == nullptr) continue;
        const std::int64_t length = static_cast<std::int64_t>(e->length);
        const std::int64_t pos = e->pos1 + 1;
        const std::int64_t end = e->type_class == 4 ? pos : pos + std::max<std::int64_t>(1, length) - 1;
        const std::string filter = e->excluded ? "ExcludedRegion" : (e->low_conf ? "LowConf" : "PASS");
        out << e->chrom1 << '\t' << pos << '\t' << vcf_text(e->id) << "\tN\t<" << alt << ">\t.\t" << filter << "\tSVTYPE="
            << alt << ";SVLEN=" << (e->type_class == 1 ? -length : length) << ";END=" << end;
        if (!std::isnan(e->support)) out << ";SUPPORT=" << static_cast<std::int64_t>(e->support);
        if (!std::isnan(e->af)) out << ";AF=" << fmt_double(e->af, "%.4g");
        if (e->small_rank > 0) out << ";RANK=" << e->small_rank;
        out << ";TIER=" << tier_name(e->tier);
        if (!e->gene1.empty()) out << ";GENE=" << vcf_text(e->gene1) << ";GENEDIST=" << e->gdist1;
        const auto flag = e->extra.find("flag");
        if (flag != e->extra.end()) out << ";CALLERFLAG=" << vcf_text(flag->second);
        const auto ins = e->extra.find("ins_seq");
        if (ins != e->extra.end()) out << ";INSSEQ=" << vcf_text(ins->second);
        out << '\n';
        ++written;
    }
    if (!out) throw std::runtime_error("cannot write small_variants.vcf");
}

// JSON for report.html. '<' is escaped so that the text can sit inside a script element.
std::string jq(const std::string& text) {
    std::string out = "\"";
    for (const char c : text) {
        switch (c) {
            case '"': out += "\\\""; break;
            case '\\': out += "\\\\"; break;
            case '\n': out += "\\n"; break;
            case '\r': out += "\\r"; break;
            case '\t': out += "\\t"; break;
            case '<': out += "\\u003c"; break;
            default:
                if (static_cast<unsigned char>(c) < 0x20) {
                    char buffer[8];
                    std::snprintf(buffer, sizeof buffer, "\\u%04x", c);
                    out += buffer;
                } else {
                    out += c;
                }
        }
    }
    return out + "\"";
}

template <class T>
std::string jints(const std::vector<T>& values) {
    std::string out = "[";
    for (std::size_t i = 0; i < values.size(); ++i) {
        if (i) out += ',';
        out += std::to_string(values[i]);
    }
    return out + "]";
}

std::string jnums(const std::vector<double>& values) {
    std::string out = "[";
    for (std::size_t i = 0; i < values.size(); ++i) {
        if (i) out += ',';
        out += std::isnan(values[i]) ? std::string("null") : fmt_double(values[i], "%.4g");
    }
    return out + "]";
}

std::string jstrs(const std::vector<std::string>& values) {
    std::string out = "[";
    for (std::size_t i = 0; i < values.size(); ++i) {
        if (i) out += ',';
        out += jq(values[i]);
    }
    return out + "]";
}

// Index of every distinct string; index 0 is the empty string.
struct StringTable {
    std::vector<std::string> values{""};
    std::map<std::string, std::int64_t> index{{"", 0}};
    std::int64_t get(const std::string& text) {
        const auto it = index.find(text);
        if (it != index.end()) return it->second;
        values.push_back(text);
        index.emplace(text, static_cast<std::int64_t>(values.size()) - 1);
        return static_cast<std::int64_t>(values.size()) - 1;
    }
};

struct ReportCounts {
    std::int64_t sv_input = 0, sv_shown = 0, sv_pages = 0;
    bool have_small = false;
    std::int64_t small_input = 0, small_passing = 0, small_shown = 0, small_pages = 0, small_excluded = 0;
    std::vector<std::string> count_rows;  // the table of the title page (what the genome pages show)
};

struct ReportOptions {
    std::string sample, matrix, svs, small_variants, genes_file;
    std::int64_t genome_max_events = 0, genome_max_small = 0;
    double genome_min_support = 0, genome_max_partners = 0, small_min_support = 0;
    std::int64_t max_small_events = 0, max_events = 0;
    bool hide_low_confidence = false;
};

// The data of the page as one JSON object of column arrays.
std::string report_data_json(const ReportOptions& opt, const ReportCounts& counts, const Matrix& matrix,
                             const std::vector<Canonical>& canon, const std::map<std::string, int>& chrom_order,
                             const std::vector<const Event*>& svs, const std::vector<const Event*>& smalls,
                             const GeneSet& genes) {
    // Chromosomes: those of the canonical set first (the genome view), then the rest of the matrix, then
    // chromosomes only named by an event.
    std::vector<std::string> names;
    std::vector<std::int64_t> lengths;
    std::map<std::string, std::int64_t> chrom_index;
    const auto add = [&](const std::string& name, std::int64_t length) {
        if (chrom_index.count(name)) return;
        chrom_index.emplace(name, static_cast<std::int64_t>(names.size()));
        names.push_back(name);
        lengths.push_back(length);
    };
    for (const Canonical& c : canon) add(c.name, c.length);
    const std::size_t n_canonical = names.size();
    for (std::size_t i = 0; i < matrix.chroms().size(); ++i) add(matrix.chroms()[i], matrix.lengths()[i]);
    const auto rank_of = [&](const std::string& name) {
        const auto it = chrom_order.find(name);
        return it == chrom_order.end() ? 1000000 : it->second;
    };
    std::vector<std::string> extra;
    for (const Event* e : svs) {
        for (const std::string* c : {&e->chrom1, &e->chrom2}) if (!chrom_index.count(*c)) extra.push_back(*c);
    }
    for (const Event* e : smalls) if (!chrom_index.count(e->chrom1)) extra.push_back(e->chrom1);
    std::sort(extra.begin(), extra.end());
    extra.erase(std::unique(extra.begin(), extra.end()), extra.end());
    for (const std::string& c : extra) add(c, 0);
    std::vector<std::string> chrom_json;
    for (std::size_t i = 0; i < names.size(); ++i) {
        chrom_json.push_back("[" + jq(names[i]) + "," + std::to_string(lengths[i]) + "," + (i < n_canonical ? "1" : "0") + "]");
    }
    (void)rank_of;

    StringTable labels, reasons, flags;
    std::string out = "{";
    out += "\"meta\":{\"sample\":" + jq(opt.sample) + ",\"matrix\":" + jq(opt.matrix) + ",\"svs\":" + jq(opt.svs) +
           ",\"smallVariants\":" + jq(opt.small_variants) + ",\"genes\":" + jq(opt.genes_file) +
           ",\"version\":" + jq(hicx::kVersion) + ",\"pdf\":\"report.pdf\"},";
    out += "\"params\":{\"genomeMaxEvents\":" + std::to_string(opt.genome_max_events) +
           ",\"genomeMaxSmall\":" + std::to_string(opt.genome_max_small) + ",\"genomeMinSupport\":" +
           fmt_double(opt.genome_min_support, "%g") + ",\"genomeMaxPartners\":" + fmt_double(opt.genome_max_partners, "%g") +
           ",\"smallMinSupport\":" + fmt_double(opt.small_min_support, "%g") + ",\"maxEvents\":" +
           std::to_string(opt.max_events) + ",\"maxSmallEvents\":" + std::to_string(opt.max_small_events) +
           ",\"hideLowConfidence\":" + (opt.hide_low_confidence ? "true" : "false") + "},";
    out += "\"chroms\":[";
    for (std::size_t i = 0; i < chrom_json.size(); ++i) out += (i ? "," : "") + chrom_json[i];
    out += "],";
    out += "\"types\":" + jstrs(std::vector<std::string>(kTypeClasses.begin(), kTypeClasses.end())) + ",";
    out += "\"layers\":" + jstrs(std::vector<std::string>(kLayers.begin(), kLayers.end())) + ",";
    out += "\"sizeClasses\":" + jstrs(std::vector<std::string>(kSizeClasses.begin(), kSizeClasses.end())) + ",";
    out += "\"counts\":{\"svInput\":" + std::to_string(counts.sv_input) + ",\"svShown\":" + std::to_string(counts.sv_shown) +
           ",\"svPages\":" + std::to_string(counts.sv_pages) + ",\"haveSmall\":" + (counts.have_small ? "true" : "false") +
           ",\"smallInput\":" + std::to_string(counts.small_input) + ",\"smallPassing\":" + std::to_string(counts.small_passing) +
           ",\"smallShown\":" + std::to_string(counts.small_shown) + ",\"smallPages\":" + std::to_string(counts.small_pages) +
           ",\"smallExcluded\":" + std::to_string(counts.small_excluded) + ",\"titleHeader\":" +
           jstrs({"Type", "Size class", "both", "read_only", "matrix_only", "all"}) + ",\"titleRows\":[";
    for (std::size_t i = 0; i < counts.count_rows.size(); ++i) out += (i ? "," : "") + counts.count_rows[i];
    out += "],\"allByTypeLayer\":[";
    {
        std::vector<std::vector<std::int64_t>> grid(3, std::vector<std::int64_t>(6, 0));
        for (const Event* e : svs) ++grid[static_cast<std::size_t>(layer_rank(e->layer))][static_cast<std::size_t>(e->type_class)];
        for (std::size_t l = 0; l < 3; ++l) out += (l ? "," : "") + jints(grid[l]);
    }
    out += "]},";

    // Structural events, in the order given.
    {
        std::vector<std::string> id;
        std::vector<std::int64_t> c1, p1, c2, p2, ty, sz, ly, su, sc, g1, g2, d1, d2, sh, pg, rs, cf, pa1, pa2;
        std::vector<double> scr, q, oe;
        std::string s1, s2;
        for (const Event* e : svs) {
            id.push_back(e->id);
            c1.push_back(chrom_index.at(e->chrom1));
            c2.push_back(chrom_index.at(e->chrom2));
            p1.push_back(e->pos1);
            p2.push_back(e->pos2);
            s1 += e->side1;
            s2 += e->side2;
            ty.push_back(e->type_class);
            sz.push_back(e->size ? *e->size : -1);
            ly.push_back(layer_rank(e->layer));
            su.push_back(std::isnan(e->support) ? -1 : static_cast<std::int64_t>(e->support));
            sc.push_back(size_class(*e));
            g1.push_back(labels.get(e->gene1));
            g2.push_back(labels.get(e->gene2));
            d1.push_back(e->gdist1);
            d2.push_back(e->gdist2);
            sh.push_back(e->shown ? 1 : 0);
            pg.push_back(e->page);
            rs.push_back(reasons.get(e->shown ? "" : (e->hidden.empty() ? "not_shown" : e->hidden)));
            cf.push_back(e->low_confidence ? 1 : 0);
            const auto partner = [](const std::string& t) {
                const auto v = to_number(t);
                return v ? static_cast<std::int64_t>(*v) : static_cast<std::int64_t>(-1);
            };
            pa1.push_back(partner(e->partners1));
            pa2.push_back(partner(e->partners2));
            scr.push_back(e->score);
            q.push_back(e->qbest);
            oe.push_back(e->oe_fine);
        }
        out += "\"sv\":{\"n\":" + std::to_string(svs.size()) + ",\"id\":" + jstrs(id) + ",\"c1\":" + jints(c1) +
               ",\"p1\":" + jints(p1) + ",\"s1\":" + jq(s1) + ",\"c2\":" + jints(c2) + ",\"p2\":" + jints(p2) +
               ",\"s2\":" + jq(s2) + ",\"ty\":" + jints(ty) + ",\"sz\":" + jints(sz) + ",\"ly\":" + jints(ly) +
               ",\"su\":" + jints(su) + ",\"sc\":" + jints(sc) + ",\"g1\":" + jints(g1) + ",\"g2\":" + jints(g2) +
               ",\"d1\":" + jints(d1) + ",\"d2\":" + jints(d2) + ",\"sh\":" + jints(sh) + ",\"pg\":" + jints(pg) +
               ",\"rs\":" + jints(rs) + ",\"cf\":" + jints(cf) + ",\"pa1\":" + jints(pa1) + ",\"pa2\":" + jints(pa2) +
               ",\"score\":" + jnums(scr) + ",\"q\":" + jnums(q) + ",\"oe\":" + jnums(oe) + "},";
    }

    // Small variants in genomic order; positions are differences within a run of one chromosome.
    {
        std::vector<const Event*> order(smalls);
        std::stable_sort(order.begin(), order.end(), [&](const Event* a, const Event* b) {
            const std::int64_t ca = chrom_index.at(a->chrom1), cb = chrom_index.at(b->chrom1);
            if (ca != cb) return ca < cb;
            if (a->pos1 != b->pos1) return a->pos1 < b->pos1;
            return a->small_rank < b->small_rank;
        });
        std::vector<std::string> runs;
        std::vector<std::int64_t> pos, len, ty, su, af, rk, tr, fl, pg, rs, g, d, fg;
        std::int64_t run_chrom = -1, run_count = 0, previous = 0;
        const auto close_run = [&] {
            if (run_count > 0) runs.push_back("[" + std::to_string(run_chrom) + "," + std::to_string(run_count) + "]");
        };
        for (const Event* e : order) {
            const std::int64_t c = chrom_index.at(e->chrom1);
            if (c != run_chrom) {
                close_run();
                run_chrom = c;
                run_count = 0;
                previous = 0;
            }
            ++run_count;
            pos.push_back(e->pos1 - previous);
            previous = e->pos1;
            len.push_back(static_cast<std::int64_t>(e->length));
            ty.push_back(e->type_class);
            su.push_back(std::isnan(e->support) ? -1 : static_cast<std::int64_t>(e->support));
            af.push_back(std::isnan(e->af) ? -1 : std::llround(e->af * 1000.0));
            rk.push_back(e->small_rank);
            tr.push_back(e->tier);
            fl.push_back((e->excluded ? 1 : 0) | (e->shown ? 2 : 0) | (e->low_conf ? 4 : 0) |
                         (e->hidden == "chromosome_not_in_matrix" ? 8 : 0));
            pg.push_back(e->page);
            rs.push_back(reasons.get(e->shown ? "" : (e->hidden.empty() ? "not_shown" : e->hidden)));
            g.push_back(labels.get(e->gene1));
            d.push_back(e->gdist1);
            const auto f = e->extra.find("flag");
            fg.push_back(flags.get(f == e->extra.end() ? "" : f->second));
        }
        close_run();
        out += "\"sm\":{\"n\":" + std::to_string(order.size()) + ",\"runs\":[";
        for (std::size_t i = 0; i < runs.size(); ++i) out += (i ? "," : "") + runs[i];
        out += "],\"pos\":" + jints(pos) + ",\"len\":" + jints(len) + ",\"ty\":" + jints(ty) + ",\"su\":" + jints(su) +
               ",\"af\":" + jints(af) + ",\"rk\":" + jints(rk) + ",\"tr\":" + jints(tr) + ",\"fl\":" + jints(fl) +
               ",\"pg\":" + jints(pg) + ",\"rs\":" + jints(rs) + ",\"g\":" + jints(g) + ",\"d\":" + jints(d) +
               ",\"fg\":" + jints(fg) + "},";
    }

    // Genes of the chromosomes of the page.
    {
        std::vector<std::string> runs, name;
        std::vector<std::int64_t> start, len;
        std::string strand;
        for (std::size_t c = 0; c < names.size(); ++c) {
            const std::vector<Gene>* list = genes.loaded() ? genes.genes_of(names[c]) : nullptr;
            if (list == nullptr || list->empty()) continue;
            runs.push_back("[" + std::to_string(c) + "," + std::to_string(list->size()) + "]");
            std::int64_t previous = 0;
            for (const Gene& g : *list) {
                start.push_back(g.start - previous);
                previous = g.start;
                len.push_back(g.end - g.start);
                strand += g.strand == '+' || g.strand == '-' ? g.strand : '.';
                name.push_back(g.name);
            }
        }
        out += "\"genes\":{\"n\":" + std::to_string(name.size()) + ",\"runs\":[";
        for (std::size_t i = 0; i < runs.size(); ++i) out += (i ? "," : "") + runs[i];
        out += "],\"start\":" + jints(start) + ",\"len\":" + jints(len) + ",\"strand\":" + jq(strand) + ",\"name\":" +
               jstrs(name) + "},";
    }
    out += "\"labels\":" + jstrs(labels.values) + ",\"reasons\":" + jstrs(reasons.values) + ",\"flags\":" +
           jstrs(flags.values) + "}";
    return out;
}

}  // namespace

int main(int argc, char** argv) {
    const Arguments args = parse_arguments(argc, argv);
    if (args.threads < 1) {
        std::fprintf(stderr, "hicPlotStructuralVariants: --threads must be at least 1\n");
        return 1;
    }
    if (const int refused = plot::preflight("hicPlotStructuralVariants", !args.plot_data.has_value()); refused != 0) {
        return refused;
    }
    try {
        Matrix matrix(args.matrix);
        std::vector<Event> all = read_sv_events(args.svs);
        SmallInput small_input;
        if (args.small_variants) {
            std::vector<Event> small =
                read_small_events(*args.small_variants, args.itd_min_length, args.small_min_support, small_input);
            all.insert(all.end(), std::make_move_iterator(small.begin()), std::make_move_iterator(small.end()));
        }
        GeneSet genes;
        if (args.genes) genes.load(*args.genes);
        std::vector<std::vector<Region>> region_files;
        std::vector<std::string> region_labels;
        const auto to_regions = [](const hicx::sv::RegionSet& set) {
            std::vector<Region> out;
            for (const hicx::sv::Interval& i : set.intervals()) out.push_back({i.chrom, i.begin, i.end});
            merge_regions(out);
            return out;
        };
        for (const std::string& path : args.exclude_regions) {
            if (fs::exists(path)) {
                region_files.push_back(read_regions(path));
                region_labels.push_back(fs::path(path).filename().string());
            } else {
                // not a file: names of the manifest (regions of either role)
                hicx::sv::SelectionRequest request;
                request.resources = {path};
                request.resource_dir = args.resource.request.resource_dir;
                hicx::sv::SelectedResources named = hicx::sv::select_resources(request, matrix.chroms(), matrix.lengths());
                for (const std::string& line : named.messages) std::fprintf(stderr, "hicPlotStructuralVariants: %s\n", line.c_str());
                if (!named.has_regions && !named.has_problem) {
                    throw std::runtime_error("--excludeRegions " + path + ": neither a file nor a region resource");
                }
                hicx::sv::RegionSet both = named.regions;
                both.merge(named.problem);
                region_files.push_back(to_regions(both));
                region_labels.push_back(path);
            }
        }
        // search modes: intervals to draw, problem regions to hide
        hicx::sv::SelectedResources resources;
        {
            const hicx::sv::SelectionRequest& wanted = args.resource.request;
            if (!wanted.region_files.empty() || !wanted.problem_files.empty() || !wanted.resources.empty()) {
                resources = hicx::sv::select_resources(wanted, matrix.chroms(), matrix.lengths());
                for (const std::string& line : resources.messages) std::fprintf(stderr, "hicPlotStructuralVariants: %s\n", line.c_str());
                if (!resources.sequences.empty()) throw std::runtime_error("sequence resources are not used by hicPlotStructuralVariants");
            }
        }
        const std::vector<Region> interest = to_regions(resources.regions);
        const bool restrict_to_regions = resources.has_regions && args.resource.regions_mode != "relax";
        if (resources.has_problem) {
            region_files.push_back(to_regions(resources.problem));
            region_labels.push_back("problem regions");
        }
        std::vector<std::int64_t> region_hits(region_files.size(), 0);
        std::int64_t n_outside = 0;
        std::vector<Event> kept, skipped;
        std::int64_t n_low = 0, n_excluded = 0, n_chrom = 0, n_beyond = 0, n_small_shown = 0, n_small_excluded = 0,
                     n_small_beyond = 0;
        kept.reserve(all.size());
        for (Event& e : all) {
            if (!prepare(e, matrix)) {
                e.status = "chromosome_not_in_matrix";
                e.hidden = "chromosome_not_in_matrix";
                e.type_class = classify_type(e.type_raw, is_trans(e));
                if (!e.size && !is_trans(e)) e.size = std::llabs(e.pos2 - e.pos1);
                if (is_trans(e)) e.size.reset();
                if (genes.loaded()) annotate_event(genes, e);
                skipped.push_back(std::move(e));
                ++n_chrom;
                continue;
            }
            if (resources.has_regions) {
                e.in_region = in_regions(interest, e.chrom1, e.pos1) || in_regions(interest, e.chrom2, e.pos2);
                if (restrict_to_regions && !e.in_region) {
                    e.status = "outside_regions";
                    e.hidden = "outside_regions";
                    skipped.push_back(e);
                    ++n_outside;
                    continue;
                }
            }
            e.excluded = false;
            for (std::size_t f = 0; f < region_files.size(); ++f) {
                if (in_regions(region_files[f], e.chrom1, e.pos1) || in_regions(region_files[f], e.chrom2, e.pos2)) {
                    e.excluded = true;
                    ++region_hits[f];
                }
            }
            const bool low_hidden = args.hide_low_confidence && e.low_confidence;
            const bool high = e.layer != "read_only" ||
                              (!low_hidden && (std::isnan(e.support) || e.support >= args.genome_min_support) &&
                               (std::isnan(e.partners_max) || e.partners_max <= args.genome_max_partners));
            const bool small_ok = !e.small_table || std::isnan(e.support) || e.support >= args.small_min_support;
            // Small variants on contigs that the genome pages do not draw (unplaced, mitochondrial) are listed
            // in the tables but take no place on the genome pages.
            const bool undrawable = e.small_table && !canonical_name(e.chrom1);
            e.genome = (e.small_table ? small_ok : high) && !e.excluded && !undrawable;
            if (undrawable && !e.excluded) {
                e.hidden = "non_canonical_chromosome";
            } else if (e.excluded) {
                ++(e.small_table ? n_small_excluded : n_excluded);
                e.hidden = "excluded_region";
            } else if (!(e.small_table ? small_ok : high)) {
                ++n_low;
                e.hidden = low_hidden ? "low_confidence"
                                      : (!std::isnan(e.support) && e.support < args.genome_min_support
                                             ? "below_genomeMinSupport"
                                             : "above_genomeMaxPartners");
            }
            e.page_ok = args.min_support ? (e.layer != "read_only" || std::isnan(e.support) || e.support >= *args.min_support)
                                         : e.genome;
            e.status = e.page_ok ? "page" : (e.excluded ? "excluded_region" : "below_filter");
            if (genes.loaded()) annotate_event(genes, e);
            kept.push_back(std::move(e));
        }
        all.clear();
        all.shrink_to_fit();
        std::stable_sort(kept.begin(), kept.end(), before);
        // Identifiers and file names, unique.
        std::set<std::string> used_ids, used_files;
        int generated = 0;
        for (Event& e : kept) {
            if (e.id.empty() || e.id == "NA") {
                e.id = (e.small_table ? "small_" : "sv_") + sanitize(e.chrom1) + "_" + std::to_string(e.pos1) +
                       (e.small_table ? "" : "_" + sanitize(e.chrom2) + "_" + std::to_string(e.pos2));
                ++generated;
            }
            std::string unique = e.id;
            for (int n = 2; used_ids.count(unique); ++n) unique = e.id + "_" + std::to_string(n);
            used_ids.insert(unique);
            e.id = unique;
            e.file = sanitize(e.id);
            std::string file = e.file;
            for (int n = 2; used_files.count(file); ++n) file = e.file + "_" + std::to_string(n);
            used_files.insert(file);
            e.file = file + ".pdf";
        }
        // At most maxEvents pages, by priority.
        std::vector<std::size_t> priority;
        for (std::size_t i = 0; i < kept.size(); ++i) {
            if (kept[i].page_ok) priority.push_back(i);
        }
        std::stable_sort(priority.begin(), priority.end(),
                         [&](std::size_t x, std::size_t y) { return priority_before(kept[x], kept[y]); });
        std::vector<bool> chosen(kept.size(), false);
        std::int64_t n_sv_chosen = 0, n_small_chosen = 0;
        std::vector<std::size_t> small_priority;
        for (const std::size_t i : priority) {
            if (kept[i].small_table) {
                small_priority.push_back(i);
                continue;
            }
            if (n_sv_chosen < args.max_events) {
                chosen[i] = true;
                ++n_sv_chosen;
            } else {
                kept[i].status = "above_maxEvents";
            }
        }
        std::stable_sort(small_priority.begin(), small_priority.end(), [&](std::size_t x, std::size_t y) {
            return small_before(kept[x], kept[y]);
        });
        for (const std::size_t i : small_priority) {
            if (n_small_chosen < args.max_small_events) {
                chosen[i] = true;
                ++n_small_chosen;
            } else {
                kept[i].status = "above_maxSmallEvents";
            }
        }
        std::vector<std::size_t> selected;
        for (std::size_t i = 0; i < kept.size(); ++i) {
            if (chosen[i]) {
                selected.push_back(i);
                kept[i].page = kFirstEventPage + static_cast<int>(selected.size()) - 1;
            }
        }
        // Genome pages: at most genomeMaxEvents structural events by priority and at most genomeMaxSmall small
        // variants in the priority of the small variants. The rank of a small variant is its place in that
        // priority; excluded ones come last.
        std::vector<Event> shown;
        {
            std::vector<std::size_t> eligible;
            for (std::size_t i = 0; i < kept.size(); ++i) {
                if (kept[i].genome && !kept[i].small_table) eligible.push_back(i);
            }
            std::stable_sort(eligible.begin(), eligible.end(),
                             [&](std::size_t x, std::size_t y) { return priority_before(kept[x], kept[y]); });
            const std::size_t limit = static_cast<std::size_t>(std::max<std::int64_t>(0, args.genome_max_events));
            n_beyond = static_cast<std::int64_t>(eligible.size() > limit ? eligible.size() - limit : 0);
            for (std::size_t k = limit; k < eligible.size(); ++k) kept[eligible[k]].hidden = "above_genomeMaxEvents";
            if (eligible.size() > limit) eligible.resize(limit);
            for (std::size_t k = 0; k < eligible.size(); ++k) {
                Event& e = kept[eligible[k]];
                e.rank = static_cast<int>(k);
                e.shown = true;
                shown.push_back(e);
            }
            std::vector<std::size_t> small_all;
            for (std::size_t i = 0; i < kept.size(); ++i) {
                if (kept[i].small_table) small_all.push_back(i);
            }
            std::stable_sort(small_all.begin(), small_all.end(), [&](std::size_t x, std::size_t y) {
                const auto group = [&](std::size_t i) { return kept[i].excluded ? 2 : (canonical_name(kept[i].chrom1) ? 0 : 1); };
                if (group(x) != group(y)) return group(x) < group(y);
                return small_before(kept[x], kept[y]);
            });
            const std::size_t small_limit = static_cast<std::size_t>(std::max<std::int64_t>(0, args.genome_max_small));
            std::size_t n_shown_small = 0;
            for (std::size_t k = 0; k < small_all.size(); ++k) {
                Event& e = kept[small_all[k]];
                e.small_rank = static_cast<int>(k) + 1;
                if (!e.genome) continue;
                if (n_shown_small < small_limit) {
                    e.shown = true;
                    shown.push_back(e);
                    ++n_shown_small;
                } else {
                    e.hidden = "above_genomeMaxSmall";
                    ++n_small_beyond;
                }
            }
            n_small_shown = static_cast<std::int64_t>(n_shown_small);
        }

        fs::create_directories(fs::path(args.out_folder) / "events");

        // Panels.
        const std::vector<Canonical> canon = canonical_chromosomes(matrix);
        std::vector<std::vector<float>> crop_data;  // per event 2 * 6400
        std::vector<std::string> event_json;
        for (const std::size_t index : selected) {
            const Event& e = kept[index];
            const bool diagonal = !is_trans(e) && (e.small_table || std::llabs(e.pos2 - e.pos1) < kDiagonalLimit);
            const std::int64_t span = std::max<std::int64_t>(e.pos2 - e.pos1, e.small_table ? static_cast<std::int64_t>(e.length) : 0);
            const std::int64_t res_a = diagonal ? matrix.diagonal_resolution(span) : matrix.nearest(kFocusResolution);
            const std::int64_t res_b = matrix.nearest(kContextResolution);
            const int slot = static_cast<int>(crop_data.size());
            std::vector<double> a, b;
            const std::string panel_a = panel_json(matrix, e, res_a, diagonal, slot * 2, a);
            const std::string panel_b = panel_json(matrix, e, res_b, diagonal, slot * 2 + 1, b);
            const std::string profiles = is_small(e) ? "null" : profile_json(e, res_a, diagonal, a);
            const LogScale scale = log_transform({&a, &b}, 0.02, 0.995);
            std::vector<float> both;
            for (const double v : a) both.push_back(static_cast<float>(v));
            for (const double v : b) both.push_back(static_cast<float>(v));
            crop_data.push_back(std::move(both));

            plot::JsonObject ev;
            ev.add("id", plot::json_string(e.id));
            ev.add("file", plot::json_string(e.file));
            ev.add("page", plot::json_int(e.page));
            ev.add("title", plot::json_string(e.id + "   " + (e.type_raw.empty() ? "event" : e.type_raw) + "   " +
                                              event_title_coordinates(e)));
            ev.add("layer", plot::json_string(layer_name(e)));
            ev.add("panel_a", panel_a);
            ev.add("panel_b", panel_b);
            ev.add("vmin", plot::json_number(scale.vmin));
            ev.add("vmax", plot::json_number(scale.vmax));
            ev.add("evidence", evidence_json(e, res_a, genes.loaded()));
            ev.add("stats", stats_json(e));
            ev.add("schematic", is_small(e) ? schematic_json(e) : "null");
            ev.add("profiles", profiles);
            ev.add("derivative", is_small(e) ? "null" : derivative_json(e));
            event_json.push_back(ev.str());
        }
        std::string crops_file;
        std::vector<std::string> temporary;
        if (!crop_data.empty()) {
            std::vector<float> flat;
            for (const auto& c : crop_data) flat.insert(flat.end(), c.begin(), c.end());
            crops_file = plot::temporary_file();
            plot::write_npy_raw(crops_file, "<f4",
                                {static_cast<std::int64_t>(crop_data.size() * 2), kWindow, kWindow}, flat.data(),
                                flat.size() * sizeof(float));
            temporary.push_back(crops_file);
        }

        // Counts.
        std::vector<std::vector<std::vector<std::int64_t>>> counts(
            3, std::vector<std::vector<std::int64_t>>(6, std::vector<std::int64_t>(6, 0)));
        for (const Event& e : shown) {
            ++counts[static_cast<std::size_t>(layer_rank(e.layer))][static_cast<std::size_t>(e.type_class)]
                    [static_cast<std::size_t>(size_class(e))];
        }
        std::vector<std::string> count_rows;
        // Columns of the table: both, read_only, matrix_only (kLayers order is
        // matrix_only, both, read_only).
        std::array<std::int64_t, 3> totals = {0, 0, 0};
        for (std::size_t t = 0; t < 6; ++t) {
            for (std::size_t s = 0; s < 6; ++s) {
                const std::array<std::int64_t, 3> cell = {counts[1][t][s], counts[2][t][s], counts[0][t][s]};
                const std::int64_t sum = cell[0] + cell[1] + cell[2];
                if (sum == 0) continue;
                count_rows.push_back(plot::json_strings({kTypeClasses[t], kSizeClasses[s], std::to_string(cell[0]),
                                                         std::to_string(cell[1]), std::to_string(cell[2]),
                                                         std::to_string(sum)}));
                for (std::size_t l = 0; l < 3; ++l) totals[l] += cell[l];
            }
        }
        count_rows.push_back(plot::json_strings({"all", "all", std::to_string(totals[0]), std::to_string(totals[1]),
                                                 std::to_string(totals[2]),
                                                 std::to_string(totals[0] + totals[1] + totals[2])}));
        std::vector<std::string> counts_nested;
        for (std::size_t l = 0; l < 3; ++l) {
            std::vector<std::string> per_type;
            for (std::size_t t = 0; t < 6; ++t) per_type.push_back(plot::json_ints(counts[l][t]));
            counts_nested.push_back(plot::json_list(per_type));
        }

        GenomeMatrix genome = build_genome_matrix(args, matrix, canon, shown);
        temporary.push_back(genome.temp_file);

        // The complete outputs. Structural events: all of them. Small variants: those with at least
        // --smallMinSupport in small_variants.tsv, the VCF and report.html; events.tsv lists the small
        // variants that are drawn (a page or a place on the genome pages).
        std::vector<const Event*> sv_rows, small_rows, events_rows;
        for (const std::size_t i : selected) events_rows.push_back(&kept[i]);
        for (std::size_t i = 0; i < kept.size(); ++i) {
            if (!chosen[i] && (!kept[i].small_table || kept[i].shown)) events_rows.push_back(&kept[i]);
        }
        for (const Event& e : skipped) {
            if (!e.small_table) events_rows.push_back(&e);
        }
        for (const Event& e : kept) (e.small_table ? small_rows : sv_rows).push_back(&e);
        for (const Event& e : skipped) (e.small_table ? small_rows : sv_rows).push_back(&e);
        {
            std::ofstream out(fs::path(args.out_folder) / "events.tsv");
            out << kEventsHeader_region(resources.has_regions);
            for (const Event* e : events_rows) write_event_row(out, *e, resources.has_regions);
            if (!out) throw std::runtime_error("cannot write events.tsv");
        }
        // Chromosome order of the matrix: the canonical ones in natural order, then the others.
        std::map<std::string, int> chrom_order;
        for (const Canonical& c : canon) chrom_order.emplace(c.name, static_cast<int>(chrom_order.size()));
        for (const std::string& name : matrix.chroms()) chrom_order.emplace(name, static_cast<int>(chrom_order.size()));
        {
            std::vector<const Event*> bedpe(sv_rows);
            const auto order_of = [&](const std::string& c) {
                const auto it = chrom_order.find(c);
                return it == chrom_order.end() ? 1000000 : it->second;
            };
            std::stable_sort(bedpe.begin(), bedpe.end(), [&](const Event* a, const Event* b) {
                if (order_of(a->chrom1) != order_of(b->chrom1)) return order_of(a->chrom1) < order_of(b->chrom1);
                if (a->chrom1 != b->chrom1) return a->chrom1 < b->chrom1;
                if (a->pos1 != b->pos1) return a->pos1 < b->pos1;
                return a->id < b->id;
            });
            write_bedpe(fs::path(args.out_folder) / "events.bedpe", bedpe);
        }
        std::int64_t vcf_written = 0;
        if (args.small_variants) {
            std::vector<const Event*> by_rank(small_rows);
            std::stable_sort(by_rank.begin(), by_rank.end(), [](const Event* a, const Event* b) {
                const int ra = a->small_rank > 0 ? a->small_rank : 1 << 30, rb = b->small_rank > 0 ? b->small_rank : 1 << 30;
                return ra < rb;
            });
            write_small_tsv(fs::path(args.out_folder) / "small_variants.tsv", by_rank, small_input);
            write_vcf(fs::path(args.out_folder) / "small_variants.vcf", small_rows, matrix, chrom_order, vcf_written);
        }

        // Numbers for the title page and the page of report.html.
        ReportCounts rc;
        rc.sv_input = static_cast<std::int64_t>(sv_rows.size());
        for (const Event* e : sv_rows) {
            if (e->shown) ++rc.sv_shown;
            if (e->page > 0) ++rc.sv_pages;
        }
        rc.have_small = args.small_variants.has_value();
        rc.small_input = small_input.total;
        rc.small_passing = small_input.passing;
        for (const Event* e : small_rows) {
            if (e->shown) ++rc.small_shown;
            if (e->page > 0) ++rc.small_pages;
            if (e->excluded) ++rc.small_excluded;
        }
        rc.count_rows = count_rows;
        const std::string sv_line =
            fmt_int(rc.sv_shown) + " of " + fmt_int(rc.sv_input) + " in the input are shown on the genome pages, " +
            fmt_int(rc.sv_pages) + " have an event page. The complete list is in events.tsv" +
            (args.no_html ? "." : " and report.html.");
        std::string small_line;
        if (rc.have_small) {
            small_line = fmt_int(rc.small_input) + " in the input, " + fmt_int(rc.small_passing) +
                         " with at least " + fmt_double(args.small_min_support, "%g") + " molecules, " +
                         fmt_int(rc.small_shown) + " shown (at most " + fmt_int(args.genome_max_small) +
                         " by priority), " + fmt_int(rc.small_pages) + " with an event page. The complete list is in small_variants.tsv" +
                         (args.no_html ? "." : " and report.html.");
        }
        if (!args.no_html) {
            ReportOptions ro;
            ro.sample = args.sample_name;
            ro.matrix = args.matrix;
            ro.svs = args.svs;
            ro.small_variants = args.small_variants.value_or("");
            ro.genes_file = args.genes.value_or("");
            ro.genome_max_events = args.genome_max_events;
            ro.genome_max_small = args.genome_max_small;
            ro.genome_min_support = args.genome_min_support;
            ro.genome_max_partners = args.genome_max_partners;
            ro.small_min_support = args.small_min_support;
            ro.max_small_events = args.max_small_events;
            ro.max_events = args.max_events;
            ro.hide_low_confidence = args.hide_low_confidence;
            std::vector<const Event*> html_sv(sv_rows);
            std::stable_sort(html_sv.begin(), html_sv.end(), [&](const Event* a, const Event* b) {
                if ((a->page > 0) != (b->page > 0)) return a->page > 0;
                return a->page < b->page;
            });
            const std::string json = report_data_json(ro, rc, matrix, canon, chrom_order, html_sv, small_rows, genes);
            std::ofstream out(fs::path(args.out_folder) / "report.html", std::ios::binary);
            out << hicx_report::html_head(args.sample_name.empty() ? "structural variants" : args.sample_name) << json
                << hicx_report::html_tail();
            if (!out) throw std::runtime_error("cannot write report.html");
        }

        std::string region_detail;
        if (!region_files.empty()) {
            region_detail = " (";
            for (std::size_t f = 0; f < region_files.size(); ++f) {
                region_detail += (f ? ", " : "") + region_labels[f] + ": " +
                                 std::to_string(region_hits[f]);
            }
            region_detail += ")";
        }
        const std::string caption =
            "Shown: " + std::to_string(shown.size() - static_cast<std::size_t>(n_small_shown)) + " structural events by priority" +
            (n_small_shown > 0 ? " and " + std::to_string(n_small_shown) + " small variants" : std::string()) +
            ". Hidden structural events: " + std::to_string(n_low + n_excluded + n_beyond + n_chrom + n_outside) + " (support < " +
            fmt_double(args.genome_min_support, "%g") + " or partners > " + fmt_double(args.genome_max_partners, "%g") +
            ": " + std::to_string(n_low) + "; excluded regions: " + std::to_string(n_excluded) + region_detail +
            "; beyond the limit of " + std::to_string(args.genome_max_events) + ": " + std::to_string(n_beyond) +
            "; chromosome not in the matrix: " + std::to_string(n_chrom) +
            (resources.has_regions ? "; outside the intervals: " + std::to_string(n_outside) : std::string()) + ")." +
            (rc.have_small
                 ? " Small variants: " + fmt_int(n_small_shown) + " shown, " + fmt_int(n_small_beyond) +
                       " beyond the limit of " + fmt_int(args.genome_max_small) + ", " + fmt_int(n_small_excluded) +
                       " in excluded regions; the complete list is in small_variants.tsv" +
                       (args.no_html ? "." : " and report.html.")
                 : std::string());
        plot::JsonObject data;
        data.add("outFolder", plot::json_string(args.out_folder));
        data.add("sampleName", plot::json_string(args.sample_name));
        data.add("matrix", plot::json_string(args.matrix));
        data.add("version", plot::json_string(hicx::kVersion));
        data.add("dpi", plot::json_int(args.dpi));
        data.add("crops", crops_file.empty() ? "null" : plot::json_string(crops_file));
        data.add("title_page", [&] {
            plot::JsonObject t;
            t.add("header", plot::json_strings({"Type", "Size class", "both", "read_only", "matrix_only", "all"}));
            t.add("rows", plot::json_list(count_rows));
            t.add("events", plot::json_int(static_cast<std::int64_t>(shown.size())));
            t.add("caption", plot::json_string(caption));
            {
                std::vector<std::string> summary;
                summary.push_back(plot::json_strings({"Structural events", sv_line}));
                if (rc.have_small) summary.push_back(plot::json_strings({"Small variants", small_line}));
                t.add("summary", plot::json_list(summary));
                std::vector<std::string> rows;
                std::size_t total = 0;
                for (const Event& e : shown) {
                    if (!e.small_table) continue;
                    ++total;
                    if (rows.size() < 16) {
                        rows.push_back(plot::json_strings({e.type_raw, fmt_int(static_cast<std::int64_t>(e.length)),
                                                           std::isnan(e.support) ? "NA" : fmt_int(static_cast<std::int64_t>(e.support)),
                                                           std::isnan(e.af) ? "NA" : fmt_double(e.af, "%.2f"),
                                                           coordinate(e.chrom1, e.pos1),
                                                           genes.loaded() ? (e.gene1.empty() ? "" : e.gene1) : (e.low_conf ? "low_confidence" : "")}));
                    }
                }
                t.add("small_header", plot::json_strings({"Type", "Length (bp)", "Molecules", "AF", "Coordinate",
                                                          genes.loaded() ? "Gene" : "Note"}));
                t.add("small_rows", plot::json_list(rows));
                t.add("small_total", plot::json_int(static_cast<std::int64_t>(total)));
                t.add("small_min_support", plot::json_number(args.small_min_support));
                t.add("small_title", plot::json_string("Small variants shown: " + std::to_string(total) + " of " +
                                                       fmt_int(rc.small_passing) + " with support >= " +
                                                       fmt_double(args.small_min_support, "%g") + " (priority order)"));
            }
            t.add("filter", plot::json_string("Genome wide pages: layers both and matrix_only, and read_only events with support >= " +
                                              fmt_double(args.genome_min_support, "%g") + " and partners <= " +
                                              fmt_double(args.genome_max_partners, "%g") + "; " +
                                              (region_files.empty() ? std::string("no regions excluded") : (args.exclude_regions.size() == region_files.size() ? "regions of " + std::to_string(args.exclude_regions.size()) + " BED file(s) excluded" : "regions of " + std::to_string(region_files.size()) + " file(s) or resources excluded"))));
            t.add("event_pages", plot::json_int(static_cast<std::int64_t>(selected.size())));
            t.add("skipped", plot::json_int(static_cast<std::int64_t>(skipped.size())));
            return t.str();
        }());
        data.add("caption", plot::json_string(caption));
        data.add("circos", circos_json(canon, shown));
        data.add("genome_matrix", genome.json);
        data.add("karyogram", karyogram_json(canon, shown));
        data.add("summary", [&] {
            plot::JsonObject s;
            s.add("layers", plot::json_strings({"matrix_only", "both", "read_only"}));
            s.add("types", plot::json_strings(std::vector<std::string>(kTypeClasses.begin(), kTypeClasses.end())));
            s.add("size_classes", plot::json_strings(std::vector<std::string>(kSizeClasses.begin(), kSizeClasses.end())));
            s.add("counts", plot::json_list(counts_nested));
            return s.str();
        }());
        data.add("events", plot::json_list(event_json));
        data.add("temporary_files", plot::json_strings(temporary));
        hicx::report_resource_usage("hicPlotStructuralVariants");
        return plot::draw("hicPlotStructuralVariants", data.str(), args.plot_data);
    } catch (const std::exception& error) {
        std::fprintf(stderr, "hicPlotStructuralVariants: %s\n", error.what());
        return 1;
    }
}
