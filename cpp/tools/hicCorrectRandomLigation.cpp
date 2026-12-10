// hicCorrectRandomLigation, new in HiCExplorer 4.1: estimates the fraction of
// contacts that come from random ligation and optionally removes it.
// The model and both estimators are described in hicx/random_ligation.hpp.

#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <optional>
#include <cmath>
#include <sstream>
#include <string>
#include <vector>

#include "hicx/argparse.hpp"
#include "hicx/cool_adapter.hpp"
#include "hicx/matrix_qc.hpp"
#include "hicx/random_ligation.hpp"
#include "hicx/resource_usage.hpp"
#include "hicx/version.hpp"

namespace {

namespace rl = hicx::random_ligation;

const char* const kUsage =
    "usage: hicCorrectRandomLigation --matrix MATRIX [--reference REFERENCE]\n"
    "                                [--outFileName OUTFILENAME] [--report REPORT]\n"
    "                                [--chromosomes CHROMOSOMES [CHROMOSOMES ...]]\n"
    "                                [--estimationBinSize ESTIMATIONBINSIZE]\n"
    "                                [--madThreshold MADTHRESHOLD] [--phi PHI]\n"
    "                                [--seed SEED] [--help] [--version]\n";

const char* const kHelp =
    "\n"
    "Estimates the fraction of contacts that come from random ligation and, with\n"
    "--outFileName, removes it. Random ligation adds a constant to every pixel of\n"
    "the genome-wide balanced matrix; its share of all contacts is reported as phi.\n"
    "Without --reference, phi is the share of contacts without compartment\n"
    "structure, estimated from the trans contacts. With --reference, a library of\n"
    "the same cell type, phi is the random ligation in excess of the reference.\n"
    "\n"
    "The corrected matrix keeps the observed over expected values of its input\n"
    "for every distance; to restore the contrast of compartments and loops,\n"
    "observed over expected has to subtract the floor, (B - c) / (E - c).\n"
    "Matrices of 100 kb to 1 Mb bins suit the estimate; a library with fewer\n"
    "than about 10M contacts needs --estimationBinSize 5000000.\n"
    "\n"
    "$ hicCorrectRandomLigation -m microc.mcool::/resolutions/100000 --report rl.json\n"
    "$ hicCorrectRandomLigation -m microc.cool --reference hic.cool -o corrected.cool\n"
    "\n"
    "Required arguments:\n"
    "  --matrix MATRIX, -m MATRIX\n"
    "                        Genome-wide matrix with raw counts (cool or\n"
    "                        mcool::/resolutions/N). Weights in the file are ignored.\n"
    "\n"
    "Optional arguments:\n"
    "  --reference REFERENCE\n"
    "                        Raw-count matrix of a library of the same cell type with\n"
    "                        the same bins. phi is then the excess over this library.\n"
    "  --outFileName OUTFILENAME, -o OUTFILENAME\n"
    "                        Write the corrected, balanced matrix (cool). Each pixel\n"
    "                        keeps the share of its contacts that is signal in\n"
    "                        expectation, B (1 - c / E) / (1 - phi), with E the expected\n"
    "                        value of its distance or chromosome pair, scaled to the\n"
    "                        mean raw coverage.\n"
    "  --report REPORT       Write the estimate as JSON.\n"
    "  --chromosomes CHROMOSOMES [CHROMOSOMES ...]\n"
    "                        Chromosomes to use; the others are masked. (Default:\n"
    "                        the autosomes and X.)\n"
    "  --estimationBinSize ESTIMATIONBINSIZE\n"
    "                        Coarse bin size in bp for the estimation. (Default: 1000000).\n"
    "  --madThreshold MADTHRESHOLD\n"
    "                        Bins whose log coverage is further than this many MADs\n"
    "                        from the median are masked. (Default: 4).\n"
    "  --phi PHI             Use this random-ligation fraction instead of estimating it.\n"
    "  --seed SEED           Seed of the binomial split of the reference. (Default: 0).\n"
    "  --help, -h            show this help message and exit\n"
    "  --version             show program's version number and exit\n";

struct Arguments {
    std::string matrix;
    std::optional<std::string> reference;
    std::optional<std::string> out_file_name;
    std::optional<std::string> report;
    std::vector<std::string> chromosomes;
    std::int64_t estimation_bin_size = 1'000'000;
    double mad_threshold = 4.0;
    std::optional<double> phi;
    std::int64_t seed = 0;
};

Arguments parse_arguments(int argc, char** argv) {
    namespace cli = hicx::cli;
    cli::Parser parser("hicCorrectRandomLigation",
                       "Estimate and remove the random-ligation share of a Hi-C or Micro-C "
                       "matrix.");
    parser.set_usage(kUsage).set_help(kHelp).set_version_string(hicx::kVersion);
    cli::ArgumentGroup& required = parser.group("Required arguments");
    required.add({"--matrix", "-m"})
        .required()
        .input({"cool", "mcool"})
        .help("Genome-wide matrix with raw counts.");
    cli::ArgumentGroup& optional = parser.group("Optional arguments");
    optional.add({"--reference"})
        .input({"cool", "mcool"})
        .help("Raw-count matrix of a library of the same cell type with the same bins.");
    optional.add({"--outFileName", "-o"})
        .output({"cool"})
        .help("Write the corrected, balanced matrix.");
    optional.add({"--report"}).output({"json"}).help("Write the estimate as JSON.");
    optional.add({"--chromosomes"}).nargs("+").help("Chromosomes to use. Default: the autosomes and X.");
    optional.add({"--estimationBinSize"})
        .type("int")
        .default_value(1000000)
        .help("Coarse bin size in bp for the estimation.");
    optional.add({"--madThreshold"})
        .type("float")
        .default_value(4)
        .help("MAD threshold of the bin filter.");
    optional.add({"--phi"}).type("float").help("Use this random-ligation fraction.");
    optional.add({"--seed"}).type("int").default_value(0).help("Seed of the binomial split.");
    optional.add({"--help", "-h"}).action(cli::Action::Help).help("show this help message and exit");
    optional.add({"--version"}).version(std::string("%(prog)s ") + hicx::kVersion);

    const cli::Namespace ns = parser.parse(argc, argv);
    Arguments args;
    args.matrix = ns.str("matrix");
    args.reference = ns.opt_str("reference");
    args.out_file_name = ns.opt_str("outFileName");
    args.report = ns.opt_str("report");
    args.chromosomes = ns.strs("chromosomes");
    args.estimation_bin_size = ns.integer("estimationBinSize");
    args.mad_threshold = ns.real("madThreshold");
    args.phi = ns.opt_real("phi");
    args.seed = ns.integer("seed");
    return args;
}

hicx::MatrixData load_raw(const std::string& uri) {
    hicx::CoolLoadOptions options;
    options.apply_correction = false;
    hicx::MatrixData data = hicx::read_cool(uri, options).data;
    // The loader returns the stored upper triangle; as ToolMatrix::load does,
    // mark it as the symmetric matrix it represents.
    data.matrix.symmetrize_in_place();
    return data;
}

// A JSON number, or null for a value that is not finite (a statistic that the
// selected bins cannot identify, such as phi_cap without trans pairs).
std::string json_number(double v) {
    if (!std::isfinite(v)) {
        return "null";
    }
    std::ostringstream s;
    s.precision(10);
    s << v;
    return s.str();
}

std::string json_report(const rl::Estimate& e, const rl::Balancing& b) {
    std::ostringstream s;
    s << "{\"method\": \"" << e.method << "\", \"phi\": " << json_number(e.phi)
      << ", \"c\": " << json_number(e.c) << ", \"phi_cap\": " << json_number(e.phi_cap)
      << ", \"trans_share\": " << json_number(e.trans_share)
      << ", \"random_trans_probability\": " << json_number(e.random_trans_probability)
      << ", \"alpha\": " << json_number(e.alpha) << ", \"valid_bins\": " << e.n_valid
      << ", \"coarse_bins\": " << e.coarse_bins
      << ", \"chromosome_pairs\": " << e.chromosome_pairs
      << ", \"balancing_iterations\": " << b.iterations
      << ", \"balancing_converged\": " << (b.converged ? "true" : "false") << "}";
    return s.str();
}

}  // namespace

int main(int argc, char** argv) {
    const Arguments args = parse_arguments(argc, argv);
    try {
        rl::Options options;
        options.estimation_bin_size = args.estimation_bin_size;
        options.mad_threshold = args.mad_threshold;
        if (options.estimation_bin_size <= 0) {
            throw std::runtime_error("--estimationBinSize must be positive");
        }

        hicx::MatrixData target = load_raw(args.matrix);
        std::vector<std::string> chromosomes = args.chromosomes;
        if (chromosomes.empty()) {
            for (const hicx::CutInterval& bin : target.cut_intervals) {
                const auto k = hicx::matrixqc::classify_chromosome(bin.chrom);
                if ((k == hicx::matrixqc::ChromosomeClass::Autosome ||
                     k == hicx::matrixqc::ChromosomeClass::X) &&
                    (chromosomes.empty() || chromosomes.back() != bin.chrom)) {
                    chromosomes.push_back(bin.chrom);
                }
            }
        }
        std::vector<char> valid =
            rl::valid_bins(target.matrix, target.cut_intervals, chromosomes, options);
        std::optional<hicx::MatrixData> reference;
        if (args.reference.has_value() && !args.phi.has_value()) {
            reference = load_raw(*args.reference);
            if (reference->cut_intervals.size() != target.cut_intervals.size()) {
                throw std::runtime_error("matrix and reference have different bins");
            }
            for (std::size_t i = 0; i < target.cut_intervals.size(); ++i) {
                const auto& a = target.cut_intervals[i];
                const auto& r = reference->cut_intervals[i];
                if (a.chrom != r.chrom || a.start != r.start || a.end != r.end) {
                    throw std::runtime_error("matrix and reference have different bins");
                }
            }
            const std::vector<char> valid_ref = rl::valid_bins(
                reference->matrix, reference->cut_intervals, chromosomes, options);
            for (std::size_t i = 0; i < valid.size(); ++i) {
                valid[i] = static_cast<char>(valid[i] && valid_ref[i]);
            }
        }
        const rl::Balancing balancing = rl::balance(target.matrix, valid, options);

        rl::Estimate estimate;
        if (args.phi.has_value()) {
            estimate.method = "given";
            rl::trans_statistics(target.matrix, target.cut_intervals, balancing, estimate);
            estimate.phi = *args.phi;
            estimate.c = estimate.phi / static_cast<double>(balancing.n_valid);
        } else if (reference.has_value()) {
            estimate = rl::estimate_reference(target.matrix, reference->matrix,
                                              target.cut_intervals, balancing,
                                              balancing.valid, options,
                                              static_cast<std::uint64_t>(args.seed));
        } else {
            estimate = rl::estimate_trans_intercept(target.matrix, target.cut_intervals,
                                                    balancing, options);
        }
        reference.reset();

        const std::string report = json_report(estimate, balancing);
        std::printf("method\t%s\n", estimate.method.c_str());
        std::printf("random-ligation fraction (phi)\t%.4f\n", estimate.phi);
        std::printf("upper bound from trans share\t%.4f\n", estimate.phi_cap);
        std::printf("trans share (balanced)\t%.4f\n", estimate.trans_share);
        std::printf("floor per balanced pixel (c)\t%.6g\n", estimate.c);
        std::printf("valid bins\t%lld\n", static_cast<long long>(estimate.n_valid));
        if (!balancing.converged) {
            std::fprintf(stderr,
                         "hicCorrectRandomLigation: warning: balancing did not converge in %d "
                         "iterations\n",
                         balancing.iterations);
        }
        if (estimate.phi > estimate.phi_cap) {
            std::fprintf(stderr,
                         "hicCorrectRandomLigation: warning: phi %.4f exceeds the bound %.4f "
                         "set by the trans share\n",
                         estimate.phi, estimate.phi_cap);
        }
        if (args.report.has_value()) {
            std::ofstream out(*args.report);
            out << report << "\n";
            if (!out) {
                throw std::runtime_error("could not write '" + *args.report + "'");
            }
        }

        if (args.out_file_name.has_value()) {
            const std::vector<double> sums = rl::row_sums(target.matrix);
            double mean_coverage = 0.0;
            for (std::size_t i = 0; i < sums.size(); ++i) {
                if (balancing.valid[i]) {
                    mean_coverage += sums[i];
                }
            }
            mean_coverage /= static_cast<double>(balancing.n_valid);
            hicx::MatrixData out;
            out.matrix =
                rl::correct(target.matrix, target.cut_intervals, balancing, estimate.c,
                            estimate.phi, mean_coverage);
            out.cut_intervals = target.cut_intervals;
            for (std::size_t i = 0; i < balancing.valid.size(); ++i) {
                if (!balancing.valid[i]) {
                    out.nan_bins.push_back(static_cast<std::int64_t>(i));
                }
            }
            target = hicx::MatrixData();
            hicx::CoolSaveOptions save;
            save.apply_correction = false;
            save.metadata_json.emplace_back("random_ligation", report);
            hicx::write_cool(*args.out_file_name, out, save);
        }
    } catch (const std::exception& error) {
        std::fprintf(stderr, "hicCorrectRandomLigation: %s\n", error.what());
        return 1;
    }
    hicx::report_resource_usage("hicCorrectRandomLigation");
    return 0;
}
