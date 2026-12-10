// Port of hicexplorer/hicConvertFormat.py.
//
// Converts a Hi-C contact matrix between the formats HiCExplorer understands.
// The tool is a thin driver over the file layer: load through the reader for
// the input format, hand the five loader values to the writer for the output
// format, save. Only two paths do anything else, and both are reproduced here
// rather than in the file layer because that is where the Python has them:
//
//   * homer and ginteractions output first replaces the matrix with
//     triu(m).maximum(triu(m).T) (hicConvertFormat.py:258-260)
//   * mcool output rebuilds the matrix through hiCMatrix.setMatrix and merges
//     its bins once per requested resolution (:294-329)
//
// .hic files (cpp/PLAN.md tier 9, item 9.1) go through hicfilecpp and
// core/src/hic_adapter.cpp:
//
//   * --inputFormat hic --outputFormat cool is hic2cool_convert, as in the
//     Python (hicConvertFormat.py:124-138): every resolution into one mcool
//     file without --resolutions, one cool file per resolution with it.
//   * --inputFormat hic into mcool, h5, homer, ginteractions and hicpro goes
//     beyond the Python, which refuses them. mcool is hic2cool's multi
//     resolution layout of every resolution or of those in --resolutions. The
//     other formats convert the single resolution in --resolutions into a
//     temporary cool file with hic2cool and continue as --inputFormat cool,
//     which is the Python route in two steps.
//   * --outputFormat hic, also beyond the Python, writes a Juicer .hic file
//     of version --hicVersion. A cool or mcool input is streamed through
//     hic2cool's cool2hic (hicx::cool_to_hic) without loading the matrix:
//     raw counts, the stored normalization vectors carried and the Juicer
//     ones computed only when none are stored (--hicNormalizations auto, the
//     default), coarser --resolutions binned from it; an mcool file is
//     written with every resolution group or with those in --resolutions.
//     cooler's balancing weight is never applied to the pixels and not
//     written as a vector: the .hic format names its vectors by Juicer
//     normalization type, and hic2cool would turn a vector named 'weight'
//     back into a bins/weight column holding the inverse of cooler's
//     weights, which every HiCExplorer tool would apply. Other inputs, and a
//     cool input cut to one --chromosome, are loaded and written by
//     hicx::write_hic, which computes the normalizations.
//
//   * --inputFormat chinput (cpp/PLAN.md 9.15's CHiCAGO tools), beyond the
//     Python: writes the real Hi-C matrix a CHiCAGO .chinput file's rows
//     represent (one bin per --rmap restriction fragment) through
//     hicx::chicago::matrix_from_chinput, the reverse direction of
//     chicChicagoBackgroundModel/chicChicagoScores' own --matrices option.
//
// --chromosome loads one chromosome of a cool input through read_cool's
// chrom_name, which is hicmatrix's chrnameList path (cool.py:119-161); as in
// the Python, the other input formats ignore it.
//
// Defects of hicConvertFormat.py 3.7.6 that HiCExplorer 4 fixes, each pinned by
// hicexplorer/test/general/test_hicConvertFormat.py:
//
//   * --enforce_integer rounded an already corrected matrix (values below 0.5)
//     to all zeros and wrote a cool file of zero valued pixels, exit status 0,
//     no warning. HiCExplorer 4 stops with an error when rounding would remove
//     every pixel of a non-empty matrix (write_cool, cool_adapter.cpp). A cool
//     or h5 matrix that carries correction factors is first returned to its raw
//     counts, as without the flag, so it rounds to the counts it came from.
//   * --outputFormat ginteractions wrote <outFileName>.tsv and left
//     <outFileName> untouched. HiCExplorer 4 writes <outFileName>.
//   * hicpro output wrote all stored entries, both triangles. HiC-Pro matrices
//     are upper triangular; HiCExplorer 4 writes each contact once.
//   * the hic_metadata dictionary was consumed in place, so of several mcool
//     resolutions only the first carried genome-assembly in its metadata
//     attribute. Every resolution carries it now.
//   * mcool output without --resolutions ignored --enforce_integer. It is
//     honoured now.

#include <algorithm>
#include <cctype>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <filesystem>
#include <iostream>
#include <map>
#include <optional>
#include <string>
#include <vector>

#include "hicx/argparse.hpp"
#include "hicx/bins.hpp"
#include "hicx/chicago.hpp"
#include "hicx/cool_adapter.hpp"
#include "hicx/h5_file.hpp"
#include "hicx/hdf5_util.hpp"
#include "hicx/hic_adapter.hpp"
#include "hicx/matrix_data.hpp"
#include "hicx/reduce_matrix.hpp"
#include "hicx/resource_usage.hpp"
#include "hicx/text_formats.hpp"
#include "hicx/version.hpp"

namespace {

const char* const kUsage =
    "usage: hicConvertFormat --matrices MATRICES [MATRICES ...] --outFileName\n"
    "                        OUTFILENAME [OUTFILENAME ...] --inputFormat\n"
    "                        {h5,cool,hic,homer,hicpro,2D-text,chinput} --outputFormat\n"
    "                        {cool,h5,homer,ginteractions,mcool,hicpro,hic}\n"
    "                        [--correction_name CORRECTION_NAME]\n"
    "                        [--correction_division] [--store_applied_correction]\n"
    "                        [--chromosome CHROMOSOME] [--enforce_integer]\n"
    "                        [--load_raw_values] [--resolutions RESOLUTIONS "
    "[RESOLUTIONS ...]]\n"
    "                        [--help] [--chromosomeSizes txt file] [--version]\n"
    "                        [--bedFileHicpro BEDFILEHICPRO [BEDFILEHICPRO ...]]\n"
    "                        [--rmap RMAP [RMAP ...]]\n"
    "                        [--hicVersion {8,9}]\n"
    "                        [--hicNormalizations {auto,VC,VC_SQRT,KR,SCALE,none} "
    "[{auto,VC,VC_SQRT,KR,SCALE,none} ...]]\n"
    "                        [--threads THREADS]\n";

const char* const kHelp =
    "\n"
    "Conversion of Hi-C matrices of different file formats. We support the\n"
    "conversion of hic to cool format via hic2cool, and homer, HicPro, h5 and cool\n"
    "format to h5, cool, homer or ginteractions format. Moreover, hicConvertFormat\n"
    "accepts multiple input files from one format with different resolutions and\n"
    "creates a mcool file. Each original file is stored under the path e.g.\n"
    "::/resolutions/10000. A batch computation is possible, the number of input\n"
    "files and output files needs to match, all input files need to be of the same\n"
    "format type and all output files too. For input and output of cooler files\n"
    "special options are available, for all other formats they will be ignored.\n"
    "HiCPro file format needs an additional bed file as input.\n"
    "chinput input (new in HiCExplorer 4) needs an additional .rmap file, and writes the real\n"
    "Hi-C matrix a CHiCAGO .chinput file's rows represent, one bin per restriction\n"
    "fragment, the reverse of chicChicagoBackgroundModel/chicChicagoScores'\n"
    "--matrices option.\n"
    "\n"
    "Required arguments:\n"
    "  --matrices MATRICES [MATRICES ...], -m MATRICES [MATRICES ...]\n"
    "                        input file(s). Could be one or many files.\n"
    "  --outFileName OUTFILENAME [OUTFILENAME ...], -o OUTFILENAME [OUTFILENAME ...]\n"
    "                        File name to save the exported matrix.\n"
    "  --inputFormat {h5,cool,hic,homer,hicpro,2D-text,chinput}\n"
    "                        File format of the input matrix file.\n"
    "  --outputFormat {cool,h5,homer,ginteractions,mcool,hicpro,hic}\n"
    "                        Output format. (Default: cool).\n"
    "\n"
    "Optional arguments:\n"
    "  --correction_name CORRECTION_NAME\n"
    "                        Name of the column which stores the correction\n"
    "                        factors. Option only for cool input files.\n"
    "                        (Default: weight).\n"
    "  --correction_division\n"
    "                        If set, division is applied for correction.\n"
    "  --store_applied_correction\n"
    "                        Store the applied correction and do not set\n"
    "                        correction factors.\n"
    "  --chromosome CHROMOSOME\n"
    "                        Load only one chromosome (a single name, not a list).\n"
    "                        To select several chromosomes use hicAdjustMatrix\n"
    "                        --chromosomes --action keep.\n"
    "  --enforce_integer     Enforce datatype of counts to integer.\n"
    "  --load_raw_values     Load only 'count' data and do not apply a correction.\n"
    "  --resolutions RESOLUTIONS [RESOLUTIONS ...], -r RESOLUTIONS [RESOLUTIONS ...]\n"
    "                        List of resolutions that should be added.\n"
    "  --help, -h            show this help message and exit.\n"
    "  --chromosomeSizes txt file, -cs txt file\n"
    "                        Chromosome sizes, required for the input format\n"
    "                        `2D-text`. With --outputFormat mcool and --resolutions\n"
    "                        the bins of every resolution follow these lengths.\n"
    "  --version             show program's version number and exit\n"
    "  --bedFileHicpro BEDFILEHICPRO [BEDFILEHICPRO ...], -bf BEDFILEHICPRO "
    "[BEDFILEHICPRO ...]\n"
    "                        Bed file(s) of hicpro file format.\n"
    "  --rmap RMAP [RMAP ...]\n"
    "                        CHiCAGO .rmap restriction fragment file(s), one per\n"
    "                        --matrices .chinput file. Required for --inputFormat\n"
    "                        chinput; the bin table (one bin per fragment) comes\n"
    "                        from this file, the .chinput file only supplies the\n"
    "                        matrix values.\n"
    "  --hicVersion {8,9}    Version of a .hic output file. (Default: 8).\n"
    "  --hicNormalizations {auto,VC,VC_SQRT,KR,SCALE,none} [{auto,VC,VC_SQRT,KR,SCALE,none} ...]\n"
    "                        Normalizations a .hic output file stores. auto: the\n"
    "                        normalization vectors a cool or mcool input stores\n"
    "                        in its bins table (VC, KR, SCALE and the other\n"
    "                        Juicer names, or every column of a file hic2cool\n"
    "                        wrote; never cooler's weight), or VC, VC_SQRT, KR\n"
    "                        and SCALE computed as Juicer tools addNorm does when\n"
    "                        it stores none. VC, VC_SQRT, KR, SCALE: compute\n"
    "                        these. none: no normalization. The pixels are the\n"
    "                        raw counts. (Default: auto).\n"
    "  --threads THREADS     Threads for writing a .hic output file; the file\n"
    "                        does not depend on the number. (Default: 1).\n";

struct Arguments {
    std::vector<std::string> matrices;
    std::vector<std::string> out_file_names;
    std::vector<std::string> resolutions;
    std::vector<std::string> bed_file_hicpro;
    std::vector<std::string> rmap_files;
    std::string input_format;
    std::string output_format = "cool";
    std::string correction_name = "weight";
    std::string chromosome;
    std::string chromosome_sizes;
    bool correction_division = false;
    bool store_applied_correction = false;
    bool enforce_integer = false;
    bool load_raw_values = false;
    std::string hic_version = "8";
    std::vector<std::string> hic_normalizations{"auto"};
    bool hic_normalizations_seen = false;
    std::string threads = "1";
};

[[noreturn]] void argument_error(const std::string& message) {
    std::fputs(kUsage, stderr);
    std::fprintf(stderr, "hicConvertFormat: error: %s\n", message.c_str());
    std::exit(2);
}

// log.error followed by exit(1), which is how the tool reports a bad
// combination of otherwise valid arguments.
int reject(const std::string& message) {
    std::fprintf(stderr, "ERROR:hicexplorer.hicConvertFormat:%s\n", message.c_str());
    return 1;
}

void report(const std::string& level, const std::string& message) {
    std::fprintf(stderr, "%s:hicexplorer.hicConvertFormat:%s\n", level.c_str(),
                 message.c_str());
}

bool one_of(const std::string& value, const std::vector<std::string>& choices) {
    return std::find(choices.begin(), choices.end(), value) != choices.end();
}

// hicConvertFormat.py parse_arguments, plus the options of the .hic writer.
Arguments parse_arguments(int argc, char** argv) {
    namespace cli = hicx::cli;
    namespace json = hicx::json;
    cli::Parser parser(
        "hicConvertFormat",
        "Conversion of Hi-C matrices of different file formats: hic, homer, HicPro, 2D-text, h5 "
        "and cool to h5, cool, mcool, homer, ginteractions or hicpro. Several input files of "
        "different resolutions can be combined into one mcool file, and a batch of inputs is "
        "converted into as many outputs.");
    parser.set_usage(kUsage).set_help(kHelp).set_version_string(hicx::kVersion);

    cli::ArgumentGroup& required = parser.group("Required arguments");
    required.add({"--matrices", "-m"})
        .nargs("+")
        .required()
        .input({"h5", "cool", "mcool", "hic", "homer", "hicpro", "txt", "chinput"})
        .help("input file(s). Could be one or many files.");
    required.add({"--outFileName", "-o"})
        .required()
        .nargs("+")
        .output({"cool", "mcool", "h5", "hic", "homer", "hicpro", "tsv"})
        .help("File name to save the exported matrix.");
    required.add({"--inputFormat"})
        .choices({"h5", "cool", "hic", "homer", "hicpro", "2D-text", "chinput"})
        .required()
        .note("The choice 'chinput' is new in HiCExplorer 4: a CHiCAGO .chinput file "
              "written out as a real Hi-C matrix, the reverse of chicChicagoBackgroundModel/"
              "chicChicagoScores' own --matrices option.")
        .help("File format of the input matrix file.");
    required.add({"--outputFormat"})
        .default_value("cool")
        .choices({"cool", "h5", "homer", "ginteractions", "mcool", "hicpro", "hic"})
        .required()
        .note("The choice 'hic' is new in HiCExplorer 4 and writes Juicer .hic files.")
        .help("Output format.");

    cli::ArgumentGroup& optional = parser.group("Optional arguments");
    optional.add({"--correction_name"})
        .default_value("weight")
        .help("Name of the column which stores the correction factors. Option only for cool "
              "input files.");
    optional.add({"--correction_division"})
        .action(cli::Action::StoreTrue)
        .help("If set, division is applied for correction. Default is a multiplication.");
    optional.add({"--store_applied_correction"})
        .action(cli::Action::StoreTrue)
        .help("Store the applied correction and do not set correction factors.");
    optional.add({"--chromosome"}).help("Load only one chromosome (a single name, not a list). Option only for cool input files. "
              "To select several chromosomes use hicAdjustMatrix --chromosomes --action keep.");
    optional.add({"--enforce_integer"})
        .action(cli::Action::StoreTrue)
        .help("Enforce datatype of counts to integer. Option only for cool input files.");
    optional.add({"--load_raw_values"})
        .action(cli::Action::StoreTrue)
        .help("Load only 'count' data and do not apply a correction.");
    optional.add({"--resolutions", "-r"})
        .nargs("+")
        .help("List of resolutions that should be added.");
    optional.add({"--help", "-h"})
        .action(cli::Action::Help)
        .help("show this help message and exit.");
    optional.add({"--chromosomeSizes", "-cs"})
        .file_type("r")
        .metavar("txt file")
        .input({"txt"})
        .help("File with the chromosome sizes, a plain name<TAB>length text file. Required "
              "for the input format `2D-text`. With --outputFormat mcool and --resolutions "
              "the bins of every resolution, the input resolution too, follow these "
              "lengths in the order of the file: the last bin of a chromosome is shorter, "
              "and chromosomes or chromosome ends the matrix has no bins for become empty "
              "bins, so that matrices of one genome have the same bins at every resolution. "
              "The matrix must have fixed-size bins and every chromosome of the matrix must "
              "be in the file.");
    optional.add({"--version"}).version(std::string("%(prog)s ") + hicx::kVersion);
    optional.add({"--bedFileHicpro", "-bf"})
        .nargs("+")
        .input({"bed"})
        .help("Bed file(s) of hicpro file format.");
    optional.add({"--rmap"})
        .nargs("+")
        .input({"rmap", "txt"})
        .cpp_only("For the input format `chinput`.")
        .help("CHiCAGO .rmap restriction fragment file(s), one per --matrices "
              ".chinput file. Required for --inputFormat chinput.");
    optional.add({"--hicVersion"})
        .choices({"8", "9"})
        .default_value("8")
        .check([](const std::string& value) -> std::optional<std::string> {
            if (value == "6" || value == "7") {
                // .hic input of versions 6 to 9 is read; writing 6 or 7 is
                // refused because no Juicer tools release that writes them can
                // be obtained to validate against (hicfilecpp
                // docs/PROVENANCE.md).
                return "writing .hic version " + value +
                       " is not supported: no Juicer tools release that writes it can be "
                       "obtained to validate against (choose from '8', '9')";
            }
            return std::nullopt;
        })
        .cpp_only("Writing .hic files is new in HiCExplorer 4.")
        .help("Version of a .hic output file.");
    optional.add({"--hicNormalizations"})
        .nargs("+")
        .choices({"auto", "VC", "VC_SQRT", "KR", "SCALE", "none"})
        .default_value(json::Value::array({json::Value::string("auto")}))
        .cpp_only("Writing .hic files is new in HiCExplorer 4.")
        .help("Normalizations a .hic output file stores. auto: the normalization vectors a cool "
              "or mcool input stores in its bins table (VC, KR, SCALE and the other Juicer "
              "names, or every column of a hic2cool file; never cooler's weight), and VC, "
              "VC_SQRT, KR and SCALE computed as Juicer tools addNorm does when it stores none. "
              "VC, VC_SQRT, KR, SCALE: compute these. none: no normalization.");
    optional.add({"--threads"})
        .type("int")
        .default_value(1)
        .cpp_only("Threads for writing a .hic output file, new in HiCExplorer 4.")
        .help("Threads for writing a .hic output file; the file does not depend on the number.");

    const cli::Namespace ns = parser.parse(argc, argv);
    Arguments args;
    args.matrices = ns.strs("matrices");
    args.out_file_names = ns.strs("outFileName");
    args.resolutions = ns.strs("resolutions");
    args.bed_file_hicpro = ns.strs("bedFileHicpro");
    args.rmap_files = ns.strs("rmap");
    args.input_format = ns.str("inputFormat");
    args.output_format = ns.str("outputFormat");
    args.correction_name = ns.str("correction_name");
    args.chromosome = ns.opt_str("chromosome").value_or("");
    args.chromosome_sizes = ns.opt_str("chromosomeSizes").value_or("");
    args.correction_division = ns.flag("correction_division");
    args.store_applied_correction = ns.flag("store_applied_correction");
    args.enforce_integer = ns.flag("enforce_integer");
    args.load_raw_values = ns.flag("load_raw_values");
    args.hic_version = ns.str("hicVersion");
    args.hic_normalizations = ns.strs("hicNormalizations");
    args.hic_normalizations_seen = ns.given("hicNormalizations");
    if (one_of("auto", args.hic_normalizations) && args.hic_normalizations.size() > 1) {
        argument_error("argument --hicNormalizations: auto cannot be combined with other values");
    }
    const std::int64_t threads = ns.integer("threads");
    if (threads < 1 || threads > 1024) {
        argument_error("argument --threads: invalid value: '" + ns.str("threads") + "'");
    }
    args.threads = std::to_string(threads);
    return args;
}

// What a load produced, plus the two pieces of cool provenance that the output
// handler is given (hicConvertFormat.py:263-268).
struct Loaded {
    hicx::MatrixData data;
    std::optional<std::string> hic2cool_version;
    std::map<std::string, std::string> metadata;
    bool has_metadata = false;
};

Loaded load_input(const Arguments& args, std::size_t index) {
    Loaded loaded;
    const std::string& matrix = args.matrices[index];
    if (args.input_format == "hicpro") {
        loaded.data = hicx::read_hicpro(matrix, args.bed_file_hicpro[index]);
    } else if (args.input_format == "chinput") {
        loaded.data = hicx::chicago::matrix_from_chinput(matrix, args.rmap_files[index]);
    } else if (args.input_format == "homer") {
        loaded.data = hicx::read_homer(matrix);
    } else if (args.input_format == "2D-text") {
        const std::vector<std::pair<std::string, std::int64_t>> sizes =
            hicx::read_chromosome_sizes(args.chromosome_sizes);
        const std::int64_t resolution = std::stoll(args.resolutions[0]);
        loaded.data = hicx::read_two_dimensional_text(matrix, sizes, resolution);
    } else if (args.input_format == "h5") {
        loaded.data = hicx::read_hicexplorer_h5(matrix);
    } else {
        hicx::CoolLoadOptions options;
        options.correction_factor_table = args.correction_name;
        options.apply_correction = !args.load_raw_values;
        if (args.correction_division) {
            options.correction_operator = '/';
        }
        if (!args.chromosome.empty()) {
            // Cool.chrnameList with the one name (hicConvertFormat.py:231-240):
            // that chromosome's block, bins and weights only. The other input
            // formats ignore the option, as their hicmatrix loaders do.
            options.chrom_name = args.chromosome;
        }
        hicx::CoolLoadResult result = hicx::read_cool(matrix, options);
        loaded.data = std::move(result.data);
        loaded.hic2cool_version = result.hic2cool_version;
        loaded.metadata = std::move(result.metadata);
        loaded.has_metadata = true;
    }
    return loaded;
}

// The save options the output Cool object carries. Note what is *not* set: the
// output handler is never given a correction operator (hicConvertFormat.py:268
// passes no pCorrectionOperator), so the inversion test at cool.py:307 sees
// None and only fileWasH5 or a hic2cool version can trigger it.
hicx::CoolSaveOptions cool_options(const Arguments& args, const Loaded& loaded,
                                   bool format_was_h5, bool enforce_integer,
                                   bool append,
                                   const std::map<std::string, std::string>& metadata,
                                   bool has_metadata) {
    hicx::CoolSaveOptions options;
    options.symmetric = true;
    options.apply_correction = !args.store_applied_correction;
    options.enforce_integer = enforce_integer;
    options.file_was_h5 = format_was_h5;
    options.hic2cool_version = loaded.hic2cool_version;
    options.hic_metadata = metadata;
    options.has_hic_metadata = has_metadata;
    options.append = append;
    return options;
}

int run(const Arguments& args);

// Removes a file when it goes out of scope.
struct TemporaryFile {
    std::string path;
    ~TemporaryFile() {
        std::error_code ignored;
        std::filesystem::remove(path, ignored);
    }
};

std::vector<std::string> split_on_dots(const std::string& text) {
    std::vector<std::string> parts{""};
    for (const char c : text) {
        if (c == '.') {
            parts.emplace_back();
        } else {
            parts.back() += c;
        }
    }
    return parts;
}

// --inputFormat hic.
int run_hic_input(const Arguments& args) {
    if (args.output_format == "hic") {
        return reject("hic to hic conversion is not supported.");
    }
    std::vector<std::int64_t> resolutions;
    for (const auto& text : args.resolutions) {
        resolutions.push_back(std::stoll(text));
    }
    try {
        if (args.output_format == "cool") {
            // hicConvertFormat.py:124-138. The Python indexes outFileName by
            // the matrix and splits it on dots, so a missing name or a name
            // without an extension raises IndexError there.
            if (args.out_file_names.size() < args.matrices.size()) {
                return reject("Number of input matrices is larger than the number of output "
                              "file names.");
            }
            for (std::size_t i = 0; i < args.matrices.size(); ++i) {
                if (resolutions.empty()) {
                    hicx::hic2cool_convert(args.matrices[i], args.out_file_names[i], 0);
                    continue;
                }
                for (std::size_t j = 0; j < resolutions.size(); ++j) {
                    std::vector<std::string> parts = split_on_dots(args.out_file_names[i]);
                    if (parts.size() < 2) {
                        return reject("The output file name " + args.out_file_names[i] +
                                      " has no extension to insert the resolution before.");
                    }
                    parts[parts.size() - 2] += "_" + args.resolutions[j];
                    std::string name = parts[0];
                    for (std::size_t k = 1; k < parts.size(); ++k) {
                        name += "." + parts[k];
                    }
                    hicx::hic2cool_convert(args.matrices[i], name, resolutions[j]);
                }
            }
            return 0;
        }
        if (args.matrices.size() != args.out_file_names.size()) {
            return reject("Number of input matrices does not match number output "
                          "matrices!: Input matrices " +
                          std::to_string(args.matrices.size()) + "; output matrices " +
                          std::to_string(args.out_file_names.size()));
        }
        if (args.output_format == "mcool") {
            for (std::size_t i = 0; i < args.matrices.size(); ++i) {
                hicx::hic2cool_convert_mcool(args.matrices[i], args.out_file_names[i],
                                             resolutions);
            }
            return 0;
        }
        if (resolutions.size() != 1) {
            return reject("--inputFormat hic with --outputFormat " + args.output_format +
                          " needs exactly one resolution in --resolutions.");
        }
        for (std::size_t i = 0; i < args.matrices.size(); ++i) {
            const std::filesystem::path out(args.out_file_names[i]);
            TemporaryFile temporary{
                (out.parent_path() / ("." + out.filename().string() + ".hic2cool.cool")).string()};
            hicx::hic2cool_convert(args.matrices[i], temporary.path, resolutions[0]);
            Arguments cool = args;
            cool.input_format = "cool";
            cool.matrices = {temporary.path};
            cool.out_file_names = {args.out_file_names[i]};
            cool.resolutions.clear();
            if (args.output_format == "hicpro" && i < args.bed_file_hicpro.size()) {
                cool.bed_file_hicpro = {args.bed_file_hicpro[i]};
            }
            const int status = run(cool);
            if (status != 0) {
                return status;
            }
        }
        return 0;
    } catch (const hicx::Hic2coolExit& exit) {
        // hic2cool's force_exit: the message on stderr, then sys.exit(1).
        std::fprintf(stderr, "%s\n", exit.what());
        return 1;
    }
}

// The resolution groups of a multi resolution cool file, numerically sorted;
// empty for anything else.
std::vector<std::string> mcool_resolutions(const std::string& path) {
    if (path.find("::") != std::string::npos || !hicx::h5::is_hdf5(path)) {
        return {};
    }
    const hicx::h5::File file(path);
    if (!file.exists("/resolutions")) {
        return {};
    }
    std::vector<std::string> groups = file.children("/resolutions");
    std::sort(groups.begin(), groups.end(), [](const std::string& a, const std::string& b) {
        return std::stoll(a) < std::stoll(b);
    });
    return groups;
}

// --hicNormalizations as cool2hic's normalization mode: "auto", "none", or
// the comma separated names to compute, in Juicer's order.
std::string normalization_mode(const Arguments& args) {
    if (one_of("none", args.hic_normalizations)) {
        return "none";
    }
    if (one_of("auto", args.hic_normalizations)) {
        return "auto";
    }
    std::string names;
    for (const auto& norm : {"VC", "VC_SQRT", "KR", "SCALE"}) {
        if (one_of(norm, args.hic_normalizations)) {
            names += (names.empty() ? "" : ",") + std::string(norm);
        }
    }
    return names;
}

// The options of hicx::write_hic, the route of a loaded matrix, which stores
// no vectors, so auto computes all four.
hicx::HicWriteOptions write_options(const Arguments& args, const std::string& mode) {
    hicx::HicWriteOptions options;
    options.version = std::stoi(args.hic_version);
    options.threads = static_cast<int>(std::stoll(args.threads));
    options.normalizations.clear();
    if (mode == "auto") {
        options.normalizations = {"VC", "VC_SQRT", "KR", "SCALE"};
    } else if (mode != "none") {
        for (const auto& norm : {"VC", "VC_SQRT", "KR", "SCALE"}) {
            if (one_of(norm, args.hic_normalizations)) {
                options.normalizations.emplace_back(norm);
            }
        }
    }
    return options;
}

// --outputFormat hic.
//
// A cool or mcool input goes through hic2cool's cool2hic (hicx::cool_to_hic),
// which streams the pixel table, carries stored normalization vectors and
// computes the others; the pixels are the raw counts. Every other input (and
// a cool input cut to one --chromosome) is loaded as a matrix and written by
// hicx::write_hic, which computes the normalizations.
int run_hic_output(const Arguments& args) {
    const std::string mode = normalization_mode(args);
    std::vector<std::int64_t> resolutions;
    for (const auto& text : args.resolutions) {
        resolutions.push_back(std::stoll(text));
    }
    const bool stream = args.input_format == "cool" && args.chromosome.empty();
    for (std::size_t i = 0; i < args.matrices.size(); ++i) {
        if (!stream && args.input_format == "cool" && !mcool_resolutions(args.matrices[i]).empty()) {
            return reject("--chromosome with --outputFormat hic takes one resolution of a multi "
                          "resolution cool file, given as " + args.matrices[i] +
                          "::/resolutions/<resolution>.");
        }
        if (stream) {
            hicx::CoolToHicOptions options;
            options.version = std::stoi(args.hic_version);
            options.threads = static_cast<int>(std::stoll(args.threads));
            options.normalizations = mode;
            const std::vector<std::string> groups = mcool_resolutions(args.matrices[i]);
            std::vector<std::int64_t> chosen;
            for (const auto& group : groups) {
                if (resolutions.empty() || std::find(resolutions.begin(), resolutions.end(),
                                                     std::stoll(group)) != resolutions.end()) {
                    chosen.push_back(std::stoll(group));
                }
            }
            if (!groups.empty() && chosen.empty()) {
                return reject("None of --resolutions is a resolution of " + args.matrices[i]);
            }
            if (chosen.size() > 1 && chosen.size() < groups.size()) {
                // cool2hic writes every group of an mcool file or one of
                // them; a subset of several groups is loaded and written by
                // write_hic below.
                std::vector<Loaded> loaded;
                for (const std::int64_t group : chosen) {
                    Arguments single = args;
                    single.matrices = {args.matrices[i] + "::/resolutions/" + std::to_string(group)};
                    single.load_raw_values = true;
                    loaded.push_back(load_input(single, 0));
                }
                hicx::HicWriteOptions written = write_options(args, mode);
                const auto assembly = loaded.front().metadata.find("genome-assembly");
                if (assembly != loaded.front().metadata.end() && !assembly->second.empty()) {
                    written.genome = assembly->second;
                }
                std::vector<const hicx::MatrixData*> matrices;
                for (const auto& entry : loaded) {
                    matrices.push_back(&entry.data);
                }
                hicx::write_hic(args.out_file_names[i], matrices, {}, written);
                continue;
            }
            if (groups.empty()) {
                options.add_resolutions = resolutions;
            } else if (chosen.size() == 1 && groups.size() > 1) {
                options.resolution = chosen.front();
            }
            try {
                hicx::cool_to_hic(args.matrices[i], args.out_file_names[i], options);
            } catch (const hicx::Hic2coolExit& exit) {
                std::fprintf(stderr, "%s\n", exit.what());
                return 1;
            }
            continue;
        }
        hicx::HicWriteOptions options = write_options(args, mode);
        Arguments raw = args;
        // The pixels of a .hic file are raw counts; a cool input's weights
        // are not applied to them.
        raw.load_raw_values = true;
        Loaded loaded = load_input(raw, i);
        const auto assembly = loaded.metadata.find("genome-assembly");
        if (assembly != loaded.metadata.end() && !assembly->second.empty()) {
            options.genome = assembly->second;
        }
        hicx::write_hic(args.out_file_names[i], {&loaded.data}, resolutions, options);
    }
    return 0;
}

int run(const Arguments& args) {
    if (args.input_format != "hic" && args.output_format != "mcool") {
        if (args.matrices.size() != args.out_file_names.size()) {
            return reject("Number of input matrices does not match number output "
                          "matrices!: Input matrices " +
                          std::to_string(args.matrices.size()) + "; output matrices " +
                          std::to_string(args.out_file_names.size()));
        }
    }
    if (args.input_format == "hic") {
        return run_hic_input(args);
    }
    if (!args.chromosome.empty() && args.input_format == "cool" &&
        args.chromosome.find(':') == std::string::npos) {
        // cooler's fetch raises ValueError on an unknown name; hicmatrix logs
        // it and the load then fails, exit status 1 (cool.py:146-148).
        for (const auto& matrix : args.matrices) {
            const hicx::CoolFile cool(matrix);
            if (!one_of(args.chromosome, cool.chrom_names())) {
                report("ERROR", "Wrong chromosome format. Please check UCSC / ensembl notation.");
                return reject("Error: Unknown sequence label: " + args.chromosome);
            }
        }
    }

    const bool format_was_h5 = args.input_format == "h5";
    const bool apply_correction = !args.store_applied_correction;

    if (args.input_format == "hicpro") {
        if (args.matrices.size() != args.bed_file_hicpro.size()) {
            reject("Number of matrices and associated bed files need to be the same.");
            return reject("Matrices: " + std::to_string(args.matrices.size()) +
                          "; Bed files: " + std::to_string(args.bed_file_hicpro.size()));
        }
    }
    if (args.input_format == "chinput") {
        if (args.matrices.size() != args.rmap_files.size()) {
            return reject("Number of matrices and associated .rmap files need to be the same. "
                          "Matrices: " + std::to_string(args.matrices.size()) +
                          "; .rmap files: " + std::to_string(args.rmap_files.size()));
        }
    }
    if (args.input_format == "2D-text") {
        if (args.resolutions.empty()) {
            return reject("The resolution must be defined via --resolutions");
        }
        if (args.chromosome_sizes.empty()) {
            return reject("The sizes of the chromosomes must be defined via "
                          "--chromosomeSizes.");
        }
    }

    if (args.output_format == "hic") {
        return run_hic_output(args);
    }

    // The Python logged this and carried on, every input matrix rewriting the
    // same output file; HiCExplorer 4 stops before writing anything.
    if (args.output_format == "mcool" && !args.resolutions.empty() && args.matrices.size() > 1) {
        return reject("Please define one matrix and many resolutions which should be created "
                      "or multiple matrices.");
    }

    for (std::size_t i = 0; i < args.matrices.size(); ++i) {
        Loaded loaded = load_input(args, i);

        if (args.output_format == "cool" || args.output_format == "h5" ||
            args.output_format == "homer" || args.output_format == "ginteractions") {
            if (args.output_format == "homer") {
                // triu then maximum with the transpose, not a sum: a sum would
                // double the diagonal.
                loaded.data.matrix = hicx::maximum_with_transpose(loaded.data.matrix);
            } else if (args.output_format == "ginteractions") {
                // Ginteractions.save takes the upper triangle of that same
                // symmetric matrix straight away, so the mirror is never
                // needed. Only the triangle is built.
                loaded.data.matrix =
                    hicx::upper_triangle_after_maximum(loaded.data.matrix);
            }
            const std::string& out = args.out_file_names[i];
            if (args.output_format == "cool") {
                std::map<std::string, std::string> metadata = loaded.metadata;
                hicx::CoolSaveOptions options =
                    cool_options(args, loaded, format_was_h5, args.enforce_integer,
                                 false, metadata, loaded.has_metadata);
                hicx::write_cool(out, loaded.data, options);
            } else if (args.output_format == "h5") {
                hicx::H5SaveOptions options;
                options.symmetric = true;
                hicx::write_hicexplorer_h5(out, loaded.data, options);
            } else if (args.output_format == "homer") {
                hicx::write_homer(out, loaded.data);
            } else {
                hicx::write_ginteractions(out, loaded.data);
            }
        }

        if (args.output_format == "hicpro") {
            if (args.matrices.size() == args.out_file_names.size() &&
                args.out_file_names.size() == args.bed_file_hicpro.size()) {
                // Each contact once, bin1 <= bin2.
                loaded.data.matrix =
                    hicx::upper_triangle_after_maximum(loaded.data.matrix);
                hicx::write_hicpro(args.out_file_names[i], args.bed_file_hicpro[i],
                                   loaded.data);
            } else {
                // The Python builds this message from args.matrix, an attribute
                // that does not exist, so it raises AttributeError instead of
                // exiting cleanly. The port reports the mismatch and exits 1.
                return reject("The number of input matrices, output files and bed "
                              "files does not match: Input: " +
                              std::to_string(args.matrices.size()) + "; Output: " +
                              std::to_string(args.out_file_names.size()) + "; Bed: " +
                              std::to_string(args.bed_file_hicpro.size()));
            }
        } else if (args.output_format == "mcool") {
            if (!args.resolutions.empty()) {
                report("INFO", "Correction factors are removed. They are not valid "
                               "for any new created resolution.");
                // hiCMatrix.setMatrix keeps only the matrix and the bin table,
                // so the nan bins, correction factors and distance counts of
                // the input do not reach the output.
                hicx::MatrixData base;
                base.matrix = loaded.data.matrix;
                base.cut_intervals = loaded.data.cut_intervals;
                const std::int64_t bin_size =
                    hicx::BinTable(base.cut_intervals).bin_size();
                // create_cooler_input of 3.7.6 popped matrix-generated-by,
                // matrix-generated-by-url and genome-assembly out of the one
                // dictionary shared by the resolutions, so only the first
                // resolution carried them. Each resolution gets the full set.
                const std::map<std::string, std::string>& metadata = loaded.metadata;
                // --chromosomeSizes: every resolution, the input one too, is laid
                // out on the chromosome lengths of the file (new in 4.1).
                hicx::ChromosomeLengths genome_sizes;
                if (!args.chromosome_sizes.empty()) {
                    genome_sizes = hicx::read_chromosome_sizes(args.chromosome_sizes);
                }

                for (std::size_t j = 0; j < args.resolutions.size(); ++j) {
                    const std::int64_t resolution = std::stoll(args.resolutions[j]);
                    const std::int64_t merge_factor =
                        bin_size == 0 ? 0 : resolution / bin_size;
                    hicx::MatrixData merged =
                        !genome_sizes.empty()
                            ? hicx::merge_bins_for_resolution(base, merge_factor, genome_sizes)
                        : resolution != bin_size
                            ? hicx::merge_bins_for_resolution(base, merge_factor)
                            : base;
                    hicx::CoolSaveOptions options = cool_options(
                        args, loaded, format_was_h5, args.enforce_integer, j > 0,
                        metadata, loaded.has_metadata);
                    hicx::write_cool(args.out_file_names[0] + "::/resolutions/" +
                                         args.resolutions[j],
                                     merged, options);
                }
            } else {
                const std::int64_t bin_size =
                    hicx::BinTable(loaded.data.cut_intervals).bin_size();
                // This branch builds no output handler metadata at all: it
                // passes neither pHiCInfo nor pHic2CoolVersion
                // (hicConvertFormat.py:338-339). The Python passed no
                // pEnforceInteger either, so the flag was ignored here;
                // HiCExplorer 4 honours it.
                hicx::CoolSaveOptions options;
                options.symmetric = true;
                options.enforce_integer = args.enforce_integer;
                options.apply_correction = apply_correction;
                options.file_was_h5 = format_was_h5;
                options.append = i > 0;
                hicx::write_cool(args.out_file_names[0] + "::/resolutions/" +
                                     std::to_string(bin_size),
                                 loaded.data, options);
            }
        }
    }
    return 0;
}

}  // namespace

int main(int argc, char** argv) {
    const Arguments args = parse_arguments(argc, argv);
    int status = 0;
    try {
        status = run(args);
    } catch (const std::exception& error) {
        std::fprintf(stderr, "hicConvertFormat: %s\n", error.what());
        return 1;
    }
    hicx::report_resource_usage("hicConvertFormat");
    return status;
}
