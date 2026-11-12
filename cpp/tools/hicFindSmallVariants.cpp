// hicFindSmallVariants: small indels and tandem duplications (ITDs) from Hi-C reads.
//
// New in HiCExplorer 4.2; there is no Python counterpart. The algorithm is
// call_small_indels.py of the Hi-C discarded reads work, the oracle the output is
// verified against, and lives in libhicx4core, namespace hicx::sv
// (hicx/sv/small_variants.hpp).

#include <algorithm>
#include <cstdio>
#include <fstream>
#include <string>

#include "hicx/argparse.hpp"
#include "hicx/resource_usage.hpp"
#include "hicx/sv/small_variants.hpp"
#include "hicx/version.hpp"

namespace {

const char* const kUsage =
    "usage: hicFindSmallVariants --bam BAM --reference REFERENCE --outFileName OUTFILENAME\n"
    "                            [--enzyme {arima,arima4,mboi,dpnii,nlaiii,hindiii,none}]\n"
    "                            [--regions REGIONS [REGIONS ...]]\n"
    "                            [--minLength MINLENGTH] [--minSupport MINSUPPORT]\n"
    "                            [--chunkSize CHUNKSIZE] [--threads THREADS]\n"
    "                            [--help] [--version]\n";

const char* const kHelp =
    "\n"
    "Finds small insertions, deletions and tandem duplications (ITDs) of about 3 bp to\n"
    "1 kb in Hi-C reads, below the size where the aligner splits a read. An event is an\n"
    "insertion or deletion inside one alignment (CIGAR I or D), or a soft clip whose\n"
    "bases continue elsewhere in the local reference (after a gap: deletion, before the\n"
    "clip point: tandem duplication); a clip that matches nothing nearby is an insertion\n"
    "of unknown sequence (INS?). Soft clips next to a Hi-C ligation motif are skipped.\n"
    "Supporting molecules are collapsed by the outer read ends. The allele fraction is\n"
    "the share of molecules whose read contains the 20-mer across the event among those\n"
    "that contain it or the reference 20-mer at the same point.\n"
    "\n"
    "Required arguments:\n"
    "  --bam BAM, -b BAM     Coordinate sorted and indexed BAM file of the Hi-C reads\n"
    "                        (all mates in one file).\n"
    "  --reference REFERENCE, -r REFERENCE\n"
    "                        Indexed reference FASTA the reads were aligned to.\n"
    "  --outFileName OUTFILENAME, -o OUTFILENAME\n"
    "                        Output table (tab separated).\n"
    "\n"
    "Optional arguments:\n"
    "  --enzyme {arima,arima4,mboi,dpnii,nlaiii,hindiii,none}\n"
    "                        Restriction enzyme of the protocol. 'none' (Micro-C,\n"
    "                        Omni-C) skips no clip. (Default: arima).\n"
    "  --regions REGIONS [REGIONS ...]\n"
    "                        Only reads overlapping these regions (chr or\n"
    "                        chr:start-end, 1-based). Default: all reference\n"
    "                        sequences of the BAM header.\n"
    "  --minLength MINLENGTH\n"
    "                        Smallest event in bp. (Default: 3).\n"
    "  --minSupport MINSUPPORT\n"
    "                        Minimum number of distinct molecules of an event.\n"
    "                        (Default: 2).\n"
    "  --chunkSize CHUNKSIZE\n"
    "                        Length in bp of the reference pieces that are processed as\n"
    "                        one task. The output does not depend on it. (Default: 8000000).\n"
    "  --threads THREADS, -t THREADS\n"
    "                        Number of threads to use. (Default: 4).\n"
    "  --help, -h            show this help message and exit\n"
    "  --version             show program's version number and exit\n"
    "\n"
    "Output columns: chrom, start0 (0-based), type (DEL, DUP, INS, INS?), length, ins_seq\n"
    "(INS only), support (distinct molecules), cigar_reads, clip_reads, ref_reads\n"
    "(molecules with the reference 20-mer), af (allele fraction), flag\n"
    "(ligation_fillin? for a 4 bp event that is a rotation of a restriction site fill-in).\n";

}  // namespace

int main(int argc, char** argv) {
    namespace cli = hicx::cli;
    cli::Parser parser("hicFindSmallVariants",
                       "Finds small insertions, deletions and tandem duplications (ITDs) in Hi-C reads.");
    parser.set_usage(kUsage).set_help(kHelp).set_version_string(hicx::kVersion);

    cli::ArgumentGroup& required = parser.group("Required arguments");
    required.add({"--bam", "-b"})
        .required()
        .input({"bam"})
        .help("Coordinate sorted and indexed BAM file of the Hi-C reads.");
    required.add({"--reference", "-r"})
        .required()
        .input({"fasta"})
        .help("Indexed reference FASTA the reads were aligned to.");
    required.add({"--outFileName", "-o"})
        .required()
        .output({"tsv"})
        .help("Output table (tab separated).");

    cli::ArgumentGroup& optional = parser.group("Optional arguments");
    optional.add({"--enzyme"})
        .choices({"arima", "arima4", "mboi", "dpnii", "nlaiii", "hindiii", "none"})
        .default_value("arima")
        .help("Restriction enzyme of the protocol.");
    optional.add({"--regions"}).nargs("+").help("Only reads overlapping these regions.");
    optional.add({"--minLength"}).type("int").default_value(3).help("Smallest event in bp.");
    optional.add({"--minSupport"})
        .type("int")
        .default_value(2)
        .help("Minimum number of distinct molecules of an event.");
    optional.add({"--chunkSize"})
        .type("int")
        .default_value(8000000)
        .help("Length in bp of the reference pieces processed as one task; the output does not depend on it.");
    optional.add({"--threads", "-t"}).type("int").default_value(4).help("Number of threads to use.");
    optional.add({"--help", "-h"}).action(cli::Action::Help).help("show this help message and exit");
    optional.add({"--version"}).version(std::string("%(prog)s ") + hicx::kVersion);

    const cli::Namespace ns = parser.parse(argc, argv);
    hicx::sv::SmallVariantOptions options;
    options.bam = ns.str("bam");
    options.reference = ns.str("reference");
    options.enzyme = ns.str("enzyme");
    if (ns.given("regions")) {
        options.regions = ns.strs("regions");
    }
    options.min_length = static_cast<std::int32_t>(ns.integer("minLength"));
    options.min_support = static_cast<std::int32_t>(ns.integer("minSupport"));
    options.chunk_bp = ns.integer("chunkSize");
    if (options.chunk_bp < 1) {
        std::fprintf(stderr, "hicFindSmallVariants: --chunkSize must be at least 1\n");
        return 2;
    }
    options.threads = static_cast<unsigned int>(std::max<std::int64_t>(1, ns.integer("threads")));
    const std::string out_file = ns.str("outFileName");

    try {
        std::ofstream create(out_file, std::ios::binary | std::ios::trunc);
        if (!create) {
            std::fprintf(stderr, "hicFindSmallVariants: cannot write '%s'\n", out_file.c_str());
            return 1;
        }
        const hicx::sv::SmallVariantResult result = hicx::sv::call_small_variants(options);
        create << hicx::sv::format_small_variant_table(result);
        create.close();
        std::fprintf(stderr, "hicFindSmallVariants: %zu events with support >= %d\n", result.calls.size(),
                     static_cast<int>(options.min_support));
    } catch (const std::exception& error) {
        std::fprintf(stderr, "hicFindSmallVariants: %s\n", error.what());
        return 1;
    }
    hicx::report_resource_usage("hicFindSmallVariants");
    return 0;
}
