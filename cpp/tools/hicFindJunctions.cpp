// hicFindJunctions: de novo genomic junctions from Hi-C split reads.
//
// New in HiCExplorer 4.2; there is no Python counterpart. The algorithm is the
// read level junction caller of the Hi-C discarded reads work (call_junctions.py
// of that repository, the oracle the output is verified against) and lives in
// libhicx4core, namespace hicx::sv, where the other read level SV tools reuse it
// (hicx/sv/junction_caller.hpp).

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <string>
#include <vector>

#include "hicx/argparse.hpp"
#include "hicx/resource_usage.hpp"
#include "hicx/sv/enzyme.hpp"
#include "hicx/sv/junction_caller.hpp"
#include "hicx/version.hpp"

namespace {

const char* const kUsage =
    "usage: hicFindJunctions --bam BAM --reference REFERENCE --outFileName OUTFILENAME\n"
    "                        [--enzyme {arima,arima4,mboi,dpnii,nlaiii,hindiii,none}]\n"
    "                        [--regions REGIONS [REGIONS ...]]\n"
    "                        [--clipWindow CLIPWINDOW]\n"
    "                        [--clusterDistance CLUSTERDISTANCE]\n"
    "                        [--minSupport MINSUPPORT] [--chunkSize CHUNKSIZE]\n"
    "                        [--threads THREADS]\n"
    "                        [--help] [--version]\n";

const char* const kHelp =
    "\n"
    "Finds genomic junctions (candidate structural variant breakpoints) in Hi-C split\n"
    "reads. A read with a supplementary alignment (SA tag) gives a junction between\n"
    "every two consecutive aligned pieces. Junctions that are Hi-C ligations are\n"
    "removed: those with a ligation motif of the enzyme next to the split point in the\n"
    "read, and those with a restriction site of the enzyme next to both breakends in\n"
    "the reference. The remaining junctions are clustered and PCR duplicates are\n"
    "collapsed.\n"
    "\n"
    "Required arguments:\n"
    "  --bam BAM, -b BAM     Coordinate sorted and indexed BAM file of the Hi-C reads\n"
    "                        (all mates in one file), aligned with SA tags.\n"
    "  --reference REFERENCE, -r REFERENCE\n"
    "                        Indexed reference FASTA the reads were aligned to.\n"
    "  --outFileName OUTFILENAME, -o OUTFILENAME\n"
    "                        Output table (tab separated).\n"
    "\n"
    "Optional arguments:\n"
    "  --enzyme {arima,arima4,mboi,dpnii,nlaiii,hindiii,none}\n"
    "                        Restriction enzyme of the protocol. 'none' (Micro-C,\n"
    "                        Omni-C) switches both ligation tests off. (Default: arima).\n"
    "  --regions REGIONS [REGIONS ...]\n"
    "                        Only reads overlapping these regions (chr or\n"
    "                        chr:start-end, 1-based). Default: all reference\n"
    "                        sequences of the BAM header.\n"
    "  --clipWindow CLIPWINDOW\n"
    "                        Realign soft clips of at least 20 bp whose clipped part\n"
    "                        has no confident SA piece within this many bp of the\n"
    "                        clip point (ungapped, both strands, unique best hit).\n"
    "                        0 switches the realignment off. (Default: 0).\n"
    "  --clusterDistance CLUSTERDISTANCE\n"
    "                        Junctions with the same chromosomes and sides whose\n"
    "                        positions differ by at most this many bp form one call.\n"
    "                        (Default: 10).\n"
    "  --minSupport MINSUPPORT\n"
    "                        Minimum number of distinct molecules of a call.\n"
    "                        (Default: 2).\n"
    "  --chunkSize CHUNKSIZE\n"
    "                        Length in bp of the reference pieces that are processed as\n"
    "                        one task. The output does not depend on it. (Default: 8000000).\n"
    "  --threads THREADS, -t THREADS\n"
    "                        Number of threads to use. (Default: 4).\n"
    "  --help, -h            show this help message and exit\n"
    "  --version             show program's version number and exit\n"
    "\n"
    "Output columns: chrom1, pos1, side1, chrom2, pos2, side2 (0-based breakends; side L:\n"
    "the retained sequence lies left of pos, R: right of pos), type, support_dedup\n"
    "(distinct molecules), support_reads, gap (positive: inserted bases, negative:\n"
    "microhomology), partners1, partners2 (calls sharing the breakend's 50 bp bin; one\n"
    "or two for a genomic breakend, many for ligation and repeat hubs). The first line\n"
    "lists the read counts of the filters.\n";

}  // namespace

int main(int argc, char** argv) {
    namespace cli = hicx::cli;
    cli::Parser parser("hicFindJunctions",
                       "Finds genomic junctions (candidate structural variant breakpoints) in Hi-C split reads.");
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
    optional.add({"--clipWindow"})
        .type("int")
        .default_value(0)
        .help("Realign soft clips within this many bp of the clip point; 0 is off.");
    optional.add({"--clusterDistance"})
        .type("int")
        .default_value(10)
        .help("Junctions within this many bp form one call.");
    optional.add({"--minSupport"})
        .type("int")
        .default_value(2)
        .help("Minimum number of distinct molecules of a call.");
    optional.add({"--chunkSize"})
        .type("int")
        .default_value(8000000)
        .help("Length in bp of the reference pieces processed as one task; the output does not depend on it.");
    optional.add({"--threads", "-t"}).type("int").default_value(4).help("Number of threads to use.");
    optional.add({"--help", "-h"}).action(cli::Action::Help).help("show this help message and exit");
    optional.add({"--version"}).version(std::string("%(prog)s ") + hicx::kVersion);

    const cli::Namespace ns = parser.parse(argc, argv);
    hicx::sv::JunctionCallOptions options;
    options.bam = ns.str("bam");
    options.reference = ns.str("reference");
    options.enzyme = ns.str("enzyme");
    if (ns.given("regions")) {
        options.regions = ns.strs("regions");
    }
    options.clip_window = static_cast<std::int32_t>(ns.integer("clipWindow"));
    options.cluster_distance = static_cast<std::int32_t>(ns.integer("clusterDistance"));
    options.min_support = static_cast<std::int32_t>(ns.integer("minSupport"));
    options.chunk_bp = ns.integer("chunkSize");
    if (options.chunk_bp < 1) {
        std::fprintf(stderr, "hicFindJunctions: --chunkSize must be at least 1\n");
        return 2;
    }
    options.threads = static_cast<unsigned int>(std::max<std::int64_t>(1, ns.integer("threads")));
    const std::string out_file = ns.str("outFileName");

    try {
        std::ofstream create(out_file, std::ios::binary | std::ios::trunc);
        if (!create) {
            std::fprintf(stderr, "hicFindJunctions: cannot write '%s'\n", out_file.c_str());
            return 1;
        }
        const hicx::sv::JunctionCallResult result = hicx::sv::call_junctions(options);
        create << hicx::sv::format_junction_table(result);
        create.close();
        std::fprintf(stderr, "hicFindJunctions: %zu calls (%zu clusters before the support filter)\n",
                     result.calls.size(), result.clusters);
    } catch (const std::exception& error) {
        std::fprintf(stderr, "hicFindJunctions: %s\n", error.what());
        return 1;
    }
    hicx::report_resource_usage("hicFindJunctions");
    return 0;
}
