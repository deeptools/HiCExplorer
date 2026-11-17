// hicAllocateMultimappers: allocation of multimapping Hi-C read pairs by the mHi-C model,
// on the reference genome or on the rearranged genome of called junctions.
//
// New in HiCExplorer 4.2; there is no Python counterpart. The model is the one of mHi-C
// (Zheng, Ay, Keles, eLife 2019; github.com/yezhengSTAT/mHiC, MIT licence), reimplemented
// in libhicx4core (hicx/mhic.hpp, hicx/sv/allocate.hpp). The original is the oracle the
// posteriors are verified against.

#include <algorithm>
#include <cstdio>
#include <string>

#include "hicx/argparse.hpp"
#include "hicx/resource_usage.hpp"
#include "hicx/sv/allocate.hpp"
#include "hicx/version.hpp"

namespace {

const char* const kUsage =
    "usage: hicAllocateMultimappers --samFiles MATE1 MATE2 --outFilePrefix OUTFILEPREFIX\n"
    "                               [--binSize BINSIZE] [--minDistance MINDISTANCE]\n"
    "                               [--uniqueMapq UNIQUEMAPQ] [--chromosomes CHROMOSOMES [CHROMOSOMES ...]]\n"
    "                               [--threshold THRESHOLD] [--splineBins SPLINEBINS]\n"
    "                               [--splinePasses SPLINEPASSES]\n"
    "                               [--priorMinDistance PRIORMINDISTANCE]\n"
    "                               [--priorMaxDistance PRIORMAXDISTANCE] [--biasFile BIASFILE]\n"
    "                               [--priorFile PRIORFILE]\n"
    "                               [--junctions JUNCTIONS [JUNCTIONS ...]] [--minSupport MINSUPPORT]\n"
    "                               [--derivativeWindow DERIVATIVEWINDOW] [--walks WALKS]\n"
    "                               [--walkAnchors {all,adjacent}] [--noBam]\n"
    "                               [--allocatedMapq ALLOCATEDMAPQ] [--mhicDirectory MHICDIRECTORY]\n"
    "                               [--threads THREADS] [--help] [--version]\n";

const char* const kHelp =
    "\n"
    "Allocates multimapping Hi-C read pairs to one of their candidate positions with the\n"
    "generative model of mHi-C (Zheng, Ay and Keles, eLife 2019). A mate is multimapping when\n"
    "the aligner lists alternative hits (XA tag); all combinations of the hits of the two\n"
    "mates are candidate contacts. The candidates are binned. The prior of a candidate bin pair\n"
    "is the contact probability at its genomic distance, estimated from the uniquely mapped\n"
    "read pairs (equal occupancy distance bins, a cubic smoothing spline, an isotonic fit,\n"
    "two passes). The posterior of every candidate follows from an EM that weighs the prior,\n"
    "the contact counts of the unique read pairs and the other multimapping read pairs. A\n"
    "candidate with a posterior above --threshold is the allocation of the read pair.\n"
    "\n"
    "With --junctions the distance of the prior is computed on the rearranged genome: when two\n"
    "positions lie on the retained sides of the two breakends of a junction (within\n"
    "--derivativeWindow bp of the breakend), they are |x - A| + |y - B| + 1 bp apart on the\n"
    "derivative chromosome, and the prior uses the smaller of this and the reference\n"
    "distance. Candidates near a breakend are then placed by their derivative distance.\n"
    "\n"
    "Required arguments:\n"
    "  --samFiles MATE1 MATE2, -s MATE1 MATE2\n"
    "                        The two per-mate BAM files of the library: the same reads in the\n"
    "                        same order, aligned with alternative hits in the XA tag.\n"
    "  --outFilePrefix OUTFILEPREFIX, -o OUTFILEPREFIX\n"
    "                        Prefix of the output files: .posteriors.tsv, .allocations.tsv,\n"
    "                        .prior.tsv, .summary.tsv and .mate1.bam / .mate2.bam.\n"
    "\n"
    "Optional arguments:\n"
    "  --binSize BINSIZE     Size of the bins of the contacts in bp. (Default: 10000).\n"
    "  --minDistance MINDISTANCE\n"
    "                        Intra-chromosomal candidates closer than this are not contacts.\n"
    "                        (Default: 2 x binSize).\n"
    "  --uniqueMapq UNIQUEMAPQ\n"
    "                        A mate is unique with a mapping quality above this value and no\n"
    "                        XA tag. Mates below it without XA drop the pair. (Default: 24).\n"
    "  --chromosomes CHROMOSOMES [CHROMOSOMES ...]\n"
    "                        Chromosomes of the contacts. (Default: all references).\n"
    "  --threshold THRESHOLD\n"
    "                        A posterior above this allocates the pair. (Default: 0.5).\n"
    "  --splineBins SPLINEBINS\n"
    "                        Equal occupancy distance bins of the prior. (Default: 150).\n"
    "  --splinePasses SPLINEPASSES\n"
    "                        Spline passes of the prior; the contacts that are outliers of the\n"
    "                        previous pass are left out. (Default: 2).\n"
    "  --priorMinDistance PRIORMINDISTANCE\n"
    "                        Contacts at most this far apart do not enter the prior.\n"
    "                        (Default: binSize).\n"
    "  --priorMaxDistance PRIORMAXDISTANCE\n"
    "                        Contacts farther than this do not enter the prior. (Default: no limit).\n"
    "  --biasFile BIASFILE   Bias of the bins (chromosome, midpoint, bias), as written by ICE or\n"
    "                        KR normalisation of mHi-C; used in the outlier test of the prior.\n"
    "  --priorFile PRIORFILE\n"
    "                        Use this prior (distance and probability per line) instead of\n"
    "                        fitting one.\n"
    "  --junctions JUNCTIONS [JUNCTIONS ...]\n"
    "                        Junction tables of hicFindJunctions: the distance prior is\n"
    "                        computed on the rearranged genome.\n"
    "  --minSupport MINSUPPORT\n"
    "                        Junctions with fewer deduplicated molecules are not used. (Default: 3).\n"
    "  --derivativeWindow DERIVATIVEWINDOW\n"
    "                        Reach of a breakend on its retained side in bp. (Default: 2000000).\n"
    "  --walks WALKS         Molecule walk table (format hicexplorer-walks, as written by\n"
    "                        hicMoleculeWalks --outWalks, optionally gzip). All unique\n"
    "                        segments of a molecule are anchors of its multimapping\n"
    "                        segments, see below.\n"
    "  --walkAnchors {all,adjacent}\n"
    "                        With --walks: all unique segments of the molecule anchor a\n"
    "                        segment (default), or only the nearest unique segment on each\n"
    "                        side in the walk.\n"
    "  --noBam               Do not write the BAM files.\n"
    "  --allocatedMapq ALLOCATEDMAPQ\n"
    "                        Mapping quality of an allocated mate that is moved. (Default: 30).\n"
    "  --mhicDirectory MHICDIRECTORY\n"
    "                        Write the files of the mHi-C pipeline into this directory\n"
    "                        (sample.validPairs and the tables of its step 4).\n"
    "  --threads THREADS, -t THREADS\n"
    "                        Number of threads to use. (Default: 4).\n"
    "  --help, -h            show this help message and exit\n"
    "  --version             show program's version number and exit\n"
    "\n"
    "Output tables: .posteriors.tsv has the format of mHi-C (read name, chromosome, bin,\n"
    "chromosome, bin, posterior); .allocations.tsv has one row per multimapping read pair\n"
    "(kind, valid candidates, bin pairs, status, allocated bin pair, posterior and the\n"
    "candidate of each mate: 0 the primary alignment, i the i-th XA hit).\n"
    "\n"
    "With --walks the prior of a candidate of a multimapping segment is the product of the\n"
    "contact probabilities (prior, unique counts and EM as above) between the candidate and every\n"
    "unique segment of the same molecule; with one unique segment (the mate of a read pair) this\n"
    "is the model above. Multimapping segments that are not the primary alignment of a mate\n"
    "(for example the 3' piece of a mate after a ligation) are allocated for the first time; they\n"
    "are listed in PREFIX.walk_allocations.tsv. The BAM files change as without --walks.\n";

}  // namespace

int main(int argc, char** argv) {
    namespace cli = hicx::cli;
    cli::Parser parser("hicAllocateMultimappers", "Allocates multimapping Hi-C read pairs with the mHi-C model.");
    parser.set_usage(kUsage).set_help(kHelp).set_version_string(hicx::kVersion);

    cli::ArgumentGroup& required = parser.group("Required arguments");
    required.add({"--samFiles", "-s"}).nargs("2").input({"bam"}).help("The two per-mate BAM files.");
    required.add({"--outFilePrefix", "-o"}).required().help("Prefix of the output files.");

    cli::ArgumentGroup& optional = parser.group("Optional arguments");
    optional.add({"--binSize"}).type("int").default_value(10000).help("Size of the bins in bp.");
    optional.add({"--minDistance"}).type("int").help("Intra-chromosomal candidates closer than this are dropped.");
    optional.add({"--uniqueMapq"}).type("int").default_value(24).help("Unique mates have a MAPQ above this value.");
    optional.add({"--chromosomes"}).nargs("+").help("Chromosomes of the contacts.");
    optional.add({"--threshold"}).type("float").default_value(0.5).help("Posterior above which a pair is allocated.");
    optional.add({"--splineBins"}).type("int").default_value(150).help("Equal occupancy distance bins of the prior.");
    optional.add({"--splinePasses"}).type("int").default_value(2).help("Spline passes of the prior.");
    optional.add({"--priorMinDistance"}).type("int").help("Contacts at most this far apart do not enter the prior.");
    optional.add({"--priorMaxDistance"}).type("int").help("Contacts farther than this do not enter the prior.");
    optional.add({"--biasFile"}).input({"tsv"}).help("Bias of the bins.");
    optional.add({"--priorFile"}).input({"tsv"}).help("A prior instead of a fitted one.");
    optional.add({"--junctions"}).nargs("+").input({"tsv"}).help("Junction tables of hicFindJunctions.");
    optional.add({"--minSupport"}).type("int").default_value(3).help("Minimum deduplicated molecules of a junction.");
    optional.add({"--derivativeWindow"}).type("int").default_value(2000000).help("Reach of a breakend in bp.");
    optional.add({"--noBam"}).action(cli::Action::StoreTrue).help("Do not write the BAM files.");
    optional.add({"--allocatedMapq"}).type("int").default_value(30).help("MAPQ of a moved mate.");
    optional.add({"--walks"}).input({"tsv"}).help("Molecule walk table (hicMoleculeWalks --outWalks).");
    optional.add({"--walkAnchors"}).choices({"all", "adjacent"}).default_value("all")
        .help("Anchors of a segment: all unique segments of its molecule, or the nearest one on each side.");
    optional.add({"--mhicDirectory"}).help("Directory for the files of the mHi-C pipeline.");
    optional.add({"--threads", "-t"}).type("int").default_value(4).help("Number of threads to use.");
    optional.add({"--help", "-h"}).action(cli::Action::Help).help("show this help message and exit");
    optional.add({"--version"}).version(std::string("%(prog)s ") + hicx::kVersion);

    const cli::Namespace ns = parser.parse(argc, argv);
    hicx::sv::AllocateOptions options;
    if (ns.given("samFiles")) {
        const std::vector<std::string> sam = ns.strs("samFiles");
        options.mate1 = sam.at(0);
        options.mate2 = sam.at(1);
    } else if (!ns.given("walks")) {
        std::fprintf(stderr, "hicAllocateMultimappers: error: the following arguments are required: --samFiles/-s\n");
        return 2;
    }
    if (ns.given("walks")) {
        options.walks = ns.str("walks");
    }
    options.walk_adjacent_anchors = ns.str("walkAnchors") == "adjacent";
    options.out_prefix = ns.str("outFilePrefix");
    options.bin_size = ns.integer("binSize");
    if (ns.given("minDistance")) {
        options.min_distance = ns.integer("minDistance");
    }
    options.unique_mapq = static_cast<std::int32_t>(ns.integer("uniqueMapq"));
    if (ns.given("chromosomes")) {
        options.chromosomes = ns.strs("chromosomes");
    }
    options.threshold = ns.real("threshold");
    options.spline_bins = static_cast<int>(ns.integer("splineBins"));
    options.passes = static_cast<int>(ns.integer("splinePasses"));
    if (ns.given("priorMinDistance")) {
        options.prior_min_distance = ns.integer("priorMinDistance");
    }
    if (ns.given("priorMaxDistance")) {
        options.prior_max_distance = ns.integer("priorMaxDistance");
    }
    if (ns.given("biasFile")) {
        options.bias_file = ns.str("biasFile");
    }
    if (ns.given("priorFile")) {
        options.prior_file = ns.str("priorFile");
    }
    if (ns.given("junctions")) {
        options.junctions = ns.strs("junctions");
    }
    options.min_support = ns.integer("minSupport");
    options.derivative_window = ns.integer("derivativeWindow");
    options.write_bam = !ns.flag("noBam");
    options.allocated_mapq = static_cast<std::int32_t>(ns.integer("allocatedMapq"));
    if (ns.given("mhicDirectory")) {
        options.mhic_dir = ns.str("mhicDirectory");
    }
    options.threads = static_cast<unsigned int>(std::max<std::int64_t>(1, ns.integer("threads")));
    if (options.bin_size < 1 || options.spline_bins < 4 || options.passes < 1) {
        std::fprintf(stderr, "hicAllocateMultimappers: --binSize must be positive, --splineBins at least 4 and --splinePasses at least 1\n");
        return 2;
    }

    try {
        const hicx::sv::AllocateResult result = hicx::sv::allocate_multimappers(options);
        std::fputs(result.summary.c_str(), stdout);
    } catch (const std::exception& error) {
        std::fprintf(stderr, "hicAllocateMultimappers: %s\n", error.what());
        return 1;
    }
    hicx::report_resource_usage("hicAllocateMultimappers");
    return 0;
}
