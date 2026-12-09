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
#include "hicx/sv/resource_options.hpp"
#include "hicx/version.hpp"

namespace {

const char* const kUsageHead =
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
    "                               [--candidates {all,bestScore}] [--scoreTolerance SCORETOLERANCE]\n"
    "                               [--allocatedMapq ALLOCATEDMAPQ] [--unallocatedMapq UNALLOCATEDMAPQ]\n"
    "                               [--mhicDirectory MHICDIRECTORY]\n"
    "                               [--segments SEGMENTS] [--segmentsFromJunctions]\n"
    "                               [--segmentMinLength SEGMENTMINLENGTH] [--segmentMaxLength SEGMENTMAXLENGTH]\n"
    "                               [--segmentSiteTolerance SEGMENTSITETOLERANCE]\n"
    "                               [--segmentAllocation {em,uniform}]\n"
    "                               [--originalCopies ORIGINALCOPIES] [--segmentTestWindow SEGMENTTESTWINDOW]\n"
    "                               [--anchorTolerance ANCHORTOLERANCE]\n";

const char* const kUsageTail =
    "                               [--regionMinSupport REGIONMINSUPPORT] [--dropProblemRegions]\n"
    "                               [--threads THREADS] [--help] [--version]\n";

const char* const kHelpHead =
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
    "With --segments (new in HiCExplorer 4.1) a table of duplicated or inserted segments is read: stretches of the\n"
    "reference that the sample carries at the original locus and at one or more other sites. Their reads map\n"
    "uniquely to the one reference copy, but each read pair with a mate in a segment comes from one of the copies.\n"
    "The candidates of such a pair are the copies; the contact probability of the other mate follows from the distance\n"
    "along the derivative chromosomes (the reference with the copies inserted). An EM over all pairs of a segment\n"
    "estimates the weight of each copy (its share of the contacts of the segment) and the posterior of each pair;\n"
    "pairs with a mate that crosses the junction of a copy (split read) are anchored to that copy. The mate of the\n"
    "allocated copy is moved to the derivative position, written in the reference frame of its partner. The tables\n"
    ".segments.tsv, .segmentShares.tsv (weights, estimated copies, test of the presence of each copy) and\n"
    ".segmentPairs.tsv are written.\n"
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
    "  --candidates {all,bestScore}\n"
    "                        Candidate positions of a multimapping mate. all: the primary alignment and every\n"
    "                        XA hit, as mHi-C does. bestScore: only the alignments whose score (aligned query\n"
    "                        bases - 5 * NM) is within --scoreTolerance of the best one; the contact model\n"
    "                        decides among these only. (Default: all).\n"
    "  --scoreTolerance SCORETOLERANCE\n"
    "                        Score difference to the best alignment that --candidates bestScore still accepts.\n"
    "                        (Default: 0).\n"
    "  --allocatedMapq ALLOCATEDMAPQ\n"
    "                        Mapping quality of an allocated multimapping mate, moved or not. (Default: 30).\n"
    "  --unallocatedMapq UNALLOCATEDMAPQ\n"
    "                        Mapping quality of the multimapping mates (mates with an XA tag) of pairs that\n"
    "                        are not allocated. (Default: unchanged).\n"
    "  --mhicDirectory MHICDIRECTORY\n"
    "                        Write the files of the mHi-C pipeline into this directory\n"
    "                        (sample.validPairs and the tables of its step 4).\n"
    "  --segments SEGMENTS   New in HiCExplorer 4.1. Table (TSV) with one line per copy of a segment: segment, chrom, start,\n"
    "                        end, siteChrom, sitePos, orientation[, label]. start is 0-based and end exclusive, sitePos is\n"
    "                        0-based (the copy lies before this base), orientation is + or -. The original locus is\n"
    "                        implicit; lines with the same segment name add copies. Lines starting with # and a header\n"
    "                        starting with 'segment' are skipped.\n"
    "  --segmentsFromJunctions\n"
    "                        New in HiCExplorer 4.1. Derive the segments from the --junctions tables (with --minSupport):\n"
    "                        two junctions that join the two sides of one site to the two ends of one segment are an\n"
    "                        insertion (forward or reverse), one junction that joins the right end of a stretch to its\n"
    "                        start on one chromosome is a tandem duplication. The segments used are written to\n"
    "                        .segments.tsv; they are added to those of --segments.\n"
    "  --segmentMinLength SEGMENTMINLENGTH, --segmentMaxLength SEGMENTMAXLENGTH\n"
    "                        Length range in bp of the derived segments. (Default: 1000 to 10000000).\n"
    "  --segmentSiteTolerance SEGMENTSITETOLERANCE\n"
    "                        The two breakends at an insertion site may be this far apart (target site duplication or\n"
    "                        small deletion); derived segments whose ends differ by less are one segment. (Default: 1000).\n"
    "  --segmentAllocation {em,uniform}\n"
    "                        em: weights of the copies by EM. uniform: equal weights and no anchors, the control of\n"
    "                        the evaluation. (Default: em).\n"
    "  --originalCopies ORIGINALCOPIES\n"
    "                        Copies of the original locus in the sample; estimated_copies of a site is this number times\n"
    "                        the weight of the site over the weight of the original locus. (Default: 2).\n"
    "  --segmentTestWindow SEGMENTTESTWINDOW\n"
    "                        Half width in bp of the window around a site in which the partners of the segment mates are\n"
    "                        counted for the presence test; the controls are windows of this size shifted along the\n"
    "                        chromosome (mirrored at the segment when site and segment share the chromosome).\n"
    "                        (Default: 500000).\n"
    "  --anchorTolerance ANCHORTOLERANCE\n"
    "                        A mate that lies within this distance of a segment edge and has a supplementary alignment\n"
    "                        within this distance of the site of a copy crosses its junction. (Default: 200).\n";

const char* const kHelpRegions =
    "  --regionMinSupport REGIONMINSUPPORT\n"
    "                        With intervals: a junction of --junctions with a breakend in an\n"
    "                        interval is used with the smaller of --minSupport and this number\n"
    "                        of molecules. Default: 0 (the same threshold everywhere).\n"
    "  --dropProblemRegions  Do not allocate the multimapping pairs that have a candidate in a\n"
    "                        problem region (--problemFile, resources of the role problem)\n"
    "                        instead of marking them.\n";

const char* const kHelpTail =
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
    "are listed in PREFIX.walk_allocations.tsv. The BAM files change as without --walks.\n"
    "\n"
    "Search modes: with intervals (--regionsFile or region resources) only the multimapping\n"
    "pairs that have a valid candidate position in an interval are allocated (status\n"
    "outside_regions for the others; the unique contacts and the prior always use every\n"
    "chromosome); with --regionsMode relax every pair is allocated. The column in_region is\n"
    "added to .allocations.tsv with intervals and in_problem_region with problem regions\n"
    "(1: a valid candidate position lies in them). A position is the start of the alignment\n"
    "plus half its aligned length. Sequence resources and --classify are not used by this tool;\n"
    "--species has no effect.\n";

}  // namespace

int main(int argc, char** argv) {
    namespace cli = hicx::cli;
    cli::Parser parser("hicAllocateMultimappers", "Allocates multimapping Hi-C read pairs with the mHi-C model.");
    // the shared usage lines are indented for a shorter program name
    std::string resource_usage = hicx::sv::resource_usage_text(false);
    for (std::size_t at = resource_usage.find("\n  "); at != std::string::npos; at = resource_usage.find("\n  ", at + 7)) {
        resource_usage.insert(at + 1, "      ");
    }
    resource_usage.insert(0, "      ");
    const std::string usage = std::string(kUsageHead) + resource_usage + kUsageTail;
    const std::string help_text = std::string(kHelpHead) + hicx::sv::resource_help_text(false) + kHelpRegions + kHelpTail;
    parser.set_usage(usage).set_help(help_text).set_version_string(hicx::kVersion);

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
    optional.add({"--candidates"}).choices({"all", "bestScore"}).default_value("all").help("Candidate positions of a multimapping mate.");
    optional.add({"--scoreTolerance"}).type("int").default_value(0).help("Score difference to the best alignment accepted by --candidates bestScore.");
    optional.add({"--walks"}).input({"tsv"}).help("Molecule walk table (hicMoleculeWalks --outWalks).");
    optional.add({"--walkAnchors"}).choices({"all", "adjacent"}).default_value("all")
        .help("Anchors of a segment: all unique segments of its molecule, or the nearest one on each side.");
    optional.add({"--allocatedMapq"}).type("int").default_value(30).help("MAPQ of an allocated multimapping mate.");
    optional.add({"--unallocatedMapq"}).type("int").default_value(-1).help("MAPQ of the multimapping mates of unallocated pairs.");
    optional.add({"--mhicDirectory"}).help("Directory for the files of the mHi-C pipeline.");
    optional.add({"--segments"}).input({"tsv"}).help("Table of duplicated or inserted segments and their copies.");
    optional.add({"--segmentsFromJunctions"}).action(cli::Action::StoreTrue).help("Derive the segments from the --junctions tables.");
    optional.add({"--segmentMinLength"}).type("int").default_value(1000).help("Minimum length of a derived segment in bp.");
    optional.add({"--segmentMaxLength"}).type("int").default_value(10000000).help("Maximum length of a derived segment in bp.");
    optional.add({"--segmentSiteTolerance"}).type("int").default_value(1000).help("Distance of the two breakends of a site in bp.");
    optional.add({"--segmentAllocation"}).choices({"em", "uniform"}).default_value("em").help("Weights of the copies: EM or equal (control).");
    optional.add({"--originalCopies"}).type("float").default_value(2.0).help("Copies of the original locus, for the copy number estimate.");
    optional.add({"--segmentTestWindow"}).type("int").default_value(500000).help("Half width of the window of the presence test in bp.");
    optional.add({"--anchorTolerance"}).type("int").default_value(200).help("Distance of a split read to breakend and segment edge in bp.");
    optional.add({"--regionMinSupport"})
        .type("int")
        .default_value(0)
        .help("Inside an interval a junction needs the smaller of --minSupport and this number of molecules.");
    optional.add({"--dropProblemRegions"})
        .action(cli::Action::StoreTrue)
        .help("Do not allocate the pairs with a candidate in a problem region instead of marking them.");
    hicx::sv::add_resource_options(optional, false);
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
    options.best_score_candidates = ns.str("candidates") == "bestScore";
    options.score_tolerance = static_cast<std::int32_t>(ns.integer("scoreTolerance"));
    options.allocated_mapq = static_cast<std::int32_t>(ns.integer("allocatedMapq"));
    options.unallocated_mapq = static_cast<std::int32_t>(ns.integer("unallocatedMapq"));
    if (ns.given("mhicDirectory")) {
        options.mhic_dir = ns.str("mhicDirectory");
    }
    {
        hicx::sv::ResourceOptions resource = hicx::sv::read_resource_options(ns, false);
        options.selection = std::move(resource.request);
        options.regions_mode = resource.regions_mode;
        options.drop_problem_regions = ns.flag("dropProblemRegions");
        options.region_min_support = ns.integer("regionMinSupport");
        if (options.region_min_support < 0) {
            std::fprintf(stderr, "hicAllocateMultimappers: --regionMinSupport must not be negative\n");
            return 2;
        }
    }
    if (ns.given("segments")) {
        options.segments = ns.str("segments");
    }
    options.segments_from_junctions = ns.flag("segmentsFromJunctions");
    options.segment_min_length = ns.integer("segmentMinLength");
    options.segment_max_length = ns.integer("segmentMaxLength");
    options.segment_site_tolerance = ns.integer("segmentSiteTolerance");
    options.segment_allocation = ns.str("segmentAllocation");
    options.original_copies = ns.real("originalCopies");
    options.segment_test_window = ns.integer("segmentTestWindow");
    options.anchor_tolerance = ns.integer("anchorTolerance");
    options.threads = static_cast<unsigned int>(std::max<std::int64_t>(1, ns.integer("threads")));
    if (options.bin_size < 1 || options.spline_bins < 4 || options.passes < 1) {
        std::fprintf(stderr, "hicAllocateMultimappers: --binSize must be positive, --splineBins at least 4 and --splinePasses at least 1\n");
        return 2;
    }

    try {
        const hicx::sv::AllocateResult result = hicx::sv::allocate_multimappers(options);
        for (const std::string& message : result.messages) {
            std::fprintf(stderr, "hicAllocateMultimappers: %s\n", message.c_str());
        }
        std::fputs(result.summary.c_str(), stdout);
    } catch (const std::exception& error) {
        std::fprintf(stderr, "hicAllocateMultimappers: %s\n", error.what());
        return 1;
    }
    hicx::report_resource_usage("hicAllocateMultimappers");
    return 0;
}
