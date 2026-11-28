// hicMatrixStructuralVariants: contact matrix evidence for structural variants (no Python HiCExplorer
// counterpart). The computation is hicx::matrixsv::run (core/src/matrix_sv.cpp).

#include <cstdio>
#include <exception>
#include <fstream>
#include <string>

#include "hicx/argparse.hpp"
#include "hicx/matrix_sv.hpp"
#include "hicx/resource_usage.hpp"
#include "hicx/sv/resource_options.hpp"
#include "hicx/version.hpp"

namespace {

namespace cli = hicx::cli;

const char* const kUsageHead =
    "usage: hicMatrixStructuralVariants --matrix MATRIX [MATRIX ...] --outFileName OUTFILENAME\n"
    "                   [--resolutions RESOLUTIONS [RESOLUTIONS ...]]\n"
    "                   [--junctions FILE] [--junctionFormat {hicexplorer,bedpe}]\n"
    "                   [--minSupport N] [--noDetect] [--minCisDistance BP]\n"
    "                   [--quadrantBins N] [--minObsExp X] [--minRatio X] [--scoreFDR Q]\n"
    "                   [--detectFDR Q] [--matchTolerance BINS] [--weightColumn NAME]\n"
    "                   [--outBedpe FILE] [--outRanked FILE]\n"
    "                   [--excludeJunctions BEDPE] [--excludeCornerBp BP]\n"
    "                   [--minEndDistance BP] [--secondaryWindow BP]\n"
    "                   [--minSpread X] [--proposalZ Z] [--bandMaxDistance BP] [--bandProposalZ Z]\n"
    "                   [--discoveryResolutions N [N ...]] [--discoveryProposalZ Z]\n"
    "                   [--cnv] [--cnvResolution BP] [--cnvPenalty X] [--cnvMinStep X] [--cnvMinBins N]\n"
    "                   [--cnvMinZ Z] [--cnvGainLog2 X] [--cnvRescueCoverage X] [--cnvAnchored]\n"
    "                   [--outCopyRatio FILE]\n"
    "                   [--regionMinSupport N] [--problemMode {add,replace}] [--dropProblemRegions]\n";

const char* const kUsageTail =
    "                   [--threads INT] [--help] [--version]\n";

const char* const kHelpHead =
    "\n"
    "Contact matrix evidence for structural variants. Junctions from read-level\n"
    "calling are scored against the balanced matrix, and matrix-only candidates are\n"
    "detected at the coarsest resolution and refined at the finest. For a junction\n"
    "the four quadrants around the breakpoint corner are compared: the predicted\n"
    "one (the sides of the junction), the two adjacent ones and the opposite one.\n"
    "Each resolution reports oe_pred, oe_adj_max, oe_opp, z (Poisson z of the raw\n"
    "counts, reported only), p and q (the statistic log(oe_pred) against an\n"
    "empirical null per class, Benjamini-Hochberg over the scored rows), ratio\n"
    "(oe_pred over the larger adjacent oe), spread (fraction of rows and columns of\n"
    "the predicted quadrant above obs/exp 1.5), rho (Spearman correlation of\n"
    "obs/exp with the distance from the corner) and a status: supported (q, ratio,\n"
    "rho<0 and spread), not_supported, masked or below_resolution. The column score ranks\n"
    "the rows.\n"
    "\n"
    "Junction table (hicexplorer): tab separated; # lines are comments; the header\n"
    "starts with chrom1; columns chrom1 pos1 side1 chrom2 pos2 side2 type\n"
    "support_dedup support_reads gap partners1 partners2 and optional further\n"
    "columns, which are passed through. Side L keeps the sequence left of the\n"
    "position, side R the sequence right of it. BEDPE: strand + is side L (the\n"
    "position is end - 1), strand - is side R (the position is start); the score\n"
    "is the support.\n"
    "\n"
    "Required arguments:\n"
    "  --matrix MATRIX [MATRIX ...], -m MATRIX [MATRIX ...]\n"
    "                        mcool files, cool files or cool URIs with balancing\n"
    "                        weights.\n"
    "  --outFileName OUTFILENAME, -o OUTFILENAME\n"
    "                        Output table (tab separated).\n"
    "\n"
    "Optional arguments:\n"
    "  --resolutions RESOLUTIONS [RESOLUTIONS ...], -r RESOLUTIONS [RESOLUTIONS ...]\n"
    "                        Resolutions to use. Default: 10000 and 100000 when\n"
    "                        present, else the two closest.\n"
    "  --junctions FILE, -j FILE\n"
    "                        Junctions to score.\n"
    "  --junctionFormat {hicexplorer,bedpe}\n"
    "                        Format of --junctions. (Default: hicexplorer).\n"
    "  --minSupport N        Read junctions with a lower support are not scored\n"
    "                        (they can still be reported as the nearest read\n"
    "                        junction of a matrix-only candidate). (Default: 1).\n"
    "  --noDetect            Do not search for matrix-only candidates.\n"
    "  --minCisDistance BP   Smallest distance of a detected cis candidate.\n"
    "                        (Default: 2000000).\n"
    "  --quadrantBins N      Bins per quadrant side. Default: 5 at the coarsest\n"
    "                        resolution, 10 at the others.\n"
    "  --minObsExp X         Smallest obs/exp of the predicted quadrant.\n"
    "                        (Default: 2.0).\n"
    "  --minRatio X          Smallest ratio of the predicted quadrant to the larger\n"
    "                        adjacent one. (Default: 1.5).\n"
    "  --scoreFDR Q          A scored junction is supported when its Benjamini-Hochberg\n"
    "                        q (against the empirical null of its class) is at most Q.\n"
    "                        (Default: 0.05).\n"
    "  --detectFDR Q         A matrix-only candidate needs a q of at most Q over all\n"
    "                        tested corners of the genome. (Default: 0.01).\n"
    "  --matchTolerance BINS Distance in coarse bins within which a candidate and a\n"
    "                        read junction are the same event. (Default: 2).\n"
    "  --weightColumn NAME   Bin column with the balancing weights. (Default:\n"
    "                        weight).\n"
    "  --outBedpe FILE       Also write the events as BEDPE.\n"
    "  --outRanked FILE      Also write the matrix_only rows sorted by score (the\n"
    "                        -log10 p of log(oe_pred) at the finest resolution where\n"
    "                        the row is supported).\n"
    "  --excludeJunctions BEDPE\n"
    "                        Panel of normals / blacklist (BEDPE): events whose two\n"
    "                        breakends are both within --matchTolerance coarse bins of\n"
    "                        an entry get artefact_blacklist yes and are never\n"
    "                        supported.\n"
    "  --excludeCornerBp BP  The pixels within about BP of the corner (k x k bins, at\n"
    "                        least one) are left out of the quadrants, so that the read\n"
    "                        pairs of the junction itself are not its evidence.\n"
    "                        0 keeps them. (Default: 20000).\n"
    "  --minEndDistance BP   A matrix-only candidate with both breakends within BP of a\n"
    "                        chromosome end is subtelomeric (layer matrix_subtelomeric).\n"
    "                        Read junctions are not affected. (Default: 2000000).\n"
    "  --secondaryWindow BP  A weaker matrix-only candidate whose corner and predicted\n"
    "                        quadrant lie within BP of the corner of a stronger event of\n"
    "                        the same chromosome pair, in the predicted quadrant of that\n"
    "                        event, is secondary to it (layer matrix_secondary, column\n"
    "                        secondary_of). 0 switches it off. (Default: 10000000).\n"
    "  --bandMaxDistance BP  Cis candidates between --minCisDistance and BP are also searched at the\n"
    "                        finest resolution (default 0: off).\n"
    "  --bandProposalZ Z     With --bandMaxDistance: null z above which a corner of the finest\n"
    "                        resolution is a candidate although the calibration rejects it\n"
    "                        (default 0: only calibrated corners).\n"
    "  --proposalZ Z         Coarse corners with a null z above Z are proposed to the finest\n"
    "                        resolution, which decides (default 3, 0 off).\n"
    "  --minSpread X         A detected candidate needs this fraction of the rows and\n"
    "                        of the columns of its predicted quadrant above obs/exp\n"
    "                        1.5. (Default: 0.5).\n"
    "  --discoveryResolutions N [N ...]\n"
    "                        Extra resolutions of the cis discovery: a scan of all corners of\n"
    "                        every chromosome, calibrated as the coarse scan, with quadrants of\n"
    "                        about 250 kb; the candidates are refined at the finest\n"
    "                        resolution. Resolutions that the matrix lacks are left out.\n"
    "                        0: none. (Default: 25000 50000).\n"
    "  --discoveryProposalZ Z\n"
    "                        Like --proposalZ for these scans; the finest resolution decides.\n"
    "                        (Default: 4, 0 calibrated corners only).\n"
    "  --cnv                 Switch the copy-number layer on (off by default; on heavily\n"
    "                        rearranged genomes it proposes many false corners).\n"
    "  --cnvResolution BP    Resolution of the coverage segmentation (the closest available).\n"
    "                        The raw row sums of the matrix, masked bins included, are\n"
    "                        segmented per chromosome by penalised least squares; the boundaries\n"
    "                        of the segments are candidate breakends whose pairs are tested as\n"
    "                        corners (layer matrix_cnv). (Default: 50000).\n"
    "  --cnvPenalty X        Penalty of a segment in units of sigma^2 ln(n). (Default: 6).\n"
    "  --cnvMinStep X        Smallest step (log2) between neighbouring segments. (Default: 0.5).\n"
    "  --cnvMinBins N        Shortest segment in bins. (Default: 5).\n"
    "  --cnvMinZ Z           Smallest Poisson z of the raw counts of the predicted quadrant of a\n"
    "                        pair of boundaries. (Default: 8).\n"
    "  --cnvGainLog2 X       A breakend that keeps a segment this far (log2) above the genome and\n"
    "                        above the median of its chromosome is a local gain; a candidate\n"
    "                        with two of them needs no decay of the quadrant. (Default: 0.3).\n"
    "  --cnvRescueCoverage X Masked bins with this fraction of the median coverage are used by\n"
    "                        the copy-number layer, weighted by their coverage. (Default: 0.15).\n"
    "  --cnvAnchored         Also test the corners with one boundary and the other breakend\n"
    "                        anywhere on the chromosome (cis).\n"
    "  --outCopyRatio FILE   Write the copy-number segments as BEDGRAPH (copy ratio relative to\n"
    "                        the genome median).\n"
    "  --regionMinSupport N  With intervals (--regionsFile or region resources): a read junction\n"
    "                        with a breakend in an interval needs the smaller of --minSupport and\n"
    "                        N. Default: 0 (the same threshold inside and outside).\n"
    "  --problemMode {add,replace}\n"
    "                        With problem regions: add (default) marks the events with a\n"
    "                        breakend in them as artefacts like the entries of --excludeJunctions,\n"
    "                        both inputs act; replace uses the problem regions instead of\n"
    "                        --excludeJunctions.\n"
    "  --dropProblemRegions  Remove the events in problem regions instead of marking them.\n";

const char* const kHelpTail =
    "  --threads INT, -p INT\n"
    "                        Number of threads. The output does not depend on it.\n"
    "                        (Default: 4).\n"
    "  --help, -h            Show this help message and exit.\n"
    "  --version             Show program's version number and exit.\n"
    "\n"
    "Search modes (resources of the manifest are described in docs/sv_resources_spec.md; the\n"
    "chromosome names and lengths are those of the first matrix). With intervals the scored\n"
    "read junctions and the matrix-only candidates are those with a breakend in an interval\n"
    "(--regionsMode restrict, default; the scans calibrate their null over the whole genome, so\n"
    "the candidates are the subset of the unrestricted ones, and the Benjamini-Hochberg q is\n"
    "taken over fewer rows) or all of them are kept and flagged (--regionsMode relax). A\n"
    "breakend lies in an interval when its bin of the finest resolution overlaps it. The column\n"
    "in_region (1 or 0) is appended after cn_step2 only with intervals, the column\n"
    "in_problem_region only with problem regions. Without these options the output is the\n"
    "same as before.\n";

void write_file(const std::string& path, const std::string& text) {
    std::ofstream out(path, std::ios::binary | std::ios::trunc);
    if (!out) {
        throw std::runtime_error("cannot write " + path);
    }
    out << text;
}

}  // namespace

int main(int argc, char** argv) {
    cli::Parser parser("hicMatrixStructuralVariants",
                       "Contact matrix evidence for structural variants: scores junctions and detects "
                       "matrix-only candidates.");
    const std::string usage = std::string(kUsageHead) + hicx::sv::resource_usage_text(false) + kUsageTail;
    const std::string help_text = std::string(kHelpHead) + hicx::sv::resource_help_text(false) + kHelpTail;
    parser.set_usage(usage).set_help(help_text).set_version_string(hicx::kVersion);
    cli::ArgumentGroup& required = parser.group("Required arguments");
    required.add({"--matrix", "-m"}).nargs("+").required().input({"cool", "mcool"}).help("Balanced cool or mcool matrices.");
    required.add({"--outFileName", "-o"}).required().output({"tabular"}).help("Output table.");
    cli::ArgumentGroup& optional = parser.group("Optional arguments");
    optional.add({"--resolutions", "-r"}).nargs("+").type("int").help("Resolutions to use.");
    optional.add({"--junctions", "-j"}).input({"tabular"}).help("Junctions to score.");
    optional.add({"--junctionFormat"}).choices({"hicexplorer", "bedpe"}).default_value("hicexplorer").help("Format of --junctions.");
    optional.add({"--minSupport"}).type("int").default_value(std::int64_t{1}).help("Smallest support of a scored read junction.");
    optional.add({"--noDetect"}).action(cli::Action::StoreTrue).help("Do not search for matrix-only candidates.");
    optional.add({"--minCisDistance"}).type("int").default_value(std::int64_t{2000000}).help("Smallest distance of a detected cis candidate.");
    optional.add({"--quadrantBins"}).type("int").default_value(std::int64_t{0}).help("Bins per quadrant side (0: 5 at the coarsest resolution, 10 otherwise).");
    optional.add({"--minObsExp"}).type("float").default_value(2.0).help("Smallest obs/exp of the predicted quadrant.");
    optional.add({"--minRatio"}).type("float").default_value(1.5).help("Smallest ratio to the larger adjacent quadrant.");
    optional.add({"--scoreFDR"}).type("float").default_value(0.05).help("Largest q of a supported junction.");
    optional.add({"--detectFDR"}).type("float").default_value(0.01).help("Largest q of a detected candidate.");
    optional.add({"--matchTolerance"}).type("int").default_value(std::int64_t{2}).help("Match distance in coarse bins.");
    optional.add({"--weightColumn"}).default_value("weight").help("Bin column with the balancing weights.");
    optional.add({"--outBedpe"}).output({"bedpe"}).help("Also write the events as BEDPE.");
    optional.add({"--outRanked"}).output({"tabular"}).help("Also write the matrix_only rows sorted by score.");
    optional.add({"--excludeJunctions"}).input({"tabular"}).help("BEDPE of artefact events (panel of normals).");
    optional.add({"--excludeCornerBp"}).type("int").default_value(std::int64_t{20000}).help("Pixels this close to the corner are left out of the quadrants.");
    optional.add({"--minEndDistance"}).type("int").default_value(std::int64_t{2000000}).help("Matrix-only candidates with both breakends this close to a chromosome end are subtelomeric.");
    optional.add({"--secondaryWindow"}).type("int").default_value(std::int64_t{10000000}).help("Derivative block of an event for the secondary corners; 0 switches it off.");
    optional.add({"--bandMaxDistance"}).type("int").default_value(std::int64_t{0}).help("Cis scan at the finest resolution up to this distance; 0 switches it off.");
    optional.add({"--bandProposalZ"}).type("float").default_value(0.0).help("Like --proposalZ for the band scan.");
    optional.add({"--proposalZ"}).type("float").default_value(3.0).help("Coarse corners above this null z are proposed to the finest resolution, which decides (0: off).");
    optional.add({"--minSpread"}).type("float").default_value(0.5).help("Smallest fraction of rows and columns of the predicted quadrant above obs/exp 1.5.");
    optional.add({"--discoveryResolutions"}).nargs("+").type("int").help("Extra resolutions of the cis discovery (0: none).");
    optional.add({"--discoveryProposalZ"}).type("float").default_value(4.0).help("Like --proposalZ for the scans of the extra discovery resolutions.");
    optional.add({"--cnvAnchored"}).action(cli::Action::StoreTrue).help("Also test the corners with one copy-number boundary and the other breakend anywhere on the chromosome (cis).");
    optional.add({"--cnv"}).action(cli::Action::StoreTrue).help("Switch the copy-number layer on (off by default; on heavily rearranged genomes it proposes many false corners).");
    optional.add({"--cnvResolution"}).type("int").default_value(std::int64_t{50000}).help("Resolution of the coverage segmentation (the closest available).");
    optional.add({"--cnvPenalty"}).type("float").default_value(6.0).help("Penalty of a segment in units of sigma^2 ln(n).");
    optional.add({"--cnvMinStep"}).type("float").default_value(0.5).help("Smallest step (log2) between neighbouring segments.");
    optional.add({"--cnvMinBins"}).type("int").default_value(std::int64_t{5}).help("Shortest segment in bins.");
    optional.add({"--cnvGainLog2"}).type("float").default_value(0.3).help("Log2 ratio from which a segment is a gain (no decay of the quadrant is asked between two gains).");
    optional.add({"--cnvMinZ"}).type("float").default_value(8.0).help("Smallest Poisson z of the raw counts of the predicted quadrant of a pair of copy-number boundaries.");
    optional.add({"--cnvRescueCoverage"}).type("float").default_value(0.15).help("Masked bins with this fraction of the median coverage are used with coverage weights by the copy-number layer.");
    optional.add({"--outCopyRatio"}).output({"bedgraph"}).help("Write the copy-number segments as BEDGRAPH.");
    optional.add({"--regionMinSupport"}).type("int").default_value(std::int64_t{0}).help("Inside an interval the read junction support threshold is the smaller of --minSupport and this number.");
    optional.add({"--problemMode"}).choices({"add", "replace"}).default_value("add").help("add: problem regions and --excludeJunctions act together; replace: problem regions instead of --excludeJunctions.");
    optional.add({"--dropProblemRegions"}).action(cli::Action::StoreTrue).help("Remove the events in problem regions instead of marking them.");
    hicx::sv::add_resource_options(optional, false);
    optional.add({"--threads", "-p"}).type("int").metavar("INT").default_value(std::int64_t{4}).help("Number of threads.");
    optional.add({"--help", "-h"}).action(cli::Action::Help).help("Show this help message and exit.");
    optional.add({"--version"}).version(std::string("%(prog)s ") + hicx::kVersion);

    const cli::Namespace ns = parser.parse(argc, argv);
    hicx::matrixsv::Options o;
    o.matrices = ns.strs("matrix");
    if (ns.given("resolutions")) o.resolutions = ns.integers("resolutions");
    if (ns.given("junctions")) o.junctions = ns.str("junctions");
    o.junction_format = ns.str("junctionFormat");
    o.min_support = ns.integer("minSupport");
    o.detect = !ns.flag("noDetect");
    o.min_cis_distance = ns.integer("minCisDistance");
    o.quadrant_bins = ns.integer("quadrantBins");
    o.min_obs_exp = ns.real("minObsExp");
    o.min_ratio = ns.real("minRatio");
    o.min_spread = ns.real("minSpread");
    o.band_max_distance = ns.integer("bandMaxDistance");
    o.band_proposal_z = ns.real("bandProposalZ");
    o.proposal_z = ns.real("proposalZ");
    o.min_end_distance = ns.integer("minEndDistance");
    o.secondary_window = ns.integer("secondaryWindow");
    o.exclude_corner_bp = ns.integer("excludeCornerBp");
    if (ns.given("excludeJunctions")) o.exclude_junctions = ns.str("excludeJunctions");
    o.score_fdr = ns.real("scoreFDR");
    o.detect_fdr = ns.real("detectFDR");
    o.match_tolerance = ns.integer("matchTolerance");
    o.weight_column = ns.str("weightColumn");
    if (ns.given("discoveryResolutions")) o.discovery_resolutions = ns.integers("discoveryResolutions");
    o.cnv = ns.flag("cnv");
    o.cnv_anchored = ns.flag("cnvAnchored");
    o.discovery_proposal_z = ns.real("discoveryProposalZ");
    o.cnv_resolution = ns.integer("cnvResolution");
    o.cnv_penalty = ns.real("cnvPenalty");
    o.cnv_min_step = ns.real("cnvMinStep");
    o.cnv_min_bins = ns.integer("cnvMinBins");
    o.cnv_gain_log2 = ns.real("cnvGainLog2");
    o.cnv_min_z = ns.real("cnvMinZ");
    o.cnv_rescue_coverage = ns.real("cnvRescueCoverage");
    {
        hicx::sv::ResourceOptions resource = hicx::sv::read_resource_options(ns, false);
        o.selection = std::move(resource.request);
        o.regions_mode = resource.regions_mode;
        o.region_min_support = ns.integer("regionMinSupport");
        o.problem_mode = ns.str("problemMode");
        o.drop_problem_regions = ns.flag("dropProblemRegions");
        if (o.region_min_support < 0) {
            std::fprintf(stderr, "hicMatrixStructuralVariants: --regionMinSupport must not be negative\n");
            return 2;
        }
    }
    const std::int64_t threads = ns.integer("threads");
    if (threads < 1) {
        std::fputs(usage.c_str(), stderr);
        std::fputs("hicMatrixStructuralVariants: error: argument --threads: must be at least 1\n", stderr);
        return 2;
    }
    o.threads = static_cast<unsigned>(std::min<std::int64_t>(threads, 256));
    try {
        const hicx::matrixsv::Result result = hicx::matrixsv::run(o);
        for (const std::string& message : result.messages) std::fprintf(stderr, "hicMatrixStructuralVariants: %s\n", message.c_str());
        write_file(ns.str("outFileName"), result.tsv);
        if (ns.given("outBedpe")) write_file(ns.str("outBedpe"), result.bedpe);
        if (ns.given("outRanked")) write_file(ns.str("outRanked"), result.ranked);
        if (ns.given("outCopyRatio")) write_file(ns.str("outCopyRatio"), result.copy_ratio);
        std::fprintf(stderr, "hicMatrixStructuralVariants: %zu read junctions (%zu below --minSupport); both %zu, read_only %zu, matrix_only %zu, matrix_cnv %zu, matrix_secondary %zu, matrix_subtelomeric %zu\n",
                     result.read_junctions, result.skipped_junctions, result.both, result.read_only, result.matrix_only, result.matrix_cnv,
                     result.matrix_secondary, result.matrix_subtelomeric);
        if (result.has_regions) {
            std::fprintf(stderr, "hicMatrixStructuralVariants: %zu read junctions or candidates outside the intervals were left out\n", result.outside_regions);
        }
        if (result.has_problem) std::fprintf(stderr, "hicMatrixStructuralVariants: %zu events in problem regions\n", result.in_problem);
    } catch (const std::exception& error) {
        std::fprintf(stderr, "hicMatrixStructuralVariants: %s\n", error.what());
        return 1;
    }
    hicx::report_resource_usage("hicMatrixStructuralVariants");
    return 0;
}
