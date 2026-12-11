// hicFindSmallVariants: small indels and tandem duplications (ITDs) from Hi-C reads.
//
// New in HiCExplorer 4.1; there is no Python counterpart. The algorithm is
// call_small_indels.py of the Hi-C discarded reads work, the oracle the output is
// verified against, and lives in libhicx4core, namespace hicx::sv
// (hicx/sv/small_variants.hpp).

#include <algorithm>
#include <cstdio>
#include <fstream>
#include <string>

#include "hicx/argparse.hpp"
#include "hicx/resource_usage.hpp"
#include "hicx/sv/resource_options.hpp"
#include "hicx/sv/small_variants.hpp"
#include "hicx/version.hpp"

namespace {

const char* const kUsage =
    "usage: hicFindSmallVariants --bam BAM --reference REFERENCE --outFileName OUTFILENAME\n"
    "                            [--enzyme {arima,arima4,mboi,dpnii,nlaiii,hindiii,none}]\n"
    "                            [--assay {hic,microc}] [--minExactMolecules N] [--assayFDR FDR]\n"
    "                            [--nullWindow BP] [--nullCalibration {heldout,all}]\n"
    "                            [--nullCurve FILE]\n"
    "                            [--countMolecules {pair,outerEnds}]\n"
    "                            [--regions REGIONS [REGIONS ...]]\n"
    "                            [--minLength MINLENGTH] [--minSupport MINSUPPORT]\n"
    "                            [--chunkSize CHUNKSIZE] [--threads THREADS]\n";

const char* const kUsageResources =
    "                            [--regionMinSupport N] [--dropProblemRegions]\n";

const char* const kUsageTail = "                            [--help] [--version]\n";

// The options of the search modes (docs/sv_resources_spec.md), inserted before --help.
const char* const kHelpResources =
    "  --regionMinSupport N  With intervals (--regionsFile or region resources, for example the\n"
    "                        hot spots of small variants of the resource folder): an event that\n"
    "                        starts in an interval needs the smaller of --minSupport and N\n"
    "                        molecules. --minLength is not changed. Default: 0 (the threshold is\n"
    "                        the same inside and outside).\n"
    "  --dropProblemRegions  Remove the events that start in a problem region (--problemFile,\n"
    "                        resources of the role problem) instead of marking them.\n";

const char* const kHelpResourcesOutput =
    "\n"
    "Intervals (--regionsFile, region resources): --regionsMode restrict reads only the\n"
    "intervals (a read that overlaps two intervals once) and keeps the events that start in an\n"
    "interval. --regionsMode relax reads as without intervals. The columns in_region (1 when the\n"
    "event starts in an interval) and in_problem_region (problem regions given) are appended\n"
    "after all other columns; without these options the table is unchanged.\n";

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
    "that contain it or the reference 20-mer at the same point. For a tandem duplication\n"
    "the duplicated allele has the reference 20-mer too, so the reference molecules are\n"
    "those with the reference 20-mer minus those with the 20-mer across the event.\n"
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
    "  --assay {hic,microc}  Library type. 'hic' (default): restriction enzyme Hi-C, nothing\n"
    "                        changes. 'microc' (Micro-C, Omni-C: no ligation motif): --enzyme\n"
    "                        is ignored; short range ligations (below 1 kb, the rule in\n"
    "                        Micro-C) otherwise appear as deletions, duplications and\n"
    "                        inversion-like clips, so the evidence of a soft clip counts only\n"
    "                        when independent molecules (read pairs, PCR duplicates collapsed)\n"
    "                        clip at the identical pair of positions more often than the\n"
    "                        distance dependent ligation null of the library predicts (see\n"
    "                        hicFindJunctions --assay). CIGAR insertions and deletions inside\n"
    "                        one alignment are not affected. INS? events are not reported.\n"
    "  --minExactMolecules N, --assayFDR FDR, --nullWindow BP, --nullCalibration {heldout,all}\n"
    "                        (--assay microc) As in hicFindJunctions. (Defaults: 3, 0.01,\n"
    "                        1000, heldout).\n"
    "  --nullCurve FILE      (--assay microc) Write the null model curve to this file.\n"
    "  --countMolecules {pair,outerEnds}\n"
    "                        --assay hic: how support counts molecules. 'pair' (default): molecules\n"
    "                        with identical outer ends are PCR duplicates and a read pair whose two\n"
    "                        mates carry the event counts once. 'outerEnds': the outer ends of each\n"
    "                        mate alone (the counting of the first version of the tool). --assay microc counts pairs.\n"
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
    "(molecules with the reference 20-mer; for DUP minus those with the event 20-mer), af (allele fraction), flag\n"
    "(ligation_fillin? for a 4 bp event that is a rotation of a restriction site fill-in).\n"
    "The last two columns are support values of DUP events (empty for the other types):\n"
    "outward_pairs (molecules: read pairs inside [start - 50, end + 50] whose left mate is\n"
    "on the reverse and whose right mate is on the forward strand) and copy_ratio (reads\n"
    "inside [start, end) over the mean of the two flanks of the same length; NA without\n"
    "reads in the flanks). No call is filtered on them.\n"
    "With --assay microc the columns clip_molecules (exact molecules of the clip evidence),\n"
    "ligation_expected, p_recurrence, q_recurrence and assay_class (genomic, uncertain,\n"
    "ligation, or cigar for an event without clip evidence) follow; support is the number\n"
    "of molecules of the CIGAR evidence plus the clip molecules when the clip evidence is\n"
    "genomic.\n";

}  // namespace

int main(int argc, char** argv) {
    namespace cli = hicx::cli;
    cli::Parser parser("hicFindSmallVariants",
                       "Finds small insertions, deletions and tandem duplications (ITDs) in Hi-C reads.");
    const std::string usage = std::string(kUsage) + kUsageResources + hicx::sv::resource_usage_text(false) + kUsageTail;
    std::string help_text = hicx::sv::insert_before(
        kHelp, "  --help, -h            show this help message and exit\n",
        std::string(kHelpResources) + hicx::sv::resource_help_text(false));
    help_text += kHelpResourcesOutput;
    parser.set_usage(usage).set_help(help_text).set_version_string(hicx::kVersion);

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
    optional.add({"--assay"})
        .choices({"hic", "microc"})
        .default_value("hic")
        .help("Library type: hic (restriction enzyme Hi-C) or microc (Micro-C, Omni-C).");
    optional.add({"--minExactMolecules"}).type("int").default_value(3).help("microc: molecules at the modal position of a genomic clip event.");
    optional.add({"--assayFDR"}).type("float").default_value(0.01).help("microc: largest q-value of a genomic clip event.");
    optional.add({"--nullWindow"}).type("int").default_value(1000).help("microc: window of the ligation null in bp.");
    optional.add({"--nullCalibration"})
        .choices({"heldout", "all"})
        .default_value("heldout")
        .help("microc: null estimated from the other half of the chromosomes (heldout) or from all.");
    optional.add({"--nullCurve"}).output({"tsv"}).help("microc: write the null model curve.");
    optional.add({"--countMolecules"})
        .choices({"pair", "outerEnds"})
        .default_value("pair")
        .help("hic: count molecules by read pair (default) or by the outer ends of one mate (the counting of the first version of the tool).");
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
    hicx::sv::add_region_threshold_options(optional, true);
    hicx::sv::add_resource_options(optional, false);
    optional.add({"--threads", "-t"}).type("int").default_value(4).help("Number of threads to use.");
    optional.add({"--help", "-h"}).action(cli::Action::Help).help("show this help message and exit");
    optional.add({"--version"}).version(std::string("%(prog)s ") + hicx::kVersion);

    const cli::Namespace ns = parser.parse(argc, argv);
    hicx::sv::SmallVariantOptions options;
    options.bam = ns.str("bam");
    options.reference = ns.str("reference");
    options.enzyme = ns.str("enzyme");
    options.assay = ns.str("assay");
    options.pair_count = ns.str("countMolecules") == "pair";
    if (options.assay != "microc" && (ns.given("minExactMolecules") || ns.given("assayFDR") || ns.given("nullWindow") ||
                                      ns.given("nullCalibration") || ns.given("nullCurve"))) {
        std::fprintf(stderr, "hicFindSmallVariants: --minExactMolecules, --assayFDR, --nullWindow, --nullCalibration and "
                             "--nullCurve need --assay microc\n");
        return 2;
    }
    options.min_exact_molecules = static_cast<std::int32_t>(ns.integer("minExactMolecules"));
    options.assay_fdr = ns.real("assayFDR");
    options.null_window = static_cast<std::int32_t>(ns.integer("nullWindow"));
    options.null_heldout = ns.str("nullCalibration") == "heldout";
    if (ns.given("regions")) {
        options.regions = ns.strs("regions");
    }
    options.min_length = static_cast<std::int32_t>(ns.integer("minLength"));
    options.min_support = static_cast<std::int32_t>(ns.integer("minSupport"));
    {
        hicx::sv::ResourceOptions resource = hicx::sv::read_resource_options(ns, false);
        options.selection = std::move(resource.request);
        options.regions_mode = resource.regions_mode;
        std::string error;
        if (!hicx::sv::read_region_threshold_options(ns, true, options.region_min_support, options.drop_problem_regions, error)) {
            std::fprintf(stderr, "hicFindSmallVariants: %s\n", error.c_str());
            return 2;
        }
    }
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
        for (const std::string& message : result.messages) {
            std::fprintf(stderr, "hicFindSmallVariants: %s\n", message.c_str());
        }
        create << hicx::sv::format_small_variant_table(result);
        create.close();
        if (ns.given("nullCurve")) {
            std::ofstream curve(ns.str("nullCurve"), std::ios::binary | std::ios::trunc);
            curve << result.null_curve_text;
        }
        std::fprintf(stderr, "hicFindSmallVariants: %zu events with support >= %d\n", result.calls.size(),
                     static_cast<int>(options.min_support));
    } catch (const std::exception& error) {
        std::fprintf(stderr, "hicFindSmallVariants: %s\n", error.what());
        return 1;
    }
    hicx::report_resource_usage("hicFindSmallVariants");
    return 0;
}
