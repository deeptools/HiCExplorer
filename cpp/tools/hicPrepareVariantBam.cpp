// hicPrepareVariantBam: a paired, mate-fixed, coordinate sorted and duplicate
// marked BAM from the two per-mate BAM files of a Hi-C library, with the bases
// next to soft clips masked, for variant calling.
//
// New in HiCExplorer 4.1; there is no Python counterpart. The steps are those of
// prototype/hic_as_wgs_calls.sh of the Hi-C discarded reads work (hic_pairs_for_calling.py,
// samtools fixmate -m, sort, markdup -s), the oracle the output is verified against
// (hicx/sv/variant_bam.hpp). The variant calling itself stays with bcftools or other callers.

#include <algorithm>
#include <cstdio>
#include <string>
#include <vector>

#include "hicx/argparse.hpp"
#include "hicx/resource_usage.hpp"
#include "hicx/sv/resource_options.hpp"
#include "hicx/sv/variant_bam.hpp"
#include "hicx/version.hpp"

namespace {

const char* const kUsage =
    "usage: hicPrepareVariantBam --mate1 MATE1 --mate2 MATE2 --outFileName OUTFILENAME\n"
    "                            [--mask MASK] [--duplicateWindow DUPLICATEWINDOW]\n"
    "                            [--metrics METRICS] [--tmpDir TMPDIR] [--sortMemory SORTMEMORY]\n"
    "                            [--noIndex] [--threads THREADS]\n";

const char* const kUsageTail = "                            [--help] [--version]\n";

const char* const kHelpResourcesOutput =
    "\n"
    "Intervals (--regionsFile, region resources, for example the hot spots of small variants): with\n"
    "--regionsMode restrict (default) only the read pairs of which a mapped record overlaps an interval,\n"
    "and the pairs without any mapped record (the unplaced tail), are written, so that the output is\n"
    "the subset of a hot spot. The mates that lie outside the intervals stay in the file by name. The counts of the duplicate\n"
    "statistics are those of this subset. --regionsMode relax writes every pair (this tool has no\n"
    "threshold the intervals could lower). Problem regions (--problemFile, resources of the role\n"
    "problem): the aligned bases inside them get base quality 2, like the bases next to a soft\n"
    "clip. Without these options the output is unchanged.\n";

const char* const kHelp =
    "\n"
    "Turns the two per-mate alignment files of a Hi-C library (the mates mapped\n"
    "separately, the same reads in the same order) into one BAM file that variant\n"
    "callers treat like whole genome sequencing: the two mates of a read are paired\n"
    "(also for contacts between chromosomes), the mate information is filled in, the\n"
    "records are sorted by coordinate and PCR duplicates are marked by the 5' ends of\n"
    "both mates. Bases next to a soft clip are unreliable in Hi-C reads, because the\n"
    "aligner extends a few bases across the ligation junction and the fill-in of the\n"
    "restriction site duplicates bases at it; their base quality is set to 2, so that\n"
    "callers with a base quality threshold ignore them. The fixing of the mate\n"
    "information, the sort and the duplicate marking follow samtools fixmate -m,\n"
    "sort and markdup (pair mode, window 300).\n"
    "\n"
    "Required arguments:\n"
    "  --mate1 MATE1         BAM file of mate 1 (all records of a read name together).\n"
    "  --mate2 MATE2         BAM file of mate 2, the same reads in the same order.\n"
    "  --outFileName OUTFILENAME, -o OUTFILENAME\n"
    "                        Output BAM file (coordinate sorted, indexed).\n"
    "\n"
    "Optional arguments:\n"
    "  --mask MASK           Aligned bases within this many bases of a soft clip get\n"
    "                        base quality 2. 0 switches the masking off. (Default: 5).\n"
    "  --duplicateWindow DUPLICATEWINDOW\n"
    "                        Reads further apart than this many bases are not compared\n"
    "                        for duplicates (samtools markdup -l). (Default: 300).\n"
    "  --metrics METRICS     Write the duplicate statistics (the lines of samtools markdup -s)\n"
    "                        to this file.\n"
    "  --tmpDir TMPDIR       Directory of the temporary files of the sort. (Default: next to\n"
    "                        the output file).\n"
    "  --sortMemory SORTMEMORY\n"
    "                        Megabytes of records held in memory before a sorted run is written\n"
    "                        to a temporary file. (Default: 4096).\n"
    "  --noIndex             Do not write the BAM index.\n"
    "  --threads THREADS, -t THREADS\n"
    "                        Number of threads for reading and writing the BAM files. The\n"
    "                        output does not depend on it. (Default: 4).\n"
    "  --help, -h            show this help message and exit\n"
    "  --version             show program's version number and exit\n";

}  // namespace

int main(int argc, char** argv) {
    namespace cli = hicx::cli;
    cli::Parser parser("hicPrepareVariantBam",
                       "Pairs, fixes, sorts and duplicate-marks the per-mate BAM files of a Hi-C library for variant calling.");
    const std::string usage = std::string(kUsage) + hicx::sv::resource_usage_text(false) + kUsageTail;
    const std::string help_text =
        hicx::sv::insert_before(kHelp, "  --help, -h            show this help message and exit\n", hicx::sv::resource_help_text(false)) +
        kHelpResourcesOutput;
    parser.set_usage(usage).set_help(help_text).set_version_string(hicx::kVersion);

    cli::ArgumentGroup& required = parser.group("Required arguments");
    required.add({"--mate1"}).required().input({"bam"}).help("BAM file of mate 1.");
    required.add({"--mate2"}).required().input({"bam"}).help("BAM file of mate 2, the same reads in the same order.");
    required.add({"--outFileName", "-o"}).required().output({"bam"}).help("Output BAM file.");

    cli::ArgumentGroup& optional = parser.group("Optional arguments");
    optional.add({"--mask"}).type("int").default_value(5).help("Bases next to a soft clip that get base quality 2.");
    optional.add({"--duplicateWindow"}).type("int").default_value(300).help("Window of the duplicate search in bp.");
    optional.add({"--metrics"}).output({"txt"}).help("Duplicate statistics file.");
    optional.add({"--tmpDir"}).help("Directory of the temporary files of the sort.");
    optional.add({"--sortMemory"}).type("int").default_value(4096).help("Megabytes of records held before a run is written.");
    optional.add({"--noIndex"}).action(cli::Action::StoreTrue).help("Do not write the BAM index.");
    hicx::sv::add_resource_options(optional, false);
    optional.add({"--threads", "-t"}).type("int").default_value(4).help("Number of threads to use.");
    optional.add({"--help", "-h"}).action(cli::Action::Help).help("show this help message and exit");
    optional.add({"--version"}).version(std::string("%(prog)s ") + hicx::kVersion);

    const cli::Namespace ns = parser.parse(argc, argv);
    hicx::sv::VariantBamOptions options;
    options.mate1 = ns.str("mate1");
    options.mate2 = ns.str("mate2");
    options.output = ns.str("outFileName");
    options.mask = static_cast<std::int32_t>(ns.integer("mask"));
    options.duplicate_window = static_cast<std::int32_t>(ns.integer("duplicateWindow"));
    if (ns.given("metrics")) {
        options.metrics = ns.str("metrics");
    }
    if (ns.given("tmpDir")) {
        options.tmp_dir = ns.str("tmpDir");
    }
    options.sort_memory = std::max<std::int64_t>(1, ns.integer("sortMemory")) << 20;
    options.index = !ns.flag("noIndex");
    options.threads = static_cast<unsigned int>(std::max<std::int64_t>(1, ns.integer("threads")));
    // Only the options that change the records; the @PG line, and with it the file, then does not
    // depend on the thread count, the temporary files or the paths.
    options.command_line = "hicPrepareVariantBam --mask " + std::to_string(options.mask) + " --duplicateWindow " +
                           std::to_string(options.duplicate_window);
    {
        hicx::sv::ResourceOptions resource = hicx::sv::read_resource_options(ns, false);
        options.selection = std::move(resource.request);
        options.regions_mode = resource.regions_mode;
        // The options of the search modes change the records, so they are part of the @PG line (only when given).
        const auto join = [](const char* name, const std::vector<std::string>& values) {
            std::string text;
            if (!values.empty()) {
                text = std::string(" ") + name;
                for (const std::string& v : values) {
                    text += " " + v;
                }
            }
            return text;
        };
        const hicx::sv::SelectionRequest& r = options.selection;
        if (!r.region_files.empty() || !r.resources.empty()) {
            options.command_line += " --regionsMode " + options.regions_mode;
        }
        options.command_line += join("--regionsFile", r.region_files) + join("--problemFile", r.problem_files) +
                                join("--resources", r.resources);
        if (!r.resource_dir.empty() || !r.species.empty()) {
            options.command_line += (r.resource_dir.empty() ? "" : " --resourceDir " + r.resource_dir) +
                                    (r.species.empty() ? "" : " --species " + r.species);
        }
    }
    try {
        const hicx::sv::VariantBamCounts c = hicx::sv::prepare_variant_bam(options);
        for (const std::string& message : c.messages) {
            std::fprintf(stderr, "hicPrepareVariantBam: %s\n", message.c_str());
        }
        if (c.pairs_outside > 0 || c.problem_bases_masked > 0) {
            std::fprintf(stderr, "hicPrepareVariantBam: %ld pairs outside the intervals left out, %ld bases in problem regions masked\n",
                         static_cast<long>(c.pairs_outside), static_cast<long>(c.problem_bases_masked));
        }
        std::fprintf(stderr, "hicPrepareVariantBam: %ld pairs, %ld clip ends masked, %ld records, %ld duplicate pairs, "
                             "%ld duplicate singles\n",
                     static_cast<long>(c.pairs), static_cast<long>(c.clip_ends_masked), static_cast<long>(c.read),
                     static_cast<long>(c.duplicate_pair), static_cast<long>(c.duplicate_single));
    } catch (const std::exception& error) {
        std::fprintf(stderr, "hicPrepareVariantBam: %s\n", error.what());
        return 1;
    }
    hicx::report_resource_usage("hicPrepareVariantBam");
    return 0;
}
