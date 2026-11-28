// hicChainStructuralVariants: rearrangement chains (derivative chromosome paths) from junction calls,
// with Hi-C contacts between the outer breakends as evidence.
//
// New in HiCExplorer 4.2; there is no Python counterpart. The algorithm is
// chain_junctions.py of the Hi-C discarded reads work, the oracle the output is
// verified against, and lives in libhicx4core, namespace hicx::sv (hicx/sv/chain.hpp).

#include <algorithm>
#include <cstdio>
#include <fstream>
#include <string>

#include "hicx/argparse.hpp"
#include "hicx/resource_usage.hpp"
#include "hicx/sv/chain.hpp"
#include "hicx/sv/resource_options.hpp"
#include "hicx/version.hpp"

namespace {

const char* const kUsageHead =
    "usage: hicChainStructuralVariants --contactBam CONTACTBAM --calls CALLS [CALLS ...]\n"
    "                  --outFilePrefix OUTFILEPREFIX\n"
    "                  [--minSupport MINSUPPORT] [--maxSegment MAXSEGMENT]\n"
    "                  [--templated TEMPLATED] [--minEnrichment MINENRICHMENT]\n"
    "                  [--minContacts MINCONTACTS] [--minExpected MINEXPECTED]\n"
    "                  [--regionMinSupport REGIONMINSUPPORT]\n";

const char* const kUsageTail =
    "                  [--threads THREADS] [--help] [--version]\n";

const char* const kHelpHead =
    "\n"
    "Links junction calls into the paths of a rearranged chromosome. Two junctions\n"
    "(A | X) and (Y | B) are linked through the reference segment between X and Y when\n"
    "both lie on one chromosome, face each other (X continues to the right, Y to the\n"
    "left, X < Y) and the segment is shorter than --maxSegment. The derivative then\n"
    "reads A - [X..Y] - B. A segment of at most --templated bp is a templated\n"
    "insertion. Each link is scored with the Hi-C contacts between the retained 50 kb\n"
    "windows of the outer breakends A and B against the same window shifted by 2, 3 and\n"
    "4 window lengths on either side; in the derivative A and B are |X - Y| apart, in\n"
    "the reference they need not be close. When A and B are already within 4 windows in\n"
    "the reference, the contacts cannot decide: such links are kept for segments of at\n"
    "least 50 bp and marked contacts_uninformative. A breakend belongs to one link at\n"
    "most (informative links first, strongest enrichment first). Linked junctions are\n"
    "followed into chains.\n"
    "\n"
    "Required arguments:\n"
    "  --contactBam CONTACTBAM, -b CONTACTBAM\n"
    "                        Coordinate sorted and indexed BAM of paired, deduplicated\n"
    "                        Hi-C reads with mate fields (hicPrepareVariantBam).\n"
    "  --calls CALLS [CALLS ...]\n"
    "                        Junction tables of hicFindJunctions.\n"
    "  --outFilePrefix OUTFILEPREFIX, -o OUTFILEPREFIX\n"
    "                        Prefix of PREFIX.links.tsv and PREFIX.chains.tsv.\n"
    "\n"
    "Optional arguments:\n"
    "  --minSupport MINSUPPORT\n"
    "                        Junctions with fewer deduplicated reads are not used.\n"
    "                        (Default: 3).\n"
    "  --maxSegment MAXSEGMENT\n"
    "                        Longest segment between two junctions. (Default: 10000000).\n"
    "  --templated TEMPLATED\n"
    "                        Segments up to this length are templated insertions.\n"
    "                        (Default: 5000).\n"
    "  --minEnrichment MINENRICHMENT\n"
    "                        Minimum (contacts + 1) / (control + 1). (Default: 2.0).\n"
    "  --minContacts MINCONTACTS\n"
    "                        Minimum read pairs between the outer windows. (Default: 5).\n"
    "  --minExpected MINEXPECTED\n"
    "                        The contacts must be at least this fraction of the contacts\n"
    "                        of A at the segment length. (Default: 0.25).\n"
    "  --regionMinSupport REGIONMINSUPPORT\n"
    "                        With intervals: a junction with a breakend in an interval needs\n"
    "                        only the smaller of --minSupport and this number of reads, and\n"
    "                        a link with such a junction the smaller of --minContacts and\n"
    "                        this number of read pairs. Default: 0 (no change).\n";

const char* const kHelpTail =
    "  --threads THREADS, -t THREADS\n"
    "                        Number of threads to use. (Default: 4).\n"
    "  --help, -h            show this help message and exit\n"
    "  --version             show program's version number and exit\n"
    "\n"
    "Intervals (--regionsFile, region resources): with --regionsMode restrict (default) only\n"
    "the chains with a junction that has a breakend in an interval are written, with their\n"
    "links (the chains keep their numbers); with relax all chains are written. The columns\n"
    "in_region (intervals given) and in_problem_region (problem regions given) follow the\n"
    "columns of both tables.\n"
    "\n"
    "Links table: outer_A, segment, segment_len, outer_B, class (adjacent_deletions,\n"
    "templated_insertion, segment_link; with the suffix (contacts_uninformative)),\n"
    "support_A, support_B, rr (contacts), ctrl, enrich, expected. Chains table: chain,\n"
    "n_junctions, junctions, segments.\n";

}  // namespace

int main(int argc, char** argv) {
    namespace cli = hicx::cli;
    cli::Parser parser("hicChainStructuralVariants", "Links junction calls into rearrangement chains with Hi-C contacts as evidence.");
    const std::string usage = std::string(kUsageHead) + hicx::sv::resource_usage_text(false) + kUsageTail;
    const std::string help_text = std::string(kHelpHead) + hicx::sv::resource_help_text(false) + kHelpTail;
    parser.set_usage(usage).set_help(help_text).set_version_string(hicx::kVersion);

    cli::ArgumentGroup& required = parser.group("Required arguments");
    required.add({"--contactBam", "-b"}).required().input({"bam"}).help("Indexed BAM of paired, deduplicated Hi-C reads.");
    required.add({"--calls"}).required().nargs("+").input({"tsv"}).help("Junction tables of hicFindJunctions.");
    required.add({"--outFilePrefix", "-o"}).required().help("Prefix of the output files.");

    cli::ArgumentGroup& optional = parser.group("Optional arguments");
    optional.add({"--minSupport"}).type("int").default_value(3).help("Minimum deduplicated reads of a junction.");
    optional.add({"--maxSegment"}).type("int").default_value(10000000).help("Longest segment between two junctions.");
    optional.add({"--templated"}).type("int").default_value(5000).help("Segments up to this length are templated insertions.");
    optional.add({"--minEnrichment"}).type("float").default_value(2.0).help("Minimum contact enrichment.");
    optional.add({"--minContacts"}).type("int").default_value(5).help("Minimum read pairs between the outer windows.");
    optional.add({"--minExpected"}).type("float").default_value(0.25).help("Fraction of the cis contacts of A at the segment length.");
    optional.add({"--regionMinSupport"})
        .type("int")
        .default_value(0)
        .help("Inside an interval the support and contact thresholds are lowered to this number.");
    hicx::sv::add_resource_options(optional, false);
    optional.add({"--threads", "-t"}).type("int").default_value(4).help("Number of threads to use.");
    optional.add({"--help", "-h"}).action(cli::Action::Help).help("show this help message and exit");
    optional.add({"--version"}).version(std::string("%(prog)s ") + hicx::kVersion);

    const cli::Namespace ns = parser.parse(argc, argv);
    hicx::sv::ChainOptions options;
    options.contact_bam = ns.str("contactBam");
    options.calls = ns.strs("calls");
    options.min_support = static_cast<std::int32_t>(ns.integer("minSupport"));
    options.max_segment = ns.integer("maxSegment");
    options.templated = ns.integer("templated");
    options.min_enrich = ns.real("minEnrichment");
    options.min_contacts = ns.integer("minContacts");
    options.min_expected = ns.real("minExpected");
    {
        hicx::sv::ResourceOptions resource = hicx::sv::read_resource_options(ns, false);
        options.selection = std::move(resource.request);
        options.regions_mode = resource.regions_mode;
        options.region_min_support = static_cast<std::int32_t>(ns.integer("regionMinSupport"));
        if (options.region_min_support < 0) {
            std::fprintf(stderr, "hicChainStructuralVariants: --regionMinSupport must not be negative\n");
            return 2;
        }
    }
    options.threads = static_cast<unsigned int>(std::max<std::int64_t>(1, ns.integer("threads")));
    const std::string prefix = ns.str("outFilePrefix");

    try {
        const hicx::sv::ChainResult result = hicx::sv::chain_junctions(options);
        for (const char* suffix : {".links.tsv", ".chains.tsv"}) {
            std::ofstream out(prefix + suffix, std::ios::binary | std::ios::trunc);
            if (!out) {
                std::fprintf(stderr, "hicChainStructuralVariants: cannot write '%s%s'\n", prefix.c_str(), suffix);
                return 1;
            }
            out << (std::string(suffix) == ".links.tsv" ? result.links_table : result.chains_table);
        }
        for (const std::string& message : result.messages) {
            std::fprintf(stderr, "hicChainStructuralVariants: %s\n", message.c_str());
        }
        if (result.chains_outside != 0) {
            std::fprintf(stderr, "hicChainStructuralVariants: %zu chains outside the intervals were left out\n", result.chains_outside);
        }
        std::printf("junctions %zu, candidate links %zu, links %zu, chains %zu\n", result.junctions,
                    result.candidates, result.links, result.chains);
    } catch (const std::exception& error) {
        std::fprintf(stderr, "hicChainStructuralVariants: %s\n", error.what());
        return 1;
    }
    hicx::report_resource_usage("hicChainStructuralVariants");
    return 0;
}
