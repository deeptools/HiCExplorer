// hicHaplotypeContacts: haplotype resolved Hi-C contacts, one cool per haplotype.
//
// New in HiCExplorer 4.1; there is no Python counterpart. The algorithm is
// hap_contacts.py of the Hi-C discarded reads work, the oracle the output is
// verified against, and lives in libhicx4core, namespace hicx::sv
// (hicx/sv/hap_contacts.hpp).

#include <algorithm>
#include <cstdio>
#include <string>

#include "hicx/argparse.hpp"
#include "hicx/resource_usage.hpp"
#include "hicx/sv/hap_contacts.hpp"
#include "hicx/version.hpp"

namespace {

const char* const kUsage =
    "usage: hicHaplotypeContacts --bam BAM --phasedVcf PHASEDVCF --outFilePrefix OUTFILEPREFIX\n"
    "                            --regions REGIONS [REGIONS ...]\n"
    "                            [--resolution RESOLUTION] [--link REGION REGION]\n"
    "                            [--minBaseQuality MINBASEQUALITY] [--minCoolPairs MINCOOLPAIRS]\n"
    "                            [--chunkSize CHUNKSIZE] [--threads THREADS]\n"
    "                            [--help] [--version]\n";

const char* const kHelp =
    "\n"
    "Labels every read pair with both mates in the given regions by the phased SNV\n"
    "alleles it carries (both mates, majority per phase block) and counts the pairs\n"
    "per label in bins. A pair whose votes fall in one phase block gets the label\n"
    "chrom:PS:h (h is haplotype 1 or 2); a pair with votes in two blocks, such as the\n"
    "two chromosomes of a translocation, gets chromA:PSa:h|chromB:PSb:h; pairs without a\n"
    "majority are NA.\n"
    "With the haplotype of an event known (hicStructuralVariantHaplotype), the contacts of the mutant\n"
    "and of the normal allele can be compared directly.\n"
    "\n"
    "Required arguments:\n"
    "  --bam BAM, -b BAM     Coordinate sorted and indexed BAM of paired Hi-C reads with\n"
    "                        mate fields (hicPrepareVariantBam).\n"
    "  --phasedVcf PHASEDVCF, -p PHASEDVCF\n"
    "                        VCF of phased heterozygous SNVs (GT a|b and PS).\n"
    "  --outFilePrefix OUTFILEPREFIX, -o OUTFILEPREFIX\n"
    "                        Prefix of the output files.\n"
    "  --regions REGIONS [REGIONS ...]\n"
    "                        Regions chr:start-end. Pairs count when both mates lie in\n"
    "                        these regions.\n"
    "\n"
    "Optional arguments:\n"
    "  --resolution RESOLUTION\n"
    "                        Bin size in bp. (Default: 10000).\n"
    "  --link REGION REGION  Two regions whose pairs are counted per label in the links\n"
    "                        table; may be given several times.\n"
    "  --minBaseQuality MINBASEQUALITY\n"
    "                        Bases below this quality do not vote. (Default: 20).\n"
    "  --minCoolPairs MINCOOLPAIRS\n"
    "                        A label needs this many pairs to get a cool file.\n"
    "                        (Default: 1000).\n"
    "  --chunkSize CHUNKSIZE\n"
    "                        Length in bp of the reference pieces that are read as one\n"
    "                        task. The output does not depend on it. (Default: 4000000).\n"
    "  --threads THREADS, -t THREADS\n"
    "                        Number of threads to use. (Default: 4).\n"
    "  --help, -h            show this help message and exit\n"
    "  --version             show program's version number and exit\n"
    "\n"
    "Output files: PREFIX.pixels.tsv (label, chrom1, bin1, chrom2, bin2, count),\n"
    "PREFIX.links.tsv (link, label, pairs, label_total) and one PREFIX.<label>.cool per\n"
    "label with at least --minCoolPairs pairs (':' becomes '_' and '|' becomes '__' in\n"
    "the file name). The cool files hold the whole chromosomes of the regions.\n";

}  // namespace

int main(int argc, char** argv) {
    namespace cli = hicx::cli;
    cli::Parser parser("hicHaplotypeContacts", "Haplotype resolved Hi-C contacts, one cool per haplotype.");
    parser.set_usage(kUsage).set_help(kHelp).set_version_string(hicx::kVersion);

    cli::ArgumentGroup& required = parser.group("Required arguments");
    required.add({"--bam", "-b"}).required().input({"bam"}).help("Indexed BAM of paired Hi-C reads with mate fields.");
    required.add({"--phasedVcf", "-p"}).required().input({"vcf", "vcf.gz"}).help("VCF of phased heterozygous SNVs.");
    required.add({"--outFilePrefix", "-o"}).required().help("Prefix of the output files.");
    required.add({"--regions"}).required().nargs("+").help("Regions chr:start-end.");

    cli::ArgumentGroup& optional = parser.group("Optional arguments");
    optional.add({"--resolution"}).type("int").default_value(10000).help("Bin size in bp.");
    optional.add({"--link"}).nargs(2).action(cli::Action::Append).help("Two regions whose pairs are counted per label.");
    optional.add({"--minBaseQuality"}).type("int").default_value(20).help("Minimum base quality of a vote.");
    optional.add({"--minCoolPairs"}).type("int").default_value(1000).help("Pairs a label needs for its cool file.");
    optional.add({"--chunkSize"}).type("int").default_value(4000000).help("Length in bp of one task; the output does not depend on it.");
    optional.add({"--threads", "-t"}).type("int").default_value(4).help("Number of threads to use.");
    optional.add({"--help", "-h"}).action(cli::Action::Help).help("show this help message and exit");
    optional.add({"--version"}).version(std::string("%(prog)s ") + hicx::kVersion);

    const cli::Namespace ns = parser.parse(argc, argv);
    hicx::sv::HapContactsOptions options;
    options.bam = ns.str("bam");
    options.phased_vcf = ns.str("phasedVcf");
    options.prefix = ns.str("outFilePrefix");
    options.regions = ns.strs("regions");
    options.resolution = ns.integer("resolution");
    if (ns.given("link")) {
        const std::vector<std::string> flat = ns.strs("link");
        for (std::size_t i = 0; i + 1 < flat.size(); i += 2) {
            options.links.emplace_back(flat[i], flat[i + 1]);
        }
    }
    options.min_bq = static_cast<std::int32_t>(ns.integer("minBaseQuality"));
    options.min_cool = ns.integer("minCoolPairs");
    options.chunk_bp = ns.integer("chunkSize");
    options.threads = static_cast<unsigned int>(std::max<std::int64_t>(1, ns.integer("threads")));

    try {
        const hicx::sv::HapContactsResult result = hicx::sv::hap_contacts(options);
        // The prototype's report: the eight largest labels, as a Python dict.
        std::vector<std::pair<std::string, std::int64_t>> top = result.totals;
        std::stable_sort(top.begin(), top.end(), [](const auto& a, const auto& b) { return a.second > b.second; });
        std::string line = "pairs per label: {";
        for (std::size_t i = 0; i < top.size() && i < 8; ++i) {
            line += (i == 0 ? "'" : ", '") + top[i].first + "': " + std::to_string(top[i].second);
        }
        line += "}";
        std::printf("%s\n", line.c_str());
    } catch (const std::exception& error) {
        std::fprintf(stderr, "hicHaplotypeContacts: %s\n", error.what());
        return 1;
    }
    hicx::report_resource_usage("hicHaplotypeContacts");
    return 0;
}
