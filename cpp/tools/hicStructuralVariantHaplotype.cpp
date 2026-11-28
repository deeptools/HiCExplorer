// hicStructuralVariantHaplotype: the haplotype that carries a structural variant or small variant,
// assigned with Hi-C read pairs.
//
// New in HiCExplorer 4.2; there is no Python counterpart. The algorithm is
// event_haplotype.py of the Hi-C discarded reads work, the oracle the output is
// verified against, and lives in libhicx4core, namespace hicx::sv
// (hicx/sv/event_haplotype.hpp).

#include <algorithm>
#include <cstdio>
#include <fstream>
#include <string>

#include "hicx/argparse.hpp"
#include "hicx/resource_usage.hpp"
#include "hicx/sv/event_haplotype.hpp"
#include "hicx/sv/resource_options.hpp"
#include "hicx/version.hpp"

namespace {

const char* const kUsageHead =
    "usage: hicStructuralVariantHaplotype --bam BAM --phasedVcf PHASEDVCF --outFileName OUTFILENAME\n"
    "                      [--junctions JUNCTIONS] [--eventsVcf EVENTSVCF]\n"
    "                      [--minSupport MINSUPPORT] [--top TOP]\n"
    "                      [--minBaseQuality MINBASEQUALITY] [--minVotes MINVOTES]\n"
    "                      [--farOnly] [--holdout] [--regionMinSupport REGIONMINSUPPORT]\n";

const char* const kUsageTail =
    "                      [--threads THREADS]\n"
    "                      [--help] [--version]\n";

const char* const kHelpHead =
    "\n"
    "Assigns structural variants and small variants to a haplotype with Hi-C read\n"
    "pairs. The reads that carry an event (alt reads) and the reads that span it\n"
    "without it (ref reads) vote, on the read and on its mate, for the haplotype\n"
    "whose alleles they carry at phased SNVs. The mate is a ligation partner that can\n"
    "lie megabases away, so the vote reaches phased SNVs far beyond the event. For a\n"
    "junction between chromosomes or more than 1 Mb apart, read pairs that join the\n"
    "retained 50 kb windows of the two breakends add contact votes. Votes are counted\n"
    "per phase block of the event chromosome; the event is assigned in the block with\n"
    "the most votes, and the ref reads of that block should point to the other\n"
    "haplotype (column ref_consistent).\n"
    "\n"
    "Required arguments:\n"
    "  --bam BAM, -b BAM     Coordinate sorted and indexed BAM of paired Hi-C reads with\n"
    "                        mate fields, duplicates flagged (hicPrepareVariantBam).\n"
    "  --phasedVcf PHASEDVCF, -p PHASEDVCF\n"
    "                        VCF of phased heterozygous SNVs (GT a|b and PS), for\n"
    "                        example from HapCUT2 --hic 1 or WhatsHap.\n"
    "  --outFileName OUTFILENAME, -o OUTFILENAME\n"
    "                        Output table (tab separated).\n"
    "\n"
    "Optional arguments:\n"
    "  --junctions JUNCTIONS\n"
    "                        Junction table of hicFindJunctions; both breakends of each\n"
    "                        call are events.\n"
    "  --eventsVcf EVENTSVCF\n"
    "                        VCF of indels, ITDs or SNVs; one event per record (first\n"
    "                        ALT).\n"
    "  --minSupport MINSUPPORT\n"
    "                        Junctions with fewer deduplicated reads (column 8) are not\n"
    "                        used. (Default: 5).\n"
    "  --top TOP             Use only the first TOP junctions that pass --minSupport\n"
    "                        (0: all). (Default: 0).\n"
    "  --minBaseQuality MINBASEQUALITY\n"
    "                        Bases below this quality do not vote. (Default: 20).\n"
    "  --minVotes MINVOTES   Votes in the block that an event needs for a cis/trans\n"
    "                        call. (Default: 3).\n"
    "  --farOnly             Vote only with phased sites at least 10 kb from the event\n"
    "                        (linkage beyond WGS pairs).\n"
    "  --holdout             Remove the event positions from the phased sites (accuracy\n"
    "                        test on phased SNVs).\n"
    "  --regionMinSupport REGIONMINSUPPORT\n"
    "                        With intervals: a junction with a breakend in an interval\n"
    "                        needs only the smaller of --minSupport and this number of\n"
    "                        deduplicated reads. Default: 0 (no change).\n";

const char* const kHelpTail =
    "  --threads THREADS, -t THREADS\n"
    "                        Number of threads to use. (Default: 4).\n"
    "  --help, -h            show this help message and exit\n"
    "  --version             show program's version number and exit\n"
    "\n"
    "Output columns: id, chrom, pos (1-based), kind (breakend, indel, snv), alt_reads,\n"
    "ref_reads, block (phase set), alt_h1, alt_h2 (pair votes of alt reads), alt_far\n"
    "(alt votes only from sites >= 10 kb away), p (two sided binomial test of the votes\n"
    "at 0.5), hap (1, 2 or NA), ref_h1, ref_h2, ref_consistent, contact_pairs, ct_h1,\n"
    "ct_h2, then in_region (intervals given) and in_problem_region (problem regions\n"
    "given). After an empty line, '#pair' lines give the relation (cis or trans) of\n"
    "event pairs in one block.\n";

}  // namespace

int main(int argc, char** argv) {
    namespace cli = hicx::cli;
    cli::Parser parser("hicStructuralVariantHaplotype",
                       "Assigns structural variants and small variants to a haplotype with Hi-C read pairs.");
    const std::string usage = std::string(kUsageHead) + hicx::sv::resource_usage_text(false) + kUsageTail;
    const std::string help_text = std::string(kHelpHead) + hicx::sv::resource_help_text(false) + kHelpTail;
    parser.set_usage(usage).set_help(help_text).set_version_string(hicx::kVersion);

    cli::ArgumentGroup& required = parser.group("Required arguments");
    required.add({"--bam", "-b"}).required().input({"bam"}).help("Indexed BAM of paired Hi-C reads with mate fields.");
    required.add({"--phasedVcf", "-p"}).required().input({"vcf", "vcf.gz"}).help("VCF of phased heterozygous SNVs.");
    required.add({"--outFileName", "-o"}).required().output({"tsv"}).help("Output table (tab separated).");

    cli::ArgumentGroup& optional = parser.group("Optional arguments");
    optional.add({"--junctions"}).input({"tsv"}).help("Junction table of hicFindJunctions.");
    optional.add({"--eventsVcf"}).input({"vcf", "vcf.gz"}).help("VCF of indels, ITDs or SNVs.");
    optional.add({"--minSupport"}).type("int").default_value(5).help("Minimum deduplicated reads of a junction.");
    optional.add({"--top"}).type("int").default_value(0).help("Only the first n junctions (0: all).");
    optional.add({"--minBaseQuality"}).type("int").default_value(20).help("Minimum base quality of a vote.");
    optional.add({"--minVotes"}).type("int").default_value(3).help("Votes needed for a cis/trans call.");
    optional.add({"--farOnly"}).action(cli::Action::StoreTrue).help("Vote only with sites at least 10 kb from the event.");
    optional.add({"--holdout"}).action(cli::Action::StoreTrue).help("Remove the event positions from the phased sites.");
    optional.add({"--regionMinSupport"})
        .type("int")
        .default_value(0)
        .help("Inside an interval a junction needs the smaller of --minSupport and this number of reads.");
    hicx::sv::add_resource_options(optional, false);
    optional.add({"--threads", "-t"}).type("int").default_value(4).help("Number of threads to use.");
    optional.add({"--help", "-h"}).action(cli::Action::Help).help("show this help message and exit");
    optional.add({"--version"}).version(std::string("%(prog)s ") + hicx::kVersion);

    const cli::Namespace ns = parser.parse(argc, argv);
    hicx::sv::HaplotypeOptions options;
    options.bam = ns.str("bam");
    options.phased_vcf = ns.str("phasedVcf");
    if (ns.given("junctions")) {
        options.junctions = ns.str("junctions");
    }
    if (ns.given("eventsVcf")) {
        options.events_vcf = ns.str("eventsVcf");
    }
    if (options.junctions.empty() && options.events_vcf.empty()) {
        std::fprintf(stderr, "hicStructuralVariantHaplotype: give --junctions, --eventsVcf or both\n");
        return 2;
    }
    options.min_support = static_cast<std::int32_t>(ns.integer("minSupport"));
    options.top = static_cast<std::int32_t>(ns.integer("top"));
    options.min_bq = static_cast<std::int32_t>(ns.integer("minBaseQuality"));
    options.min_votes = static_cast<std::int32_t>(ns.integer("minVotes"));
    options.far_only = ns.flag("farOnly");
    options.holdout = ns.flag("holdout");
    {
        hicx::sv::ResourceOptions resource = hicx::sv::read_resource_options(ns, false);
        options.selection = std::move(resource.request);
        options.regions_mode = resource.regions_mode;
        options.region_min_support = static_cast<std::int32_t>(ns.integer("regionMinSupport"));
        if (options.region_min_support < 0) {
            std::fprintf(stderr, "hicStructuralVariantHaplotype: --regionMinSupport must not be negative\n");
            return 2;
        }
    }
    options.threads = static_cast<unsigned int>(std::max<std::int64_t>(1, ns.integer("threads")));
    const std::string out_file = ns.str("outFileName");

    try {
        std::ofstream create(out_file, std::ios::binary | std::ios::trunc);
        if (!create) {
            std::fprintf(stderr, "hicStructuralVariantHaplotype: cannot write '%s'\n", out_file.c_str());
            return 1;
        }
        const hicx::sv::HaplotypeResult result = hicx::sv::assign_haplotypes(options);
        create << hicx::sv::format_haplotype_table(result);
        create.close();
        std::size_t assigned = 0;
        for (const auto& row : result.rows) {
            assigned += row.hap != "NA" ? 1 : 0;
        }
        for (const std::string& message : result.messages) {
            std::fprintf(stderr, "hicStructuralVariantHaplotype: %s\n", message.c_str());
        }
        if (result.skipped_outside != 0) {
            std::fprintf(stderr, "hicStructuralVariantHaplotype: %zu events outside the intervals were skipped\n", result.skipped_outside);
        }
        std::printf("events %zu, assigned %zu\n", result.rows.size(), assigned);
        if (result.skipped_genotypes != 0) {
            std::fprintf(stderr, "hicStructuralVariantHaplotype: %zu phased records with a single allele were skipped\n",
                         result.skipped_genotypes);
        }
    } catch (const std::exception& error) {
        std::fprintf(stderr, "hicStructuralVariantHaplotype: %s\n", error.what());
        return 1;
    }
    hicx::report_resource_usage("hicStructuralVariantHaplotype");
    return 0;
}
