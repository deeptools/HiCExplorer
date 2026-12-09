// hicFindJunctions: de novo genomic junctions from Hi-C split reads.
//
// New in HiCExplorer 4.1; there is no Python counterpart. The algorithm is the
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
#include "hicx/sv/resource_options.hpp"
#include "hicx/version.hpp"

namespace {

const char* const kUsage =
    "usage: hicFindJunctions --bam BAM --reference REFERENCE --outFileName OUTFILENAME\n"
    "                        | --annotateTable TSV --outFileName OUTFILENAME\n"
    "                        [--enzyme {arima,arima4,mboi,dpnii,nlaiii,hindiii,none}]\n"
    "                        [--assay {hic,microc}] [--minExactMolecules N] [--assayFDR FDR]\n"
    "                        [--nullWindow BP] [--nullCalibration {heldout,all}] [--keepLigation]\n"
    "                        [--nullCurve FILE] [--assaySummary FILE] [--matrix COOL]\n"
    "                        [--countMolecules {pair,outerEnds}] [--polyGMask {auto,on,off}]\n"
    "                        [--regions REGIONS [REGIONS ...]]\n"
    "                        [--clipWindow CLIPWINDOW]\n"
    "                        [--clusterDistance CLUSTERDISTANCE]\n"
    "                        [--minSupport MINSUPPORT] [--chunkSize CHUNKSIZE]\n"
    "                        [--threads THREADS]\n"
    "                        [--uniqueness] [--uniqueMapq MAPQ]\n"
    "                        [--repeatBed BED] [--repeatClasses CLASS [CLASS ...]]\n"
    "                        [--repeatWindow BP] [--panelOfNormals TSV [TSV ...]]\n"
    "                        [--ponTolerance BP] [--ponMinSupport N] [--largeEvent BP]\n"
    "                        [--anchorMapq MAPQ] [--anchorReads N] [--rescueSupport N]\n"
    "                        [--ponMinLibraries N] [--ponLowConfidence]\n";

const char* const kUsageResources =
    "                        [--regionMinSupport N] [--dropProblemRegions]\n"
    "                        [--library LIBRARY [LIBRARY ...]] [--kmer KMER] [--minKmerHits N]\n";

const char* const kUsageTail = "                        [--help] [--version]\n";

// The options of the search modes (docs/sv_resources_spec.md), inserted before --help.
const char* const kHelpResources =
    "  --regionMinSupport N  With intervals (--regionsFile or region resources): a call with a\n"
    "                        breakend in an interval needs the smaller of --minSupport and N\n"
    "                        molecules, the smaller of --rescueSupport and N for the rescue of a\n"
    "                        repeat call and (--assay microc) the smaller of --minExactMolecules\n"
    "                        and N exact molecules. Default: 0 (the thresholds are the same\n"
    "                        inside and outside).\n"
    "  --dropProblemRegions  Remove the calls with a breakend in a problem region (--problemFile,\n"
    "                        resources of the role problem) instead of marking them.\n"
    "  --library LIBRARY [LIBRARY ...]\n"
    "                        Sequence mode: FASTA file(s) (records may carry class=, use=START-END,\n"
    "                        species= and source= fields in the header, as for hicFindInsertions;\n"
    "                        also the sequence resources of --resources and the records of --classify).\n"
    "                        The read piece retained at each breakend of a call (a piece of a split read,\n"
    "                        the soft clip of a realigned clip) is matched against them. Not with\n"
    "                        --assay microc.\n"
    "  --kmer KMER           Odd k-mer size of the library search. (Default: 25).\n"
    "  --minKmerHits N       k-mers a read piece must share with a library record. (Default: 1).\n";

const char* const kHelpResourcesOutput =
    "\n"
    "Sequence mode (--library, --classify, sequence resources): the columns partner_class1,\n"
    "partner_element1, partner_reads1 and partner_class2, partner_element2, partner_reads2 follow the\n"
    "other columns. They name the class (vector, virus, transgene, tag, transposon, other, or\n"
    "transposon_other_species for a transposon of another species than --species or the genome build) and\n"
    "the library record that most reads of the call have as the sequence retained at the breakend ('.' and\n"
    "0: none), and how many reads have it. A false translocation at a non-reference transposon insertion has\n"
    "one side made of transposon sequence, which these columns show; a record of the species transposon wins\n"
    "a tie against a vector that contains the same sequence.\n"
    "\n"
    "Intervals (--regionsFile, region resources): --regionsMode restrict reads only the\n"
    "intervals (a read that overlaps two intervals once) and keeps a call when one of its two\n"
    "breakends lies in an interval; the molecules of a call are those whose own alignment lies\n"
    "in the intervals. --regionsMode relax reads as without intervals. The columns in_region\n"
    "(1 when one breakend of the call lies in an interval) and in_problem_region (problem\n"
    "regions given) are appended after all other columns; without these options the table\n"
    "is unchanged.\n";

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
    "  --assay {hic,microc}  Library type. 'hic' (default): restriction enzyme Hi-C, the\n"
    "                        ligation tests above apply and nothing else changes. 'microc'\n"
    "                        (Micro-C and Omni-C, MNase or DNase fragmentation, no motif):\n"
    "                        --enzyme is ignored, every split is a candidate, and a\n"
    "                        junction is genomic when independent molecules split at the\n"
    "                        identical base pair more often than ligations do (see below).\n"
    "  --minExactMolecules N (--assay microc) Molecules at the modal position needed for\n"
    "                        a genomic call. (Default: 3).\n"
    "  --assayFDR FDR        (--assay microc) Largest q-value of a genomic call. (Default: 0.01).\n"
    "  --nullWindow BP       (--assay microc) Width of the window around each breakend in\n"
    "                        which molecules join by chance. (Default: 1000).\n"
    "  --nullCalibration {heldout,all}\n"
    "                        (--assay microc) Estimate the ligation null for the\n"
    "                        chromosomes of one parity from the other parity (heldout,\n"
    "                        default) or from all of them. Bins with too few pairs borrow\n"
    "                        from the neighbouring distance bins, then from all chromosomes.\n"
    "  --keepLigation        (--assay microc) Also write the clusters classified as ligation.\n"
    "  --matrix COOL         (--assay microc) Contact matrix (cool or mcool::/resolutions/N URI,\n"
    "                        fixed bin size) of the same library. The number of molecules that\n"
    "                        join the two windows of a call by chance is the larger of the\n"
    "                        observed number and the number expected from the pixel's contact count\n"
    "                        (the library's split molecules per contact times the pixel count\n"
    "                        scaled to the window), so a window with few observed splits in a\n"
    "                        dense pixel does not look quiet.\n"
    "  --nullCurve FILE      (--assay microc) Write the null model (collision rate of\n"
    "                        independent molecules per distance bin) to this file.\n"
    "  --assaySummary FILE   (--assay microc) Write the library summary (including the\n"
    "                        multi-joint rate) to this file; it is also printed to stderr.\n"
    "  --countMolecules {pair,outerEnds}\n"
    "                        --assay hic: how support_dedup counts molecules. 'pair' (default): a\n"
    "                        read pair is one molecule, so a junction read by both mates counts\n"
    "                        once. 'outerEnds': the outer mapped ends of each mate alone (the counting of the first\n"
    "                        version of the tool, a pair with the junction in both mates counts twice).\n"
    "                        --assay microc always counts pairs.\n"
    "  --polyGMask {auto,on,off}\n"
    "                        Drop junctions with a piece of at least 20 bases of which 80 percent or\n"
    "                        more are G, or C (a poly-G tail of a two-colour sequencer read on the\n"
    "                        other strand): such pieces map to G-rich loci and give junctions that\n"
    "                        recur in unrelated molecules. The count is junction_polyg in the first\n"
    "                        line. 'auto' (default): on for --assay microc, off for --assay hic.\n"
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
    "  --annotateTable TSV   Do not read a BAM: add the repeat and panel of normals columns\n"
    "                        to an existing table of this tool (--bam and --reference\n"
    "                        are not needed; --uniqueness is not available).\n"
    "  --uniqueness          Add mapq_best (largest per-read minimum MAPQ of the two\n"
    "                        pieces), xa_frac (fraction of reads whose primary record\n"
    "                        has alternative placements, XA tag), unique_reads (reads\n"
    "                        without alternatives and with minimum MAPQ >= --uniqueMapq)\n"
    "                        and dust (low-complexity score of the more repetitive piece,\n"
    "                        mean over reads; high is repetitive).\n"
    "  --uniqueMapq MAPQ     MAPQ for unique_reads. (Default: 30).\n"
    "  --repeatBed BED       Repeat annotation (rmsk BED, gz ok; chrom, start, end, name,\n"
    "                        class, family). Adds repeat1, repeat2 (the selected class of\n"
    "                        the nearest element within --repeatWindow of the breakend,\n"
    "                        or '.') and repeat_context (none, one, both).\n"
    "  --repeatClasses CLASS [CLASS ...]\n"
    "                        Repeat families or classes (column 5 or 6 of the BED) that\n"
    "                        count. (Default: L1 Alu SVA LTR Satellite).\n"
    "  --repeatWindow BP     Distance of a breakend from an element. (Default: 300).\n"
    "  --panelOfNormals TSV [TSV ...]\n"
    "                        Junction tables of other, unrelated libraries. Adds pon_libs\n"
    "                        (libraries with a call whose two breakends lie within\n"
    "                        --ponTolerance, same chromosomes and sides) and\n"
    "                        pon_recurrent (yes/no).\n"
    "  --ponTolerance BP     (Default: 1000).\n"
    "  --ponMinSupport N     Only panel calls with at least this many molecules count.\n"
    "                        (Default: 2).\n"
    "  --largeEvent BP       Confidence is given to interchromosomal calls and to calls\n"
    "                        at least this far apart; others get '.'. (Default: 1000000).\n"
    "  --anchorMapq MAPQ, --anchorReads N\n"
    "                        A call with a repeat at one or both breakends is low\n"
    "                        confidence unless it has unique anchors: mapq_best >=\n"
    "                        MAPQ and unique_reads >= N (needs --uniqueness, or a table\n"
    "                        with these columns). (Default: 50 and 5).\n"
    "  --rescueSupport N     Also keep a repeat call with at least N molecules (0: off).\n"
    "  --ponMinLibraries N   Panel libraries needed for pon_recurrent. (Default: 1).\n"
    "  --ponLowConfidence    pon_recurrent calls are low confidence (reason pon). By\n"
    "                        default pon_recurrent is a flag only.\n"
    "  --help, -h            show this help message and exit\n"
    "  --version             show program's version number and exit\n"
    "\n"
    "Output columns: chrom1, pos1, side1, chrom2, pos2, side2 (0-based breakends; side L:\n"
    "the retained sequence lies left of pos, R: right of pos), type, support_dedup\n"
    "(distinct molecules), support_reads, gap (positive: inserted bases, negative:\n"
    "microhomology), partners1, partners2 (calls sharing the breakend's 50 bp bin; one\n"
    "or two for a genomic breakend, many for ligation and repeat hubs). The first line\n"
    "lists the read counts of the filters. With --repeatBed, --panelOfNormals or\n"
    "--uniqueness the columns named above follow, then confidence (high or low for large\n"
    "events, '.' otherwise; with --repeatBed or --panelOfNormals) and filter_reason (repeat_one, repeat_both, pon). The columns of the\n"
    "table without these options are unchanged.\n"
    "\n"
    "--assay microc. Micro-C has no ligation motif, so a ligation and a genomic junction\n"
    "look the same in one read. A genomic junction is part of the DNA: every independent\n"
    "molecule splits at the identical base pair on both breakends (after left-normalising\n"
    "a microhomology), usually with different outer ends and ligation partners. A ligation\n"
    "joins two random MNase ends, so independent molecules rarely share both exact\n"
    "positions. Molecules are read pairs (read name; a junction read by both mates counts\n"
    "once), and reads with identical outer ends are PCR duplicates of one molecule. The\n"
    "table has the columns above and then exact_molecules (molecules at the modal\n"
    "position of both breakends), position_spread (bp; larger MAD of the two breakends in\n"
    "the cluster), partner_loci (distinct 10 kb loci of the mates and other pieces of the\n"
    "molecules), multi_joint_molecules (molecules of the call with two or more joints over\n"
    "both mates), ligation_expected (expected number of other independent ligation\n"
    "molecules that share both exact positions with a molecule joining the two windows),\n"
    "p_recurrence (Poisson upper tail, times the number of distinct exact positions in the\n"
    "windows), q_recurrence (Benjamini-Hochberg over the clusters with two or more exact\n"
    "molecules) and assay_class: genomic (at least --minExactMolecules molecules and q <=\n"
    "--assayFDR), uncertain (two or more exact molecules, not genomic), ligation (one);\n"
    "cluster_molecules (last column) counts the molecules of the whole cluster (any position\n"
    "within --clusterDistance), merged by read name and outer ends.\n"
    "The null is the library's own collision rate: of all pairs of molecules that join the\n"
    "same two windows, the fraction that share both exact positions, by cis distance (two\n"
    "bins per octave) and for trans, cross-fitted over the chromosomes of even and odd\n"
    "index. Written by default are the genomic and uncertain clusters with support_dedup >=\n"
    "--minSupport. The mates are found in a second pass over the whole BAM.\n";

}  // namespace

int main(int argc, char** argv) {
    namespace cli = hicx::cli;
    cli::Parser parser("hicFindJunctions",
                       "Finds genomic junctions (candidate structural variant breakpoints) in Hi-C split reads.");
    const std::string usage = std::string(kUsage) + kUsageResources + hicx::sv::resource_usage_text(true) + kUsageTail;
    std::string help_text = hicx::sv::insert_before(
        kHelp, "  --help, -h            show this help message and exit\n",
        std::string(kHelpResources) + hicx::sv::resource_help_text(true));
    help_text = hicx::sv::insert_before(help_text, "\n--assay microc. Micro-C", kHelpResourcesOutput);
    {
        // --classify here is another way to name library records, not a labelling of events
        const std::size_t from = help_text.find("  --classify CLASSIFY [CLASSIFY ...]\n");
        const std::size_t to = help_text.find("inserted_kmers.\n", from);
        if (from != std::string::npos && to != std::string::npos) {
            help_text.replace(from, to + std::string("inserted_kmers.\n").size() - from,
                              "  --classify CLASSIFY [CLASSIFY ...]\n"
                              "                        Sequence resources (names of the manifest) or FASTA files that are added to\n"
                              "                        the library of the sequence mode.\n");
        }
    }
    parser.set_usage(usage).set_help(help_text).set_version_string(hicx::kVersion);

    cli::ArgumentGroup& required = parser.group("Required arguments");
    required.add({"--bam", "-b"})
        .input({"bam"})
        .help("Coordinate sorted and indexed BAM file of the Hi-C reads.");
    required.add({"--reference", "-r"})
        .input({"fasta"})
        .help("Indexed reference FASTA the reads were aligned to.");
    required.add({"--outFileName", "-o"})
        .required()
        .output({"tsv"})
        .help("Output table (tab separated).");

    cli::ArgumentGroup& optional = parser.group("Optional arguments");
    optional.add({"--annotateTable"}).input({"tsv"}).help("Annotate an existing table instead of reading a BAM.");
    optional.add({"--uniqueness"}).action(cli::Action::StoreTrue).help("Add the uniqueness columns.");
    optional.add({"--uniqueMapq"}).type("int").default_value(30).help("MAPQ for unique_reads.");
    optional.add({"--repeatBed"}).input({"bed"}).help("Repeat annotation (rmsk BED).");
    optional.add({"--repeatClasses"}).nargs("+").help("Repeat families or classes that count.");
    optional.add({"--repeatWindow"}).type("int").default_value(300).help("Distance of a breakend from a repeat.");
    optional.add({"--panelOfNormals"}).nargs("+").input({"tsv"}).help("Junction tables of unrelated libraries.");
    optional.add({"--ponTolerance"}).type("int").default_value(1000).help("Breakend distance for a panel match.");
    optional.add({"--ponMinSupport"}).type("int").default_value(2).help("Minimum support of a panel call.");
    optional.add({"--largeEvent"}).type("int").default_value(1000000).help("Minimum distance of a large event.");
    optional.add({"--anchorMapq"}).type("int").default_value(50).help("Unique anchors: minimum mapq_best.");
    optional.add({"--anchorReads"}).type("int").default_value(5).help("Unique anchors: minimum unique_reads.");
    optional.add({"--rescueSupport"}).type("int").default_value(0).help("Molecules that rescue a repeat call; 0 is off.");
    optional.add({"--ponMinLibraries"}).type("int").default_value(1).help("Panel libraries needed for pon_recurrent.");
    optional.add({"--ponLowConfidence"}).action(cli::Action::StoreTrue).help("pon_recurrent calls are low confidence.");
    optional.add({"--enzyme"})
        .choices({"arima", "arima4", "mboi", "dpnii", "nlaiii", "hindiii", "none"})
        .default_value("arima")
        .help("Restriction enzyme of the protocol.");
    optional.add({"--assay"})
        .choices({"hic", "microc"})
        .default_value("hic")
        .help("Library type: hic (restriction enzyme Hi-C) or microc (Micro-C, Omni-C).");
    optional.add({"--minExactMolecules"}).type("int").default_value(3).help("microc: molecules at the modal position of a genomic call.");
    optional.add({"--assayFDR"}).type("float").default_value(0.01).help("microc: largest q-value of a genomic call.");
    optional.add({"--nullWindow"}).type("int").default_value(1000).help("microc: window of the ligation null in bp.");
    optional.add({"--nullCalibration"})
        .choices({"heldout", "all"})
        .default_value("heldout")
        .help("microc: null estimated from the other half of the chromosomes (heldout) or from all.");
    optional.add({"--keepLigation"}).action(cli::Action::StoreTrue).help("microc: also write ligation clusters.");
    optional.add({"--nullCurve"}).output({"tsv"}).help("microc: write the null model curve.");
    optional.add({"--matrix"}).input({"cool"}).help("microc: contact matrix (cool or mcool URI) that scales the expected ligation molecules.");
    optional.add({"--assaySummary"}).output({"txt"}).help("microc: write the library summary.");
    optional.add({"--countMolecules"})
        .choices({"pair", "outerEnds"})
        .default_value("pair")
        .help("hic: count molecules by read pair (default) or by the outer ends of one mate (the counting of the first version of the tool).");
    optional.add({"--polyGMask"})
        .choices({"auto", "on", "off"})
        .default_value("auto")
        .help("Drop junctions with a poly-G (or poly-C) piece; auto: on for microc, off for hic.");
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
    hicx::sv::add_region_threshold_options(optional, true);
    optional.add({"--library"}).nargs("+").input({"fasta"}).help("Sequence mode: FASTA file(s) the read pieces at the breakends are matched against.");
    optional.add({"--kmer"}).type("int").default_value(25).help("Odd k-mer size of the library search.");
    optional.add({"--minKmerHits"}).type("int").default_value(1).help("k-mers a read piece must share with a library record.");
    hicx::sv::add_resource_options(optional, true);
    optional.add({"--threads", "-t"}).type("int").default_value(4).help("Number of threads to use.");
    optional.add({"--help", "-h"}).action(cli::Action::Help).help("show this help message and exit");
    optional.add({"--version"}).version(std::string("%(prog)s ") + hicx::kVersion);

    const cli::Namespace ns = parser.parse(argc, argv);
    hicx::sv::JunctionCallOptions options;
    hicx::sv::AnnotationOptions& an = options.annotation;
    an.uniqueness = ns.flag("uniqueness");
    an.unique_mapq = static_cast<std::int32_t>(ns.integer("uniqueMapq"));
    if (ns.given("repeatBed")) an.repeat_bed = ns.str("repeatBed");
    if (ns.given("repeatClasses")) an.repeat_classes = ns.strs("repeatClasses");
    an.repeat_window = static_cast<std::int32_t>(ns.integer("repeatWindow"));
    if (ns.given("panelOfNormals")) an.panel = ns.strs("panelOfNormals");
    an.pon_tolerance = static_cast<std::int32_t>(ns.integer("ponTolerance"));
    an.pon_min_support = static_cast<std::int32_t>(ns.integer("ponMinSupport"));
    an.large_bp = ns.integer("largeEvent");
    an.anchor_mapq = static_cast<std::int32_t>(ns.integer("anchorMapq"));
    an.anchor_reads = static_cast<std::int32_t>(ns.integer("anchorReads"));
    an.rescue_support = static_cast<std::int32_t>(ns.integer("rescueSupport"));
    an.pon_min_libraries = static_cast<std::int32_t>(ns.integer("ponMinLibraries"));
    an.pon_low = ns.flag("ponLowConfidence");
    if (ns.given("annotateTable")) {
        if (an.uniqueness || (an.repeat_bed.empty() && an.panel.empty())) {
            std::fprintf(stderr, "hicFindJunctions: --annotateTable needs --repeatBed and/or --panelOfNormals and cannot add --uniqueness\n");
            return 2;
        }
        try {
            const std::string text = hicx::sv::annotate_junction_table(ns.str("annotateTable"), an);
            std::ofstream out(ns.str("outFileName"), std::ios::binary | std::ios::trunc);
            out << text;
            if (!out) {
                std::fprintf(stderr, "hicFindJunctions: cannot write '%s'\n", ns.str("outFileName").c_str());
                return 1;
            }
        } catch (const std::exception& error) {
            std::fprintf(stderr, "hicFindJunctions: %s\n", error.what());
            return 1;
        }
        return 0;
    }
    if (!ns.given("bam") || !ns.given("reference")) {
        std::fprintf(stderr, "hicFindJunctions: --bam and --reference are required (or --annotateTable)\n");
        return 2;
    }
    options.bam = ns.str("bam");
    options.reference = ns.str("reference");
    options.enzyme = ns.str("enzyme");
    options.assay = ns.str("assay");
    options.pair_count = ns.str("countMolecules") == "pair";
    options.poly_g_mask = ns.str("polyGMask");
    const bool microc = options.assay == "microc";
    if (!microc && (ns.given("minExactMolecules") || ns.given("assayFDR") || ns.given("nullWindow") ||
                    ns.given("nullCalibration") || ns.flag("keepLigation") || ns.given("nullCurve") ||
                    ns.given("assaySummary") || ns.given("matrix"))) {
        std::fprintf(stderr, "hicFindJunctions: --minExactMolecules, --assayFDR, --nullWindow, --nullCalibration, "
                             "--keepLigation, --nullCurve, --assaySummary and --matrix need --assay microc\n");
        return 2;
    }
    options.min_exact_molecules = static_cast<std::int32_t>(ns.integer("minExactMolecules"));
    options.assay_fdr = ns.real("assayFDR");
    options.null_window = static_cast<std::int32_t>(ns.integer("nullWindow"));
    options.null_heldout = ns.str("nullCalibration") == "heldout";
    options.keep_ligation = ns.flag("keepLigation");
    if (ns.given("matrix")) {
        options.matrix = ns.str("matrix");
    }
    if (microc && (options.null_window < 10 || options.min_exact_molecules < 2)) {
        std::fprintf(stderr, "hicFindJunctions: --nullWindow must be at least 10 and --minExactMolecules at least 2\n");
        return 2;
    }
    if (ns.given("regions")) {
        options.regions = ns.strs("regions");
    }
    options.clip_window = static_cast<std::int32_t>(ns.integer("clipWindow"));
    options.cluster_distance = static_cast<std::int32_t>(ns.integer("clusterDistance"));
    options.min_support = static_cast<std::int32_t>(ns.integer("minSupport"));
    {
        hicx::sv::ResourceOptions resource = hicx::sv::read_resource_options(ns, true);
        options.selection = std::move(resource.request);
        options.regions_mode = resource.regions_mode;
        if (ns.given("library")) {
            options.libraries = ns.strs("library");
        }
        options.kmer = static_cast<std::int32_t>(ns.integer("kmer"));
        options.min_kmer_hits = static_cast<std::int32_t>(ns.integer("minKmerHits"));
        std::string error;
        if (!hicx::sv::read_region_threshold_options(ns, true, options.region_min_support, options.drop_problem_regions, error)) {
            std::fprintf(stderr, "hicFindJunctions: %s\n", error.c_str());
            return 2;
        }
    }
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
        for (const std::string& message : result.messages) {
            std::fprintf(stderr, "hicFindJunctions: %s\n", message.c_str());
        }
        create << hicx::sv::format_junction_table(result);
        create.close();
        if (microc) {
            if (ns.given("nullCurve")) {
                std::ofstream curve(ns.str("nullCurve"), std::ios::binary | std::ios::trunc);
                curve << result.null_curve_text;
            }
            if (ns.given("assaySummary")) {
                std::ofstream summary(ns.str("assaySummary"), std::ios::binary | std::ios::trunc);
                summary << result.summary_text;
            }
            std::fprintf(stderr, "%s", result.summary_text.c_str());
        }
        std::fprintf(stderr, "hicFindJunctions: %zu calls (%zu clusters before the support filter)\n",
                     result.calls.size(), result.clusters);
    } catch (const std::exception& error) {
        std::fprintf(stderr, "hicFindJunctions: %s\n", error.what());
        return 1;
    }
    hicx::report_resource_usage("hicFindJunctions");
    return 0;
}
