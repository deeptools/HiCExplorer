// hicFindInsertions: non-reference insertions and integration sites from Hi-C reads.
//
// New in HiCExplorer 4.1; there is no Python counterpart. The vector search is that
// of scripts/transgene.py of the Hi-C discarded reads work (the oracle of the k-mer
// counts, tests/equiv_cpp_insertions.py there); the algorithm lives in libhicx4core,
// namespace hicx::sv (hicx/sv/insertions.hpp).

#include <algorithm>
#include <cstdio>
#include <fstream>
#include <stdexcept>
#include <string>

#include "hicx/argparse.hpp"
#include "hicx/resource_usage.hpp"
#include "hicx/sv/insertions.hpp"
#include "hicx/sv/resource_options.hpp"
#include "hicx/version.hpp"

namespace {

const char* const kUsageHead =
    "usage: hicFindInsertions --bam BAM --reference REFERENCE --outFileName OUTFILENAME\n"
    "                         [--library LIBRARY [LIBRARY ...]]\n"
    "                         [--enzyme {arima,arima4,mboi,dpnii,nlaiii,hindiii,none}]\n"
    "                         [--assay {hic,microc}]\n"
    "                         [--regions REGIONS [REGIONS ...]] [--kmer KMER]\n"
    "                         [--minKmerHits MINKMERHITS] [--minClip MINCLIP]\n"
    "                         [--clipWindow CLIPWINDOW] [--minMapq MINMAPQ]\n"
    "                         [--anchorMapq ANCHORMAPQ] [--window WINDOW]\n"
    "                         [--clusterDistance CLUSTERDISTANCE]\n"
    "                         [--pairDistance PAIRDISTANCE] [--minSupport MINSUPPORT]\n"
    "                         [--minJunctionSupport MINJUNCTIONSUPPORT]\n"
    "                         [--siteTolerance SITETOLERANCE]\n"
    "                         [--minConsensus MINCONSENSUS]\n"
    "                         [--minSingleSupport MINSINGLESUPPORT]\n"
    "                         [--minAnchorSupport MINANCHORSUPPORT]\n"
    "                         [--linkDistance LINKDISTANCE]\n"
    "                         [--multimapUnplaced] [--anchorAllHits] [--unplacedPairs]\n"
    "                         [--requireLibrary] [--noLowConfidence]\n"
    "                         [--libraryTables PREFIX] [--detailTables]\n"
    "                         [--libraryClipMin LIBRARYCLIPMIN]\n"
    "                         [--regionMinSupport REGIONMINSUPPORT] [--dropProblemRegions]\n";

const char* const kUsageTail =
    "                         [--walks WALKS]\n"
    "                         [--chunkSize CHUNKSIZE] [--threads THREADS]\n"
    "                         [--help] [--version]\n";

const char* const kHelpHead =
    "\n"
    "Finds non-reference insertions and integration sites (transposable elements,\n"
    "vectors, viruses, any sequence) in Hi-C reads whose partner sequence does not\n"
    "map to the reference. Evidence: pairs with one unmapped mate and a uniquely\n"
    "mapped mate, and soft clips of at least --minClip bases at a confidently mapped\n"
    "position whose clipped bases are not placed elsewhere and are not a Hi-C\n"
    "ligation. Evidence is clustered by position and orientation, molecules are\n"
    "collapsed by the outer read ends, the clusters of the two junctions of an\n"
    "insertion are paired (target site duplication or short gap), and the sequences\n"
    "of each event are compared with the k-mer index of the --library FASTA files\n"
    "and assembled into a consensus.\n"
    "\n"
    "Required arguments:\n"
    "  --bam BAM, -b BAM     Coordinate sorted and indexed BAM file of the Hi-C reads\n"
    "                        (all mates in one file, the mates of a pair share the read\n"
    "                        name), including the unmapped reads.\n"
    "  --reference REFERENCE, -r REFERENCE\n"
    "                        Indexed reference FASTA the reads were aligned to.\n"
    "  --outFileName OUTFILENAME, -o OUTFILENAME\n"
    "                        Output table (tab separated), one line per event.\n"
    "\n"
    "Optional arguments:\n"
    "  --library LIBRARY [LIBRARY ...]\n"
    "                        FASTA files of the sequences to look for (every record is\n"
    "                        one library sequence). Without a library only the\n"
    "                        sequences of the events are reported.\n"
    "  --enzyme {arima,arima4,mboi,dpnii,nlaiii,hindiii,none}\n"
    "                        Restriction enzyme of the protocol. (Default: arima).\n"
    "  --assay {hic,microc}  Library type. 'hic' (default): no change. 'microc' (Micro-C,\n"
    "                        Omni-C: no ligation motif or restriction site): --enzyme is\n"
    "                        ignored, so neither the ligation motif test of the clips nor the\n"
    "                        restriction site test of the junction clusters applies. Nothing\n"
    "                        else depends on the motif: a clip cluster is reported only with\n"
    "                        a consensus of the clipped bases (--minConsensus) shared by the\n"
    "                        molecules, which ligation partners at one MNase end do not give,\n"
    "                        and anchors (unplaced mate beside a placed one) need no motif.\n"
    "  --regions REGIONS [REGIONS ...]\n"
    "                        Only reads overlapping these regions (chr or\n"
    "                        chr:start-end, 1-based); the unmapped reads without a\n"
    "                        position are always read. Default: all reference\n"
    "                        sequences of the BAM header.\n"
    "  --kmer KMER           Odd k-mer size of the library search. (Default: 25).\n"
    "  --minKmerHits MINKMERHITS\n"
    "                        k-mers a read must share with the library. (Default: 1).\n"
    "  --minClip MINCLIP     Shortest soft clip used as evidence. (Default: 20).\n"
    "  --clipWindow CLIPWINDOW\n"
    "                        A clip found within this many bp of its clip point is\n"
    "                        placed and not evidence; 0 switches the search off.\n"
    "                        (Default: 20000).\n"
    "  --minMapq MINMAPQ     Minimum mapping quality of a read with a clip; reads with\n"
    "                        an XA tag (alternative hits) are not used. (Default: 30).\n"
    "  --anchorMapq ANCHORMAPQ\n"
    "                        Minimum mapping quality of the mate that anchors an\n"
    "                        unplaced read. (Default: 30).\n"
    "  --window WINDOW       Anchors of one orientation whose positions chain within\n"
    "                        this many bp form a cluster. (Default: 500).\n"
    "  --clusterDistance CLUSTERDISTANCE\n"
    "                        Clips whose junction positions chain within this many bp\n"
    "                        form a junction cluster. (Default: 10).\n"
    "  --pairDistance PAIRDISTANCE\n"
    "                        Largest target site duplication and largest gap between\n"
    "                        the left and the right junction of an event. (Default: 50).\n"
    "  --minSupport MINSUPPORT\n"
    "                        Minimum number of distinct molecules of an event.\n"
    "                        (Default: 3).\n"
    "  --minJunctionSupport MINJUNCTIONSUPPORT\n"
    "                        Minimum number of distinct molecules of a junction (clip)\n"
    "                        cluster. (Default: 2).\n"
    "  --siteTolerance SITETOLERANCE\n"
    "                        A junction cluster within this many bp of a restriction site\n"
    "                        of the enzyme in the reference is a Hi-C ligation or a\n"
    "                        fragment end and is dropped; 0 switches the test off.\n"
    "                        (Default: 4).\n"
    "  --minConsensus MINCONSENSUS\n"
    "                        Minimum length of the clip consensus of a junction cluster:\n"
    "                        the clips of one insertion agree on the inserted bases, the\n"
    "                        clips of Hi-C ligations to different partners do not.\n"
    "                        (Default: 20).\n"
    "  --minSingleSupport MINSINGLESUPPORT\n"
    "                        Minimum number of distinct molecules of an event with only\n"
    "                        one junction. (Default: 6).\n"
    "  --minAnchorSupport MINANCHORSUPPORT\n"
    "                        Minimum number of distinct molecules of an event without\n"
    "                        junction. (Default: 10).\n"
    "  --linkDistance LINKDISTANCE\n"
    "                        An event without junction that has the library sequence\n"
    "                        of an event with junction within this many bp is marked\n"
    "                        as linked to it (the unplaced mates of an insertion are\n"
    "                        in contact with the surrounding region). (Default: 100000).\n"
    "  --multimapUnplaced    Reads with MAPQ 0 and no XA tag whose sequence has a\n"
    "                        library hit also count as unplaced.\n"
    "  --anchorAllHits       Every read with a library hit anchors its mate, mapped or\n"
    "                        not (the vector search of the feasibility test).\n"
    "  --unplacedPairs       Count pairs of which neither mate is placed per library\n"
    "                        sequence (column unplaced_pairs of the library table).\n"
    "  --requireLibrary      Report only events with a library hit.\n"
    "  --noLowConfidence     Drop the low confidence events. By default the events that\n"
    "                        have neither both junctions nor a library sequence (one\n"
    "                        junction, or unplaced mates only) go to\n"
    "                        OUTFILENAME-without-.tsv.low_confidence.tsv.\n"
    "  --libraryTables PREFIX\n"
    "                        Also write PREFIX.library.tsv (counts per library\n"
    "                        sequence) and PREFIX.coverage.tsv.\n"
    "  --detailTables        With --libraryTables also write the tables of the reads\n"
    "                        with a library hit: PREFIX.hit_reads.tsv, PREFIX.anchors.tsv\n"
    "                        and PREFIX.clips.tsv (large for a repeat library).\n"
    "  --libraryClipMin LIBRARYCLIPMIN\n"
    "                        Soft clip length of a library hit read in PREFIX.clips.tsv.\n"
    "                        (Default: 15).\n"
    "  --regionMinSupport REGIONMINSUPPORT\n"
    "                        With intervals (--regionsFile or region resources): inside an\n"
    "                        interval --minSupport, --minSingleSupport, --minAnchorSupport\n"
    "                        and --minJunctionSupport are replaced by the smaller of their\n"
    "                        value and this number, so that the full evidence in known hot\n"
    "                        spots is reported. Default: 0 (the thresholds are the same\n"
    "                        inside and outside).\n"
    "  --dropProblemRegions  Remove the events in problem regions (--problemFile, resources of\n"
    "                        the role problem) instead of marking them.\n";

const char* const kHelpTail =
    "  --walks WALKS         Molecule walk table (hicMoleculeWalks --outWalks, plain or\n"
    "                        gzip). Unplaced read stretches between the unique segments\n"
    "                        of a walk are insertion evidence with the inserted sequence:\n"
    "                        a stretch between two segments of one locus (same chromosome\n"
    "                        and strand, at most --window bp apart) gives both junctions,\n"
    "                        a stretch next to one segment gives one junction. The\n"
    "                        output gets the columns walk_full_span, walk_partial and\n"
    "                        walk_seq_len_max.\n"
    "  --chunkSize CHUNKSIZE\n"
    "                        Length in bp of the reference pieces that are processed as\n"
    "                        one task. The output does not depend on it. (Default: 8000000).\n"
    "  --threads THREADS, -t THREADS\n"
    "                        Number of threads to use. (Default: 4).\n"
    "  --help, -h            show this help message and exit\n"
    "  --version             show program's version number and exit\n"
    "\n"
    "Output columns: chrom, pos (0-based first base after the left junction), right_pos\n"
    "(0-based first base after the insertion), tsd (pos - right_pos: target site\n"
    "duplication, negative for a gap), class (pair: both junctions, junction: one,\n"
    "anchors: none), strand and element (best library\n"
    "sequence), element_start and element_end, library_reads, support_left,\n"
    "support_right, support_anchor, support (distinct molecules), consensus_length,\n"
    "consensus_reads, linked, left_seq, right_seq, consensus. Only with the option that\n"
    "fills it, further columns follow: element_class (--library with class= fields, or\n"
    "--classify), inserted_class, inserted_element, inserted_species, inserted_kmers\n"
    "(--classify), in_region (intervals given) and in_problem_region (problem regions given). With --walks the\n"
    "columns walk_full_span, walk_partial (distinct molecules) and walk_seq_len_max follow.\n"
    "\n"
    "FASTA header fields of a --library record (after the name, key=value separated by\n"
    "space): class={vector,virus,transgene,tag,transposon,other}, use=START-END (1-based,\n"
    "inclusive: only this part of the record is matched), species=NAME, source=TEXT.\n";

}  // namespace

int main(int argc, char** argv) {
    namespace cli = hicx::cli;
    cli::Parser parser("hicFindInsertions",
                       "Finds non-reference insertions and integration sites in Hi-C reads.");
    const std::string usage = std::string(kUsageHead) + hicx::sv::resource_usage_text(true) + kUsageTail;
    // the help text is the head, the options of the search modes, then the rest
    const std::string help_text = std::string(kHelpHead) + hicx::sv::resource_help_text(true) + kHelpTail;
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
    optional.add({"--library"}).nargs("+").input({"fasta"}).help("FASTA files of the sequences to look for.");
    optional.add({"--enzyme"})
        .choices({"arima", "arima4", "mboi", "dpnii", "nlaiii", "hindiii", "none"})
        .default_value("arima")
        .help("Restriction enzyme of the protocol.");
    optional.add({"--assay"})
        .choices({"hic", "microc"})
        .default_value("hic")
        .help("Library type: hic (restriction enzyme Hi-C) or microc (Micro-C, Omni-C).");
    optional.add({"--regions"}).nargs("+").help("Only reads overlapping these regions.");
    optional.add({"--kmer"}).type("int").default_value(25).help("Odd k-mer size of the library search.");
    optional.add({"--minKmerHits"}).type("int").default_value(1).help("k-mers a read must share with the library.");
    optional.add({"--minClip"}).type("int").default_value(20).help("Shortest soft clip used as evidence.");
    optional.add({"--clipWindow"})
        .type("int")
        .default_value(20000)
        .help("A clip found within this many bp of its clip point is placed; 0 switches the search off.");
    optional.add({"--minMapq"}).type("int").default_value(30).help("Minimum mapping quality of a read with a clip.");
    optional.add({"--anchorMapq"})
        .type("int")
        .default_value(30)
        .help("Minimum mapping quality of the mate that anchors an unplaced read.");
    optional.add({"--window"}).type("int").default_value(500).help("Anchor clustering distance in bp.");
    optional.add({"--clusterDistance"}).type("int").default_value(10).help("Junction clustering distance in bp.");
    optional.add({"--pairDistance"})
        .type("int")
        .default_value(50)
        .help("Largest target site duplication and gap between the two junctions of an event.");
    optional.add({"--minSupport"})
        .type("int")
        .default_value(3)
        .help("Minimum number of distinct molecules of an event.");
    optional.add({"--minJunctionSupport"})
        .type("int")
        .default_value(2)
        .help("Minimum number of distinct molecules of a junction (clip) cluster.");
    optional.add({"--siteTolerance"})
        .type("int")
        .default_value(4)
        .help("A junction cluster within this many bp of a restriction site is dropped; 0 switches the test off.");
    optional.add({"--minConsensus"})
        .type("int")
        .default_value(20)
        .help("Minimum length of the clip consensus of a junction cluster.");
    optional.add({"--minSingleSupport"})
        .type("int")
        .default_value(6)
        .help("Minimum number of distinct molecules of an event with only one junction.");
    optional.add({"--minAnchorSupport"})
        .type("int")
        .default_value(10)
        .help("Minimum number of distinct molecules of an event without junction.");
    optional.add({"--linkDistance"})
        .type("int")
        .default_value(100000)
        .help("An event without junction is linked to an event with junction of the same library sequence within this distance.");
    optional.add({"--multimapUnplaced"})
        .action(cli::Action::StoreTrue)
        .help("Reads with MAPQ 0, no XA tag and a library hit also count as unplaced.");
    optional.add({"--anchorAllHits"})
        .action(cli::Action::StoreTrue)
        .help("Every read with a library hit anchors its mate, mapped or not.");
    optional.add({"--unplacedPairs"})
        .action(cli::Action::StoreTrue)
        .help("Count pairs of which neither mate is placed per library sequence.");
    optional.add({"--requireLibrary"}).action(cli::Action::StoreTrue).help("Report only events with a library hit.");
    optional.add({"--noLowConfidence"})
        .action(cli::Action::StoreTrue)
        .help("Drop the events with one junction or anchors only and no library sequence.");
    optional.add({"--libraryTables"}).help("Prefix of the library detail tables.");
    optional.add({"--detailTables"})
        .action(cli::Action::StoreTrue)
        .help("With --libraryTables also write the per-read tables of the library hits.");
    optional.add({"--libraryClipMin"})
        .type("int")
        .default_value(15)
        .help("Soft clip length of a library hit read in the clip table.");
    optional.add({"--regionMinSupport"})
        .type("int")
        .default_value(0)
        .help("Inside an interval every support threshold is replaced by the smaller of it and this number.");
    optional.add({"--dropProblemRegions"})
        .action(cli::Action::StoreTrue)
        .help("Remove the events in problem regions instead of marking them.");
    hicx::sv::add_resource_options(optional, true);
    optional.add({"--walks"}).input({"tsv"}).help("Molecule walk table; unplaced stretches between unique segments are insertion evidence.");
    optional.add({"--chunkSize"})
        .type("int")
        .default_value(8000000)
        .help("Length in bp of the reference pieces processed as one task; the output does not depend on it.");
    optional.add({"--threads", "-t"}).type("int").default_value(4).help("Number of threads to use.");
    optional.add({"--help", "-h"}).action(cli::Action::Help).help("show this help message and exit");
    optional.add({"--version"}).version(std::string("%(prog)s ") + hicx::kVersion);

    const cli::Namespace ns = parser.parse(argc, argv);
    hicx::sv::InsertionOptions options;
    options.bam = ns.str("bam");
    options.reference = ns.str("reference");
    if (ns.given("library")) {
        options.libraries = ns.strs("library");
    }
    options.enzyme = ns.str("assay") == "microc" ? std::string("none") : ns.str("enzyme");
    if (ns.given("walks")) {
        options.walks = ns.str("walks");
    }
    if (ns.given("regions")) {
        options.regions = ns.strs("regions");
    }
    const auto integer = [&](const char* name) { return static_cast<std::int32_t>(ns.integer(name)); };
    options.kmer = integer("kmer");
    options.min_kmer_hits = integer("minKmerHits");
    options.min_clip = integer("minClip");
    options.clip_window = integer("clipWindow");
    options.min_mapq = integer("minMapq");
    options.anchor_mapq = integer("anchorMapq");
    options.window = integer("window");
    options.cluster_distance = integer("clusterDistance");
    options.pair_distance = integer("pairDistance");
    options.min_support = integer("minSupport");
    options.library_clip_min = integer("libraryClipMin");
    options.min_junction_support = integer("minJunctionSupport");
    options.link_distance = integer("linkDistance");
    options.min_consensus = integer("minConsensus");
    options.min_single_support = integer("minSingleSupport");
    options.site_tolerance = integer("siteTolerance");
    options.min_anchor_support = integer("minAnchorSupport");
    {
        hicx::sv::ResourceOptions resource = hicx::sv::read_resource_options(ns, true);
        options.selection = std::move(resource.request);
        options.regions_mode = resource.regions_mode;
        options.drop_problem_regions = ns.flag("dropProblemRegions");
        options.region_min_support = integer("regionMinSupport");
        if (options.region_min_support < 0) {
            std::fprintf(stderr, "hicFindInsertions: --regionMinSupport must not be negative\n");
            return 2;
        }
    }
    options.multimap_unplaced = ns.flag("multimapUnplaced");
    options.anchor_all_hits = ns.flag("anchorAllHits");
    options.keep_low_confidence = !ns.flag("noLowConfidence");
    options.unplaced_pairs = ns.flag("unplacedPairs");
    options.require_library = ns.flag("requireLibrary");
    const std::string prefix = ns.given("libraryTables") ? ns.str("libraryTables") : std::string();
    options.library_tables = !prefix.empty();
    options.detail_tables = options.library_tables && ns.flag("detailTables");
    // --libraryTables needs a sequence library, from --library or a sequence resource of
    // --resources; it is checked once the resources are resolved (find_insertions).
    if (options.library_tables && options.libraries.empty() && options.selection.resources.empty()) {
        std::fprintf(stderr, "hicFindInsertions: --libraryTables needs --library or a sequence resource\n");
        return 2;
    }
    if (options.kmer < 5 || options.kmer > 31 || options.kmer % 2 == 0) {
        std::fprintf(stderr, "hicFindInsertions: --kmer must be odd and between 5 and 31\n");
        return 2;
    }
    options.chunk_bp = ns.integer("chunkSize");
    if (options.chunk_bp < 1) {
        std::fprintf(stderr, "hicFindInsertions: --chunkSize must be at least 1\n");
        return 2;
    }
    options.threads = static_cast<unsigned int>(std::max<std::int64_t>(1, ns.integer("threads")));
    const std::string out_file = ns.str("outFileName");

    try {
        std::ofstream create(out_file, std::ios::binary | std::ios::trunc);
        if (!create) {
            std::fprintf(stderr, "hicFindInsertions: cannot write '%s'\n", out_file.c_str());
            return 1;
        }
        const hicx::sv::InsertionResult result = hicx::sv::find_insertions(options);
        for (const std::string& message : result.messages) {
            std::fprintf(stderr, "hicFindInsertions: %s\n", message.c_str());
        }
        create << hicx::sv::format_insertion_table(result);
        create.close();
        if (options.keep_low_confidence) {
            std::string base = out_file;
            if (base.size() > 4 && base.compare(base.size() - 4, 4, ".tsv") == 0) {
                base.resize(base.size() - 4);
            }
            std::ofstream low(base + ".low_confidence.tsv", std::ios::binary | std::ios::trunc);
            if (!low) {
                throw std::runtime_error("cannot write '" + base + ".low_confidence.tsv'");
            }
            low << hicx::sv::format_low_confidence_table(result);
        }
        if (options.library_tables) {
            const auto write = [&](const std::string& suffix, const std::string& text) {
                std::ofstream f(prefix + suffix, std::ios::binary | std::ios::trunc);
                if (!f) {
                    throw std::runtime_error("cannot write '" + prefix + suffix + "'");
                }
                f << text;
            };
            write(".library.tsv", hicx::sv::format_library_table(result));
            write(".coverage.tsv", result.coverage_text);
            if (options.detail_tables) {
                write(".hit_reads.tsv", result.hit_reads_text);
                write(".anchors.tsv", result.anchors_text);
                write(".clips.tsv", result.clips_text);
            }
        }
        const auto count = [&](const char* name) {
            const auto it = result.counters.find(name);
            return it == result.counters.end() ? 0LL : static_cast<long long>(it->second);
        };
        std::fprintf(stderr,
                     "hicFindInsertions: %zu confident events (%lld with both junctions, %lld with one junction and a "
                     "library sequence, %lld anchors only with a library sequence), %lld low confidence (%lld one "
                     "junction, %lld anchors only)\n",
                     result.events.size(), count("events_pair"), count("events_junction"), count("events_anchors"),
                     count("low_confidence_events"), count("low_confidence_junction"), count("low_confidence_anchors"));
    } catch (const std::exception& error) {
        std::fprintf(stderr, "hicFindInsertions: %s\n", error.what());
        return 1;
    }
    hicx::report_resource_usage("hicFindInsertions");
    return 0;
}
