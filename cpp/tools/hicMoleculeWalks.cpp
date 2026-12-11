// hicMoleculeWalks: multi-fragment molecule walks from Hi-C read pairs, long
// reads or Pore-C fragment tables.
//
// New in HiCExplorer 4.1; there is no Python counterpart. The algorithm is
// caller/molecule_walks.py of the Hi-C discarded reads work (the oracle the
// output is verified against); it lives in libhicx4core, namespace hicx::sv
// (hicx/sv/molecule_walks.hpp, hicx/sv/walk.hpp).

#include <algorithm>
#include <cstdio>
#include <fstream>
#include <string>
#include <vector>

#include "hicx/argparse.hpp"
#include "hicx/resource_usage.hpp"
#include "hicx/sv/molecule_walks.hpp"
#include "hicx/sv/resource_options.hpp"
#include "hicx/version.hpp"

namespace {

const char* const kUsageHead =
    "usage: hicMoleculeWalks (--hic MATE1 MATE2 | --bam BAM | --poreCTable TABLE [TABLE ...])\n"
    "                        --outFilePrefix OUTFILEPREFIX\n"
    "                        [--reference REFERENCE]\n"
    "                        [--enzyme {arima,arima4,mboi,dpnii,nlaiii,hindiii,none}]\n"
    "                        [--assay {hic,microc}] [--junctions TSV]\n"
    "                        [--readMotif] [--minMapq MINMAPQ] [--minLength MINLENGTH]\n"
    "                        [--minEvent MINEVENT] [--maxGap MAXGAP]\n"
    "                        [--siteTolerance SITETOLERANCE]\n"
    "                        [--clusterDistance CLUSTERDISTANCE]\n"
    "                        [--minSupport MINSUPPORT] [--resolution RESOLUTION]\n"
    "                        [--outWalks OUTWALKS] [--maxUnplacedSeq MAXUNPLACEDSEQ]\n"
    "                        [--maxMolecules MAXMOLECULES] [--batchSize BATCHSIZE]\n"
    "                        [--regionMinSupport REGIONMINSUPPORT]\n"
    "                        [--library LIBRARY [LIBRARY ...]] [--libraryKmer LIBRARYKMER]\n"
    "                        [--libraryMinHits LIBRARYMINHITS]\n"
    "                        [--libraryMinLength LIBRARYMINLENGTH]\n";

const char* const kUsageTail =
    "                        [--threads THREADS]\n"
    "                        [--help] [--version]\n";

const char* const kHelpHead =
    "\n"
    "Reconstructs the multi-fragment walk of every ligation molecule from Hi-C read\n"
    "pairs, long reads or Pore-C fragment tables, and calls genomic junctions and\n"
    "their contacts from the walks. The walk is the ordered list of aligned\n"
    "segments of the molecule: for Hi-C the pieces of read 1 in read order, then\n"
    "the pieces of read 2 in reverse order with flipped strand; for a long read the\n"
    "pieces of the read. Consecutive segments are joined by one of\n"
    "  ~  ligation: a restriction site within --siteTolerance bp of both segment ends\n"
    "     in the reference, or (Hi-C, --readMotif) a ligation motif at the split point\n"
    "  =  genomic: contiguous on the read (|gap| <= --maxGap) and not a ligation; a\n"
    "     candidate rearrangement junction\n"
    "  |  mate gap: the unsequenced middle of a Hi-C pair\n"
    "  .  read gap: segments separated by unaligned read sequence\n"
    "  ^  fold-back: the next segment overlaps the previous one on the opposite strand\n"
    "  *  library: to or from a node of a sequence library (--library)\n"
    "Segments contiguous in the reference (same chromosome and strand, less than\n"
    "--minEvent bp apart) are merged first.\n"
    "\n"
    "Intervals (--regionsFile, region resources): the input is read completely; with\n"
    "--regionsMode restrict (default) only the walks with a piece that overlaps an\n"
    "interval are kept (walks file, junctions, contacts), with relax all walks are kept\n"
    "and the columns in_region mark them. Junctions get in_region when a breakend lies\n"
    "in an interval. Problem regions (--problemFile, resources of the role problem) are\n"
    "only flagged (in_problem_region).\n"
    "\n"
    "Input (one of):\n"
    "  --hic MATE1 MATE2     BAM files of the two mates in the same read order\n"
    "                        (aligner output, not sorted), with SA tags.\n"
    "  --bam BAM             BAM of long reads or Pore-C reads with SA tags, any order;\n"
    "                        every primary record is one molecule.\n"
    "  --poreCTable TABLE    HiPore-C fragment tables (csv, optionally gzip) with the\n"
    "                        columns read_name, read_start, read_end, strand, chrom, start,\n"
    "                        end, MapQual and, for the ligation test, LvdF_pdist and\n"
    "                        RvdF_pdist. Tables without these two columns need\n"
    "                        --reference and --enzyme.\n"
    "\n"
    "Required arguments:\n"
    "  --outFilePrefix PREFIX, -o PREFIX\n"
    "                        Prefix of the output files.\n"
    "\n"
    "Optional arguments:\n"
    "  --reference REFERENCE, -r REFERENCE\n"
    "                        Indexed reference FASTA for the restriction site tests.\n"
    "  --enzyme {arima,arima4,mboi,dpnii,nlaiii,hindiii,none}\n"
    "                        Restriction enzyme of the protocol. (Default: arima).\n"
    "  --assay {hic,microc}  Library type. 'hic' (default): ligations are called from the\n"
    "                        restriction sites and motifs above. 'microc' (Micro-C, Omni-C: no\n"
    "                        motif, no site): --enzyme and --readMotif are ignored and an edge\n"
    "                        is genomic (=) only when it matches a junction that\n"
    "                        hicFindJunctions --assay microc called as genomic (within\n"
    "                        --clusterDistance bp at both breakends); every other split is a\n"
    "                        ligation (~). Needs --junctions; BAM input only.\n"
    "  --junctions TSV       (--assay microc) Table of hicFindJunctions --assay microc. Rows with\n"
    "                        assay_class genomic count (all rows when there is no such column).\n"
    "  --readMotif           Also call ligations from the motif in the read (long reads;\n"
    "                        always on for --hic).\n"
    "  --minMapq MINMAPQ     Minimum mapping quality of a segment. (Default: 20).\n"
    "  --minLength MINLENGTH Minimum aligned length on the read of a segment.\n"
    "                        (Default: 20).\n"
    "  --minEvent MINEVENT   Segments closer than this in the reference are merged; a\n"
    "                        genomic edge whose breakends are closer is trivial.\n"
    "                        (Default: 50).\n"
    "  --maxGap MAXGAP       Largest gap or overlap on the read between two segments of\n"
    "                        one edge. (Default: 30).\n"
    "  --siteTolerance SITETOLERANCE\n"
    "                        Distance in bp of a segment end to a restriction site for a\n"
    "                        ligation. (Default: 20).\n"
    "  --clusterDistance CLUSTERDISTANCE\n"
    "                        Genomic edges with the same chromosomes and sides whose\n"
    "                        breakends chain within this many bp form one junction.\n"
    "                        (Default: 20).\n"
    "  --minSupport MINSUPPORT\n"
    "                        Minimum number of distinct molecules of a called junction.\n"
    "                        (Default: 2).\n"
    "  --resolution RESOLUTION\n"
    "                        Bin size of the junction contacts. (Default: 10000).\n"
    "  --outWalks OUTWALKS   Also write the full walk table (format hicexplorer-walks version 1,\n"
    "                        gzip when the name ends in .gz): one row per segment including\n"
    "                        the multimapping segments (MAPQ below --minMapq) and the unplaced\n"
    "                        read stretches (at least --minLength bases without alignment) that\n"
    "                        the walk drops, the XA alternatives of each record and the called\n"
    "                        junction of each edge. All other outputs are unchanged by it.\n"
    "  --maxUnplacedSeq MAXUNPLACEDSEQ\n"
    "                        Longest unplaced stretch written with its bases to --outWalks;\n"
    "                        longer stretches get '.'. (Default: 10000).\n"
    "  --maxMolecules MAXMOLECULES\n"
    "                        Stop after this many molecules; 0 reads all. (Default: 0).\n"
    "  --batchSize BATCHSIZE\n"
    "                        Molecules per task and per gzip member of the walks file.\n"
    "                        The content of the output does not depend on it.\n"
    "                        (Default: 2000).\n"
    "  --regionMinSupport REGIONMINSUPPORT\n"
    "                        With intervals (--regionsFile or region resources): a junction\n"
    "                        with a breakend in an interval needs only the smaller of\n"
    "                        --minSupport and this number of molecules. Default: 0 (the\n"
    "                        threshold is the same inside and outside).\n"
    "  --library LIBRARY [LIBRARY ...]\n"
    "                        FASTA file(s) of a sequence library (vectors, viruses,\n"
    "                        transposon consensus sequences; header fields class=, use=,\n"
    "                        species=, source= as in hicFindInsertions). BAM input: an\n"
    "                        unaligned piece of a read, or an unmapped mate, that matches a\n"
    "                        record becomes a node of the walk, written as\n"
    "                        record:start-end:strand and joined to its neighbours by '*'.\n"
    "                        Sequence resources of --resources and the records of\n"
    "                        --classify are searched as well. The walks file gets the column\n"
    "                        library_class (the classes of the nodes of the walk, or '.').\n"
    "                        Loci, junctions and contacts are those of a run without a\n"
    "                        library; the counters get library_nodes and edge*.\n"
    "  --libraryKmer LIBRARYKMER\n"
    "                        Odd k-mer size of the library search. (Default: 25).\n"
    "  --libraryMinHits LIBRARYMINHITS\n"
    "                        K-mers a piece must share with a record. (Default: 3).\n"
    "  --libraryMinLength LIBRARYMINLENGTH\n"
    "                        Shortest unaligned piece that is searched; it must also be\n"
    "                        longer than --maxGap. (Default: 30).\n";

const char* const kHelpTail =
    "  --threads THREADS, -t THREADS\n"
    "                        Number of threads to use. (Default: 4).\n"
    "  --help, -h            show this help message and exit\n"
    "  --version             show program's version number and exit\n"
    "\n"
    "Output files:\n"
    "  PREFIX.walks.tsv.gz        molecule, n_loci, walk (chrom:start-end:strand joined by\n"
    "                             the edge symbols); with a library the column library_class;\n"
    "                             with intervals the column in_region, with\n"
    "                             problem regions in_problem_region (1: a piece of the walk\n"
    "                             overlaps one)\n"
    "  PREFIX.junctions.tsv       genomic edges clustered as hicFindJunctions does (same\n"
    "                             columns) plus multiway, the molecules with three or more\n"
    "                             loci. The first line lists the counts of molecules and edges.\n"
    "  PREFIX.junction_contacts.tsv\n"
    "                             per called junction the other segments of its molecules,\n"
    "                             binned: the contacts of the rearranged allele, reached\n"
    "                             through side A or side B\n"
    "  PREFIX.junction_pairs.tsv  pairs of called junctions on one molecule with the number\n"
    "                             of molecules and the median segment count and span between\n";

}  // namespace

int main(int argc, char** argv) {
    namespace cli = hicx::cli;
    cli::Parser parser("hicMoleculeWalks",
                       "Reconstructs multi-fragment molecule walks from Hi-C pairs, long reads or Pore-C tables.");
    const std::string usage = std::string(kUsageHead) + hicx::sv::resource_usage_text(true) + kUsageTail;
    const std::string help_text = std::string(kHelpHead) + hicx::sv::resource_help_text(true) + kHelpTail;
    parser.set_usage(usage).set_help(help_text).set_version_string(hicx::kVersion);

    cli::ArgumentGroup& required = parser.group("Required arguments");
    cli::MutuallyExclusiveGroup& input = parser.mutually_exclusive(required, /*required=*/true);
    input.add({"--hic"}).nargs(2).metavar("MATE").input({"bam"}).help("BAM files of the two mates in read order.");
    input.add({"--bam"}).input({"bam"}).help("BAM file of long reads or Pore-C reads.");
    input.add({"--poreCTable"}).nargs("+").input({"csv"}).help("HiPore-C fragment tables.");
    required.add({"--outFilePrefix", "-o"})
        .required()
        .output({}, "prefix")
        .help("Prefix of the output files.");

    cli::ArgumentGroup& optional = parser.group("Optional arguments");
    optional.add({"--reference", "-r"}).input({"fasta"}).help("Indexed reference FASTA for the restriction site tests.");
    optional.add({"--enzyme"})
        .choices({"arima", "arima4", "mboi", "dpnii", "nlaiii", "hindiii", "none"})
        .default_value("arima")
        .help("Restriction enzyme of the protocol.");
    optional.add({"--assay"})
        .choices({"hic", "microc"})
        .default_value("hic")
        .help("Library type: hic (restriction enzyme Hi-C) or microc (Micro-C, Omni-C).");
    optional.add({"--junctions"}).input({"tsv"}).help("microc: table of hicFindJunctions --assay microc.");
    optional.add({"--readMotif"})
        .action(cli::Action::StoreTrue)
        .help("Also call ligations from the motif in the read (always on for --hic).");
    optional.add({"--minMapq"}).type("int").default_value(20).help("Minimum mapping quality of a segment.");
    optional.add({"--minLength"}).type("int").default_value(20).help("Minimum aligned length on the read.");
    optional.add({"--minEvent"}).type("int").default_value(50).help("Merge and trivial-edge distance in bp.");
    optional.add({"--maxGap"}).type("int").default_value(30).help("Largest gap or overlap on the read of one edge.");
    optional.add({"--siteTolerance"}).type("int").default_value(20).help("Distance of a segment end to a restriction site.");
    optional.add({"--clusterDistance"}).type("int").default_value(20).help("Chaining distance of genomic edges.");
    optional.add({"--minSupport"}).type("int").default_value(2).help("Minimum number of distinct molecules of a junction.");
    optional.add({"--resolution"}).type("int").default_value(10000).help("Bin size of the junction contacts.");
    optional.add({"--outWalks"}).output({}, "file").help("Also write the full walk table (multi and unplaced segments).");
    optional.add({"--maxUnplacedSeq"}).type("int").default_value(10000).help("Longest unplaced stretch written with its bases.");
    optional.add({"--maxMolecules"}).type("int").default_value(0).help("Stop after this many molecules; 0 reads all.");
    optional.add({"--batchSize"})
        .type("int")
        .default_value(2000)
        .help("Molecules per task and per gzip member of the walks file.");
    optional.add({"--regionMinSupport"})
        .type("int")
        .default_value(0)
        .help("Inside an interval a junction needs the smaller of --minSupport and this number of molecules.");
    optional.add({"--library"}).nargs("+").input({"fasta"}).help("FASTA file(s) of a sequence library for the nodes of the walks.");
    optional.add({"--libraryKmer"}).type("int").default_value(25).help("Odd k-mer size of the library search.");
    optional.add({"--libraryMinHits"}).type("int").default_value(3).help("K-mers a piece must share with a record.");
    optional.add({"--libraryMinLength"}).type("int").default_value(30).help("Shortest unaligned piece that is searched.");
    hicx::sv::add_resource_options(optional, true);
    optional.add({"--threads", "-t"}).type("int").default_value(4).help("Number of threads to use.");
    optional.add({"--help", "-h"}).action(cli::Action::Help).help("show this help message and exit");
    optional.add({"--version"}).version(std::string("%(prog)s ") + hicx::kVersion);

    const cli::Namespace ns = parser.parse(argc, argv);
    hicx::sv::MoleculeWalkOptions options;
    if (ns.given("hic")) {
        options.input = hicx::sv::WalkInput::HicMates;
        options.files = ns.strs("hic");
    } else if (ns.given("bam")) {
        options.input = hicx::sv::WalkInput::LongReads;
        options.files = {ns.str("bam")};
    } else {
        options.input = hicx::sv::WalkInput::PoreCTable;
        options.files = ns.strs("poreCTable");
    }
    options.out_prefix = ns.str("outFilePrefix");
    if (ns.given("reference")) {
        options.reference = ns.str("reference");
    }
    options.enzyme = ns.str("enzyme");
    options.read_motif = ns.flag("readMotif");
    options.assay = ns.str("assay");
    if (ns.given("junctions")) {
        options.junctions = ns.str("junctions");
    }
    if (options.assay != "microc" && ns.given("junctions")) {
        std::fprintf(stderr, "hicMoleculeWalks: --junctions needs --assay microc\n");
        return 2;
    }
    options.min_mapq = static_cast<std::int32_t>(ns.integer("minMapq"));
    options.min_len = static_cast<std::int32_t>(ns.integer("minLength"));
    options.min_event = static_cast<std::int32_t>(ns.integer("minEvent"));
    options.max_gap = static_cast<std::int32_t>(ns.integer("maxGap"));
    options.site_tolerance = static_cast<std::int32_t>(ns.integer("siteTolerance"));
    options.cluster_distance = static_cast<std::int32_t>(ns.integer("clusterDistance"));
    options.min_support = static_cast<std::int32_t>(ns.integer("minSupport"));
    options.resolution = static_cast<std::int32_t>(ns.integer("resolution"));
    options.max_molecules = ns.integer("maxMolecules");
    if (ns.given("outWalks")) {
        options.out_walks = ns.str("outWalks");
    }
    options.max_unplaced_seq = static_cast<std::int32_t>(ns.integer("maxUnplacedSeq"));
    options.batch_molecules = ns.integer("batchSize");
    if (options.batch_molecules < 1 || options.resolution < 1) {
        std::fprintf(stderr, "hicMoleculeWalks: --batchSize and --resolution must be at least 1\n");
        return 2;
    }
    {
        hicx::sv::ResourceOptions resource = hicx::sv::read_resource_options(ns, true);
        options.selection = std::move(resource.request);
        options.regions_mode = resource.regions_mode;
        options.region_min_support = static_cast<std::int32_t>(ns.integer("regionMinSupport"));
        if (ns.given("library")) {
            options.libraries = ns.strs("library");
        }
        options.library_kmer = static_cast<std::int32_t>(ns.integer("libraryKmer"));
        options.library_min_hits = static_cast<std::int32_t>(ns.integer("libraryMinHits"));
        options.library_min_length = static_cast<std::int32_t>(ns.integer("libraryMinLength"));
        if (options.library_kmer < 5 || options.library_kmer > 31 || options.library_kmer % 2 == 0) {
            std::fprintf(stderr, "hicMoleculeWalks: --libraryKmer must be odd and between 5 and 31\n");
            return 2;
        }
        if (options.region_min_support < 0) {
            std::fprintf(stderr, "hicMoleculeWalks: --regionMinSupport must not be negative\n");
            return 2;
        }
    }
    options.threads = static_cast<unsigned int>(std::max<std::int64_t>(1, ns.integer("threads")));

    try {
        const hicx::sv::MoleculeWalkResult result = hicx::sv::run_molecule_walks(options);
        const auto write = [&](const char* suffix, const std::string& text) {
            const std::string path = options.out_prefix + suffix;
            std::ofstream out(path, std::ios::binary | std::ios::trunc);
            out << text;
            out.close();
            if (!out) {
                throw std::runtime_error("cannot write '" + path + "'");
            }
        };
        for (const std::string& message : result.messages) {
            std::fprintf(stderr, "hicMoleculeWalks: %s\n", message.c_str());
        }
        write(".junctions.tsv", result.junctions_text);
        write(".junction_contacts.tsv", result.contacts_text);
        write(".junction_pairs.tsv", result.pairs_text);
        std::string counts;
        for (const auto& [name, value] : result.counters) {
            counts += (counts.empty() ? "" : ", ") + std::string("'") + name + "': " + std::to_string(value);
        }
        std::string loci;
        for (const auto& [n, value] : result.loci_histogram) {
            loci += (loci.empty() ? "" : ", ") + std::to_string(n) + ": " + std::to_string(value);
        }
        if (!result.walks_stats.empty()) {
            std::string stats;
            for (const auto& [name, value] : result.walks_stats) {
                stats += (stats.empty() ? "" : " ") + name + "=" + std::to_string(value);
            }
            std::fprintf(stderr, "hicMoleculeWalks: walk table %s: %s\n", options.out_walks.c_str(), stats.c_str());
        }
        std::printf("{%s} loci {%s} called %zu pairs %zu\n", counts.c_str(), loci.c_str(), result.called,
                    result.pair_count);
    } catch (const std::exception& error) {
        std::fprintf(stderr, "hicMoleculeWalks: %s\n", error.what());
        return 1;
    }
    hicx::report_resource_usage("hicMoleculeWalks");
    return 0;
}
