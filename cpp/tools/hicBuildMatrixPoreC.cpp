// hicBuildMatrixPoreC: a contact matrix from Pore-C, HiPore-C or long-read
// ligation molecules, with the molecules kept in the same cool file.
//
// New in HiCExplorer 4.1; there is no Python counterpart. The molecules are the
// walks of hicMoleculeWalks (hicx/sv/molecule_walks.hpp), the matrix and the
// extension are written by hicx/porec_matrix.hpp.

#include <algorithm>
#include <cstdio>
#include <string>

#include "hicx/argparse.hpp"
#include "hicx/porec_matrix.hpp"
#include "hicx/resource_usage.hpp"
#include "hicx/version.hpp"

namespace {

const char* const kUsage =
    "usage: hicBuildMatrixPoreC (--bam BAM | --poreCTable TABLE [TABLE ...] | --hic MATE1 MATE2)\n"
    "                           --outFileName FILENAME --resolutions RESOLUTION [RESOLUTION ...]\n"
    "                           [--chromosomeSizes FILE] [--chromosomes CHR [CHR ...]]\n"
    "                           [--decomposition {all,adjacent,weighted}]\n"
    "                           [--correctionMethod {none,ICE}] [--iterNum ITERNUM]\n"
    "                           [--filterThreshold LOWER UPPER]\n"
    "                           [--keepReadNames] [--triplets MINCOUNT]\n"
    "                           [--tripletsMinResolution BP] [--tripletsMaxFragments N]\n"
    "                           [--outPairs FILE] [--QCfolder FOLDER] [--genomeAssembly ASSEMBLY]\n"
    "                           [--reference REFERENCE]\n"
    "                           [--enzyme {arima,arima4,mboi,dpnii,nlaiii,hindiii,none}]\n"
    "                           [--readMotif] [--minMapq MINMAPQ] [--minLength MINLENGTH]\n"
    "                           [--minEvent MINEVENT] [--maxGap MAXGAP]\n"
    "                           [--siteTolerance SITETOLERANCE] [--maxMolecules MAXMOLECULES]\n"
    "                           [--batchSize BATCHSIZE] [--tmpDir DIRECTORY] [--memoryGB GB]\n"
    "                           [--threads THREADS] [--help] [--version]\n";

const char* const kHelp =
    "\n"
    "Builds a contact matrix from Pore-C, HiPore-C or long-read ligation molecules and\n"
    "keeps the molecules in the same cool file. A molecule joins several fragments; its\n"
    "walk is reconstructed as in hicMoleculeWalks (same input, same segment filters,\n"
    "same edge types). Every molecule with at least two fragments is decomposed into\n"
    "fragment pairs in three ways:\n"
    "  all       every pair of fragments, n (n - 1) / 2 pairs for n fragments\n"
    "  adjacent  consecutive fragments of the walk, n - 1 pairs\n"
    "  weighted  every pair with weight 1 / (n - 1), so that a molecule adds n / 2\n"
    "A fragment belongs to the bin of its midpoint.\n"
    "\n"
    "The pixel table of the cool has the columns count (the decomposition chosen with\n"
    "--decomposition), count_all, count_adjacent, count_weighted and n_molecules (the\n"
    "number of distinct molecules of the pixel). All other tools read count as in any\n"
    "cool. The group molecules of the file holds the molecules: the fragments of every\n"
    "molecule in walk order with position, strand and the type of the edge to the next\n"
    "fragment, and for every bin the molecules that touch it.\n"
    "\n"
    "Input (one of):\n"
    "  --bam BAM             BAM of long reads or Pore-C reads with SA tags; every primary\n"
    "                        record is one molecule.\n"
    "  --poreCTable TABLE [TABLE ...]\n"
    "                        HiPore-C fragment tables (csv, optionally gzip), see\n"
    "                        hicMoleculeWalks.\n"
    "  --hic MATE1 MATE2     BAM files of the two mates of Hi-C read pairs.\n"
    "\n"
    "Required arguments:\n"
    "  --outFileName FILENAME, -o FILENAME\n"
    "                        Output file: .cool for one resolution, .mcool for several.\n"
    "  --resolutions RESOLUTION [RESOLUTION ...], --binSize RESOLUTION [RESOLUTION ...], -bs RESOLUTION [RESOLUTION ...]\n"
    "                        Bin sizes in bp. Every resolution is counted from the\n"
    "                        molecules, so the sizes need not be multiples of each other.\n"
    "\n"
    "Optional arguments:\n"
    "  --chromosomeSizes FILE, -cs FILE\n"
    "                        Two column file, chromosome name and length. Without it the\n"
    "                        lengths come from the BAM header, or from the column\n"
    "                        chrom_length of the first 500,000 molecules of a table.\n"
    "                        Fragments on other chromosomes are counted and dropped.\n"
    "  --chromosomes CHR [CHR ...]\n"
    "                        Chromosomes of the matrix, in this order. (Default: all, in\n"
    "                        natural order for tables, in header order for BAM files).\n"
    "  --decomposition {all,adjacent,weighted}\n"
    "                        Decomposition stored as count. (Default: adjacent).\n"
    "  --correctionMethod {none,ICE}\n"
    "                        Balance count with the iterative correction (ICE) of\n"
    "                        hicCorrectMatrix and store the factors as the bin column\n"
    "                        weight of every resolution, so that tools that need a\n"
    "                        balanced matrix (hicMatrixStructuralVariants) read the file as it is.\n"
    "                        (Default: none).\n"
    "  --iterNum ITERNUM     Maximum number of ICE iterations. (Default: 500).\n"
    "  --filterThreshold LOWER UPPER\n"
    "                        Bins whose coverage has a modified z-score outside these limits\n"
    "                        get weight 0, as in hicCorrectMatrix. (Default: -1.5 5).\n"
    "  --keepReadNames       Store the read name of every molecule.\n"
    "  --triplets MINCOUNT   Also write the distinct bin triples of the molecules that are\n"
    "                        seen in at least MINCOUNT molecules. Needs memory in\n"
    "                        proportion to the distinct triples. (Default: off).\n"
    "  --tripletsMinResolution BP\n"
    "                        Smallest resolution that gets triplets. (Default: 25000).\n"
    "  --tripletsMaxFragments N\n"
    "                        Molecules with more fragments give no triplets. (Default: 50).\n"
    "  --outPairs FILE       Also write all pairs of fragments as a 4DN pairs file, sorted,\n"
    "                        gzip compressed when the name ends in .gz. The extra column\n"
    "                        walk_distance is the number of steps between the two fragments\n"
    "                        in the walk (1 for adjacent). The pairs are held in memory.\n"
    "  --QCfolder FOLDER     Folder for QC.log.\n"
    "  --genomeAssembly ASSEMBLY, -ga ASSEMBLY\n"
    "                        The genome the reads were mapped to.\n"
    "  --reference REFERENCE, -r REFERENCE\n"
    "                        Indexed reference FASTA for the restriction site tests.\n"
    "  --enzyme {arima,arima4,mboi,dpnii,nlaiii,hindiii,none}\n"
    "                        Restriction enzyme of the protocol. (Default: arima).\n"
    "  --readMotif           Also call ligations from the motif in the read (BAM input).\n"
    "  --minMapq MINMAPQ     Minimum mapping quality of a fragment. (Default: 20).\n"
    "  --minLength MINLENGTH Minimum aligned length on the read of a fragment. (Default: 20).\n"
    "  --minEvent MINEVENT   Fragments closer than this in the reference are merged.\n"
    "                        (Default: 50).\n"
    "  --maxGap MAXGAP       Largest gap or overlap on the read between two fragments of one\n"
    "                        edge. (Default: 30).\n"
    "  --siteTolerance SITETOLERANCE\n"
    "                        Distance in bp of a fragment end to a restriction site for a\n"
    "                        ligation. (Default: 20).\n"
    "  --maxMolecules MAXMOLECULES\n"
    "                        Stop after this many molecules; 0 reads all. (Default: 0).\n"
    "  --batchSize BATCHSIZE Molecules per task. The content of the output does not depend\n"
    "                        on it, except for the last digits of count_weighted.\n"
    "                        (Default: 10000).\n"
    "  --tmpDir DIRECTORY    Folder for the sorting files of large inputs. (Default: the\n"
    "                        folder of the output file).\n"
    "  --memoryGB GB         Memory the pixel sorting may hold before it writes to disk.\n"
    "                        (Default: 8).\n"
    "  --threads THREADS, -t THREADS\n"
    "                        Number of threads to use. The output does not depend on it.\n"
    "                        (Default: 4).\n"
    "  --help, -h            show this help message and exit\n"
    "  --version             show program's version number and exit\n";

}  // namespace

int main(int argc, char** argv) {
    namespace cli = hicx::cli;
    cli::Parser parser("hicBuildMatrixPoreC",
                       "Builds a contact matrix from Pore-C, HiPore-C or long-read ligation molecules and keeps "
                       "the molecules in the same cool file.");
    parser.set_usage(kUsage).set_help(kHelp).set_version_string(hicx::kVersion);

    cli::ArgumentGroup& required = parser.group("Required arguments");
    cli::MutuallyExclusiveGroup& input = parser.mutually_exclusive(required, /*required=*/true);
    input.add({"--hic"}).nargs(2).metavar("MATE").input({"bam"}).help("BAM files of the two mates in read order.");
    input.add({"--bam"}).input({"bam"}).help("BAM file of long reads or Pore-C reads.");
    input.add({"--poreCTable"}).nargs("+").input({"csv"}).help("HiPore-C fragment tables.");
    required.add({"--outFileName", "-o"})
        .metavar("FILENAME")
        .required()
        .output({"cool", "mcool"})
        .help("Output file: .cool for one resolution, .mcool for several.");
    required.add({"--resolutions", "--binSize", "-bs"})
        .metavar("RESOLUTION")
        .type("int")
        .nargs("+")
        .required()
        .help("Bin sizes in bp.");

    cli::ArgumentGroup& optional = parser.group("Optional arguments");
    optional.add({"--chromosomeSizes", "-cs"}).metavar("FILE").input({"txt"}).help("Chromosome names and lengths.");
    optional.add({"--chromosomes"}).metavar("CHR").nargs("+").help("Chromosomes of the matrix, in this order.");
    optional.add({"--decomposition"})
        .choices({"all", "adjacent", "weighted"})
        .default_value("adjacent")
        .help("Decomposition stored as count.");
    optional.add({"--correctionMethod"}).choices({"none", "ICE"}).default_value("none").help("Balance count with ICE.");
    optional.add({"--filterThreshold"}).metavar("THRESHOLD").type("float").nargs(2).help("Lower and upper z-score limit of the coverage.");
    optional.add({"--iterNum"}).type("int").default_value(500).help("Maximum number of ICE iterations.");
    optional.add({"--keepReadNames"}).action(cli::Action::StoreTrue).help("Store the read name of every molecule.");
    optional.add({"--triplets"}).metavar("MINCOUNT").type("int").default_value(0).help("Write bin triples seen in at least this many molecules.");
    optional.add({"--tripletsMinResolution"}).metavar("BP").type("int").default_value(25000).help("Smallest resolution with triplets.");
    optional.add({"--tripletsMaxFragments"}).metavar("N").type("int").default_value(50).help("Molecules with more fragments give no triplets.");
    optional.add({"--outPairs"}).metavar("FILE").output({"pairs", "gz"}).help("4DN pairs file with walk_distance.");
    optional.add({"--QCfolder"}).metavar("FOLDER").output({}, "directory").help("Folder for QC.log.");
    optional.add({"--genomeAssembly", "-ga"}).help("The genome the reads were mapped to.");
    optional.add({"--reference", "-r"}).input({"fasta"}).help("Indexed reference FASTA for the restriction site tests.");
    optional.add({"--enzyme"})
        .choices({"arima", "arima4", "mboi", "dpnii", "nlaiii", "hindiii", "none"})
        .default_value("arima")
        .help("Restriction enzyme of the protocol.");
    optional.add({"--readMotif"}).action(cli::Action::StoreTrue).help("Also call ligations from the motif in the read.");
    optional.add({"--minMapq"}).type("int").default_value(20).help("Minimum mapping quality of a fragment.");
    optional.add({"--minLength"}).type("int").default_value(20).help("Minimum aligned length on the read.");
    optional.add({"--minEvent"}).type("int").default_value(50).help("Merge distance in bp.");
    optional.add({"--maxGap"}).type("int").default_value(30).help("Largest gap or overlap on the read of one edge.");
    optional.add({"--siteTolerance"}).type("int").default_value(20).help("Distance of a fragment end to a restriction site.");
    optional.add({"--maxMolecules"}).type("int").default_value(0).help("Stop after this many molecules; 0 reads all.");
    optional.add({"--batchSize"}).type("int").default_value(10000).help("Molecules per task.");
    optional.add({"--tmpDir"}).metavar("DIRECTORY").output({}, "directory").help("Folder for the sorting files.");
    optional.add({"--memoryGB"}).metavar("GB").type("float").default_value(8.0).help("Memory of the pixel sorting.");
    optional.add({"--threads", "-t"}).type("int").default_value(4).help("Number of threads to use.");
    optional.add({"--help", "-h"}).action(cli::Action::Help).help("show this help message and exit");
    optional.add({"--version"}).version(std::string("%(prog)s ") + hicx::kVersion);

    const cli::Namespace ns = parser.parse(argc, argv);
    hicx::porec::MatrixOptions options;
    hicx::sv::MoleculeWalkOptions& walk = options.walk;
    if (ns.given("hic")) {
        walk.input = hicx::sv::WalkInput::HicMates;
        walk.files = ns.strs("hic");
    } else if (ns.given("bam")) {
        walk.input = hicx::sv::WalkInput::LongReads;
        walk.files = {ns.str("bam")};
    } else {
        walk.input = hicx::sv::WalkInput::PoreCTable;
        walk.files = ns.strs("poreCTable");
    }
    if (ns.given("reference")) {
        walk.reference = ns.str("reference");
    }
    walk.enzyme = ns.str("enzyme");
    walk.read_motif = ns.flag("readMotif");
    walk.min_mapq = static_cast<std::int32_t>(ns.integer("minMapq"));
    walk.min_len = static_cast<std::int32_t>(ns.integer("minLength"));
    walk.min_event = static_cast<std::int32_t>(ns.integer("minEvent"));
    walk.max_gap = static_cast<std::int32_t>(ns.integer("maxGap"));
    walk.site_tolerance = static_cast<std::int32_t>(ns.integer("siteTolerance"));
    walk.max_molecules = ns.integer("maxMolecules");
    walk.batch_molecules = ns.integer("batchSize");
    walk.threads = static_cast<unsigned int>(std::max<std::int64_t>(1, ns.integer("threads")));
    if (walk.batch_molecules < 1) {
        std::fprintf(stderr, "hicBuildMatrixPoreC: --batchSize must be at least 1\n");
        return 2;
    }
    options.out_file = ns.str("outFileName");
    options.resolutions = ns.integers("resolutions");
    if (ns.given("chromosomeSizes")) {
        options.chromosome_sizes = ns.str("chromosomeSizes");
    }
    if (ns.given("chromosomes")) {
        options.chromosomes = ns.strs("chromosomes");
    }
    const std::string decomposition = ns.str("decomposition");
    options.decomposition = decomposition == "all"        ? hicx::porec::Decomposition::All
                            : decomposition == "weighted" ? hicx::porec::Decomposition::Weighted
                                                          : hicx::porec::Decomposition::Adjacent;
    options.correction = ns.str("correctionMethod") == "ICE" ? hicx::porec::Correction::Ice : hicx::porec::Correction::None;
    options.ice_iterations = ns.integer("iterNum");
    if (ns.given("filterThreshold")) {
        const std::vector<double> limits = ns.reals("filterThreshold");
        options.filter_lower = limits[0];
        options.filter_upper = limits[1];
    }
    options.keep_read_names = ns.flag("keepReadNames");
    options.triplets_min_count = ns.integer("triplets");
    options.triplets_min_resolution = ns.integer("tripletsMinResolution");
    options.triplets_max_fragments = ns.integer("tripletsMaxFragments");
    if (ns.given("outPairs")) {
        options.out_pairs = ns.str("outPairs");
    }
    if (ns.given("QCfolder")) {
        options.qc_folder = ns.str("QCfolder");
    }
    if (ns.given("tmpDir")) {
        options.tmp_dir = ns.str("tmpDir");
    }
    options.memory_gb = ns.real("memoryGB");
    if (ns.given("genomeAssembly")) {
        options.genome_assembly = ns.str("genomeAssembly");
    }

    try {
        const hicx::porec::MatrixResult result = hicx::porec::build_porec_matrix(options);
        std::printf("%s", result.qc_text.c_str());
        for (const auto& [resolution, pixels] : result.pixels) {
            std::printf("pixels at %lld bp\t%lld\n", static_cast<long long>(resolution), static_cast<long long>(pixels));
        }
    } catch (const std::exception& error) {
        std::fprintf(stderr, "hicBuildMatrixPoreC: %s\n", error.what());
        return 1;
    }
    hicx::report_resource_usage("hicBuildMatrixPoreC");
    return 0;
}
