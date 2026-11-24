#include "hicx/sv/resource_options.hpp"

namespace hicx::sv {

void add_resource_options(cli::ArgumentGroup& group, bool classify) {
    group.add({"--regionsFile"}).nargs("+").input({"bed"}).help("BED file(s) of intervals to search.");
    group.add({"--problemFile"}).nargs("+").input({"bed"}).help("BED file(s) of problem regions (flagged, not searched).");
    group.add({"--resources"}).nargs("+").help("Resources of the manifest: [BUILD:]NAME[,NAME ...].");
    group.add({"--resourceDir"}).help("Folder with manifest.tsv (default: HICX_SV_RESOURCES, else the installed data).");
    group.add({"--regionsMode"})
        .choices({"restrict", "relax"})
        .default_value("restrict")
        .help("restrict: search only the intervals; relax: search as without them, the intervals lower the thresholds.");
    group.add({"--species"}).help("Species of the sample (default: from the genome build).");
    if (classify) {
        group.add({"--classify"}).nargs("+").help("Label the reported sequences against these resources or FASTA files.");
    }
}

void add_region_threshold_options(cli::ArgumentGroup& group, bool drop_problem) {
    group.add({"--regionMinSupport"})
        .type("int")
        .default_value(0)
        .help("Inside an interval every support threshold is replaced by the smaller of it and this number.");
    if (drop_problem) {
        group.add({"--dropProblemRegions"})
            .action(cli::Action::StoreTrue)
            .help("Remove the events in problem regions instead of marking them.");
    }
}

bool read_region_threshold_options(const cli::Namespace& ns, bool drop_problem, std::int32_t& region_min_support,
                                   bool& drop_problem_regions, std::string& error) {
    region_min_support = static_cast<std::int32_t>(ns.integer("regionMinSupport"));
    if (region_min_support < 0) {
        error = "--regionMinSupport must not be negative";
        return false;
    }
    drop_problem_regions = drop_problem && ns.flag("dropProblemRegions");
    return true;
}

ResourceOptions read_resource_options(const cli::Namespace& ns, bool classify) {
    ResourceOptions o;
    if (ns.given("regionsFile")) {
        o.request.region_files = ns.strs("regionsFile");
    }
    if (ns.given("problemFile")) {
        o.request.problem_files = ns.strs("problemFile");
    }
    if (ns.given("resources")) {
        o.request.resources = ns.strs("resources");
    }
    if (ns.given("resourceDir")) {
        o.request.resource_dir = ns.str("resourceDir");
    }
    if (ns.given("species")) {
        o.request.species = ns.str("species");
    }
    if (classify && ns.given("classify")) {
        o.request.classify = ns.strs("classify");
    }
    o.regions_mode = ns.str("regionsMode");
    return o;
}

const char* resource_usage_text(bool classify) {
    return classify ? "                         [--regionsFile REGIONSFILE [REGIONSFILE ...]]\n"
                      "                         [--resources RESOURCES [RESOURCES ...]]\n"
                      "                         [--problemFile PROBLEMFILE [PROBLEMFILE ...]]\n"
                      "                         [--resourceDir RESOURCEDIR] [--regionsMode {restrict,relax}]\n"
                      "                         [--species SPECIES] [--classify CLASSIFY [CLASSIFY ...]]\n"
                    : "                         [--regionsFile REGIONSFILE [REGIONSFILE ...]]\n"
                      "                         [--resources RESOURCES [RESOURCES ...]]\n"
                      "                         [--problemFile PROBLEMFILE [PROBLEMFILE ...]]\n"
                      "                         [--resourceDir RESOURCEDIR] [--regionsMode {restrict,relax}]\n"
                      "                         [--species SPECIES]\n";
}

const char* resource_help_text(bool classify) {
    return classify ?
        "  --regionsFile REGIONSFILE [REGIONSFILE ...]\n"
        "                        BED file(s) (0-based, half open, chromosome names of the BAM\n"
        "                        header). Regions mode: with --regionsMode restrict (default)\n"
        "                        only these intervals are searched. The chromosome names and\n"
        "                        the lengths are checked against the header (wrong naming or\n"
        "                        genome build is an error). Adds the column in_region.\n"
        "  --problemFile PROBLEMFILE [PROBLEMFILE ...]\n"
        "                        BED file(s) of problem regions (low mappability, segmental\n"
        "                        duplications, blacklists), not a search space: events in them\n"
        "                        get 1 in the column in_problem_region. Resources of the role\n"
        "                        problem act the same way.\n"
        "  --resources RESOURCES [RESOURCES ...]\n"
        "                        Resources of the manifest of the resource folder, comma\n"
        "                        separated, BUILD:NAME sets the build of it and of the names\n"
        "                        after it (hg38:fusion_breakpoints,viruses). Region resources\n"
        "                        act as --regionsFile, sequence resources are added to the\n"
        "                        library.\n"
        "  --resourceDir RESOURCEDIR\n"
        "                        Folder with manifest.tsv. Default: the environment variable\n"
        "                        HICX_SV_RESOURCES, else the folder installed with the tools.\n"
        "  --regionsMode {restrict,relax}\n"
        "                        restrict (default): search only the intervals. relax: search\n"
        "                        as without intervals; the intervals lower the thresholds\n"
        "                        (--regionMinSupport) and are marked in the output.\n"
        "  --species SPECIES     Species of the sample (human, mouse). Transposons of this\n"
        "                        species form the class transposon, those of another species\n"
        "                        transposon_other_species. Default: from the genome build.\n"
        "  --classify CLASSIFY [CLASSIFY ...]\n"
        "                        Label the sequences of the reported events against these\n"
        "                        sequence resources (names of the manifest, or 'all') or FASTA\n"
        "                        files; adds the columns inserted_class, inserted_element,\n"
        "                        inserted_species and inserted_kmers.\n"
        :
        "  --regionsFile REGIONSFILE [REGIONSFILE ...]\n"
        "                        BED file(s) (0-based, half open, chromosome names of the BAM\n"
        "                        header). Regions mode: with --regionsMode restrict (default)\n"
        "                        only these intervals are searched. The chromosome names and\n"
        "                        the lengths are checked against the header (wrong naming or\n"
        "                        genome build is an error).\n"
        "  --problemFile PROBLEMFILE [PROBLEMFILE ...]\n"
        "                        BED file(s) of problem regions (low mappability, segmental\n"
        "                        duplications, blacklists), not a search space: events in them\n"
        "                        get 1 in the column in_problem_region. Resources of the role\n"
        "                        problem act the same way.\n"
        "  --resources RESOURCES [RESOURCES ...]\n"
        "                        Resources of the manifest of the resource folder, comma\n"
        "                        separated, BUILD:NAME sets the build of it and of the names\n"
        "                        after it. Region resources act as --regionsFile.\n"
        "  --resourceDir RESOURCEDIR\n"
        "                        Folder with manifest.tsv. Default: the environment variable\n"
        "                        HICX_SV_RESOURCES, else the folder installed with the tools.\n"
        "  --regionsMode {restrict,relax}\n"
        "                        restrict (default): search only the intervals. relax: search\n"
        "                        as without intervals; the intervals only lower thresholds.\n"
        "  --species SPECIES     Species of the sample. Default: from the genome build.\n";
}

}  // namespace hicx::sv
