// Search modes and the resource collection of the structural variant tools
// (docs/sv_resources_spec.md): the manifest of data/sv_resources, region sets from
// BED files with a build check, sequence libraries with fields in the FASTA header
// (class, use, species, source) and the classification of sequences against them.
//
// Everything here is shared by the tools of hicx::sv; the tool specific part is only
// what is done with the region set and the records.

#ifndef HICX_SV_RESOURCES_HPP
#define HICX_SV_RESOURCES_HPP

#include <cstdint>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

#include "hicx/sv/library_index.hpp"

namespace hicx::sv {

// Group alias of the resource manifest: all regions entries of the role problem.
inline constexpr const char* kProblemRegionsAlias = "problem_regions";

// ---------------------------------------------------------------------------------------------
// Builds, species, checksums.

// The genome build of a header from the length of chr1 (or 1): hg19, hg38, chm13, mm10 or mm39;
// empty when it is none of them.
[[nodiscard]] std::string guess_build(const std::vector<std::string>& names,
                                      const std::vector<std::int64_t>& lengths);
// human for hg19, hg38 and chm13, mouse for mm10 and mm39, empty otherwise.
[[nodiscard]] std::string species_of_build(const std::string& build);
[[nodiscard]] bool is_known_build(const std::string& build);

// SHA-256 as 64 lower case hex digits.
[[nodiscard]] std::string sha256_hex(std::string_view data);
[[nodiscard]] std::string sha256_file_hex(const std::string& path);

// ---------------------------------------------------------------------------------------------
// Manifest.

struct ResourceEntry {
    std::string name;
    std::string build;    // hg19, hg38, chm13, mm10, mm39 or all
    std::string type;     // regions or sequences
    std::string cls;      // sequences: default class of the records; regions: interest (default) or problem
    std::string species;  // empty: none
    std::string file;     // relative to the manifest folder
    std::string source;
    std::string accession;
    std::string licence;
    std::string checksum;  // sha256:<64 hex digits>
};

class ResourceManifest {
  public:
    // directory/manifest.tsv. Throws std::runtime_error with the line of the problem.
    [[nodiscard]] static ResourceManifest load(const std::string& directory);
    [[nodiscard]] static ResourceManifest parse(const std::string& text, const std::string& directory);

    [[nodiscard]] const std::string& directory() const noexcept { return directory_; }
    [[nodiscard]] const std::vector<ResourceEntry>& entries() const noexcept { return entries_; }
    // The name `problem_regions` is a group alias: when no entry has this name it expands to every
    // regions entry of the role problem (problem_blacklist_v2, problem_gaps, problem_satellites,
    // problem_segdups) of the build.
    // Entries with this name whose build is `build` or all, in manifest order; build empty: only the
    // entries of the build all.
    [[nodiscard]] std::vector<const ResourceEntry*> find(const std::string& name, const std::string& build) const;
    [[nodiscard]] std::string path_of(const ResourceEntry& entry) const;
    // Throws std::runtime_error when the file is missing or its checksum differs.
    void verify(const ResourceEntry& entry) const;
    // "name (build, type)" of every entry, for error messages.
    [[nodiscard]] std::string describe() const;

  private:
    std::string directory_;
    std::vector<ResourceEntry> entries_;
};

// The folder of the manifest: `option` when not empty, else the environment variable
// HICX_SV_RESOURCES, else <bin>/../share/hicexplorer/sv_resources, else
// <bin>/../../../data/sv_resources (build tree). Throws std::runtime_error listing the places.
[[nodiscard]] std::string find_resource_directory(const std::string& option);
// Directory of the running executable ("" when the system does not tell).
[[nodiscard]] std::string executable_directory();

struct ResourceRequest {
    std::string build;  // empty: the default build of the caller
    std::string name;
};
// "hg38:a,b c": items of comma separated tokens; BUILD:NAME sets the build for itself and the
// following items without prefix. `default_build` is used before the first prefix.
[[nodiscard]] std::vector<ResourceRequest> parse_resource_spec(const std::vector<std::string>& tokens,
                                                               const std::string& default_build = "");

// ---------------------------------------------------------------------------------------------
// Regions.

struct Interval {
    std::string chrom;
    std::int64_t begin = 0;  // 0-based, half open
    std::int64_t end = 0;
};

class RegionSet {
  public:
    void add(const std::string& chrom, std::int64_t begin, std::int64_t end);
    // Sorts by (chromosome name, begin) and merges overlapping and touching intervals. Call once.
    void finish();
    [[nodiscard]] bool empty() const noexcept { return intervals_.empty(); }
    [[nodiscard]] std::size_t size() const noexcept { return intervals_.size(); }
    [[nodiscard]] const std::vector<Interval>& intervals() const noexcept { return intervals_; }
    // pos 0-based. Needs finish().
    [[nodiscard]] bool contains(const std::string& chrom, std::int64_t pos) const;
    [[nodiscard]] bool overlaps(const std::string& chrom, std::int64_t begin, std::int64_t end) const;
    // Union with another finished set.
    void merge(const RegionSet& other);
    [[nodiscard]] std::int64_t bases() const;

  private:
    std::vector<Interval> intervals_;
};

struct BedStats {
    std::int64_t intervals = 0;         // data lines
    std::int64_t unknown_chrom = 0;     // intervals on a chromosome that is not in the header
    std::int64_t clipped = 0;           // intervals that end beyond the chromosome
    std::int64_t kept = 0;
};

// Reads a BED file (plain or gzip) into `into` (not finished). Chromosomes that are not in the
// header are skipped; no interval left, or more than 5 % beyond the chromosome end, throws
// std::runtime_error (wrong naming or build). `label` names the file in messages.
BedStats load_bed(const std::string& path, const std::vector<std::string>& names,
                  const std::vector<std::int64_t>& lengths, RegionSet& into, const std::string& label = "");

// ---------------------------------------------------------------------------------------------
// Sequence records.

inline constexpr const char* kClassVector = "vector";
inline constexpr const char* kClassVirus = "virus";
inline constexpr const char* kClassTransgene = "transgene";
inline constexpr const char* kClassTag = "tag";
inline constexpr const char* kClassTransposon = "transposon";
inline constexpr const char* kClassOther = "other";
inline constexpr const char* kClassForeignTransposon = "transposon_other_species";

struct LibraryRecord {
    std::string name;
    std::string sequence;
    std::string cls;       // vector, virus, transgene, tag, transposon, other; empty: none
    std::string species;
    std::string source;
    std::int64_t use_begin = 0;   // 0-based, half open
    std::int64_t use_end = -1;    // -1: the whole record
    bool use_set = false;
    bool has_metadata = false;    // at least one of class, use, species, source
};

// The fields of a FASTA header line (without '>'). Throws std::runtime_error naming the record
// for an unknown class or a malformed or out of range use.
void parse_library_header(const std::string& name, const std::string& header, LibraryRecord& record);
// All records of a FASTA file (plain or gzip). A record without class gets `default_class` (and
// species `default_species`), which count as metadata when not empty.
[[nodiscard]] std::vector<LibraryRecord> read_library_fasta(const std::string& path,
                                                            const std::string& default_class = "",
                                                            const std::string& default_species = "");
// The class that decides ties and is reported: a transposon of another species than the
// sample's is transposon_other_species.
[[nodiscard]] std::string effective_class(const LibraryRecord& record, const std::string& sample_species);
// Lower is stronger: transposon of the sample species, vector, transgene, tag, virus, other
// (and no class), transposon_other_species.
[[nodiscard]] int class_priority(const std::string& effective_cls);

struct ElementInfo {
    std::string cls;  // effective class, empty: none
    std::string species;
    std::string source;
    std::int64_t use_begin = 0;
    std::int64_t use_end = -1;
    bool use_set = false;
};
// Adds the records to the index in order and returns their ElementInfo in the same order
// (element i of the index is info[i] plus `first_element`).
[[nodiscard]] std::vector<ElementInfo> add_records(LibraryIndex& index, const std::vector<LibraryRecord>& records,
                                                   const std::string& sample_species);
// "START-END" (1-based, inclusive) or "." without a use range.
[[nodiscard]] std::string format_use(const ElementInfo& info, std::int64_t length);

struct ClassLabel {
    std::string cls;
    std::string element;
    std::string species;
    std::int32_t kmers = 0;
};

// The classification of sequences against the records of a resource set.
class SequenceClassifier {
  public:
    SequenceClassifier(int kmer, std::string sample_species);
    void add(const std::vector<LibraryRecord>& records);
    void finish();
    [[nodiscard]] bool empty() const noexcept { return empty_; }
    // The label of the best hit of any of the sequences (most k-mers; ties by class priority);
    // nothing when none has at least min_hits k-mers.
    [[nodiscard]] std::optional<ClassLabel> classify(const std::vector<std::string_view>& sequences,
                                                     int min_hits) const;

  private:
    LibraryIndex index_;
    std::string species_;
    std::vector<ElementInfo> info_;
    bool empty_ = true;
};

// ---------------------------------------------------------------------------------------------
// What a tool asks for and gets.

struct SelectionRequest {
    std::vector<std::string> region_files;  // --regionsFile
    std::vector<std::string> problem_files; // --problemFile: regions that are flagged (or dropped), not searched
    std::vector<std::string> resources;     // --resources tokens
    std::string resource_dir;               // --resourceDir
    std::string species;                    // --species
    std::vector<std::string> classify;      // --classify tokens: manifest names or FASTA paths
};

struct SelectedResources {
    RegionSet regions;                          // finished
    bool has_regions = false;                   // some interval source was given
    RegionSet problem;                          // finished: problem regions (resources of the role problem, --problemFile)
    bool has_problem = false;
    std::vector<LibraryRecord> sequences;       // sequence resources of --resources
    std::vector<LibraryRecord> classification;  // records of --classify
    std::string build;                          // recognised build of the header, may be empty
    std::string species;                        // --species, else of the build, else empty
    std::vector<std::string> messages;          // one line each, for the log of the tool
};

// Resolves everything against the reference names and lengths of the BAM or cool header.
[[nodiscard]] SelectedResources select_resources(const SelectionRequest& request,
                                                 const std::vector<std::string>& names,
                                                 const std::vector<std::int64_t>& lengths);

}  // namespace hicx::sv

#endif  // HICX_SV_RESOURCES_HPP
