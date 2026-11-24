// Unit tests of the resource collection of the structural variant tools
// (hicx/sv/resources.hpp, docs/sv_resources_spec.md).

#include <doctest/doctest.h>

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <random>
#include <string>
#include <vector>

#include "hicx/sv/library_index.hpp"
#include "hicx/sv/resources.hpp"

using namespace hicx::sv;
namespace fs = std::filesystem;

namespace {

std::string random_dna(unsigned seed, std::size_t length) {
    std::mt19937 gen(seed);
    std::string out;
    for (std::size_t i = 0; i < length; ++i) {
        out += "ACGT"[gen() % 4];
    }
    return out;
}

std::string reverse_complement(const std::string& s) {
    std::string out(s.rbegin(), s.rend());
    for (char& c : out) {
        c = c == 'A' ? 'T' : c == 'C' ? 'G' : c == 'G' ? 'C' : 'A';
    }
    return out;
}

struct TempDir {
    fs::path path;
    explicit TempDir(const std::string& name) {
        path = fs::path(HICX_TEST_OUTPUT_DIR) / ("sv_resources_" + name);
        fs::remove_all(path);
        fs::create_directories(path);
    }
    ~TempDir() { fs::remove_all(path); }
    std::string file(const std::string& name, const std::string& content) const {
        const fs::path p = path / name;
        fs::create_directories(p.parent_path());
        std::ofstream(p, std::ios::binary) << content;
        return p.string();
    }
    std::string str() const { return path.string(); }
};

std::string manifest_text(const std::string& rows) {
    return "name\tbuild\ttype\tclass\tspecies\tfile\tsource\taccession\tlicence\tchecksum\n" + rows;
}

std::string row(const std::string& name, const std::string& build, const std::string& type, const std::string& cls,
                const std::string& species, const std::string& file, const std::string& content) {
    return name + '\t' + build + '\t' + type + '\t' + cls + '\t' + species + '\t' + file + "\tsrc\tacc\tCC0\tsha256:" +
           sha256_hex(content) + '\n';
}

const std::vector<std::string> kNames = {"chr1", "chr2", "chr21"};
const std::vector<std::int64_t> kLengths = {249250621, 243199373, 48129895};

}  // namespace

TEST_CASE("sv resources: sha256 of the standard vectors") {
    CHECK(sha256_hex("") == "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855");
    CHECK(sha256_hex("abc") == "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad");
    CHECK(sha256_hex(std::string(1000, 'a')) == "41edece42d63e8d9bf515a9ba6932e1c20cbc9f5a5d134645adb5db1b9737ea3");
}

TEST_CASE("sv resources: builds are recognised by the length of chr1") {
    CHECK(guess_build({"chr2", "chr1"}, {5, 249250621}) == "hg19");
    CHECK(guess_build({"1"}, {248956422}) == "hg38");
    CHECK(guess_build({"chr1"}, {248387328}) == "chm13");
    CHECK(guess_build({"chr1"}, {195471971}) == "mm10");
    CHECK(guess_build({"chr1"}, {195154279}) == "mm39");
    CHECK(guess_build({"chr1"}, {1000}) == "");
    CHECK(guess_build({"chrS"}, {40000}) == "");
    CHECK(species_of_build("hg38") == "human");
    CHECK(species_of_build("mm10") == "mouse");
    CHECK(species_of_build("") == "");
}

TEST_CASE("sv resources: manifest parsing, lookup and checksum verification") {
    TempDir dir("manifest");
    const std::string bed = "chr21\t10\t20\n";
    const std::string fa = ">a\nACGT\n";
    dir.file("hg19/hot.bed", bed);
    dir.file("sequences/v.fa", fa);
    dir.file("manifest.tsv", "# comment\n" +
                                 manifest_text(row("hot", "hg19", "regions", "-", "-", "hg19/hot.bed", bed) +
                                               row("hot", "hg38", "regions", "-", "-", "hg38/hot.bed", bed) +
                                               row("vec", "all", "sequences", "vector", "-", "sequences/v.fa", fa)));
    const ResourceManifest m = ResourceManifest::load(dir.str());
    CHECK(m.entries().size() == 3);
    CHECK(m.find("hot", "hg19").size() == 1);
    CHECK(m.find("hot", "mm10").empty());
    CHECK(m.find("hot", "").empty());
    CHECK(m.find("vec", "").size() == 1);  // build independent
    CHECK(m.find("vec", "hg38")[0]->cls == "vector");
    CHECK(m.find("vec", "hg38")[0]->species.empty());
    CHECK_NOTHROW(m.verify(*m.find("hot", "hg19")[0]));
    CHECK_THROWS_WITH_AS(m.verify(*m.find("hot", "hg38")[0]), doctest::Contains("is missing"), std::runtime_error);
    dir.file("hg19/hot.bed", bed + "chr21\t30\t40\n");
    CHECK_THROWS_WITH_AS(m.verify(*m.find("hot", "hg19")[0]), doctest::Contains("checksum"), std::runtime_error);
}

TEST_CASE("sv resources: a malformed manifest names the line") {
    const std::string good = row("a", "hg19", "regions", "-", "-", "a.bed", "x");
    CHECK_THROWS_WITH_AS(ResourceManifest::parse("name\tbuild\n", "d"), doctest::Contains("header line must be"),
                         std::runtime_error);
    CHECK_THROWS_WITH_AS(ResourceManifest::parse(manifest_text(good + good), "d"), doctest::Contains("line 3: duplicate"),
                         std::runtime_error);
    CHECK_THROWS_WITH_AS(ResourceManifest::parse(manifest_text(row("a", "hg99", "regions", "-", "-", "a", "x")), "d"),
                         doctest::Contains("unknown build"), std::runtime_error);
    CHECK_THROWS_WITH_AS(ResourceManifest::parse(manifest_text(row("a", "hg19", "tracks", "-", "-", "a", "x")), "d"),
                         doctest::Contains("unknown type"), std::runtime_error);
    CHECK_THROWS_WITH_AS(ResourceManifest::parse(manifest_text(row("a", "all", "regions", "-", "-", "a", "x")), "d"),
                         doctest::Contains("needs a build"), std::runtime_error);
    CHECK_THROWS_WITH_AS(ResourceManifest::parse(manifest_text(row("a", "hg19", "regions", "-", "-", "../a", "x")), "d"),
                         doctest::Contains("relative path"), std::runtime_error);
    CHECK_THROWS_WITH_AS(ResourceManifest::parse(manifest_text(row("a", "hg19", "regions", "vector", "-", "a", "x")), "d"),
                         doctest::Contains("interest or problem"), std::runtime_error);
    CHECK_THROWS_WITH_AS(ResourceManifest::parse(manifest_text(row("a", "all", "sequences", "plasmid", "-", "a", "x")), "d"),
                         doctest::Contains("unknown class"), std::runtime_error);
    CHECK_THROWS_WITH_AS(ResourceManifest::parse(manifest_text("a\thg19\tregions\n"), "d"),
                         doctest::Contains("10 tab separated columns"), std::runtime_error);
    std::string bad_sum = good;
    bad_sum.replace(bad_sum.find("sha256:") + 7, 4, "zz");
    bad_sum.erase(bad_sum.size() - 3, 2);
    CHECK_THROWS_WITH_AS(ResourceManifest::parse(manifest_text(bad_sum), "d"), doctest::Contains("checksum"),
                         std::runtime_error);
}

TEST_CASE("sv resources: the folder is found by option, environment variable or the installed place") {
    TempDir dir("folder");
    dir.file("a/manifest.tsv", manifest_text(""));
    dir.file("b/manifest.tsv", manifest_text(""));
    dir.file("empty/readme", "x");
    CHECK(find_resource_directory(dir.str() + "/a") == dir.str() + "/a");
    CHECK_THROWS_WITH_AS(find_resource_directory(dir.str() + "/empty"), doctest::Contains("has no manifest.tsv"),
                         std::runtime_error);
    const std::string env_b = dir.str() + "/b";
    setenv("HICX_SV_RESOURCES", env_b.c_str(), 1);
    CHECK(find_resource_directory("") == env_b);
    CHECK(find_resource_directory(dir.str() + "/a") == dir.str() + "/a");  // the option wins
    const std::string env_empty = dir.str() + "/empty";
    setenv("HICX_SV_RESOURCES", env_empty.c_str(), 1);
    CHECK_THROWS_WITH_AS(find_resource_directory(""), doctest::Contains("HICX_SV_RESOURCES"), std::runtime_error);
    unsetenv("HICX_SV_RESOURCES");
    // the test executable lies in cpp/build/tests: neither <bin>/../share nor <bin>/../../../data has a manifest
    // in the build tree of a fresh clone; the error lists the places
    try {
        (void)find_resource_directory("");
    } catch (const std::runtime_error& e) {
        CHECK(std::string(e.what()).find("--resourceDir") != std::string::npos);
    }
}

TEST_CASE("sv resources: resource specifications") {
    const auto items = parse_resource_spec({"hg38:fusion_breakpoints,problem_regions", "viruses", "mm10:hot"}, "");
    REQUIRE(items.size() == 4);
    CHECK(items[0].build == "hg38");
    CHECK(items[0].name == "fusion_breakpoints");
    CHECK(items[1].build == "hg38");
    CHECK(items[1].name == "problem_regions");
    CHECK(items[2].build == "hg38");  // the build stays until the next prefix
    CHECK(items[2].name == "viruses");
    CHECK(items[3].build == "mm10");
    CHECK(parse_resource_spec({"a,,b"}, "hg19").size() == 2);
    CHECK(parse_resource_spec({"a"}, "hg19")[0].build == "hg19");
    CHECK_THROWS_AS(parse_resource_spec({"hg99:a"}, ""), std::runtime_error);
}

TEST_CASE("sv resources: region sets merge, and answer point and interval queries") {
    RegionSet set;
    set.add("chr2", 100, 200);
    set.add("chr1", 50, 60);
    set.add("chr1", 10, 20);
    set.add("chr1", 15, 30);
    set.add("chr1", 30, 35);  // touching: merged
    set.add("chr1", 70, 70);  // empty: ignored
    set.finish();
    REQUIRE(set.size() == 3);
    CHECK(set.intervals()[0].begin == 10);
    CHECK(set.intervals()[0].end == 35);
    CHECK(set.bases() == 25 + 10 + 100);
    CHECK(set.contains("chr1", 10));
    CHECK(set.contains("chr1", 34));
    CHECK_FALSE(set.contains("chr1", 35));
    CHECK_FALSE(set.contains("chr1", 9));
    CHECK(set.contains("chr1", 59));
    CHECK_FALSE(set.contains("chr1", 60));
    CHECK(set.contains("chr2", 150));
    CHECK_FALSE(set.contains("chr3", 150));
    CHECK(set.overlaps("chr1", 0, 11));
    CHECK_FALSE(set.overlaps("chr1", 35, 50));
    CHECK(set.overlaps("chr1", 0, 1000));
    CHECK_FALSE(RegionSet().contains("chr1", 0));
}

TEST_CASE("sv resources: BED files are checked against the header") {
    TempDir dir("bed");
    {
        RegionSet set;
        const std::string path = dir.file("ok.bed", "#header\ntrack name=x\nchr1\t100\t200\tn\nchr21\t5\t10\nchrUn\t1\t2\n");
        const BedStats stats = load_bed(path, kNames, kLengths, set);
        set.finish();
        CHECK(stats.intervals == 3);
        CHECK(stats.unknown_chrom == 1);
        CHECK(stats.kept == 2);
        CHECK(set.size() == 2);
    }
    {
        RegionSet set;
        const std::string path = dir.file("naming.bed", "1\t100\t200\n2\t5\t10\n");
        CHECK_THROWS_WITH_AS(load_bed(path, kNames, kLengths, set), doctest::Contains("wrong chromosome naming"),
                             std::runtime_error);
    }
    {
        RegionSet set;
        const std::string path = dir.file("build.bed", "chr21\t100\t200\nchr21\t48129000\t48200000\nchr21\t60000000\t60001000\n");
        CHECK_THROWS_WITH_AS(load_bed(path, kNames, kLengths, set), doctest::Contains("wrong genome build"),
                             std::runtime_error);
    }
    {
        RegionSet set;
        std::string body;
        for (int i = 0; i < 40; ++i) {
            body += "chr21\t" + std::to_string(1000 * i) + "\t" + std::to_string(1000 * i + 100) + "\n";
        }
        body += "chr21\t48129000\t48200000\n";  // 1 of 41 beyond the end: clipped
        const BedStats stats = load_bed(dir.file("clip.bed", body), kNames, kLengths, set);
        set.finish();
        CHECK(stats.clipped == 1);
        CHECK(set.intervals().back().end == 48129895);
    }
    {
        RegionSet set;
        CHECK_THROWS_WITH_AS(load_bed(dir.file("bad.bed", "chr1\tx\t5\n"), kNames, kLengths, set),
                             doctest::Contains("integers"), std::runtime_error);
        CHECK_THROWS_WITH_AS(load_bed(dir.file("two.bed", "chr1\t5\n"), kNames, kLengths, set),
                             doctest::Contains("three"), std::runtime_error);
    }
}

TEST_CASE("sv resources: FASTA header fields") {
    TempDir dir("fasta");
    const std::string plain = random_dna(1, 400);
    const std::string path = dir.file(
        "lib.fa", ">plain\n" + plain + "\n>meta extra words class=vector use=101-300 species=human source=Addgene_52961 x=y\n" +
                      plain + "\n>free text only\n" + plain.substr(0, 50) + "\n");
    const auto records = read_library_fasta(path);
    REQUIRE(records.size() == 3);
    CHECK_FALSE(records[0].has_metadata);
    CHECK(records[0].cls.empty());
    CHECK_FALSE(records[0].use_set);
    CHECK(records[1].name == "meta");
    CHECK(records[1].cls == "vector");
    CHECK(records[1].use_begin == 100);
    CHECK(records[1].use_end == 300);
    CHECK(records[1].species == "human");
    CHECK(records[1].source == "Addgene_52961");
    CHECK(records[1].has_metadata);
    CHECK_FALSE(records[2].has_metadata);
    CHECK(read_library_fasta(path, "other", "mouse")[0].cls == "other");
    CHECK(read_library_fasta(path, "other", "mouse")[1].cls == "vector");  // the record's own class wins
    for (const char* bad : {"use=0-5", "use=5-3", "use=1-401", "use=10", "use=a-b", "class=plasmid"}) {
        const std::string text = std::string(">r ") + bad + "\n" + plain + "\n";
        CHECK_THROWS_WITH_AS(read_library_fasta(dir.file("bad.fa", text)), doctest::Contains("library record 'r'"),
                             std::runtime_error);
    }
}

TEST_CASE("sv resources: a use range removes the hits on backbone and flanks") {
    const std::string backbone5 = random_dna(11, 600);
    const std::string provirus = random_dna(12, 500);
    const std::string backbone3 = random_dna(13, 600);
    const std::string plasmid = backbone5 + provirus + backbone3;  // provirus = 601..1100

    LibraryIndex whole(25);
    whole.add("pLV", plasmid);
    whole.finish();
    LibraryIndex used(25);
    used.add("pLV", plasmid, 600, 1100);
    used.finish();

    const std::string on_backbone = backbone5.substr(100, 100);
    const std::string on_provirus = provirus.substr(100, 100);
    const std::string on_junction = backbone5.substr(560, 40) + provirus.substr(0, 60);  // straddles the range start

    REQUIRE(whole.search(on_backbone, 1).has_value());
    CHECK_FALSE(used.search(on_backbone, 1).has_value());
    const auto hit = used.search(on_provirus, 1);
    REQUIRE(hit.has_value());
    CHECK(hit->start == 700);  // coordinates of the whole record
    CHECK(hit->end == 800);
    CHECK(hit->strand == '+');
    CHECK(used.search(reverse_complement(on_provirus), 1)->strand == '-');
    CHECK(used.length(0) == 1700);
    // only the k-mers inside the range count: 60 bases of the provirus give 36 k-mers
    const auto edge = used.search(on_junction, 1);
    REQUIRE(edge.has_value());
    CHECK(edge->kmers == 36);
    CHECK(whole.search(on_junction, 1)->kmers == 76);
    // the other side
    const std::string on_flank = backbone3.substr(10, 80);
    CHECK(whole.search(on_flank, 1).has_value());
    CHECK_FALSE(used.search(on_flank, 1).has_value());
}

TEST_CASE("sv resources: without a use range and class the index is the old one") {
    const std::string a = random_dna(21, 300);
    LibraryIndex plain(25);
    plain.add("a", a);
    plain.add("b", a);  // a tie: the first record wins
    plain.finish();
    CHECK(plain.name(plain.search(a.substr(0, 80), 1)->element) == "a");
    LibraryIndex ranged(25);
    ranged.add("a", a, 0, static_cast<std::int64_t>(a.size()));  // the whole record as a range
    ranged.add("b", a);
    ranged.finish();
    const auto x = plain.search(a.substr(0, 80), 1);
    const auto y = ranged.search(a.substr(0, 80), 1);
    CHECK(x->element == y->element);
    CHECK(x->kmers == y->kmers);
}

TEST_CASE("sv resources: the transposon of the species wins a tie and is not labelled vector") {
    const std::string alu = random_dna(31, 300);
    const std::string vector_specific = random_dna(32, 300);
    LibraryRecord vec;
    vec.name = "pVec";
    vec.sequence = random_dna(33, 200) + alu + vector_specific;  // a vector with an Alu inside
    vec.cls = "vector";
    vec.has_metadata = true;
    LibraryRecord te;
    te.name = "AluY";
    te.sequence = alu;
    te.cls = "transposon";
    te.species = "human";
    te.has_metadata = true;
    LibraryRecord other;
    other.name = "B1_Mm";
    other.sequence = random_dna(34, 200);
    other.cls = "transposon";
    other.species = "mouse";
    other.has_metadata = true;

    // the vector comes first in the file: without the class it would win the tie
    SequenceClassifier human(25, "human");
    human.add({vec, te, other});
    human.finish();
    const std::string read_in_alu = alu.substr(50, 120);
    const auto label = human.classify({read_in_alu}, 1);
    REQUIRE(label.has_value());
    CHECK(label->cls == "transposon");
    CHECK(label->element == "AluY");
    CHECK(label->species == "human");
    CHECK(label->kmers == 96);
    // a sequence that has the vector specific part is a vector
    const auto v = human.classify({vec.sequence.substr(520, 100)}, 1);
    REQUIRE(v.has_value());
    CHECK(v->cls == "vector");
    CHECK(v->element == "pVec");
    // sequences are tried in turn, the best hit wins
    const auto both = human.classify({read_in_alu.substr(0, 40), vec.sequence.substr(520, 120)}, 1);
    CHECK(both->kmers == 96);
    CHECK(both->cls == "vector");
    // the mouse transposon in a human sample is another class
    const auto foreign = human.classify({other.sequence.substr(10, 100)}, 1);
    CHECK(foreign->cls == "transposon_other_species");
    // a mouse sample
    SequenceClassifier mouse(25, "mouse");
    mouse.add({vec, te, other});
    mouse.finish();
    CHECK(mouse.classify({other.sequence.substr(10, 100)}, 1)->cls == "transposon");
    // a human Alu in a mouse sample that has no vector record to tie with
    SequenceClassifier mouse_only(25, "mouse");
    mouse_only.add({te, other});
    mouse_only.finish();
    CHECK(mouse_only.classify({read_in_alu}, 1)->cls == "transposon_other_species");
    // with the vector in the set the tie goes to the vector, which is the stronger class
    CHECK(mouse.classify({read_in_alu}, 1)->cls == "vector");
    // no species known: every transposon is a transposon
    SequenceClassifier unknown(25, "");
    unknown.add({vec, te, other});
    unknown.finish();
    CHECK(unknown.classify({other.sequence.substr(10, 100)}, 1)->cls == "transposon");
    CHECK_FALSE(human.classify({random_dna(99, 100)}, 1).has_value());
    CHECK_FALSE(human.classify({"ACGT"}, 1).has_value());
    // a tie in the other order of the records: the same label
    SequenceClassifier reversed(25, "human");
    reversed.add({other, te, vec});
    reversed.finish();
    CHECK(reversed.classify({read_in_alu}, 1)->cls == "transposon");
}

TEST_CASE("sv resources: the classes order ties vector, transgene, tag, virus") {
    const std::string shared = random_dna(41, 120);
    std::vector<LibraryRecord> records;
    for (const char* cls : {"virus", "tag", "transgene", "vector"}) {
        LibraryRecord r;
        r.name = cls;
        r.sequence = shared;
        r.cls = cls;
        r.has_metadata = true;
        records.push_back(r);
    }
    SequenceClassifier c(25, "human");
    c.add(records);
    c.finish();
    CHECK(c.classify({shared}, 1)->cls == "vector");
    CHECK(class_priority("transposon") < class_priority("vector"));
    CHECK(class_priority("vector") < class_priority("transgene"));
    CHECK(class_priority("transgene") < class_priority("tag"));
    CHECK(class_priority("tag") < class_priority("virus"));
    CHECK(class_priority("virus") < class_priority("other"));
    CHECK(class_priority("other") < class_priority("transposon_other_species"));
    CHECK(class_priority("") == class_priority("other"));
}

TEST_CASE("sv resources: problem_regions is a group alias of the entries with the role problem") {
    TempDir dir("alias");
    const std::string bed = "chr21\t10\t20\n";
    for (const char* f : {"hg38/hot.bed", "hg38/problem_a.bed", "hg38/problem_b.bed", "hg19/problem_a.bed"}) {
        dir.file(f, bed);
    }
    dir.file("manifest.tsv",
             manifest_text(row("hot", "hg38", "regions", "-", "-", "hg38/hot.bed", bed) +
                           row("problem_a", "hg38", "regions", "problem", "-", "hg38/problem_a.bed", bed) +
                           row("problem_b", "hg38", "regions", "problem", "-", "hg38/problem_b.bed", bed) +
                           row("problem_a", "hg19", "regions", "problem", "-", "hg19/problem_a.bed", bed)));
    const ResourceManifest m = ResourceManifest::load(dir.str());
    const auto got = m.find("problem_regions", "hg38");
    REQUIRE(got.size() == 2);
    CHECK(got[0]->name == "problem_a");
    CHECK(got[1]->name == "problem_b");
    CHECK(m.find("problem_regions", "hg19").size() == 1);
    CHECK(m.find("problem_regions", "mm10").empty());
    CHECK(m.find("problem_regions", "").empty());

    SelectionRequest request;
    request.resource_dir = dir.str();
    request.resources = {"problem_regions"};  // the header is hg19: one entry
    const SelectedResources sel = select_resources(request, kNames, kLengths);
    CHECK(sel.has_problem);
    CHECK_FALSE(sel.has_regions);
    CHECK(sel.problem.size() == 1);  // the same interval in both files, merged
}

TEST_CASE("sv resources: select_resources resolves names, builds and files") {
    TempDir dir("select");
    const std::string hot19 = "chr21\t100\t200\nchr1\t5\t50\n";
    const std::string hot38 = "chr21\t100\t200\n";
    const std::string seq = ">vec class=vector\n" + random_dna(51, 200) + "\n>te\n" + random_dna(52, 200) + "\n";
    dir.file("res/hg19/hot.bed", hot19);
    dir.file("res/hg38/hot.bed", hot38);
    const std::string bad19 = "chr21\t150\t250\n";
    dir.file("res/hg19/bad.bed", bad19);
    dir.file("res/sequences/s.fa", seq);
    dir.file("res/manifest.tsv",
             manifest_text(row("hot", "hg19", "regions", "-", "-", "hg19/hot.bed", hot19) +
                           row("hot", "hg38", "regions", "-", "-", "hg38/hot.bed", hot38) +
                           row("bad", "hg19", "regions", "problem", "-", "hg19/bad.bed", bad19) +
                           row("seqs", "all", "sequences", "other", "human", "sequences/s.fa", seq)));
    dir.file("user.bed", "chr2\t1000\t2000\n");
    const std::string resdir = dir.str() + "/res";

    SelectionRequest request;
    request.resource_dir = resdir;
    request.resources = {"hot", "seqs"};
    // the build of the header is hg19 (chr1 length): "hot" has no prefix and takes it
    SelectedResources got = select_resources(request, kNames, kLengths);
    CHECK(got.build == "hg19");
    CHECK(got.species == "human");
    CHECK(got.has_regions);
    CHECK(got.regions.size() == 2);
    REQUIRE(got.sequences.size() == 2);
    CHECK(got.sequences[0].cls == "vector");  // the class of the record
    CHECK(got.sequences[1].cls == "other");   // the default class of the manifest
    CHECK(got.sequences[1].species == "human");
    CHECK(got.classification.empty());
    CHECK_FALSE(got.has_problem);

    // a resource of the role problem is not a search interval
    request.resources = {"hot", "bad"};
    got = select_resources(request, kNames, kLengths);
    CHECK(got.has_problem);
    CHECK(got.problem.size() == 1);
    CHECK(got.regions.size() == 2);
    CHECK(got.problem.contains("chr21", 200));
    CHECK_FALSE(got.regions.contains("chr21", 220));
    request.resources = {"bad"};  // only problem regions: no search space
    got = select_resources(request, kNames, kLengths);
    CHECK_FALSE(got.has_regions);
    request.resources = {"hot", "seqs"};

    // a user BED joins the resource intervals
    request.region_files = {dir.str() + "/user.bed"};
    got = select_resources(request, kNames, kLengths);
    CHECK(got.regions.size() == 3);

    // another build than the header's
    request.resources = {"hg38:hot"};
    CHECK_THROWS_WITH_AS(select_resources(request, kNames, kLengths), doctest::Contains("for the build hg38"),
                         std::runtime_error);
    // a header that is not recognised: the prefix is needed, and then the intervals decide
    request.resources = {"hot"};
    request.region_files.clear();
    CHECK_THROWS_WITH_AS(select_resources(request, {"chr1", "chr21"}, {1000, 500}), doctest::Contains("write BUILD:hot"),
                         std::runtime_error);
    request.resources = {"nothing"};
    CHECK_THROWS_WITH_AS(select_resources(request, kNames, kLengths), doctest::Contains("available: hot (hg19"),
                         std::runtime_error);
    // a sequence resource asked as regions-only type mismatch in --classify
    request.resources.clear();
    request.region_files.clear();
    request.classify = {"hot"};
    CHECK_THROWS_WITH_AS(select_resources(request, kNames, kLengths), doctest::Contains("not sequences"),
                         std::runtime_error);
    request.classify = {"seqs", dir.str() + "/res/sequences/s.fa"};
    request.species = "mouse";
    got = select_resources(request, kNames, kLengths);
    CHECK(got.species == "mouse");
    CHECK(got.classification.size() == 4);
    request.classify = {"all"};
    CHECK(select_resources(request, kNames, kLengths).classification.size() == 2);
    // nothing asked: nothing loaded, no folder needed
    SelectionRequest none;
    const SelectedResources empty = select_resources(none, kNames, kLengths);
    CHECK_FALSE(empty.has_regions);
    CHECK(empty.sequences.empty());
}

TEST_CASE("sv resources: the shipped resource folder has a valid manifest and matching checksums") {
    const ResourceManifest m = ResourceManifest::load(HICX_SV_RESOURCES_SOURCE_DIR);
    CHECK_FALSE(m.entries().empty());
    for (const ResourceEntry& e : m.entries()) {
        INFO("resource " << e.name << " (" << e.build << ")");
        CHECK_NOTHROW(m.verify(e));
        CHECK_FALSE(e.licence.empty());
        CHECK_FALSE(e.source.empty());
    }
    // every file of the folder is in the manifest (the README is documentation)
    std::size_t files = 0;
    for (const auto& item : fs::recursive_directory_iterator(HICX_SV_RESOURCES_SOURCE_DIR)) {
        if (item.is_regular_file() && item.path().filename() != "manifest.tsv" &&
            item.path().filename() != "README.md" && item.path().filename().string()[0] != '.') {
            ++files;
        }
    }
    CHECK(files == m.entries().size());
}
