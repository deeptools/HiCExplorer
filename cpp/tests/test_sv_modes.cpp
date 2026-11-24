// Unit tests of the search modes of hicMoleculeWalks, hicSVHaplotype and hicChainSV
// (docs/sv_resources_spec.md section 6), on the synthetic libraries of the CLI tests.

#include <doctest/doctest.h>

#include <unistd.h>

#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

#include "hicx/sv/molecule_walks.hpp"

using namespace hicx::sv;
namespace fs = std::filesystem;

namespace {

struct TempDir {
    fs::path path;
    explicit TempDir(const std::string& name) {
        path = fs::temp_directory_path() / (name + "_" + std::to_string(::getpid()));
        fs::remove_all(path);
        fs::create_directories(path);
    }
    ~TempDir() { fs::remove_all(path); }
    [[nodiscard]] std::string file(const std::string& name) const { return (path / name).string(); }
};

void write_text(const std::string& path, const std::string& text) {
    std::ofstream out(path, std::ios::binary);
    out << text;
}

const std::string kWalksFixture = HICX_SV_WALKS_FIXTURE_DIR;

MoleculeWalkOptions walk_options(const TempDir& dir) {
    MoleculeWalkOptions o;
    o.input = WalkInput::HicMates;
    o.files = {kWalksFixture + "/proto_m1.bam", kWalksFixture + "/proto_m2.bam"};
    o.reference = kWalksFixture + "/proto.fa";
    o.out_prefix = dir.file("w");
    o.threads = 2;
    return o;
}

std::size_t lines(const std::string& text) {
    std::size_t n = 0;
    for (const char c : text) {
        n += c == '\n' ? 1 : 0;
    }
    return n;
}

}  // namespace

TEST_CASE("sv modes: hicMoleculeWalks without options has no region columns and no new counter") {
    TempDir dir("sv_modes_walks_plain");
    const MoleculeWalkResult r = run_molecule_walks(walk_options(dir));
    CHECK(r.junctions_text.find("in_region") == std::string::npos);
    CHECK(r.junctions_text.find("outside") == std::string::npos);
    CHECK(r.messages.empty());
    CHECK(r.called == 2);
}

TEST_CASE("sv modes: hicMoleculeWalks restrict keeps the walks with a piece in an interval") {
    TempDir dir("sv_modes_walks_restrict");
    write_text(dir.file("a.bed"), "chr1\t900\t1100\n");
    MoleculeWalkOptions o = walk_options(dir);
    o.selection.region_files = {dir.file("a.bed")};
    const MoleculeWalkResult r = run_molecule_walks(o);
    CHECK(r.counters.at("molecules") == 5);
    CHECK(r.counters.at("molecules_outside_regions") == 2);
    CHECK(r.loci_histogram.size() == 1);
    CHECK(r.junctions_text.find("\tin_region\n") != std::string::npos);
    CHECK(lines(r.junctions_text) == 4);
    CHECK(r.messages.size() == 1);
}

TEST_CASE("sv modes: hicMoleculeWalks relax keeps all walks and lowers the junction threshold in an interval") {
    TempDir dir("sv_modes_walks_relax");
    write_text(dir.file("b.bed"), "chr2\t5100\t5300\n");
    MoleculeWalkOptions o = walk_options(dir);
    o.selection.region_files = {dir.file("b.bed")};
    o.regions_mode = "relax";
    o.min_support = 4;
    const MoleculeWalkResult none = run_molecule_walks(o);
    CHECK(none.called == 0);
    o.region_min_support = 3;
    const MoleculeWalkResult lowered = run_molecule_walks(o);
    CHECK(lowered.called == 1);
    CHECK(lowered.counters.at("molecules") == 5);
    CHECK(lowered.counters.count("molecules_outside_regions") == 0);
}

TEST_CASE("sv modes: hicMoleculeWalks refuses a region threshold without intervals") {
    TempDir dir("sv_modes_walks_refuse");
    MoleculeWalkOptions o = walk_options(dir);
    o.region_min_support = 1;
    CHECK_THROWS_AS(static_cast<void>(run_molecule_walks(o)), std::runtime_error);
}

TEST_CASE("sv modes: hicMoleculeWalks library nodes leave the called junctions as they are") {
    TempDir dir("sv_modes_walks_library");
    MoleculeWalkOptions o;
    o.input = WalkInput::HicMates;
    o.files = {kWalksFixture + "/lib_m1.bam", kWalksFixture + "/lib_m2.bam"};
    o.enzyme = "none";
    o.out_prefix = dir.file("plain");
    o.threads = 2;
    const MoleculeWalkResult plain = run_molecule_walks(o);
    o.out_prefix = dir.file("lib");
    o.libraries = {kWalksFixture + "/lib_vector.fa"};
    const MoleculeWalkResult withlib = run_molecule_walks(o);
    CHECK(withlib.counters.at("library_nodes") == 9);
    CHECK(withlib.counters.at("edge*") == 9);
    CHECK(plain.counters.count("library_nodes") == 0);
    CHECK(withlib.called == plain.called);
    CHECK(withlib.contacts_text == plain.contacts_text);
    CHECK(withlib.pairs_text == plain.pairs_text);
    CHECK(withlib.loci_histogram == plain.loci_histogram);
    CHECK(withlib.junctions_text.substr(withlib.junctions_text.find('\n')) ==
          plain.junctions_text.substr(plain.junctions_text.find('\n')));
}

TEST_CASE("sv modes: hicMoleculeWalks refuses a library without sequence and with Pore-C tables") {
    TempDir dir("sv_modes_walks_library_refuse");
    write_text(dir.file("empty.fa"), "");
    MoleculeWalkOptions o = walk_options(dir);
    o.libraries = {dir.file("empty.fa")};
    CHECK_THROWS_AS(static_cast<void>(run_molecule_walks(o)), std::runtime_error);
    MoleculeWalkOptions table;
    table.input = WalkInput::PoreCTable;
    table.files = {kWalksFixture + "/porec_full.csv.gz"};
    table.out_prefix = dir.file("t");
    table.libraries = {kWalksFixture + "/lib_vector.fa"};
    CHECK_THROWS_AS(static_cast<void>(run_molecule_walks(table)), std::runtime_error);
}
