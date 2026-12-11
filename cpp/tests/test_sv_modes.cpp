// Unit tests of the search modes of hicMoleculeWalks, hicStructuralVariantHaplotype and hicChainStructuralVariants
// (docs/sv_resources_spec.md section 6), on the synthetic libraries of the CLI tests.

#include <doctest/doctest.h>

#include <unistd.h>

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

#include "hicx/sv/chain.hpp"
#include "hicx/sv/event_haplotype.hpp"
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
const std::string kHaploFixture = HICX_SV_HAPLO_FIXTURE_DIR;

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

namespace {

HaplotypeOptions haplotype_options() {
    HaplotypeOptions o;
    o.bam = kHaploFixture + "/s1.bam";
    o.phased_vcf = kHaploFixture + "/s1.phased.vcf";
    o.junctions = kHaploFixture + "/s1.junctions.tsv";
    o.events_vcf = kHaploFixture + "/s1.events.vcf";
    o.threads = 2;
    return o;
}

}  // namespace

TEST_CASE("sv modes: hicStructuralVariantHaplotype restrict skips the events outside the intervals, relax flags them") {
    TempDir dir("sv_modes_haplo");
    write_text(dir.file("a.bed"), "chr3\t50000\t50200\nchr2\t60700\t60900\n");
    write_text(dir.file("p.bed"), "chr2\t60100\t60300\n");
    const HaplotypeResult plain = assign_haplotypes(haplotype_options());
    CHECK(plain.rows.size() == 18);
    CHECK_FALSE(plain.region_column);
    CHECK(plain.skipped_outside == 0);

    HaplotypeOptions o = haplotype_options();
    o.selection.region_files = {dir.file("a.bed")};
    const HaplotypeResult restricted = assign_haplotypes(o);
    REQUIRE(restricted.rows.size() == 3);
    CHECK(restricted.skipped_outside == 15);
    CHECK(restricted.region_column);
    for (const HaplotypeRow& row : restricted.rows) {
        CHECK(row.in_region);
        // the rows are those of the run without intervals
        const auto same = std::find_if(plain.rows.begin(), plain.rows.end(),
                                       [&](const HaplotypeRow& r) { return r.id == row.id; });
        REQUIRE(same != plain.rows.end());
        CHECK(same->alt_reads == row.alt_reads);
        CHECK(same->hap == row.hap);
    }

    o.regions_mode = "relax";
    o.selection.problem_files = {dir.file("p.bed")};
    const HaplotypeResult relaxed = assign_haplotypes(o);
    REQUIRE(relaxed.rows.size() == 18);
    CHECK(relaxed.problem_column);
    std::size_t in_region = 0;
    std::size_t in_problem = 0;
    for (const HaplotypeRow& row : relaxed.rows) {
        in_region += row.in_region ? 1 : 0;
        in_problem += row.in_problem ? 1 : 0;
    }
    CHECK(in_region == 3);
    CHECK(in_problem == 4);  // J1 and J5, both breakends (the partner lies in the region)
    const std::string table = format_haplotype_table(relaxed);
    CHECK(table.find("ct_h2\tin_region\tin_problem_region\n") != std::string::npos);
}

TEST_CASE("sv modes: hicStructuralVariantHaplotype lowers the junction threshold inside an interval") {
    TempDir dir("sv_modes_haplo_lowered");
    write_text(dir.file("a.bed"), "chr3\t50000\t50200\n");
    HaplotypeOptions o = haplotype_options();
    o.events_vcf.clear();
    o.min_support = 8;
    CHECK(assign_haplotypes(o).rows.size() == 4);  // J1 (12) and J2 (9): both breakends each
    o.selection.region_files = {dir.file("a.bed")};
    o.regions_mode = "relax";
    o.region_min_support = 3;
    CHECK(assign_haplotypes(o).rows.size() == 8);  // plus the two junctions with support 6 and 3
    o.selection.region_files.clear();
    CHECK_THROWS_AS(static_cast<void>(assign_haplotypes(o)), std::runtime_error);
}

namespace {

ChainOptions chain_options() {
    ChainOptions o;
    o.contact_bam = kHaploFixture + "/chain1.bam";
    o.calls = {kHaploFixture + "/chain1.calls.tsv"};
    o.threads = 2;
    return o;
}

}  // namespace

TEST_CASE("sv modes: hicChainStructuralVariants restrict keeps the chains with a call in an interval, relax flags them") {
    TempDir dir("sv_modes_chain");
    write_text(dir.file("a.bed"), "chr2\t100000\t100100\nchr4\t150000\t150500\n");
    write_text(dir.file("p.bed"), "chr5\t200000\t200100\n");
    const ChainResult plain = chain_junctions(chain_options());
    CHECK(plain.chains == 4);
    CHECK(plain.links == 6);
    CHECK(plain.links_table.find("in_region") == std::string::npos);
    CHECK(plain.messages.empty());

    ChainOptions o = chain_options();
    o.selection.region_files = {dir.file("a.bed")};
    o.selection.problem_files = {dir.file("p.bed")};
    const ChainResult restricted = chain_junctions(o);
    CHECK(restricted.chains == 2);
    CHECK(restricted.chains_outside == 2);
    CHECK(restricted.links == 2);
    CHECK(restricted.chains_table.find("\nC2\t") != std::string::npos);
    CHECK(restricted.chains_table.find("\nC3\t") != std::string::npos);
    CHECK(restricted.chains_table.find("\nC1\t") == std::string::npos);

    o.regions_mode = "relax";
    const ChainResult relaxed = chain_junctions(o);
    CHECK(relaxed.chains == 4);
    CHECK(relaxed.links == 6);
    CHECK(relaxed.chains_outside == 0);
    CHECK(relaxed.chains_table.find("segments\tin_region\tin_problem_region\n") != std::string::npos);
}

TEST_CASE("sv modes: hicChainStructuralVariants lowers the junction threshold inside an interval and refuses it without intervals") {
    TempDir dir("sv_modes_chain_lowered");
    write_text(dir.file("low.bed"), "chr2\t102900\t103100\n");
    ChainOptions o = chain_options();
    o.min_support = 10;
    CHECK(chain_junctions(o).chains == 1);
    o.selection.region_files = {dir.file("low.bed")};
    o.regions_mode = "relax";
    o.region_min_support = 8;
    CHECK(chain_junctions(o).chains == 2);
    o.selection.region_files.clear();
    CHECK_THROWS_AS(static_cast<void>(chain_junctions(o)), std::runtime_error);
}
