// hicMatrixStructuralVariants on synthetic balanced coolers with events (sv_fixture.hpp): a reciprocal and a
// one-sided translocation, a 5 Mb deletion and a 3 Mb inversion; a control without events;
// wrong-side and shifted junctions; threads identity; BEDPE input.

#include <doctest/doctest.h>

#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <algorithm>
#include <fstream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include <cmath>
#include <random>

#include "portable_random.hpp"
#include "hicx/matrix_cnv.hpp"
#include "hicx/matrix_sv.hpp"
#include "hicx/sv/resources.hpp"
#include "sv_fixture.hpp"

namespace {

const std::string kDir = HICX_TEST_OUTPUT_DIR;

struct Table {
    std::vector<std::string> header;
    std::vector<std::map<std::string, std::string>> rows;
};

Table parse(const std::string& tsv) {
    Table t;
    std::istringstream in(tsv);
    std::string line;
    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::vector<std::string> f;
        std::istringstream ls(line);
        std::string cell;
        while (std::getline(ls, cell, '\t')) f.push_back(cell);
        if (t.header.empty()) {
            t.header = f;
            continue;
        }
        std::map<std::string, std::string> row;
        for (std::size_t k = 0; k < f.size() && k < t.header.size(); ++k) row[t.header[k]] = f[k];
        t.rows.push_back(row);
    }
    return t;
}

void make_fixtures() {
    static bool done = false;
    if (done) return;
    svfixture::write_pair(kDir + "/sv_events", true, 11);
    svfixture::write_pair(kDir + "/sv_control", false, 22);
    svfixture::write_pair(kDir + "/sv_artefacts", false, 23, true);
    svfixture::write_pair(kDir + "/sv_insertion", true, 24, false, 1);
    svfixture::write_pair(kDir + "/sv_telomere", false, 25, false, 2);
    done = true;
}

hicx::matrixsv::Options base_options(const std::string& prefix) {
    hicx::matrixsv::Options o;
    o.matrices = {prefix + ".50000.cool", prefix + ".250000.cool"};
    o.threads = 4;
    return o;
}

std::string junction_line(const std::string& c1, std::int64_t p1, char s1, const std::string& c2, std::int64_t p2,
                          char s2, const std::string& type, int support) {
    return c1 + "\t" + std::to_string(p1) + "\t" + s1 + "\t" + c2 + "\t" + std::to_string(p2) + "\t" + s2 + "\t" + type +
           "\t" + std::to_string(support) + "\t" + std::to_string(support + 3) + "\t0\t2\t2\n";
}

const char* const kJunctionHeader = "chrom1\tpos1\tside1\tchrom2\tpos2\tside2\ttype\tsupport_dedup\tsupport_reads\tgap\tpartners1\tpartners2\n";

std::string write_text(const std::string& name, const std::string& text) {
    const std::string path = kDir + "/" + name;
    std::ofstream(path) << text;
    return path;
}

// true junctions of the fixture events, then wrong-side and shifted ones
std::string junction_text() {
    std::string text = std::string("# synthetic\n") + kJunctionHeader;
    for (const svfixture::Event& e : svfixture::events()) {
        text += junction_line(svfixture::kChroms[e.a.chrom], svfixture::pos_of(e.a), e.a.side, svfixture::kChroms[e.b.chrom],
                              svfixture::pos_of(e.b), e.b.side, "true_" + e.name, 5);
    }
    // wrong sides: the deletion and the one-sided translocation with both sides flipped, an
    // inversion junction (L, L) read as (L, R)
    const auto flipped = [](char side) { return side == 'L' ? 'R' : 'L'; };
    const auto ev = svfixture::events();
    const auto name = [](const svfixture::Breakend& e) { return svfixture::kChroms[e.chrom]; };
    auto wrong = [&](const svfixture::Event& e, const char* type) {
        svfixture::Breakend a = e.a, b = e.b;
        a.side = flipped(a.side);
        b.side = flipped(b.side);
        return junction_line(name(a), svfixture::pos_of(a), a.side, name(b), svfixture::pos_of(b), b.side, type, 5);
    };
    text += wrong(ev[3], "wrong_del");
    text += wrong(ev[2], "wrong_oneside");
    {
        svfixture::Breakend a = ev[4].a, b = ev[4].b;
        b.side = 'R';
        text += junction_line(name(a), svfixture::pos_of(a), a.side, name(b), svfixture::pos_of(b), b.side, "wrong_inv", 5);
    }
    // right sides, partner chromosome position 3 Mb (60 bins) from the true one
    {
        svfixture::Breakend a = ev[2].a, b = ev[2].b;
        b.bin += 60;
        text += junction_line(name(a), svfixture::pos_of(a), a.side, name(b), svfixture::pos_of(b), b.side, "shifted_oneside", 5);
    }
    // low support: the position of recip1
    text += junction_line("chrA", svfixture::pos_of(ev[0].a), 'L', "chrB", svfixture::pos_of(ev[0].b), 'R', "low_support", 1);
    return text;
}

std::map<std::string, std::map<std::string, std::string>> by_type(const Table& t) {
    std::map<std::string, std::map<std::string, std::string>> out;
    for (const auto& r : t.rows) out[r.at("type")] = r;
    return out;
}

}  // namespace

TEST_CASE("hicMatrixStructuralVariants scores true junctions as supported and wrong-side ones as not_supported") {
    make_fixtures();
    hicx::matrixsv::Options o = base_options(kDir + "/sv_events");
    o.junctions = write_text("sv_junctions.tsv", junction_text());
    o.detect = false;
    const hicx::matrixsv::Result r = hicx::matrixsv::run(o);
    const Table t = parse(r.tsv);
    const auto rows = by_type(t);
    for (const char* name : {"true_recip1", "true_recip2", "true_oneside", "true_del5Mb", "true_inv3Mb_LL", "true_inv3Mb_RR"}) {
        CAPTURE(name);
        REQUIRE(rows.count(name) == 1);
        const auto& row = rows.at(name);
        CHECK(row.at("layer") == "both");
        CHECK(row.at("status_50000") == "supported");
        CHECK(std::stod(row.at("rho_50000")) < 0);
        CHECK(std::stod(row.at("oe_pred_50000")) > 2.0 * std::stod(row.at("oe_adj_max_50000")));
    }
    for (const char* name : {"wrong_del", "wrong_oneside", "wrong_inv", "shifted_oneside"}) {
        CAPTURE(name);
        REQUIRE(rows.count(name) == 1);
        const auto& row = rows.at(name);
        CHECK(row.at("layer") == "read_only");
        CHECK(row.at("status_50000") == "not_supported");
        CHECK(row.at("status_250000") == "not_supported");
    }
    // the sides of the wrong deletion lie on the opposite quadrant, which is strongly enriched
    CHECK(std::stod(rows.at("wrong_del").at("oe_opp_50000")) > 2.0);
    CHECK(rows.at("true_del5Mb").at("size") == "5000001");
    // the three events of the larger structures are supported at both resolutions
    for (const char* name : {"true_recip1", "true_recip2", "true_oneside", "true_del5Mb"}) {
        CHECK(rows.at(name).at("status_250000") == "supported");
    }
    CHECK(rows.at("true_recip1").at("size") == "NA");
    CHECK(r.both == 7);  // six events and the weak junction at recip1
    CHECK(rows.at("low_support").at("layer") == "both");
}

TEST_CASE("hicMatrixStructuralVariants --minSupport leaves out weak read junctions") {
    make_fixtures();
    hicx::matrixsv::Options o = base_options(kDir + "/sv_events");
    o.junctions = write_text("sv_junctions.tsv", junction_text());
    o.detect = false;
    o.min_support = 2;
    const Table t = parse(hicx::matrixsv::run(o).tsv);
    CHECK(by_type(t).count("low_support") == 0);
}

TEST_CASE("hicMatrixStructuralVariants detects the inserted events at the right corners and orientations") {
    make_fixtures();
    hicx::matrixsv::Options o = base_options(kDir + "/sv_events");
    const Table t = parse(hicx::matrixsv::run(o).tsv);
    std::size_t found = 0;
    for (const svfixture::Event& e : svfixture::events()) {
        bool hit = false;
        for (const auto& row : t.rows) {
            if (row.at("layer") != "matrix_only") continue;
            const std::int64_t tol = 50000;
            auto near = [&](const std::string& c1, const std::string& p1, const std::string& s1, const std::string& c2,
                            const std::string& p2, const std::string& s2) {
                return c1 == svfixture::kChroms[e.a.chrom] && c2 == svfixture::kChroms[e.b.chrom] &&
                       s1 == std::string(1, e.a.side) && s2 == std::string(1, e.b.side) &&
                       std::llabs(std::stoll(p1) - svfixture::pos_of(e.a)) <= tol &&
                       std::llabs(std::stoll(p2) - svfixture::pos_of(e.b)) <= tol;
            };
            if (near(row.at("chrom1"), row.at("pos1"), row.at("side1"), row.at("chrom2"), row.at("pos2"), row.at("side2"))) {
                hit = true;
                CHECK(row.at("position_precision") == "50000");
                CHECK(row.at("status_50000") == "supported");
            }
        }
        CAPTURE(e.name);
        CHECK(hit);
        found += hit ? 1 : 0;
    }
    CHECK(found == 6);
    // report the matrix-only calls that are not one of the inserted events
    std::size_t extra = 0;
    for (const auto& row : t.rows) {
        if (row.at("layer") != "matrix_only") continue;
        bool known = false;
        for (const svfixture::Event& e : svfixture::events()) {
            if (row.at("chrom1") == svfixture::kChroms[e.a.chrom] && row.at("chrom2") == svfixture::kChroms[e.b.chrom] &&
                row.at("side1") == std::string(1, e.a.side) && row.at("side2") == std::string(1, e.b.side) &&
                std::llabs(std::stoll(row.at("pos1")) - svfixture::pos_of(e.a)) <= 100000 &&
                std::llabs(std::stoll(row.at("pos2")) - svfixture::pos_of(e.b)) <= 100000) {
                known = true;
            }
        }
        extra += known ? 0 : 1;
    }
    MESSAGE("matrix_only calls that are not an inserted event (false positives): " << extra);
    CHECK(extra == 0);
}

TEST_CASE("hicMatrixStructuralVariants finds nothing in a control without events") {
    make_fixtures();
    const hicx::matrixsv::Options o = base_options(kDir + "/sv_control");
    const Table t = parse(hicx::matrixsv::run(o).tsv);
    MESSAGE("false positives in the control matrix: " << t.rows.size());
    CHECK(t.rows.size() == 0);
}

TEST_CASE("a read junction absorbs its matrix candidate; a weak one is reported as nearest") {
    make_fixtures();
    const auto ev = svfixture::events();
    hicx::matrixsv::Options o = base_options(kDir + "/sv_events");
    o.junctions = write_text("sv_junctions.tsv", junction_text());
    o.min_support = 2;
    Table t = parse(hicx::matrixsv::run(o).tsv);
    // all six events have a strong read junction: nothing is matrix_only
    for (const auto& row : t.rows) CHECK(row.at("layer") != "matrix_only");
    // only the weak junction at recip1: that event is matrix_only and names the weak junction
    o.junctions = write_text("sv_weak.tsv", std::string(kJunctionHeader) +
        junction_line("chrA", svfixture::pos_of(ev[0].a), 'L', "chrB", svfixture::pos_of(ev[0].b), 'R', "low_support", 1));
    t = parse(hicx::matrixsv::run(o).tsv);
    std::size_t named = 0, matrix_only = 0;
    for (const auto& row : t.rows) {
        if (row.at("layer") == "matrix_only") ++matrix_only;
        if (row.at("nearest_read_junction") == "chrA:10249999:L-chrB:12250000:R:1") ++named;
    }
    CHECK(matrix_only == 6);
    CHECK(named == 1);
}

TEST_CASE("hicMatrixStructuralVariants output does not depend on the number of threads") {
    make_fixtures();
    hicx::matrixsv::Options o = base_options(kDir + "/sv_events");
    o.junctions = write_text("sv_junctions.tsv", junction_text());
    o.threads = 1;
    const hicx::matrixsv::Result one = hicx::matrixsv::run(o);
    o.threads = 8;
    const hicx::matrixsv::Result eight = hicx::matrixsv::run(o);
    CHECK(one.tsv == eight.tsv);
    CHECK(one.bedpe == eight.bedpe);
    CHECK(one.tsv.size() > 1000);
}

TEST_CASE("hicMatrixStructuralVariants reads BEDPE junctions") {
    make_fixtures();
    hicx::matrixsv::Options o = base_options(kDir + "/sv_events");
    o.detect = false;
    // strand + is side L (position = end - 1), strand - is side R (position = start)
    std::string bedpe;
    for (const svfixture::Event& e : svfixture::events()) {
        const std::int64_t pa = svfixture::pos_of(e.a), pb = svfixture::pos_of(e.b);
        bedpe += svfixture::kChroms[e.a.chrom] + "\t" + std::to_string(pa) + "\t" + std::to_string(pa + 1) + "\t" +
                 svfixture::kChroms[e.b.chrom] + "\t" + std::to_string(pb) + "\t" + std::to_string(pb + 1) + "\t" + e.name +
                 "\t7\t" + e.a.side + "\t" + e.b.side + "\n";
    }
    // the strands are + and -
    for (char& c : bedpe) (void)c;
    std::string fixed;
    std::istringstream in(bedpe);
    std::string line;
    while (std::getline(in, line)) {
        std::vector<std::string> f;
        std::istringstream ls(line);
        std::string cell;
        while (std::getline(ls, cell, '\t')) f.push_back(cell);
        f[8] = f[8] == "L" ? "+" : "-";
        f[9] = f[9] == "L" ? "+" : "-";
        for (std::size_t k = 0; k < f.size(); ++k) fixed += (k ? "\t" : "") + f[k];
        fixed += "\n";
    }
    o.junctions = write_text("sv_junctions.bedpe", fixed);
    o.junction_format = "bedpe";
    const Table t = parse(hicx::matrixsv::run(o).tsv);
    REQUIRE(t.rows.size() == 6);
    for (const auto& row : t.rows) {
        CHECK(row.at("layer") == "both");
        CHECK(row.at("support_dedup") == "7");
        CHECK(row.at("name").size() > 3);
    }
}

TEST_CASE("hicMatrixStructuralVariants reports q values and counts neighbouring junctions") {
    make_fixtures();
    const auto ev = svfixture::events();
    hicx::matrixsv::Options o = base_options(kDir + "/sv_events");
    o.detect = false;
    const std::int64_t pa = svfixture::pos_of(ev[0].a), pb = svfixture::pos_of(ev[0].b);
    o.junctions = write_text("sv_near.tsv", std::string(kJunctionHeader) +
        junction_line("chrA", pa, 'L', "chrB", pb, 'R', "first", 9) +
        junction_line("chrA", pa - 150, 'L', "chrB", pb + 40, 'R', "second", 9) +
        junction_line("chrA", svfixture::pos_of(ev[3].a), 'L', "chrA", svfixture::pos_of(ev[3].b), 'R', "alone", 9));
    const Table t = parse(hicx::matrixsv::run(o).tsv);
    const auto rows = by_type(t);
    CHECK(rows.at("first").at("nearby_junctions") == "1");
    CHECK(rows.at("second").at("nearby_junctions") == "1");
    CHECK(rows.at("alone").at("nearby_junctions") == "0");
    for (const char* name : {"first", "alone"}) {
        // strtod: the p-value of a strong cis event is a denormal that std::stod rejects
        const double q = std::strtod(rows.at(name).at("q_50000").c_str(), nullptr);
        const double p = std::strtod(rows.at(name).at("p_50000").c_str(), nullptr);
        CHECK(q <= 0.05);
        CHECK(p <= q);
        CHECK(rows.at(name).at("status_50000") == "supported");
    }
}

TEST_CASE("hicMatrixStructuralVariants does not call an isolated hot pixel or a narrow stripe") {
    make_fixtures();
    const hicx::matrixsv::Options o = base_options(kDir + "/sv_artefacts");
    const Table t = parse(hicx::matrixsv::run(o).tsv);
    MESSAGE("calls in the matrix with a hot pixel and a stripe: " << t.rows.size());
    CHECK(t.rows.size() == 0);
}

TEST_CASE("hicMatrixStructuralVariants ranks the matrix_only rows by score in a separate output") {
    make_fixtures();
    const hicx::matrixsv::Result r = hicx::matrixsv::run(base_options(kDir + "/sv_events"));
    const Table main = parse(r.tsv);
    const Table ranked = parse(r.ranked);
    REQUIRE(ranked.rows.size() == 6);
    REQUIRE(main.rows.size() == 6);
    double previous = 1e9;
    for (const auto& row : ranked.rows) {
        const double score = std::stod(row.at("score"));
        CHECK(score <= previous);
        previous = score;
        CHECK(std::stod(row.at("spread_50000")) >= 0.5);
        CHECK(std::stod(row.at("ratio_50000")) >= 1.5);
    }
    // the main file stays in coordinate order
    CHECK(main.rows.front().at("chrom1") == "chrA");
    // same ids in both files
    std::set<std::string> a, b;
    for (const auto& row : main.rows) a.insert(row.at("id"));
    for (const auto& row : ranked.rows) b.insert(row.at("id"));
    CHECK(a == b);
}

TEST_CASE("hicMatrixStructuralVariants leaves the corner pixels out of the evidence of a junction") {
    make_fixtures();
    // a junction exactly on the isolated hot pixel (chrA bin 100, chrC bin 400): only its own corner is hot
    hicx::matrixsv::Options o = base_options(kDir + "/sv_artefacts");
    o.detect = false;
    o.junctions = write_text("sv_hot.tsv", std::string(kJunctionHeader) +
        junction_line("chrA", 100 * svfixture::kFine + 25000, 'L', "chrC", 400 * svfixture::kFine + 25000, 'R', "hot_pixel", 9));
    Table t = parse(hicx::matrixsv::run(o).tsv);
    REQUIRE(t.rows.size() == 1);
    CHECK(t.rows[0].at("status_50000") != "supported");
    // with the corner kept (--excludeCornerBp 0) the hot pixel dominates the quadrant
    o.exclude_corner_bp = 0;
    t = parse(hicx::matrixsv::run(o).tsv);
    CHECK(std::stod(t.rows[0].at("oe_pred_50000")) > 5.0);
}

TEST_CASE("hicMatrixStructuralVariants flags events of the panel of normals and never supports them") {
    make_fixtures();
    const auto ev = svfixture::events();
    hicx::matrixsv::Options o = base_options(kDir + "/sv_events");
    // a BEDPE with the recip1 breakends (a 1 bp interval each) and an unrelated entry
    const std::int64_t pa = svfixture::pos_of(ev[0].a), pb = svfixture::pos_of(ev[0].b);
    o.exclude_junctions = write_text("sv_blacklist.bedpe",
        "chrA\t" + std::to_string(pa) + "\t" + std::to_string(pa + 1) + "\tchrB\t" + std::to_string(pb) + "\t" + std::to_string(pb + 1) +
        "\tnormal1\t1\t.\t.\nchrA\t1000000\t1000001\tchrC\t1000000\t1000001\tother\t1\t.\t.\n");
    o.junctions = write_text("sv_junctions.tsv", junction_text());
    const Table t = parse(hicx::matrixsv::run(o).tsv);
    std::size_t flagged = 0, matrix_only = 0;
    for (const auto& row : t.rows) {
        if (row.at("artefact_blacklist") == "yes") {
            ++flagged;
            CHECK(row.at("status_50000") == "blacklisted");
            CHECK(row.at("layer") == "read_only");
        }
        if (row.at("layer") == "matrix_only") ++matrix_only;
    }
    // recip1, its weak duplicate and recip2, whose breakends lie 1 bp away (inside the match tolerance)
    CHECK(flagged == 3);
    CHECK(matrix_only == 0);
    // without the junction table the detected recip1 candidate is dropped
    o.junctions.clear();
    const Table d = parse(hicx::matrixsv::run(o).tsv);
    CHECK(d.rows.size() == 4);  // both reciprocal candidates are dropped
}

TEST_CASE("hicMatrixStructuralVariants gives two primary calls for an inserted segment") {
    make_fixtures();
    hicx::matrixsv::Options o = base_options(kDir + "/sv_insertion");
    const hicx::matrixsv::Result r = hicx::matrixsv::run(o);
    const Table t = parse(r.tsv);
    MESSAGE("insertion, defaults: matrix_only " << r.matrix_only << ", secondary " << r.matrix_secondary);
    REQUIRE(r.matrix_only == 2);
    CHECK(t.rows.size() == 2);
    CHECK(t.rows[0].at("pos1") == "29999999");
    CHECK(t.rows[0].at("side1") == "L");
    CHECK(t.rows[1].at("pos1") == "30000000");
    CHECK(t.rows[1].at("side1") == "R");

    // with looser thresholds weaker corners appear inside the derivative blocks; they are secondary to the two
    o.min_ratio = 1.1;
    o.min_spread = 0.2;
    o.min_obs_exp = 1.5;
    o.detect_fdr = 0.2;
    const hicx::matrixsv::Result loose = hicx::matrixsv::run(o);
    const Table lt = parse(loose.tsv);
    MESSAGE("insertion, loose thresholds: matrix_only " << loose.matrix_only << ", secondary " << loose.matrix_secondary);
    CHECK(loose.matrix_only == 2);
    CHECK(loose.matrix_secondary >= 1);
    std::map<std::string, std::string> layer_of;
    for (const auto& row : lt.rows) layer_of[row.at("id")] = row.at("layer");
    for (const auto& row : lt.rows) {
        if (row.at("layer") == "matrix_secondary") {
            REQUIRE(layer_of.count(row.at("secondary_of")) == 1);
            CHECK(layer_of.at(row.at("secondary_of")) == "matrix_only");
        } else {
            CHECK(row.at("secondary_of") == "NA");
        }
    }
    // switched off, the same corners are matrix_only
    o.secondary_window = 0;
    const hicx::matrixsv::Result off = hicx::matrixsv::run(o);
    CHECK(off.matrix_only == 2 + loose.matrix_secondary);
    CHECK(off.matrix_secondary == 0);
}

TEST_CASE("hicMatrixStructuralVariants does not call a block of telomere contacts") {
    make_fixtures();
    hicx::matrixsv::Options o = base_options(kDir + "/sv_telomere");
    const hicx::matrixsv::Result r = hicx::matrixsv::run(o);
    MESSAGE("telomere block: matrix_only " << r.matrix_only << ", subtelomeric " << r.matrix_subtelomeric);
    CHECK(r.matrix_only == 0);
    REQUIRE(r.matrix_subtelomeric >= 1);
    for (const auto& row : parse(r.tsv).rows) {
        CHECK(row.at("layer") == "matrix_subtelomeric");
        CHECK(std::stoll(row.at("end_distance")) <= 2000000);
    }
    // without the end distance rule the block would be called
    o.min_end_distance = 0;
    const hicx::matrixsv::Result off = hicx::matrixsv::run(o);
    CHECK(off.matrix_only >= 1);
}

// ---------------------------------------------------------------------------------------------
// Copy-number layer

TEST_CASE("the coverage segmentation finds a loss, a gain and a gained chromosome") {
    // chrom 1: 400 bins, loss (one copy of two) in bins 100 to 159, gain (three copies) in bins 250 to 329, bins 200 to 203 masked;
    // chrom 2: 200 bins, all gained
    std::mt19937_64 rng(5);
    auto noise = [](std::mt19937_64& r) { return hicx_test::normal(r, 0.0, 0.1); };
    std::vector<double> cov;
    for (int b = 0; b < 400; ++b) {
        double level = 0.0;
        if (b >= 100 && b < 160) level = -1.0;
        if (b >= 250 && b < 330) level = std::log2(1.5);
        cov.push_back(b >= 200 && b < 204 ? 0.0 : 1000.0 * std::exp2(level + noise(rng)));
    }
    for (int b = 0; b < 200; ++b) cov.push_back(1000.0 * std::exp2(std::log2(1.5) + noise(rng)));
    const std::vector<std::string> names = {"c1", "c2"};
    const std::vector<std::int64_t> lengths = {400 * 50000, 200 * 50000};
    const std::vector<std::int64_t> first = {0, 400, 600};
    const hicx::matrixcnv::Options options;
    const hicx::matrixcnv::Profile p = hicx::matrixcnv::segment_coverage(cov, names, lengths, first, 50000, options, 1);
    REQUIRE(p.segments[0].size() == 5);
    const std::int64_t expected_edges[] = {100, 160, 250, 330};
    const double expected_level[] = {0.0, -1.0, 0.0, std::log2(1.5), 0.0};
    for (std::size_t k = 0; k < 5; ++k) {
        CHECK(std::fabs(p.segments[0][k].log2 - expected_level[k]) < 0.1);
        if (k > 0) CHECK(std::llabs(p.segments[0][k].first_bin - expected_edges[k - 1]) <= 1);
    }
    // the gained chromosome is one segment, 0.585 above the baseline of the genome
    REQUIRE(p.segments[1].size() == 1);
    CHECK(std::fabs(p.segments[1][0].log2 - std::log2(1.5)) < 0.1);
    CHECK(p.segments[0].front().first_bin == 0);
    CHECK(p.segments[0].back().end_bin == 400);
    // the same for any number of threads
    CHECK(hicx::matrixcnv::to_bedgraph(p) == hicx::matrixcnv::to_bedgraph(hicx::matrixcnv::segment_coverage(cov, names, lengths, first, 50000, options, 8)));
    const std::string bedgraph = hicx::matrixcnv::to_bedgraph(p);
    CHECK(bedgraph.find("c1\t5000000\t8000000\t") != std::string::npos);
}

TEST_CASE("hicMatrixStructuralVariants reports the copy-number segments and the steps at the breakends") {
    svfixture::write_pair(kDir + "/sv_cnv", true, 31, false, 3);
    hicx::matrixsv::Options o = base_options(kDir + "/sv_cnv");
    const hicx::matrixsv::Result r = hicx::matrixsv::run(o);
    // chrA 28 to 33 Mb: one copy of two; chrC 20 to 25 Mb: four copies of two
    const auto ratio_of = [&](const std::string& chrom, std::int64_t pos) {
        std::istringstream in(r.copy_ratio);
        std::string line;
        while (std::getline(in, line)) {
            std::istringstream ls(line);
            std::string c;
            std::int64_t a = 0, b = 0;
            double v = 0;
            if (ls >> c >> a >> b >> v && c == chrom && pos >= a && pos < b) return v;
        }
        return -1.0;
    };
    CHECK(std::fabs(ratio_of("chrA", 30500000) - 0.5) < 0.12);
    CHECK(ratio_of("chrC", 22500000) > 1.4);
    CHECK(ratio_of("chrC", 22500000) < 2.2);
    CHECK(std::fabs(ratio_of("chrA", 10000000) - 1.0) < 0.15);
    // the deletion del5Mb: the sequence kept on both breakends has twice the coverage of the sequence it removes
    const Table t = parse(r.tsv);
    bool seen = false;
    for (const auto& row : t.rows) {
        if (row.at("chrom1") == "chrA" && row.at("chrom2") == "chrA" && row.at("side1") == "L" && row.at("side2") == "R" &&
            std::llabs(std::stoll(row.at("pos1")) - 27999999) <= 100000 && std::llabs(std::stoll(row.at("pos2")) - 33000000) <= 100000) {
            seen = true;
            CHECK(std::fabs(std::stod(row.at("cn_step1")) - 1.0) < 0.3);
            CHECK(std::fabs(std::stod(row.at("cn_step2")) - 1.0) < 0.3);
            CHECK(row.at("discovery_resolution") != "NA");
        }
    }
    CHECK(seen);
    // switched off: no segments and NA steps
    o.cnv = false;
    const hicx::matrixsv::Result off = hicx::matrixsv::run(o);
    CHECK(off.copy_ratio.empty());
}

// ---------------------------------------------------------------------------------------------
// Search modes and resources (docs/sv_resources_spec.md, section 6).

namespace {

// The table without one column (found in the header line).
std::string without_column(const std::string& tsv, const std::string& column) {
    std::istringstream in(tsv);
    std::string line, out;
    std::size_t drop = static_cast<std::size_t>(-1);
    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '#') {
            out += line + "\n";
            continue;
        }
        std::vector<std::string> f;
        std::istringstream ls(line);
        std::string cell;
        while (std::getline(ls, cell, '\t')) f.push_back(cell);
        if (drop == static_cast<std::size_t>(-1)) {
            for (std::size_t k = 0; k < f.size(); ++k) {
                if (f[k] == column) drop = k;
            }
        }
        std::string joined;
        for (std::size_t k = 0; k < f.size(); ++k) {
            if (k != drop) joined += (joined.empty() ? "" : "\t") + f[k];
        }
        out += joined + "\n";
    }
    return out;
}

bool has_column(const Table& t, const std::string& name) {
    return std::find(t.header.begin(), t.header.end(), name) != t.header.end();
}

std::string body(const std::string& tsv) {
    std::istringstream in(tsv);
    std::string line, out;
    while (std::getline(in, line)) {
        if (line.empty() || line[0] != '#') out += line + "\n";
    }
    return out;
}

std::string breakends(const std::map<std::string, std::string>& r) {
    return r.at("chrom1") + ":" + r.at("pos1") + ":" + r.at("side1") + "-" + r.at("chrom2") + ":" + r.at("pos2") + ":" + r.at("side2");
}

// recip1 and recip2 have their chrA breakends at 10.25 Mb: an interval around it
std::string interval_bed(const std::string& name) { return write_text(name, "chrA\t10000000\t10500000\n"); }

hicx::matrixsv::Options resource_options(const std::string& prefix) {
    hicx::matrixsv::Options o = base_options(prefix);
    o.cnv = false;
    return o;
}

}  // namespace

TEST_CASE("hicMatrixStructuralVariants without resource options has no new column and no new comment") {
    make_fixtures();
    hicx::matrixsv::Options o = resource_options(kDir + "/sv_events");
    const hicx::matrixsv::Result r = hicx::matrixsv::run(o);
    const Table t = parse(r.tsv);
    for (const std::string& name : t.header) {
        CHECK(name != "in_region");
        CHECK(name != "in_problem_region");
    }
    CHECK(r.tsv.find("# regions:") == std::string::npos);
    CHECK_FALSE(r.has_regions);
    CHECK(r.messages.empty());
}

TEST_CASE("hicMatrixStructuralVariants restrict mode keeps the matrix-only candidates with a breakend in an interval") {
    make_fixtures();
    hicx::matrixsv::Options o = resource_options(kDir + "/sv_events");
    const Table all = parse(hicx::matrixsv::run(o).tsv);
    REQUIRE(all.rows.size() == 6);
    o.selection.region_files = {interval_bed("sv_region.bed")};
    const hicx::matrixsv::Result restricted = hicx::matrixsv::run(o);
    const Table t = parse(restricted.tsv);
    CHECK(has_column(t, "in_region"));
    CHECK_FALSE(has_column(t, "in_problem_region"));
    // the subset of the unrestricted rows with a chrA breakend in [10.0, 10.5) Mb
    std::set<std::string> expected;
    for (const auto& r : all.rows) {
        const auto in = [](const std::string& chrom, const std::string& pos) {
            return chrom == "chrA" && std::stoll(pos) >= 10000000 && std::stoll(pos) < 10500000;
        };
        if (in(r.at("chrom1"), r.at("pos1")) || in(r.at("chrom2"), r.at("pos2"))) expected.insert(breakends(r));
    }
    REQUIRE(expected.size() == 2);
    std::set<std::string> got;
    for (const auto& r : t.rows) {
        got.insert(breakends(r));
        CHECK(r.at("in_region") == "1");
    }
    CHECK(got == expected);
    CHECK(restricted.outside_regions >= 4);  // candidates before the final filters
    CHECK(restricted.tsv.find("# regions: mode=restrict intervals=1") != std::string::npos);
    // a BED file and the same intervals as a second file are the same set
    hicx::matrixsv::Options two = o;
    two.selection.region_files = {interval_bed("sv_region.bed"), interval_bed("sv_region2.bed")};
    CHECK(body(hicx::matrixsv::run(two).tsv) == body(restricted.tsv));
}

TEST_CASE("hicMatrixStructuralVariants relax mode changes no value and flags the events in an interval") {
    make_fixtures();
    hicx::matrixsv::Options o = resource_options(kDir + "/sv_events");
    o.junctions = write_text("sv_junctions.tsv", junction_text());
    const hicx::matrixsv::Result plain = hicx::matrixsv::run(o);
    o.selection.region_files = {interval_bed("sv_region.bed")};
    o.regions_mode = "relax";
    const hicx::matrixsv::Result relaxed = hicx::matrixsv::run(o);
    CHECK(body(without_column(relaxed.tsv, "in_region")) == body(plain.tsv));
    const Table t = parse(relaxed.tsv);
    std::size_t flagged = 0;
    for (const auto& r : t.rows) {
        const bool inside = (r.at("chrom1") == "chrA" && std::stoll(r.at("pos1")) >= 10000000 && std::stoll(r.at("pos1")) < 10500000) ||
                            (r.at("chrom2") == "chrA" && std::stoll(r.at("pos2")) >= 10000000 && std::stoll(r.at("pos2")) < 10500000);
        CHECK(r.at("in_region") == (inside ? "1" : "0"));
        flagged += inside ? 1 : 0;
    }
    CHECK(flagged >= 2);
    CHECK(relaxed.outside_regions == 0);
}

TEST_CASE("hicMatrixStructuralVariants restrict mode scores only the read junctions with a breakend in an interval") {
    make_fixtures();
    const auto ev = svfixture::events();
    const std::string head = std::string(kJunctionHeader);
    std::string text = head;
    text += junction_line("chrA", svfixture::pos_of(ev[0].a), 'L', "chrB", svfixture::pos_of(ev[0].b), 'R', "in_region", 5);
    text += junction_line("chrA", svfixture::pos_of(ev[3].a), 'L', "chrA", svfixture::pos_of(ev[3].b), 'R', "outside", 5);
    // the weak junction of recip2: support 2
    text += junction_line("chrA", svfixture::pos_of(ev[1].a), 'R', "chrB", svfixture::pos_of(ev[1].b), 'L', "weak_in_region", 2);
    hicx::matrixsv::Options o = resource_options(kDir + "/sv_events");
    o.detect = false;
    o.min_support = 3;
    o.junctions = write_text("sv_resj.tsv", text);
    CHECK(hicx::matrixsv::run(o).read_junctions == 3);
    const hicx::matrixsv::Result unrestricted = hicx::matrixsv::run(o);
    CHECK(unrestricted.skipped_junctions == 1);
    CHECK(parse(unrestricted.tsv).rows.size() == 2);

    o.selection.region_files = {interval_bed("sv_region.bed")};
    const hicx::matrixsv::Result restricted = hicx::matrixsv::run(o);
    const Table t = parse(restricted.tsv);
    REQUIRE(t.rows.size() == 1);
    CHECK(t.rows[0].at("type") == "in_region");
    CHECK(restricted.skipped_junctions == 2);
    CHECK(restricted.outside_regions == 1);

    // --regionMinSupport lets the weak junction of the interval in, and only that one
    o.region_min_support = 2;
    const Table lowered = parse(hicx::matrixsv::run(o).tsv);
    REQUIRE(lowered.rows.size() == 2);
    std::set<std::string> types;
    for (const auto& r : lowered.rows) types.insert(r.at("type"));
    CHECK(types == std::set<std::string>{"in_region", "weak_in_region"});
    // in relax mode the junction outside is scored too
    o.regions_mode = "relax";
    CHECK(parse(hicx::matrixsv::run(o).tsv).rows.size() == 3);
}

TEST_CASE("hicMatrixStructuralVariants problem regions act as the panel of normals, add or replace it") {
    make_fixtures();
    const auto ev = svfixture::events();
    hicx::matrixsv::Options o = resource_options(kDir + "/sv_events");
    o.junctions = write_text("sv_junctions.tsv", junction_text());
    const Table plain = parse(hicx::matrixsv::run(o).tsv);
    // the problem region lies on the chrC breakend of the inversions
    o.selection.problem_files = {write_text("sv_problem.bed", "chrC\t7400000\t7600000\n")};
    const hicx::matrixsv::Result marked = hicx::matrixsv::run(o);
    const Table t = parse(marked.tsv);
    CHECK(has_column(t, "in_problem_region"));
    CHECK(marked.in_problem > 0);
    std::size_t problems = 0;
    for (const auto& r : t.rows) {
        if (r.at("in_problem_region") == "1") {
            ++problems;
            CHECK(r.at("artefact_blacklist") == "yes");
            CHECK(r.at("status_50000") == "blacklisted");
        } else {
            CHECK(r.at("artefact_blacklist") == "no");
        }
    }
    CHECK(problems == marked.in_problem);
    // a table without intervals has no in_region column
    for (const std::string& name : t.header) CHECK(name != "in_region");
    // dropping removes the rows
    o.drop_problem_regions = true;
    const Table dropped = parse(hicx::matrixsv::run(o).tsv);
    CHECK(dropped.rows.size() == t.rows.size() - problems);
    for (const auto& r : dropped.rows) CHECK(r.at("in_problem_region") == "0");
    o.drop_problem_regions = false;

    // an exclusion BEDPE on recip1; add: both act, replace: only the problem regions
    const std::int64_t pa = svfixture::pos_of(ev[0].a), pb = svfixture::pos_of(ev[0].b);
    o.exclude_junctions = write_text("sv_blacklist.bedpe",
        "chrA\t" + std::to_string(pa) + "\t" + std::to_string(pa + 1) + "\tchrB\t" + std::to_string(pb) + "\t" + std::to_string(pb + 1) + "\tn\t1\t.\t.\n");
    const auto flagged = [](const Table& table) {
        std::size_t n = 0;
        for (const auto& r : table.rows) n += r.at("artefact_blacklist") == "yes" ? 1 : 0;
        return n;
    };
    const std::size_t only_exclusion = [&] {
        hicx::matrixsv::Options p = o;
        p.selection.problem_files.clear();
        return flagged(parse(hicx::matrixsv::run(p).tsv));
    }();
    CHECK(only_exclusion > 0);
    const std::size_t added = flagged(parse(hicx::matrixsv::run(o).tsv));
    CHECK(added >= std::max(only_exclusion, problems));
    CHECK(added <= only_exclusion + problems);
    o.problem_mode = "replace";
    CHECK(flagged(parse(hicx::matrixsv::run(o).tsv)) == problems);
    CHECK(plain.rows.size() >= t.rows.size());
}

TEST_CASE("hicMatrixStructuralVariants with resources gives the same output for any number of threads") {
    make_fixtures();
    hicx::matrixsv::Options o = resource_options(kDir + "/sv_events");
    o.junctions = write_text("sv_junctions.tsv", junction_text());
    o.selection.region_files = {interval_bed("sv_region.bed")};
    o.selection.problem_files = {write_text("sv_problem.bed", "chrC\t7400000\t7600000\n")};
    o.threads = 1;
    const hicx::matrixsv::Result one = hicx::matrixsv::run(o);
    o.threads = 7;
    const hicx::matrixsv::Result seven = hicx::matrixsv::run(o);
    CHECK(one.tsv == seven.tsv);
    CHECK(one.bedpe == seven.bedpe);
}

TEST_CASE("hicMatrixStructuralVariants resource names come from a manifest, wrong files fail") {
    make_fixtures();
    namespace fs = std::filesystem;
    const std::string dir = kDir + "/sv_resdir";
    fs::remove_all(dir);
    fs::create_directories(dir + "/hg19");
    std::ofstream(dir + "/hg19/hot.bed") << "chrA\t10000000\t10500000\n";
    std::ofstream(dir + "/hg19/bad.bed") << "chrC\t7400000\t7600000\n";
    const auto row = [&](const std::string& name, const std::string& role) {
        return name + "\thg19\tregions\t" + role + "\t-\thg19/" + name + ".bed\ttest\t-\tCC0\tsha256:" +
               hicx::sv::sha256_file_hex(dir + "/hg19/" + name + ".bed") + "\n";
    };
    std::ofstream(dir + "/manifest.tsv") << "name\tbuild\ttype\tclass\tspecies\tfile\tsource\taccession\tlicence\tchecksum\n"
                                         << row("hot", "-") << row("bad", "problem");
    hicx::matrixsv::Options o = resource_options(kDir + "/sv_events");
    o.selection.resource_dir = dir;
    o.selection.resources = {"hg19:hot"};
    const hicx::matrixsv::Result by_name = hicx::matrixsv::run(o);
    hicx::matrixsv::Options file = resource_options(kDir + "/sv_events");
    file.selection.region_files = {dir + "/hg19/hot.bed"};
    CHECK(body(by_name.tsv) == body(hicx::matrixsv::run(file).tsv));
    CHECK_FALSE(by_name.messages.empty());
    // a resource of the role problem is a problem region
    o.selection.resources = {"hg19:hot,bad"};
    const hicx::matrixsv::Result both = hicx::matrixsv::run(o);
    CHECK(both.has_regions);
    CHECK(both.has_problem);
    // unknown name, wrong naming, missing intervals for --regionMinSupport, drop without problem regions
    o.selection.resources = {"hg19:nothing"};
    CHECK_THROWS_WITH_AS(hicx::matrixsv::run(o), doctest::Contains("available"), std::runtime_error);
    o.selection.resources.clear();
    o.selection.region_files = {write_text("sv_naming.bed", "1\t100\t200\n")};
    CHECK_THROWS_WITH_AS(hicx::matrixsv::run(o), doctest::Contains("wrong chromosome naming"), std::runtime_error);
    o.selection.region_files.clear();
    o.region_min_support = 2;
    CHECK_THROWS_WITH_AS(hicx::matrixsv::run(o), doctest::Contains("needs intervals"), std::runtime_error);
    o.region_min_support = 0;
    o.drop_problem_regions = true;
    CHECK_THROWS_WITH_AS(hicx::matrixsv::run(o), doctest::Contains("needs problem regions"), std::runtime_error);
}
