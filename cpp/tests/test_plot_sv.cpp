// hicPlotStructuralVariants: the matrix layer's rectangle read and an end to end run of the
// tool on a synthetic mcool with weights (power law decay, an inserted
// translocation and two deletions), a hand written table of hicMatrixStructuralVariants and a
// small variant table with an ITD.

#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include <doctest/doctest.h>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <limits>
#include <map>
#include <regex>
#include <sstream>
#include <string>
#include <vector>

#include "hicx/cool_adapter.hpp"
#include "hicx/matrix_data.hpp"
#include "hicx/sparse_matrix.hpp"
#include "hicx/sv/resources.hpp"

namespace fs = std::filesystem;

namespace {

const std::vector<std::pair<std::string, std::int64_t>> kChroms = {
    {"chr1", 6000000}, {"chr2", 5000000}, {"chr3", 4000000}};
const std::vector<std::int64_t> kResolutions = {5000, 25000, 100000};

struct Genome {
    std::vector<std::int64_t> first;  // first bin of every chromosome
    std::vector<std::int64_t> bins;
    std::int64_t total = 0;
};

Genome genome_at(std::int64_t r) {
    Genome g;
    for (const auto& [name, length] : kChroms) {
        g.first.push_back(g.total);
        g.bins.push_back((length + r - 1) / r);
        g.total += g.bins.back();
    }
    return g;
}

int chrom_of(const Genome& g, std::int64_t bin) {
    for (std::size_t c = kChroms.size(); c-- > 0;) {
        if (bin >= g.first[c]) return static_cast<int>(c);
    }
    return 0;
}

// The weight column: bins 30 to 32 of chr1 at 100 kb (3.0 to 3.2 Mb) are
// masked (weight 0), every other bin has a deterministic weight.
bool masked(std::int64_t r, int chrom, std::int64_t rel) {
    return chrom == 0 && rel * r >= 4800000 && rel * r < 4900000;
}

double weight_of(std::int64_t bin) { return 0.7 + 0.6 * static_cast<double>((bin * 7919) % 101) / 100.0; }

// The balanced value of the pair of bins (a <= b, global ids).
double balanced(std::int64_t r, const Genome& g, std::int64_t a, std::int64_t b) {
    const int ca = chrom_of(g, a), cb = chrom_of(g, b);
    const std::int64_t ra = a - g.first[static_cast<std::size_t>(ca)];
    const std::int64_t rb = b - g.first[static_cast<std::size_t>(cb)];
    const double scale = static_cast<double>(r) / 1e5;
    const auto pos = [&](std::int64_t rel) { return static_cast<double>(rel) * static_cast<double>(r); };
    if (ca == cb) {
        double d = pos(rb) - pos(ra);
        // chr1: deletion of 3 Mb between 1.5 and 4.5 Mb; chr3: deletion of
        // 300 kb between 1.0 and 1.3 Mb.
        if (ca == 0 && pos(ra) <= 1500000 && pos(rb) >= 4500000) d -= 3000000;
        if (ca == 2 && pos(ra) <= 1000000 && pos(rb) >= 1300000) d -= 300000;
        return 1e-2 * scale / (1.0 + d / 1e5);
    }
    double value = 2e-3 * scale;
    // translocation chr1 (L, rows) to chr2 (R, columns) at 3.0 Mb and 2.0 Mb
    if (ca == 0 && cb == 1 && pos(ra) <= 3000000 && pos(rb) >= 2000000) {
        value += 0.2 * scale * std::exp(-((3000000 - pos(ra)) + (pos(rb) - 2000000)) / 300000.0);
    }
    // chr2 (R, rows) to chr3 (L, columns) at 3.5 Mb and 1.0 Mb
    if (ca == 1 && cb == 2 && pos(ra) >= 3500000 && pos(rb) <= 1000000) {
        value += 0.2 * scale * std::exp(-((pos(ra) - 3500000) + (1000000 - pos(rb))) / 300000.0);
    }
    return value;
}

void write_mcool(const std::string& path) {
    bool first = true;
    for (const std::int64_t r : kResolutions) {
        const Genome g = genome_at(r);
        hicx::MatrixData data;
        std::vector<std::int32_t> rows, cols;
        std::vector<double> values;
        std::vector<double> factors(static_cast<std::size_t>(g.total));
        for (std::int64_t i = 0; i < g.total; ++i) {
            const int c = chrom_of(g, i);
            const bool bad = masked(r, c, i - g.first[static_cast<std::size_t>(c)]);
            factors[static_cast<std::size_t>(i)] = bad ? std::numeric_limits<double>::quiet_NaN() : 1.0 / weight_of(i);
            const auto& [name, length] = kChroms[static_cast<std::size_t>(c)];
            const std::int64_t rel = i - g.first[static_cast<std::size_t>(c)];
            data.cut_intervals.push_back(
                hicx::CutInterval{name, rel * r, std::min<std::int64_t>((rel + 1) * r, length), 1.0, ""});
        }
        for (std::int64_t i = 0; i < g.total; ++i) {
            if (std::isnan(factors[static_cast<std::size_t>(i)])) continue;
            for (std::int64_t j = i; j < g.total; ++j) {
                if (std::isnan(factors[static_cast<std::size_t>(j)])) continue;
                if (chrom_of(g, i) == chrom_of(g, j) && (j - i) * r > 2000000 && r == 5000) continue;
                rows.push_back(static_cast<std::int32_t>(i));
                cols.push_back(static_cast<std::int32_t>(j));
                values.push_back(balanced(r, g, i, j));
            }
        }
        data.matrix = hicx::CsrMatrix::from_coo(g.total, g.total, rows, cols, std::move(values), "float64");
        data.correction_factors = factors;
        hicx::CoolSaveOptions options;
        options.correction_operator = '/';
        options.append = !first;
        hicx::write_cool(path + "::/resolutions/" + std::to_string(r), data, options);
        first = false;
    }
}

std::string work_dir() {
    const fs::path dir = fs::path(HICX_TEST_OUTPUT_DIR) / "plot_sv_test";
    fs::create_directories(dir);
    return dir.string();
}

std::string slurp(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    std::stringstream buffer;
    buffer << in.rdbuf();
    return buffer.str();
}

std::vector<std::vector<std::string>> read_tsv(const std::string& path) {
    std::ifstream in(path);
    std::string line;
    std::vector<std::vector<std::string>> rows;
    while (std::getline(in, line)) {
        std::vector<std::string> fields;
        std::stringstream stream(line);
        std::string field;
        while (std::getline(stream, field, '\t')) fields.push_back(field);
        rows.push_back(fields);
    }
    return rows;
}

const std::string kSvHeader =
    "id\tchrom1\tpos1\tside1\tchrom2\tpos2\tside2\ttype\tsize\tsupport_dedup\tpartners1\tpartners2\tlayer\t"
    "position_precision\toe_pred_25000\toe_adj_max_25000\toe_opp_25000\tz_25000\trho_25000\tstatus_25000\t"
    "oe_pred_100000\toe_adj_max_100000\toe_opp_100000\tz_100000\trho_100000\tstatus_100000\t"
    "nearest_read_junction\tcomment\tconfidence\n";

void write_tables(const std::string& dir) {
    std::ofstream sv(dir + "/svs.tsv");
    sv << "# hicMatrixStructuralVariants test table\n" << kSvHeader;
    const std::string stats = "4.1\t1.0\t0.9\t22.5\t-0.4\tsupported\t3.2\t1.1\t1.0\t12.0\t-0.3\tsupported\t";
    const std::string none = "NA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\t";
    sv << "t_long_name_ins_11_9\tchr1\t3000000\tL\tchr2\t2000000\tR\tinterchromosomal\tNA\t40\t5\t7\tboth\tbp\t"
       << stats << "NA\tx\thigh\n";
    sv << "m_only\tchr2\t3500000\tR\tchr3\t1000000\tL\tinterchromosomal\tNA\tNA\tNA\tNA\tmatrix_only\t100000\t"
       << stats << "NA\tchr2:3500100:R-chr3:999900:L:2\t.\n";
    sv << "del3M\tchr1\t1500000\tL\tchr1\t4500000\tR\tdeletion-like\t3000000\t25\t3\t3\tboth\tbp\t" << stats
       << "NA\ty\thigh\n";
    sv << "del300k\tchr3\t1000000\tL\tchr3\t1300000\tR\tdeletion-like\t300000\t12\t2\t2\tread_only\tbp\t" << none
       << "NA\tz\thigh\n";
    sv << "del500bp\tchr3\t3000000\tL\tchr3\t3000500\tR\tdeletion-like\t500\t14\t1\t1\tread_only\tbp\t" << none
       << "NA\tw\tlow\n";
    sv << "elsewhere\tchrZ\t100\tL\tchr1\t200\tR\tinterchromosomal\tNA\t9\t1\t1\tread_only\tbp\t" << none
       << "NA\tv\thigh\n";
    sv << "excl\tchr2\t4000000\tL\tchr3\t3500000\tR\tinterchromosomal\tNA\t30\t1\t1\tread_only\tbp\t" << none
       << "NA\tu\thigh\n";
    sv << "manypartners\tchr1\t5000000\tL\tchr3\t3900000\tR\tinterchromosomal\tNA\t30\t9\t9\tread_only\tbp\t"
       << none << "NA\tt\thigh\n";
    std::ofstream bed(dir + "/exclude.bed");
    bed << "chr2\t3999000\t4001000\n";
    std::ofstream small(dir + "/small.tsv");
    small << "chrom\tpos\ttype\tlength\tsupport\taf\tnote\n";
    small << "chr2\t1000261\tITD\t21\t81\t0.51\tn\n";
    small << "chr2\t2000100\tDUP\t15\t20\t0.30\tn\n";
    small << "chr2\t2500100\tINS\t5\t3\t0.10\tn\n";
    small << "chr2\t2200100\tDUP\t4\t90\t0.00\tn\n";
    small << "chr2\t2300100\tINS\t6\t60\t0.50\tn\n";
    std::ofstream bed2(dir + "/exclude2.bed");
    bed2 << "chr3\t3899000\t3901000\n";
}

int run_tool(const std::string& dir, const std::string& out, int threads, const std::string& extra = "") {
    const std::string python = std::getenv("HICX_PLOT_PYTHON") ? std::getenv("HICX_PLOT_PYTHON") : "python3";
    const std::string command = "HICX_PLOT_PYTHON='" + python + "' '" HICX_PLOT_SV_EXE "' --matrix " + dir +
                                "/syn.mcool --svs " + dir + "/svs.tsv --smallVariants " + dir +
                                "/small.tsv --excludeRegions " + dir + "/exclude.bed " + dir + "/exclude2.bed --outFolder " + out + " --sampleName synthetic --threads " +
                                std::to_string(threads) + " --dpi 80 " + extra + " > " + out + ".log 2>&1";
    return std::system(command.c_str());
}

}  // namespace

TEST_CASE("read_cool_block assembles both triangles and masks bins") {
    const std::string dir = work_dir();
    const std::string path = dir + "/syn.mcool";
    fs::remove(path);
    write_mcool(path);
    const std::int64_t r = 100000;
    const Genome g = genome_at(r);
    const hicx::CoolFile cool(path + "::/resolutions/100000");
    // A rectangle that crosses the diagonal of chr1 and reaches the masked bins.
    const std::int64_t r0 = 40, r1 = 55, c0 = 30, c1 = 50;
    const std::vector<double> block = hicx::read_cool_block(cool, r0, r1, c0, c1);
    REQUIRE(block.size() == static_cast<std::size_t>((r1 - r0) * (c1 - c0)));
    int checked = 0, masked_seen = 0;
    for (std::int64_t i = r0; i < r1; ++i) {
        for (std::int64_t j = c0; j < c1; ++j) {
            const double v = block[static_cast<std::size_t>((i - r0) * (c1 - c0) + (j - c0))];
            if (masked(r, 0, i) || masked(r, 0, j)) {
                CHECK(std::isnan(v));
                ++masked_seen;
            } else {
                CHECK(v == doctest::Approx(balanced(r, g, std::min(i, j), std::max(i, j))).epsilon(1e-9));
                ++checked;
            }
        }
    }
    CHECK(checked > 100);
    CHECK(masked_seen > 10);
    // The transposed rectangle is the transpose.
    const std::vector<double> transposed = hicx::read_cool_block(cool, c0, c1, r0, r1);
    for (std::int64_t i = r0; i < r1; ++i) {
        for (std::int64_t j = c0; j < c1; ++j) {
            const double a = block[static_cast<std::size_t>((i - r0) * (c1 - c0) + (j - c0))];
            const double b = transposed[static_cast<std::size_t>((j - c0) * (r1 - r0) + (i - r0))];
            CHECK((a == b || (std::isnan(a) && std::isnan(b))));
        }
    }
    // Between two chromosomes.
    const std::vector<double> trans = hicx::read_cool_block(cool, g.first[0] + 10, g.first[0] + 20,
                                                            g.first[1] + 5, g.first[1] + 15);
    CHECK(trans[0] == doctest::Approx(balanced(r, g, g.first[0] + 10, g.first[1] + 5)).epsilon(1e-9));
    CHECK_THROWS(static_cast<void>(hicx::read_cool_block(cool, 0, g.total + 1, 0, 1)));
}

TEST_CASE("hicPlotStructuralVariants draws the events of a synthetic matrix in the order of the report") {
    const std::string dir = work_dir();
    const std::string path = dir + "/syn.mcool";
    if (!fs::exists(path)) write_mcool(path);
    write_tables(dir);
    const std::string out1 = dir + "/out_t1", out4 = dir + "/out_t4";
    fs::remove_all(out1);
    fs::remove_all(out4);
    REQUIRE(run_tool(dir, out1, 1) == 0);
    REQUIRE(run_tool(dir, out4, 4) == 0);

    for (const char* name : {"genome_circos.pdf", "genome_matrix.pdf", "karyogram.pdf", "summary.pdf", "report.pdf",
                             "events.tsv", "events/t_long_name_ins_11_9.pdf", "events/m_only.pdf", "events/del3M.pdf",
                             "events/del300k.pdf", "events/del500bp.pdf"}) {
        CHECK_MESSAGE(fs::exists(out1 + "/" + name), name);
    }
    // The ITD gets a page; its file name comes from the generated id.
    const auto rows = read_tsv(out1 + "/events.tsv");
    // header, nine pages, three events without a page; the small variant below --smallMinSupport is not
    // read into the report
    REQUIRE(rows.size() == 13);
    const std::vector<std::string> expected = {"m_only", "t_long_name_ins_11_9", "del3M", "del300k"};
    for (std::size_t k = 0; k < expected.size(); ++k) {
        CHECK(rows[k + 1][0] == std::to_string(6 + k));
        CHECK(rows[k + 1][1] == expected[k]);
    }
    CHECK(rows[5][1] == "small_chr2_1000261");   // ITD-like, AF > 0
    CHECK(rows[5][0] == "10");
    CHECK(rows[6][1] == "small_chr2_2000100");   // DUP of 15 bp, AF > 0
    CHECK(rows[7][1] == "small_chr2_2300100");   // other variant with AF > 0
    CHECK(rows[8][1] == "small_chr2_2200100");   // AF = 0: last, low confidence
    CHECK(rows[8][16] == "low_confidence");
    CHECK(rows[9][1] == "del500bp");
    std::map<std::string, std::vector<std::string>> by_id;
    for (std::size_t k = 10; k < rows.size(); ++k) by_id[rows[k][1]] = rows[k];
    CHECK(by_id.at("elsewhere")[0] == "NA");
    CHECK(by_id.at("elsewhere")[14] == "chromosome_not_in_matrix");
    CHECK(by_id.at("excl")[14] == "excluded_region");
    CHECK(by_id.at("excl")[16] == "excluded_region");
    CHECK(by_id.at("excl")[15] == "no");
    CHECK(by_id.at("manypartners")[14] == "excluded_region");  // by the second BED file
    CHECK(by_id.at("manypartners")[16] == "excluded_region");
    CHECK(rows[1][15] == "yes");
    // --hideLowConfidence takes the read junction flagged 'low' out of the pages (only del500bp is)
    const std::string out_low = dir + "/out_low";
    fs::remove_all(out_low);
    REQUIRE(run_tool(dir, out_low, 2, "--hideLowConfidence") == 0);
    const auto rows_low = read_tsv(out_low + "/events.tsv");
    bool seen_low = false;
    for (const auto& row : rows_low) {
        if (row.size() > 14 && row[1] == "del500bp") {
            seen_low = true;
            CHECK(row[14] == "below_filter");
        }
    }
    CHECK(seen_low);
    fs::path itd_file;
    for (const auto& entry : fs::directory_iterator(out1 + "/events")) {
        if (entry.path().filename().string().rfind("small_", 0) == 0) itd_file = entry.path();
    }
    CHECK(!itd_file.empty());

    // The report has a title page, four genome pages and six event pages.
    const std::string report = slurp(out1 + "/report.pdf");
    int pages = 0;
    const std::regex page_pattern("/Type /Page[^s]");
    for (std::sregex_iterator it(report.begin(), report.end(), page_pattern), end; it != end; ++it) {
        ++pages;
    }
    CHECK(pages == 14);

    // A quota of one small variant page: the ITD keeps its page, the DUP loses it.
    const std::string out_q = dir + "/out_q";
    fs::remove_all(out_q);
    REQUIRE(run_tool(dir, out_q, 2, "--maxSmallEvents 1") == 0);
    std::map<std::string, std::vector<std::string>> quota;
    for (const auto& row : read_tsv(out_q + "/events.tsv")) quota[row[1]] = row;
    CHECK(quota.at("small_chr2_1000261")[0] == "10");
    CHECK(quota.at("small_chr2_2000100")[14] == "above_maxSmallEvents");

    // The output does not depend on the number of threads.
    CHECK(slurp(out1 + "/events.tsv") == slurp(out4 + "/events.tsv"));
    CHECK(slurp(out1 + "/report.pdf") == slurp(out4 + "/report.pdf"));
    for (const char* name : {"events.bedpe", "small_variants.tsv", "small_variants.vcf", "report.html"}) {
        CHECK_MESSAGE(slurp(out1 + "/" + name) == slurp(out4 + "/" + name), name);
        CHECK_MESSAGE(!slurp(out1 + "/" + name).empty(), name);
    }
    CHECK(slurp(out1 + "/events/del3M.pdf") == slurp(out4 + "/events/del3M.pdf"));
}

// Search modes and resources: names in --excludeRegions, intervals to draw, problem regions.
TEST_CASE("hicPlotStructuralVariants takes resource names, intervals and problem regions") {
    const std::string dir = work_dir();
    const std::string path = dir + "/syn.mcool";
    if (!fs::exists(path)) write_mcool(path);
    write_tables(dir);
    const std::string res = dir + "/resdir";
    fs::remove_all(res);
    fs::create_directories(res + "/hg19");
    fs::copy_file(dir + "/exclude.bed", res + "/hg19/excl_res.bed");
    fs::copy_file(dir + "/exclude2.bed", res + "/hg19/prob_res.bed");
    std::ofstream(res + "/hg19/hot.bed") << "chr1\t2900000\t3100000\n";
    {
        std::ofstream manifest(res + "/manifest.tsv");
        manifest << "name\tbuild\ttype\tclass\tspecies\tfile\tsource\taccession\tlicence\tchecksum\n";
        for (const auto& [name, role] : std::vector<std::pair<std::string, std::string>>{
                 {"excl_res", "-"}, {"prob_res", "problem"}, {"hot", "-"}}) {
            manifest << name << "\thg19\tregions\t" << role << "\t-\thg19/" << name << ".bed\ttest\t-\tCC0\tsha256:"
                     << hicx::sv::sha256_file_hex(res + "/hg19/" + name + ".bed") << "\n";
        }
    }
    const auto run = [&](const std::string& out, const std::string& options) {
        const std::string python = std::getenv("HICX_PLOT_PYTHON") ? std::getenv("HICX_PLOT_PYTHON") : "python3";
        fs::remove_all(out);
        const std::string command = "HICX_PLOT_PYTHON='" + python + "' '" HICX_PLOT_SV_EXE "' --matrix " + dir + "/syn.mcool --svs " +
                                    dir + "/svs.tsv --smallVariants " + dir + "/small.tsv --outFolder " + out +
                                    " --sampleName synthetic --threads 2 --dpi 80 " + options + " > " + out + ".log 2>&1";
        return std::system(command.c_str());
    };
    const auto statuses = [&](const std::string& out) {
        std::map<std::string, std::vector<std::string>> by_id;
        for (const auto& row : read_tsv(out + "/events.tsv")) by_id[row[0] == "page" ? "header" : row[1]] = row;
        return by_id;
    };
    // names instead of files: the same events.tsv and the same pages
    const std::string files = dir + "/rs_files", names = dir + "/rs_names";
    REQUIRE(run(files, "--excludeRegions " + dir + "/exclude.bed " + dir + "/exclude2.bed") == 0);
    REQUIRE(run(names, "--resourceDir " + res + " --excludeRegions hg19:excl_res hg19:prob_res") == 0);
    CHECK(slurp(files + "/events.tsv") == slurp(names + "/events.tsv"));
    // a name that is no resource and no file fails
    CHECK(run(dir + "/rs_bad", "--resourceDir " + res + " --excludeRegions hg19:nothing") != 0);
    CHECK(slurp(dir + "/rs_bad.log").find("available") != std::string::npos);
    // problem regions of --problemFile hide like excluded regions
    const std::string problem = dir + "/rs_problem";
    REQUIRE(run(problem, "--problemFile " + dir + "/exclude.bed") == 0);
    CHECK(statuses(problem).at("excl")[14] == "excluded_region");
    CHECK(statuses(problem).at("excl")[16] == "excluded_region");
    // a resource of the role problem in --resources does the same
    const std::string role = dir + "/rs_role";
    REQUIRE(run(role, "--resourceDir " + res + " --resources hg19:prob_res") == 0);
    CHECK(statuses(role).at("manypartners")[14] == "excluded_region");
    // intervals: restrict draws only the events with a breakend in them
    const std::string restrict_dir = dir + "/rs_restrict";
    REQUIRE(run(restrict_dir, "--resourceDir " + res + " --resources hg19:hot") == 0);
    const auto restricted = statuses(restrict_dir);
    CHECK(restricted.at("header").back() == "in_region");
    CHECK(restricted.at("t_long_name_ins_11_9")[14] == "page");
    CHECK(restricted.at("t_long_name_ins_11_9").back() == "1");
    CHECK(restricted.at("del3M")[14] == "outside_regions");
    CHECK(restricted.at("del3M")[0] == "NA");
    CHECK(restricted.at("del3M").back() == "0");
    CHECK(!fs::exists(restrict_dir + "/events/del3M.pdf"));
    CHECK(fs::exists(restrict_dir + "/events/t_long_name_ins_11_9.pdf"));
    // relax: every event as without intervals, only the column differs
    const std::string relax = dir + "/rs_relax";
    REQUIRE(run(relax, "--resourceDir " + res + " --resources hg19:hot --regionsMode relax") == 0);
    const auto plain = statuses(files);
    const auto relaxed = statuses(relax);
    CHECK(relaxed.at("del3M")[14] == "page");
    CHECK(relaxed.at("del3M").back() == "0");
    CHECK(relaxed.at("t_long_name_ins_11_9").back() == "1");
    // without intervals the table has the columns of before
    CHECK(plain.at("header").back() == "hidden_reason");
    CHECK(plain.at("header").size() == 33);
    CHECK(restricted.at("header").size() == 34);
}

namespace {

std::vector<std::string> split_fields(const std::string& line) {
    std::vector<std::string> fields;
    std::string field;
    std::stringstream stream(line);
    while (std::getline(stream, field, '\t')) fields.push_back(field);
    if (!line.empty() && line.back() == '\t') fields.emplace_back();
    return fields;
}

std::size_t column_of(const std::vector<std::string>& header, const std::string& name) {
    for (std::size_t i = 0; i < header.size(); ++i) {
        if (header[i] == name) return i;
    }
    FAIL("missing column " << name);
    return 0;
}

}  // namespace

TEST_CASE("hicPlotStructuralVariants keeps the report an overview and writes the complete tables") {
    const std::string dir = work_dir();
    const std::string path = dir + "/syn.mcool";
    if (!fs::exists(path)) write_mcool(path);
    write_tables(dir);
    // 150 small variants with at least 10 molecules (one of them an ITD with the highest support), 30 below
    {
        std::ofstream small(dir + "/small_many.tsv");
        small << "chrom\tstart0\ttype\tlength\tins_seq\tsupport\tcigar_reads\tclip_reads\tref_reads\taf\tflag\n";
        small << "chr2\t1000260\tDUP\t21\t\t500\t1\t1\t1\t0.40\t\n";
        for (int i = 0; i < 149; ++i) {
            const char* type = i % 3 == 0 ? "DEL" : (i % 3 == 1 ? "DUP" : "INS");
            small << "chr1\t" << 100000 + 1000 * i << "\t" << type << "\t" << 2 + i % 7 << "\t\t" << 10 + i % 40
                  << "\t1\t1\t1\t0." << 10 + i % 80 << "\t" << (i % 11 == 0 ? "ligation_fillin?" : "") << "\n";
        }
        for (int i = 0; i < 30; ++i) {
            small << "chr3\t" << 200000 + 1000 * i << "\tDEL\t3\t\t" << 1 + i % 9 << "\t1\t1\t1\t0.5\t\n";
        }
        std::ofstream genes(dir + "/genes.gtf");
        genes << "##description: synthetic\n"
              << "chr2\ttest\tgene\t1000001\t1002000\t.\t+\t.\tgene_id \"G1\"; gene_name \"ITDGENE\";\n"
              << "chr2\ttest\texon\t1000001\t1000500\t.\t+\t.\tgene_id \"G1\"; gene_name \"ITDGENE\";\n"
              << "chr3\ttest\tgene\t998501\t999500\t.\t-\t.\tgene_id \"G2\"; gene_name \"NEARGENE\";\n";
    }
    const std::string out = dir + "/out_many";
    fs::remove_all(out);
    const std::string python = std::getenv("HICX_PLOT_PYTHON") ? std::getenv("HICX_PLOT_PYTHON") : "python3";
    const std::string command = "HICX_PLOT_PYTHON='" + python + "' '" HICX_PLOT_SV_EXE "' --matrix " + dir +
                                "/syn.mcool --svs " + dir + "/svs.tsv --smallVariants " + dir + "/small_many.tsv --genes " +
                                dir + "/genes.gtf --maxSmallEvents 3 --maxEvents 3 --sampleName synthetic --dpi 60 "
                                "--outFolder " + out + " --plotData " + out + ".json > " + out + ".log 2>&1";
    REQUIRE(std::system(command.c_str()) == 0);

    // small_variants.tsv: every row with at least 10 molecules, the ITD first
    const auto small = read_tsv(out + "/small_variants.tsv");
    REQUIRE(small.size() == 151);
    const std::size_t c_rank = column_of(small[0], "rank"), c_shown = column_of(small[0], "shown_genome"),
                      c_page = column_of(small[0], "event_page"), c_gene = column_of(small[0], "gene"),
                      c_reason = column_of(small[0], "hidden_reason"), c_dist = column_of(small[0], "gene_distance");
    CHECK(small[1][c_rank] == "1");
    CHECK(small[1][c_gene] == "ITDGENE");
    CHECK(small[1][c_dist] == "0");
    CHECK(small[1][c_shown] == "yes");
    CHECK(small[1][c_page] == "9");  // after the three pages of structural events
    int shown = 0, pages = 0;
    for (std::size_t k = 1; k < small.size(); ++k) {
        CHECK(small[k].size() == small[0].size());
        shown += small[k][c_shown] == "yes";
        pages += small[k][c_page] != ".";
        if (small[k][c_shown] == "no") CHECK(small[k][c_reason] == "above_genomeMaxSmall");
    }
    CHECK(shown == 40);  // --genomeMaxSmall default
    CHECK(pages == 3);   // --maxSmallEvents

    // events.tsv: the structural events (all) and the small variants that are drawn
    const auto events = read_tsv(out + "/events.tsv");
    const std::size_t e_source = column_of(events[0], "source"), e_shown = column_of(events[0], "shown_genome"),
                      e_id = column_of(events[0], "id"), e_gene1 = column_of(events[0], "gene1"),
                      e_dist1 = column_of(events[0], "gene_distance1"), e_reason = column_of(events[0], "hidden_reason");
    int sv_rows = 0, small_shown = 0, small_not_shown = 0;
    for (std::size_t k = 1; k < events.size(); ++k) {
        CHECK(events[k].size() == events[0].size());
        if (events[k][e_source] == "sv") ++sv_rows;
        else if (events[k][e_shown] == "yes") ++small_shown;
        else ++small_not_shown;
        if (events[k][e_id] == "del300k") {
            CHECK(events[k][e_gene1] == "NEARGENE");
            CHECK(events[k][e_dist1] == "501");
        }
        if (events[k][e_id] == "elsewhere") CHECK(events[k][e_reason] == "chromosome_not_in_matrix");
    }
    CHECK(sv_rows == 8);  // every structural event of the table, also those without a page
    CHECK(small_shown == 40);
    CHECK(small_not_shown == 0);

    // VCF: header and one record per small variant, 1-based positions
    std::ifstream vcf(out + "/small_variants.vcf");
    std::string line;
    int records = 0;
    bool fileformat = false, contig = false, header = false, itd = false;
    while (std::getline(vcf, line)) {
        if (line.rfind("##fileformat=VCFv4.3", 0) == 0) fileformat = true;
        if (line.rfind("##contig=<ID=chr1,length=6000000>", 0) == 0) contig = true;
        if (line.rfind("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO", 0) == 0) header = true;
        if (line.empty() || line[0] == '#') continue;
        ++records;
        CHECK(split_fields(line).size() == 8);
        if (line.rfind("chr2\t1000261\t", 0) == 0) {
            itd = true;
            CHECK(line.find("SVTYPE=DUP;SVLEN=21;END=1000281;SUPPORT=500;AF=0.4;RANK=1") != std::string::npos);
            CHECK(line.find("GENE=ITDGENE;GENEDIST=0") != std::string::npos);
        }
    }
    CHECK(fileformat);
    CHECK(contig);
    CHECK(header);
    CHECK(itd);
    CHECK(records == 150);
    if (std::system("command -v bcftools > /dev/null 2>&1") == 0) {
        CHECK(std::system(("bcftools view -H " + out + "/small_variants.vcf | wc -l | grep -q -x 150").c_str()) == 0);
    }

    // BEDPE: a header line with # and ten standard columns plus the named ones in every row
    std::ifstream bedpe(out + "/events.bedpe");
    std::getline(bedpe, line);
    CHECK(line.rfind("#chrom1\tstart1\tend1\tchrom2\tstart2\tend2\tname\tscore\tstrand1\tstrand2\t", 0) == 0);
    const std::size_t width = split_fields(line).size();
    CHECK(width > 10);
    int bedpe_rows = 0;
    while (std::getline(bedpe, line)) {
        CHECK(split_fields(line).size() == width);
        ++bedpe_rows;
    }
    CHECK(bedpe_rows == 8);  // every structural event of the table

    // report.html: one file with the data, without a reference to the network
    const std::string html = slurp(out + "/report.html");
    CHECK(html.find("id=\"hicplotstructuralvariants-data\"") != std::string::npos);
    CHECK(html.find("ITDGENE") != std::string::npos);
    CHECK(html.find("http://") == std::string::npos);
    CHECK(html.find("https://") == std::string::npos);

    // The title page states totals, the number passing, the number shown and where the complete list is.
    const std::string plot_data = slurp(out + ".json");
    CHECK(plot_data.find("180 in the input, 150 with at least 10 molecules, 40 shown") != std::string::npos);
    CHECK(plot_data.find("small_variants.tsv and report.html") != std::string::npos);

    // --noHtml
    const std::string out_no = dir + "/out_nohtml";
    fs::remove_all(out_no);
    const std::string command2 = "HICX_PLOT_PYTHON='" + python + "' '" HICX_PLOT_SV_EXE "' --matrix " + dir +
                                 "/syn.mcool --svs " + dir + "/svs.tsv --noHtml --outFolder " + out_no + " --plotData " +
                                 out_no + ".json > " + out_no + ".log 2>&1";
    REQUIRE(std::system(command2.c_str()) == 0);
    CHECK(!fs::exists(out_no + "/report.html"));
    CHECK(fs::exists(out_no + "/events.bedpe"));
    CHECK(!fs::exists(out_no + "/small_variants.tsv"));
}
