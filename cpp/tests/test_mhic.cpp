// Unit tests of the mHi-C allocation model (hicx/mhic.hpp) and of the smoothing spline it uses.
// Reference values: the original mHi-C (github.com/yezhengSTAT/mHiC) and SciPy 1.11 where stated.

#include <doctest/doctest.h>

#include <cmath>
#include <filesystem>
#include <fstream>
#include <random>
#include <sstream>
#include <string>
#include <vector>

#include "hicx/math/smoothing_spline.hpp"
#include "hicx/mhic.hpp"

using namespace hicx;

TEST_CASE("mhic: python_repr prints floats like Python") {
    CHECK(mhic::python_repr(0.5) == "0.5");
    CHECK(mhic::python_repr(1.0) == "1.0");
    CHECK(mhic::python_repr(0.1) == "0.1");
    CHECK(mhic::python_repr(1e-5) == "1e-05");
    CHECK(mhic::python_repr(0.0001) == "0.0001");
    CHECK(mhic::python_repr(1.5e-7) == "1.5e-07");
    CHECK(mhic::python_repr(123456789.5) == "123456789.5");
    CHECK(mhic::python_repr(1e16) == "1e+16");
    CHECK(mhic::python_repr(0.9999999999999999) == "0.9999999999999999");
}

TEST_CASE("mhic: version_compare orders digit runs numerically") {
    CHECK(mhic::version_compare("chr2", "chr10") < 0);
    CHECK(mhic::version_compare("chr10", "chr2") > 0);
    CHECK(mhic::version_compare("chrX", "chrX") == 0);
    CHECK(mhic::version_compare("chr9", "chrX") < 0);
    CHECK(mhic::version_compare("r1.2", "r1.10") < 0);
}

TEST_CASE("smoothing spline: non-increasing isotonic fit pools violators") {
    const std::vector<double> y = {5, 4, 4.5, 3, 3.5, 1};
    const std::vector<double> fit = math::isotonic_non_increasing(y);
    REQUIRE(fit.size() == y.size());
    CHECK(fit[0] == doctest::Approx(5));
    CHECK(fit[1] == doctest::Approx(4.25));
    CHECK(fit[2] == doctest::Approx(4.25));
    CHECK(fit[3] == doctest::Approx(3.25));
    CHECK(fit[4] == doctest::Approx(3.25));
    CHECK(fit[5] == doctest::Approx(1));
}

TEST_CASE("smoothing spline: residual budget and polynomial case") {
    std::mt19937 gen(3);
    std::normal_distribution<double> noise(0.0, 0.05);
    std::vector<double> x;
    std::vector<double> y;
    for (int i = 0; i < 80; ++i) {
        x.push_back(10.0 * (i + 1));
        y.push_back(std::exp(-0.03 * (i + 1)) + noise(gen));
    }
    // A very large budget gives the least-squares cubic polynomial (no interior knot).
    const math::SmoothingSpline poly = math::fit_smoothing_spline(x, y, 1e6);
    CHECK(poly.knots.size() == 8);
    CHECK(poly.status == -2);
    // A smaller budget is met within the tolerance of 0.1 %.
    const double budget = 0.15;
    const math::SmoothingSpline fit = math::fit_smoothing_spline(x, y, budget);
    double residual = 0.0;
    for (std::size_t i = 0; i < x.size(); ++i) {
        const double d = math::evaluate(fit, x[i]) - y[i];
        residual += d * d;
    }
    CHECK(std::fabs(residual - budget) < 0.002 * budget);
    CHECK(fit.knots.size() > 8);
    // The value at the first and last abscissa is finite and evaluation clamps outside the data range.
    CHECK(std::isfinite(math::evaluate(fit, x.front())));
    CHECK(math::evaluate(fit, x.front() - 100) == doctest::Approx(math::evaluate(fit, x.front())));
}

namespace {
std::vector<double> numbers(const std::string& line) {
    std::vector<double> out;
    std::istringstream in(line);
    std::string field;
    std::getline(in, field, '\t');  // the record name
    while (std::getline(in, field, '\t')) {
        out.push_back(std::strtod(field.c_str(), nullptr));
    }
    return out;
}
}  // namespace

// The fit is the one of FITPACK as SciPy's UnivariateSpline calls it: a first call with at most max(m / 2, 8)
// knots and, when that is too few, a second call that goes on from those knots with m + 4 at most. The
// fixture was written by SciPy 1.11.4 (cpp/scripts/gen_smoothing_spline_fixture.py).
TEST_CASE("smoothing spline: knots and values equal SciPy's UnivariateSpline bit for bit") {
    std::ifstream in(std::string(HICX_MULTIMAP_FIXTURE_DIR) + "/spline_oracle.tsv");
    REQUIRE(in.good());
    std::string line;
    int cases = 0;
    int restarted = 0;
    while (std::getline(in, line)) {
        if (line.rfind("case\t", 0) != 0) {
            continue;
        }
        std::istringstream header(line);
        std::string tag, name, s_text, m_text, ier_text;
        std::getline(header, tag, '\t');
        std::getline(header, name, '\t');
        std::getline(header, s_text, '\t');
        std::getline(header, m_text, '\t');
        std::getline(header, ier_text, '\t');
        std::string xl, yl, kl, fl;
        std::getline(in, xl);
        std::getline(in, yl);
        std::getline(in, kl);
        std::getline(in, fl);
        const std::vector<double> x = numbers(xl), y = numbers(yl), knots = numbers(kl), fit = numbers(fl);
        const double s = std::strtod(s_text.c_str(), nullptr);
        INFO("case " << name);
        REQUIRE(x.size() == static_cast<std::size_t>(std::atoi(m_text.c_str())));
        const math::SmoothingSpline spline = math::fit_smoothing_spline(x, y, s);
        CHECK(spline.status == std::atoi(ier_text.c_str()));
        REQUIRE(spline.knots.size() == knots.size());
        bool same_knots = true;
        for (std::size_t i = 0; i < knots.size(); ++i) {
            same_knots = same_knots && spline.knots[i] == knots[i];
        }
        CHECK(same_knots);
        bool same_values = true;
        for (std::size_t i = 0; i < x.size(); ++i) {
            same_values = same_values && math::evaluate(spline, x[i]) == fit[i];
        }
        CHECK(same_values);
        if (knots.size() > static_cast<std::size_t>(std::max<int>(static_cast<int>(x.size()) / 2, 8)) + 0) {
            ++restarted;
        }
        ++cases;
    }
    CHECK(cases == 13);
    CHECK(restarted >= 3);  // cases that need the second call of FITPACK
}

TEST_CASE("mhic: a junction with a breakend in an interval needs the lower support only there") {
    namespace fs = std::filesystem;
    const fs::path dir = fs::temp_directory_path() / ("hicx_mhic_junctions_" + std::to_string(std::random_device{}()));
    fs::create_directories(dir);
    const std::string path = (dir / "junctions.tsv").string();
    {
        std::ofstream out(path);
        out << "chrom1\tpos1\tside1\tchrom2\tpos2\tside2\ttype\tsupport_dedup\n"
            << "chrA\t1000\tL\tchrB\t5000\tR\tx\t30\n"   // strong
            << "chrA\t2000\tL\tchrB\t6000\tR\tx\t8\n"    // breakend chrA:2000 inside the interval
            << "chrA\t3000\tL\tchrB\t7000\tR\tx\t8\n"    // no breakend inside
            << "chrA\t4000\tL\tchrB\t8000\tR\tx\t2\n";   // below the lower support as well
    }
    const std::unordered_map<std::string, std::int32_t> ids = {{"chrA", 0}, {"chrB", 1}};
    const auto in_region = [](std::int32_t chrom, std::int64_t pos) { return chrom == 0 && pos >= 1500 && pos < 2500; };
    CHECK(mhic::load_junctions({path}, ids, 10).size() == 1);
    CHECK(mhic::load_junctions({path}, ids, 10, 0, in_region).size() == 1);  // 0: off
    CHECK(mhic::load_junctions({path}, ids, 10, 5, nullptr).size() == 1);    // no intervals: off
    const auto lowered = mhic::load_junctions({path}, ids, 10, 5, in_region);
    REQUIRE(lowered.size() == 2);
    CHECK(lowered[1].a.pos == 2000);
    CHECK(mhic::load_junctions({path}, ids, 10, 9, in_region).size() == 1);  // 8 molecules are below 9
    CHECK(mhic::load_junctions({path}, ids, 10, 20, in_region).size() == 1); // never above --minSupport itself
    fs::remove_all(dir);
}

TEST_CASE("mhic: derivative distance of a junction") {
    // deletion-like junction chr 0: ... pos 1000 (retained left) | pos 5000 (retained right) ...
    mhic::Junction j;
    j.a = {0, 1000, 'L'};
    j.b = {0, 5000, 'R'};
    const mhic::Rearrangement r({j}, 2000);
    // x = 900 (100 left of A), y = 5200 (200 right of B): 100 + 200 + 1
    CHECK(r.distance(0, 900, 0, 5200) == 301);
    CHECK(r.distance(0, 5200, 0, 900) == 301);
    // x on the wrong side of A, or too far from the breakend
    CHECK(r.distance(0, 1100, 0, 5200) == -1);
    CHECK(r.distance(0, 900, 0, 4900) == -1);
    CHECK(r.distance(0, 100, 0, 5200) == 900 + 200 + 1);
    CHECK(r.distance(0, -1001, 0, 5200) == -1);  // 2001 bp from A, beyond the window
    // inter-chromosomal junction
    mhic::Junction t;
    t.a = {0, 3000, 'L'};
    t.b = {1, 100, 'R'};
    const mhic::Rearrangement tr({t}, 2000);
    CHECK(tr.distance(0, 2950, 1, 160) == 111);
    CHECK(tr.distance(1, 160, 0, 2950) == 111);
    CHECK(tr.distance(0, 2950, 0, 160) == -1);
}

TEST_CASE("mhic: EM allocates a read to the candidate with unique support, independent of the thread count") {
    // chromosomes 0 and 1 (names for the keys); bin pair B is supported by 40 unique reads, bin pair A by none.
    const std::vector<std::string> names = {"chrA", "chrB"};
    const mhic::BinPair a{0, 5000, 0, 205000};
    const mhic::BinPair b{0, 5000, 0, 305000};
    std::vector<mhic::BinPairCount> unique = {{a, 0 + 1}, {b, 40}};
    std::vector<mhic::MultiRead> reads;
    for (std::uint32_t i = 0; i < 30; ++i) {
        reads.push_back({i, {a, b}, {}});
    }
    mhic::Prior prior;
    for (std::int64_t d = 10000; d <= 400000; d += 10000) {
        prior.distance.push_back(d);
        prior.probability.push_back(1e-5 / static_cast<double>(d / 10000));
    }
    prior.inter = 1e-8;
    mhic::EmOptions options;
    options.threads = 1;
    const mhic::EmResult one = mhic::run_em(reads, unique, names, prior, nullptr, options);
    options.threads = 4;
    const mhic::EmResult four = mhic::run_em(reads, unique, names, prior, nullptr, options);
    REQUIRE(one.keys.size() == 30);
    for (std::size_t r = 0; r < reads.size(); ++r) {
        REQUIRE(one.posterior[r].size() == 2);
        CHECK(one.posterior[r][0] + one.posterior[r][1] == doctest::Approx(1.0));
        CHECK(one.posterior[r][1] > one.posterior[r][0]);
        CHECK(one.posterior[r] == four.posterior[r]);  // bitwise equal
    }
    CHECK(one.iterations == four.iterations);
    // total read number as in the original: number of multi reads - 1 + unique counts of the bin pairs of the multi reads
    CHECK(one.total_read_number == 29 + 41);
}

TEST_CASE("mhic: a further anchor of the molecule decides between candidates of equal prior") {
    const std::vector<std::string> names = {"chrA"};
    // two candidate bin pairs with the same distance to the first anchor (bin 5000); a second anchor lies 20 kb from
    // candidate A and 120 kb from candidate B
    const mhic::BinPair a{0, 5000, 0, 205000};
    const mhic::BinPair b{0, 5000, 0, 305000};
    const mhic::BinPair a_far{0, 205000, 0, 225000};
    const mhic::BinPair b_far{0, 225000, 0, 305000};
    mhic::Prior prior;
    for (std::int64_t d = 10000; d <= 400000; d += 10000) {
        prior.distance.push_back(d);
        prior.probability.push_back(1e-4 / static_cast<double>(d / 10000));
    }
    prior.inter = 1e-9;
    std::vector<mhic::BinPairCount> unique = {{a, 1}, {b, 1}};
    mhic::EmOptions options;
    options.threads = 1;
    std::vector<mhic::MultiRead> plain = {{0, {a, b}, {}}};
    const mhic::EmResult without = mhic::run_em(plain, unique, names, prior, nullptr, options);
    CHECK(without.posterior[0][0] == doctest::Approx(without.posterior[0][1]).epsilon(0.5));
    std::vector<mhic::MultiRead> anchored = {{0, {a, b}, {{a_far}, {b_far}}}};
    const mhic::EmResult with = mhic::run_em(anchored, unique, names, prior, nullptr, options);
    CHECK(with.posterior[0][0] + with.posterior[0][1] == doctest::Approx(1.0));
    CHECK(with.posterior[0][0] > 0.9);
    // a read without further anchors next to a read with: the model of the read without is unchanged in form
    std::vector<mhic::MultiRead> both = {{0, {a, b}, {{a_far}, {b_far}}}, {1, {a, b}, {}}};
    const mhic::EmResult mixed = mhic::run_em(both, unique, names, prior, nullptr, options);
    CHECK(mixed.posterior[1][0] + mixed.posterior[1][1] == doctest::Approx(1.0));
    CHECK(mixed.posterior[0][0] > mixed.posterior[1][0]);
}

TEST_CASE("mhic: the derivative prior moves a candidate near a breakend") {
    mhic::Prior prior;
    for (std::int64_t d = 10000; d <= 400000; d += 10000) {
        prior.distance.push_back(d);
        prior.probability.push_back(1e-4 / static_cast<double>(d / 10000));
    }
    prior.inter = 1e-9;
    mhic::Junction j;
    j.a = {0, 100000, 'L'};
    j.b = {1, 50000, 'R'};
    const mhic::Rearrangement rearrangement({j}, 1000000);
    const mhic::PriorLookup plain(prior, nullptr);
    const mhic::PriorLookup rearranged(prior, &rearrangement);
    const mhic::BinPair near_junction{0, 95000, 1, 75000};
    const mhic::BinPair elsewhere{0, 5000, 1, 75000};
    CHECK(plain(near_junction) == doctest::Approx(1e-9));
    CHECK(rearranged(near_junction) > 1e-6);
    CHECK(rearranged(elsewhere) == doctest::Approx(1e-9));
}
