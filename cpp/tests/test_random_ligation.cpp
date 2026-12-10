// Unit tests for hicx/random_ligation.hpp (hicCorrectRandomLigation).
//
// The synthetic matrices follow the model of the header: a true map with
// distance decay in cis and territory times compartment structure in trans,
// balanced, plus a constant floor, multiplied by uneven bin visibilities. The
// estimator has to recover the floor that was added. Validation on real data
// (U937 Arima with injected random ligation, numpy oracle) is recorded in
// prototypes/random_ligation/REGISTRY.md.

#include <cmath>
#include <cstdint>
#include <string>
#include <vector>

#include <doctest/doctest.h>

#include "hicx/bins.hpp"
#include "hicx/random_ligation.hpp"
#include "hicx/sparse_matrix.hpp"

namespace rl = hicx::random_ligation;

namespace {

constexpr int kChroms = 6;
constexpr int kBinsPerChrom = 48;
constexpr std::int64_t kBinSize = 100;
constexpr int kN = kChroms * kBinsPerChrom;

std::vector<hicx::CutInterval> make_bins() {
    std::vector<hicx::CutInterval> bins;
    for (int c = 0; c < kChroms; ++c) {
        for (int i = 0; i < kBinsPerChrom; ++i) {
            hicx::CutInterval bin;
            bin.chrom = "chr" + std::to_string(c + 1);
            bin.start = i * kBinSize;
            bin.end = (i + 1) * kBinSize;
            bins.push_back(bin);
        }
    }
    return bins;
}

// Dense symmetric true map balanced to row sums 1.
std::vector<double> true_map() {
    std::vector<double> e(kN);
    std::vector<double> t(kChroms);
    for (int c = 0; c < kChroms; ++c) {
        t[c] = 0.6 + 0.15 * c;
        for (int i = 0; i < kBinsPerChrom; ++i) {
            // compartments in runs of 4 to 8 bins
            e[c * kBinsPerChrom + i] = std::sin(0.9 * i + 1.3 * c) > 0 ? 1.0 : -1.0;
        }
    }
    std::vector<double> m(static_cast<std::size_t>(kN) * kN);
    for (int a = 0; a < kN; ++a) {
        for (int b = 0; b < kN; ++b) {
            const int ca = a / kBinsPerChrom;
            const int cb = b / kBinsPerChrom;
            double v;
            if (ca == cb) {
                v = 50.0 * std::pow(1.0 + std::abs(a - b), -1.0) * (1.0 + 0.3 * e[a] * e[b]);
            } else {
                v = 0.4 * t[ca] * t[cb] * (1.0 + 0.5 * e[a] * e[b]);
            }
            m[static_cast<std::size_t>(a) * kN + b] = v;
        }
    }
    std::vector<double> w(kN, 1.0);
    for (int it = 0; it < 5000; ++it) {
        double worst = 0.0;
        for (int a = 0; a < kN; ++a) {
            double s = 0.0;
            for (int b = 0; b < kN; ++b) {
                s += m[static_cast<std::size_t>(a) * kN + b] * w[b];
            }
            s *= w[a];
            const double f = std::sqrt(s);
            w[a] /= f;
            worst = std::max(worst, std::abs(f - 1.0));
        }
        if (worst < 1e-13) {
            break;
        }
    }
    for (int a = 0; a < kN; ++a) {
        for (int b = 0; b < kN; ++b) {
            m[static_cast<std::size_t>(a) * kN + b] *= w[a] * w[b];
        }
    }
    return m;
}

// raw = v_i v_j ((1 - phi) T + phi / N) * scale, stored as the upper triangle.
hicx::CsrMatrix observed(const std::vector<double>& truth, double phi, bool round_counts) {
    std::vector<double> v(kN);
    for (int i = 0; i < kN; ++i) {
        v[i] = 1.0 + 0.5 * std::sin(2.1 * i);
    }
    std::vector<std::int32_t> rows;
    std::vector<std::int32_t> cols;
    std::vector<double> data;
    const double scale = 2.0e5;
    for (int a = 0; a < kN; ++a) {
        for (int b = a; b < kN; ++b) {
            double x = v[a] * v[b] *
                       ((1.0 - phi) * truth[static_cast<std::size_t>(a) * kN + b] +
                        phi / kN) *
                       scale;
            if (round_counts) {
                x = std::round(x);
            }
            rows.push_back(a);
            cols.push_back(b);
            data.push_back(x);
        }
    }
    hicx::CsrMatrix m = hicx::CsrMatrix::from_coo(kN, kN, rows, cols, data, "float64");
    m.set_symmetry(hicx::Symmetry::UpperTriangle);
    return m;
}

rl::Options test_options() {
    rl::Options options;
    options.estimation_bin_size = 4 * kBinSize;
    options.balance_tolerance = 1e-12;
    options.balance_max_iterations = 10000;
    return options;
}

}  // namespace

TEST_CASE("random_ligation: balancing turns the floor into a constant") {
    const auto bins = make_bins();
    const auto truth = true_map();
    const double phi = 0.4;
    const hicx::CsrMatrix m = observed(truth, phi, false);
    const rl::Options options = test_options();
    const auto valid = rl::valid_bins(m, bins, {}, options);
    const rl::Balancing b = rl::balance(m, valid, options);
    CHECK(b.converged);
    CHECK(b.n_valid == kN);
    // balanced = (1 - phi) T + phi / N exactly (unique balancing)
    double worst = 0.0;
    m.for_each_upper([&](std::int64_t i, std::int64_t j, double x) {
        const double balanced = x * b.weights[i] * b.weights[j];
        const double expected =
            (1.0 - phi) * truth[static_cast<std::size_t>(i) * kN + j] + phi / kN;
        worst = std::max(worst, std::abs(balanced / expected - 1.0));
    });
    CHECK(worst < 1e-9);
}

TEST_CASE("random_ligation: the trans intercept follows the added floor") {
    const auto bins = make_bins();
    const auto truth = true_map();
    const rl::Options options = test_options();
    std::vector<double> estimates;
    for (const double phi : {0.0, 0.2, 0.5}) {
        const hicx::CsrMatrix m = observed(truth, phi, false);
        const rl::Balancing b = rl::balance(m, rl::valid_bins(m, bins, {}, options), options);
        const rl::Estimate est = rl::estimate_trans_intercept(m, bins, b, options);
        CHECK(est.chromosome_pairs == kChroms * (kChroms - 1) / 2);
        CHECK(est.phi <= est.phi_cap + 1e-12);
        estimates.push_back(est.phi);
    }
    // phi(f) = phi0 + f (1 - phi0) for the structureless share phi0 of the truth
    const double phi0 = estimates[0];
    CHECK(estimates[1] == doctest::Approx(phi0 + 0.2 * (1.0 - phi0)).epsilon(0.01));
    CHECK(estimates[2] == doctest::Approx(phi0 + 0.5 * (1.0 - phi0)).epsilon(0.01));
}

TEST_CASE("random_ligation: the reference estimate measures the excess") {
    const auto bins = make_bins();
    const auto truth = true_map();
    const rl::Options options = test_options();
    const hicx::CsrMatrix reference = observed(truth, 0.1, true);
    const hicx::CsrMatrix target = observed(truth, 0.5, true);
    std::vector<char> valid = rl::valid_bins(target, bins, {}, options);
    const rl::Balancing b = rl::balance(target, valid, options);
    const rl::Estimate est =
        rl::estimate_reference(target, reference, bins, b, b.valid, options, 7);
    // excess over the reference: (0.5 - 0.1) / (1 - 0.1)
    CHECK(est.phi == doctest::Approx(0.4 / 0.9).epsilon(0.02));
    CHECK(est.alpha == doctest::Approx(0.5 / 0.9).epsilon(0.02));
}

TEST_CASE("random_ligation: thinning splits every count") {
    const auto truth = true_map();
    const hicx::CsrMatrix m = observed(truth, 0.3, true);
    hicx::CsrMatrix a;
    hicx::CsrMatrix b;
    rl::thin(m, 0.5, 3, a, b);
    double total = 0.0;
    double half = 0.0;
    for (std::size_t k = 0; k < m.data().size(); ++k) {
        CHECK(a.data()[k] + b.data()[k] == m.data()[k]);
        total += m.data()[k];
        half += a.data()[k];
    }
    CHECK(half / total == doctest::Approx(0.5).epsilon(0.01));
}

TEST_CASE("random_ligation: correct restores every diagonal and trans block") {
    const auto bins = make_bins();
    const auto truth = true_map();
    const double phi = 0.3;
    const rl::Options options = test_options();
    const hicx::CsrMatrix m = observed(truth, phi, false);
    const rl::Balancing b = rl::balance(m, rl::valid_bins(m, bins, {}, options), options);
    const hicx::CsrMatrix c = rl::correct(m, bins, b, phi / kN, phi, 1.0);
    // Sums per cis distance (per chromosome) and per trans block, corrected vs truth.
    std::vector<double> got(kChroms * kBinsPerChrom + kChroms * kChroms, 0.0);
    std::vector<double> want(got.size(), 0.0);
    auto key = [](int i, int j) {
        const int ci = i / kBinsPerChrom;
        const int cj = j / kBinsPerChrom;
        return ci == cj ? ci * kBinsPerChrom + std::abs(i - j)
                        : kChroms * kBinsPerChrom + ci * kChroms + cj;
    };
    c.for_each_upper([&](std::int64_t i, std::int64_t j, double x) {
        got[key(static_cast<int>(i), static_cast<int>(j))] += x;
    });
    for (int i = 0; i < kN; ++i) {
        for (int j = i; j < kN; ++j) {
            want[key(i, j)] += truth[static_cast<std::size_t>(i) * kN + j];
        }
    }
    double worst = 0.0;
    for (std::size_t k = 0; k < got.size(); ++k) {
        if (want[k] > 0.0) {
            worst = std::max(worst, std::abs(got[k] / want[k] - 1.0));
        }
    }
    CHECK(worst < 1e-8);
}

TEST_CASE("random_ligation: equal coverage everywhere keeps every bin (zero MAD)") {
    // A constant matrix: every row sum is the same, the MAD is 0, and both
    // bounds of the window are the median; the bins on the bounds stay valid.
    const auto bins = make_bins();
    std::vector<std::int32_t> r, c;
    std::vector<double> v;
    for (std::int64_t i = 0; i < kN; ++i) {
        for (std::int64_t j = 0; j < kN; ++j) {
            r.push_back(static_cast<std::int32_t>(i));
            c.push_back(static_cast<std::int32_t>(j));
            v.push_back(1.0);
        }
    }
    const hicx::CsrMatrix m = hicx::CsrMatrix::from_coo(kN, kN, r, c, std::move(v), "float64");
    const auto valid = rl::valid_bins(m, bins, {}, test_options());
    std::int64_t n = 0;
    for (const char x : valid) { n += x ? 1 : 0; }
    CHECK(n == kN);
}
