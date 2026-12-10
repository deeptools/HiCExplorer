// See hicx/random_ligation.hpp.

#include "hicx/random_ligation.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <random>
#include <set>
#include <stdexcept>
#include <utility>

#include "hicx/lapack_shim.hpp"

namespace hicx::random_ligation {

namespace {

double median(std::vector<double> values) {
    if (values.empty()) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    const std::size_t n = values.size();
    std::nth_element(values.begin(), values.begin() + static_cast<std::ptrdiff_t>(n / 2),
                     values.end());
    const double upper = values[n / 2];
    if (n % 2 == 1) {
        return upper;
    }
    const double lower =
        *std::max_element(values.begin(), values.begin() + static_cast<std::ptrdiff_t>(n / 2));
    return 0.5 * (lower + upper);
}

// Chromosome index per bin, in order of first appearance.
std::vector<std::int32_t> chromosome_index(const std::vector<CutInterval>& bins,
                                           std::vector<std::string>* names = nullptr) {
    std::map<std::string, std::int32_t> index;
    std::vector<std::int32_t> out(bins.size());
    for (std::size_t i = 0; i < bins.size(); ++i) {
        auto it = index.find(bins[i].chrom);
        if (it == index.end()) {
            it = index.emplace(bins[i].chrom, static_cast<std::int32_t>(index.size())).first;
            if (names != nullptr) {
                names->push_back(bins[i].chrom);
            }
        }
        out[i] = it->second;
    }
    return out;
}

// Leading eigenvector (largest eigenvalue) of a dense symmetric K x K matrix.
std::vector<double> leading_eigenvector(std::vector<double> a, int k) {
    const char jobz = 'V';
    const char range = 'I';
    const char uplo = 'U';
    const double vl = 0.0;
    const double vu = 0.0;
    const int il = k;
    const int iu = k;
    const double abstol = 0.0;
    int m = 0;
    std::vector<double> w(static_cast<std::size_t>(k));
    std::vector<double> z(static_cast<std::size_t>(k));
    std::vector<int> isuppz(2);
    int info = 0;
    int lwork = -1;
    int liwork = -1;
    double work_query = 0.0;
    int iwork_query = 0;
    dsyevr_(&jobz, &range, &uplo, &k, a.data(), &k, &vl, &vu, &il, &iu, &abstol, &m, w.data(),
            z.data(), &k, isuppz.data(), &work_query, &lwork, &iwork_query, &liwork, &info);
    lwork = static_cast<int>(work_query);
    liwork = iwork_query;
    std::vector<double> work(static_cast<std::size_t>(lwork));
    std::vector<int> iwork(static_cast<std::size_t>(liwork));
    dsyevr_(&jobz, &range, &uplo, &k, a.data(), &k, &vl, &vu, &il, &iu, &abstol, &m, w.data(),
            z.data(), &k, isuppz.data(), work.data(), &lwork, iwork.data(), &liwork, &info);
    if (info != 0 || m != 1) {
        throw std::runtime_error("dsyevr failed (info " + std::to_string(info) + ")");
    }
    return z;
}

// Weighted least squares y = b0 + b1 x; returns {b0, b1}.
std::pair<double, double> weighted_line(const std::vector<double>& x,
                                        const std::vector<double>& y,
                                        const std::vector<double>& w) {
    double sw = 0.0;
    double sx = 0.0;
    double sy = 0.0;
    for (std::size_t i = 0; i < x.size(); ++i) {
        sw += w[i];
        sx += w[i] * x[i];
        sy += w[i] * y[i];
    }
    const double mx = sx / sw;
    const double my = sy / sw;
    double sxx = 0.0;
    double sxy = 0.0;
    for (std::size_t i = 0; i < x.size(); ++i) {
        sxx += w[i] * (x[i] - mx) * (x[i] - mx);
        sxy += w[i] * (x[i] - mx) * (y[i] - my);
    }
    if (!(sxx > 0.0)) {
        throw std::runtime_error("degenerate regression: no variance in the regressor");
    }
    const double b1 = sxy / sxx;
    return {my - b1 * mx, b1};
}

}  // namespace

std::vector<double> row_sums(const CsrMatrix& matrix) {
    std::vector<double> s(static_cast<std::size_t>(matrix.rows()), 0.0);
    const bool upper = matrix.symmetry() == Symmetry::UpperTriangle;
    matrix.for_each_stored([&](std::int64_t i, std::int64_t j, double v) {
        s[static_cast<std::size_t>(i)] += v;
        if (upper && i != j) {
            s[static_cast<std::size_t>(j)] += v;
        }
    });
    return s;
}

std::vector<char> valid_bins(const CsrMatrix& matrix, const std::vector<CutInterval>& bins,
                             const std::vector<std::string>& use, const Options& options) {
    const std::set<std::string> wanted(use.begin(), use.end());
    const std::vector<double> s = row_sums(matrix);
    std::vector<char> on_chrom(s.size(), 1);
    if (!wanted.empty()) {
        for (std::size_t i = 0; i < s.size(); ++i) {
            on_chrom[i] = wanted.count(bins[i].chrom) > 0 ? 1 : 0;
        }
    }
    std::vector<double> logs;
    for (std::size_t i = 0; i < s.size(); ++i) {
        if (on_chrom[i] && s[i] > 0.0) {
            logs.push_back(std::log(s[i]));
        }
    }
    const double med = median(logs);
    std::vector<double> dev;
    dev.reserve(logs.size());
    for (const double l : logs) {
        dev.push_back(std::abs(l - med));
    }
    const double mad = 1.4826 * median(dev);
    std::vector<char> valid(s.size(), 0);
    for (std::size_t i = 0; i < s.size(); ++i) {
        if (on_chrom[i] && s[i] > 0.0) {
            const double l = std::log(s[i]);
            // bounds included: with zero MAD (equal coverage everywhere) both
            // bounds are the median, and strict bounds would reject every bin
            valid[i] = (l >= med - options.mad_threshold * mad &&
                        l <= med + options.mad_threshold * mad)
                           ? 1
                           : 0;
        }
    }
    return valid;
}

Balancing balance(const CsrMatrix& matrix, std::vector<char> valid, const Options& options) {
    const std::size_t n = valid.size();
    const bool upper = matrix.symmetry() == Symmetry::UpperTriangle;
    Balancing out;
    out.valid = std::move(valid);
    out.weights.assign(n, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        if (out.valid[i]) {
            out.weights[i] = 1.0;
            ++out.n_valid;
        }
    }
    if (out.n_valid == 0) {
        throw std::runtime_error("no valid bins");
    }
    std::vector<double> s(n);
    auto weighted_row_sums = [&]() {
        std::fill(s.begin(), s.end(), 0.0);
        matrix.for_each_stored([&](std::int64_t i, std::int64_t j, double v) {
            const auto a = static_cast<std::size_t>(i);
            const auto b = static_cast<std::size_t>(j);
            if (!out.valid[a] || !out.valid[b]) {
                return;
            }
            s[a] += v * out.weights[b];
            if (upper && a != b) {
                s[b] += v * out.weights[a];
            }
        });
        double mean = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            if (out.valid[i]) {
                s[i] *= out.weights[i];
                mean += s[i];
            }
        }
        return mean / static_cast<double>(out.n_valid);
    };
    for (int it = 0; it < options.balance_max_iterations; ++it) {
        const double mean = weighted_row_sums();
        double worst = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            if (!out.valid[i]) {
                continue;
            }
            if (!(s[i] > 0.0)) {
                throw std::runtime_error("a valid bin has no contacts with other valid bins");
            }
            const double f = std::sqrt(s[i] / mean);
            out.weights[i] /= f;
            worst = std::max(worst, std::abs(f - 1.0));
        }
        out.iterations = it + 1;
        if (worst < options.balance_tolerance) {
            out.converged = true;
            break;
        }
    }
    // Scale so that the balanced rows sum to 1.
    const double mean = weighted_row_sums();
    const double scale = 1.0 / std::sqrt(mean);
    for (double& w : out.weights) {
        w *= scale;
    }
    return out;
}

CoarseTrans coarse_trans(const CsrMatrix& matrix, const std::vector<CutInterval>& bins,
                         const Balancing& balancing, const Options& options) {
    const std::vector<std::int32_t> chrom = chromosome_index(bins);
    const std::size_t n = bins.size();
    // Coarse slot per (chromosome, start / size); count valid and all fine bins.
    std::map<std::pair<std::int32_t, std::int64_t>, std::int64_t> slot_of;
    std::vector<std::int64_t> fine_slot(n, -1);
    std::vector<std::int64_t> slot_valid;
    std::vector<std::int64_t> slot_all;
    std::vector<std::int32_t> slot_chrom;
    for (std::size_t i = 0; i < n; ++i) {
        const auto key = std::make_pair(chrom[i], bins[i].start / options.estimation_bin_size);
        auto it = slot_of.find(key);
        if (it == slot_of.end()) {
            it = slot_of.emplace(key, static_cast<std::int64_t>(slot_valid.size())).first;
            slot_valid.push_back(0);
            slot_all.push_back(0);
            slot_chrom.push_back(chrom[i]);
        }
        fine_slot[i] = it->second;
        ++slot_all[static_cast<std::size_t>(it->second)];
        if (balancing.valid[i]) {
            ++slot_valid[static_cast<std::size_t>(it->second)];
        }
    }
    // Slots in use get a coarse index.
    std::vector<std::int64_t> coarse_of_slot(slot_valid.size(), -1);
    CoarseTrans out;
    for (std::size_t k = 0; k < slot_valid.size(); ++k) {
        if (slot_valid[k] > 0 &&
            static_cast<double>(slot_valid[k]) >=
                options.min_coarse_fill * static_cast<double>(slot_all[k])) {
            coarse_of_slot[k] = out.size++;
            out.coarse_chrom.push_back(slot_chrom[k]);
        }
    }
    const auto K = static_cast<std::size_t>(out.size);
    out.mean.assign(K * K, 0.0);
    const bool upper = matrix.symmetry() == Symmetry::UpperTriangle;
    matrix.for_each_stored([&](std::int64_t i, std::int64_t j, double v) {
        const auto a = static_cast<std::size_t>(i);
        const auto b = static_cast<std::size_t>(j);
        if (!balancing.valid[a] || !balancing.valid[b] || chrom[a] == chrom[b]) {
            return;
        }
        const std::int64_t ca = coarse_of_slot[static_cast<std::size_t>(fine_slot[a])];
        const std::int64_t cb = coarse_of_slot[static_cast<std::size_t>(fine_slot[b])];
        if (ca < 0 || cb < 0) {
            return;
        }
        const double value = v * balancing.weights[a] * balancing.weights[b];
        out.mean[static_cast<std::size_t>(ca) * K + static_cast<std::size_t>(cb)] += value;
        if (upper) {
            out.mean[static_cast<std::size_t>(cb) * K + static_cast<std::size_t>(ca)] += value;
        }
    });
    std::vector<double> valid_count(K, 0.0);
    for (std::size_t k = 0; k < slot_valid.size(); ++k) {
        if (coarse_of_slot[k] >= 0) {
            valid_count[static_cast<std::size_t>(coarse_of_slot[k])] =
                static_cast<double>(slot_valid[k]);
        }
    }
    for (std::size_t a = 0; a < K; ++a) {
        for (std::size_t b = 0; b < K; ++b) {
            out.mean[a * K + b] /= valid_count[a] * valid_count[b];
        }
    }
    return out;
}

void trans_statistics(const CsrMatrix& matrix, const std::vector<CutInterval>& bins,
                      const Balancing& balancing, Estimate& estimate) {
    const std::vector<std::int32_t> chrom = chromosome_index(bins);
    const bool upper = matrix.symmetry() == Symmetry::UpperTriangle;
    double total = 0.0;
    double trans = 0.0;
    matrix.for_each_stored([&](std::int64_t i, std::int64_t j, double v) {
        const auto a = static_cast<std::size_t>(i);
        const auto b = static_cast<std::size_t>(j);
        if (!balancing.valid[a] || !balancing.valid[b]) {
            return;
        }
        const double value =
            v * balancing.weights[a] * balancing.weights[b] * ((upper && a != b) ? 2.0 : 1.0);
        total += value;
        if (chrom[a] != chrom[b]) {
            trans += value;
        }
    });
    std::map<std::int32_t, double> per_chrom;
    for (std::size_t i = 0; i < bins.size(); ++i) {
        if (balancing.valid[i]) {
            per_chrom[chrom[i]] += 1.0;
        }
    }
    double same = 0.0;
    for (const auto& [c, count] : per_chrom) {
        const double p = count / static_cast<double>(balancing.n_valid);
        same += p * p;
    }
    estimate.trans_share = trans / total;
    estimate.random_trans_probability = 1.0 - same;
    estimate.phi_cap = estimate.trans_share / estimate.random_trans_probability;
    estimate.n_valid = balancing.n_valid;
}

Estimate estimate_trans_intercept(const CsrMatrix& matrix, const std::vector<CutInterval>& bins,
                                  const Balancing& balancing, const Options& options) {
    Estimate est;
    est.method = "trans_intercept";
    trans_statistics(matrix, bins, balancing, est);
    const CoarseTrans coarse = coarse_trans(matrix, bins, balancing, options);
    const auto K = static_cast<std::size_t>(coarse.size);
    est.coarse_bins = coarse.size;
    const std::int32_t n_chrom =
        coarse.coarse_chrom.empty()
            ? 0
            : *std::max_element(coarse.coarse_chrom.begin(), coarse.coarse_chrom.end()) + 1;
    // Block means of the trans blocks.
    std::vector<double> block_sum(static_cast<std::size_t>(n_chrom * n_chrom), 0.0);
    std::vector<double> block_n(block_sum.size(), 0.0);
    for (std::size_t a = 0; a < K; ++a) {
        for (std::size_t b = 0; b < K; ++b) {
            const auto ca = coarse.coarse_chrom[a];
            const auto cb = coarse.coarse_chrom[b];
            if (ca != cb) {
                const auto idx = static_cast<std::size_t>(ca * n_chrom + cb);
                block_sum[idx] += coarse.mean[a * K + b];
                block_n[idx] += 1.0;
            }
        }
    }
    // Trans cells minus their block mean, cis cells 0. A floor c and the
    // factor (1 - phi) it brings only scale this matrix, so the compartment
    // vector does not depend on phi. (Dividing by the block mean would not
    // have that property: the floor changes each block mean by a different
    // relative amount.)
    std::vector<double> rel(K * K, 0.0);
    for (std::size_t a = 0; a < K; ++a) {
        for (std::size_t b = 0; b < K; ++b) {
            const auto ca = coarse.coarse_chrom[a];
            const auto cb = coarse.coarse_chrom[b];
            if (ca != cb) {
                const auto idx = static_cast<std::size_t>(ca * n_chrom + cb);
                rel[a * K + b] = coarse.mean[a * K + b] - block_sum[idx] / block_n[idx];
            }
        }
    }
    std::vector<double> e = leading_eigenvector(std::move(rel), static_cast<int>(K));
    double mean = 0.0;
    for (const double v : e) {
        mean += v;
    }
    mean /= static_cast<double>(K);
    double var = 0.0;
    for (double& v : e) {
        v -= mean;
        var += v * v;
    }
    const double sd = std::sqrt(var / static_cast<double>(K));
    for (double& v : e) {
        v /= sd;
    }
    // Per pair of chromosomes: cells = I + S e_i e_j.
    std::vector<std::vector<std::size_t>> members(static_cast<std::size_t>(n_chrom));
    for (std::size_t a = 0; a < K; ++a) {
        members[static_cast<std::size_t>(coarse.coarse_chrom[a])].push_back(a);
    }
    std::vector<double> intercepts;
    std::vector<double> slopes;
    std::vector<double> weights;
    for (std::int32_t ca = 0; ca < n_chrom; ++ca) {
        for (std::int32_t cb = ca + 1; cb < n_chrom; ++cb) {
            const auto& ia = members[static_cast<std::size_t>(ca)];
            const auto& ib = members[static_cast<std::size_t>(cb)];
            if (ia.size() * ib.size() < 3) {
                continue;
            }
            std::vector<double> x;
            std::vector<double> y;
            for (const std::size_t a : ia) {
                for (const std::size_t b : ib) {
                    x.push_back(e[a] * e[b]);
                    y.push_back(coarse.mean[a * K + b]);
                }
            }
            const std::vector<double> ones(x.size(), 1.0);
            try {
                const auto [i0, s0] = weighted_line(x, y, ones);
                intercepts.push_back(i0);
                slopes.push_back(s0);
                weights.push_back(static_cast<double>(x.size()));
            } catch (const std::runtime_error&) {
                // A block without compartment variation carries no information.
            }
        }
    }
    if (intercepts.size() < 3) {
        throw std::runtime_error(
            "fewer than 3 usable chromosome pairs; the trans-intercept estimate needs a "
            "genome-wide matrix with several chromosomes");
    }
    est.chromosome_pairs = static_cast<std::int64_t>(intercepts.size());
    est.c = weighted_line(slopes, intercepts, weights).first;
    est.phi = est.c * static_cast<double>(balancing.n_valid);
    return est;
}

void thin(const CsrMatrix& matrix, double p, std::uint64_t seed, CsrMatrix& kept,
          CsrMatrix& rest) {
    std::mt19937_64 rng(seed);
    std::vector<double> a(matrix.data().size());
    std::vector<double> b(matrix.data().size());
    for (std::size_t k = 0; k < a.size(); ++k) {
        const double v = matrix.data()[k];
        const auto count = static_cast<std::int64_t>(std::llround(v));
        if (std::abs(v - static_cast<double>(count)) > 1e-9 || count < 0) {
            throw std::runtime_error(
                "the reference must hold raw integer counts (an uncorrected matrix)");
        }
        std::binomial_distribution<std::int64_t> draw(count, p);
        const std::int64_t x = count > 0 ? draw(rng) : 0;
        a[k] = static_cast<double>(x);
        b[k] = static_cast<double>(count - x);
    }
    kept = CsrMatrix(matrix.rows(), matrix.cols(), matrix.indptr(), matrix.indices(),
                     std::move(a), matrix.dtype());
    kept.set_symmetry(matrix.symmetry());
    rest = CsrMatrix(matrix.rows(), matrix.cols(), matrix.indptr(), matrix.indices(),
                     std::move(b), matrix.dtype());
    rest.set_symmetry(matrix.symmetry());
}

Estimate estimate_reference(const CsrMatrix& target, const CsrMatrix& reference,
                            const std::vector<CutInterval>& bins,
                            const Balancing& target_balancing, const std::vector<char>& valid,
                            const Options& options, std::uint64_t seed) {
    Estimate est;
    est.method = "reference";
    trans_statistics(target, bins, target_balancing, est);
    CsrMatrix half1;
    CsrMatrix half2;
    thin(reference, 0.5, seed, half1, half2);
    const Balancing b1 = balance(half1, valid, options);
    const Balancing b2 = balance(half2, valid, options);
    const CoarseTrans y = coarse_trans(target, bins, target_balancing, options);
    const CoarseTrans x1 = coarse_trans(half1, bins, b1, options);
    const CoarseTrans x2 = coarse_trans(half2, bins, b2, options);
    if (y.size != x1.size || y.size != x2.size) {
        throw std::runtime_error("coarse bins differ between target and reference");
    }
    const auto K = static_cast<std::size_t>(y.size);
    est.coarse_bins = y.size;
    double n = 0.0;
    double my = 0.0;
    double m1 = 0.0;
    double m2 = 0.0;
    for (std::size_t a = 0; a < K; ++a) {
        for (std::size_t b = a + 1; b < K; ++b) {
            if (y.coarse_chrom[a] != y.coarse_chrom[b]) {
                n += 1.0;
                my += y.mean[a * K + b];
                m1 += x1.mean[a * K + b];
                m2 += x2.mean[a * K + b];
            }
        }
    }
    my /= n;
    m1 /= n;
    m2 /= n;
    double cyz = 0.0;
    double cxz = 0.0;
    for (std::size_t a = 0; a < K; ++a) {
        for (std::size_t b = a + 1; b < K; ++b) {
            if (y.coarse_chrom[a] != y.coarse_chrom[b]) {
                const double z = x2.mean[a * K + b] - m2;
                cyz += (y.mean[a * K + b] - my) * z;
                cxz += (x1.mean[a * K + b] - m1) * z;
            }
        }
    }
    est.alpha = cyz / cxz;
    est.c = my - est.alpha * m1;
    est.phi = est.c * static_cast<double>(target_balancing.n_valid);
    return est;
}

Expected expected_values(const CsrMatrix& matrix, const std::vector<CutInterval>& bins,
                         const Balancing& balancing) {
    std::vector<std::string> names;
    Expected out;
    out.chrom = chromosome_index(bins, &names);
    const auto n_chrom = names.size();
    const std::size_t n = bins.size();
    // Position of each bin within its chromosome and the chromosome lengths.
    out.position.assign(n, 0);
    std::vector<std::int64_t> length(n_chrom, 0);
    for (std::size_t i = 0; i < n; ++i) {
        out.position[i] = length[static_cast<std::size_t>(out.chrom[i])]++;
    }
    out.cis.resize(n_chrom);
    for (std::size_t c = 0; c < n_chrom; ++c) {
        out.cis[c].assign(static_cast<std::size_t>(length[c]), 0.0);
    }
    out.n_chrom = static_cast<std::int64_t>(n_chrom);
    out.trans.assign(n_chrom * n_chrom, 0.0);
    const bool upper = matrix.symmetry() == Symmetry::UpperTriangle;
    matrix.for_each_stored([&](std::int64_t i, std::int64_t j, double v) {
        const auto a = static_cast<std::size_t>(i);
        const auto b = static_cast<std::size_t>(j);
        if (!balancing.valid[a] || !balancing.valid[b]) {
            return;
        }
        const double value = v * balancing.weights[a] * balancing.weights[b];
        const auto ca = static_cast<std::size_t>(out.chrom[a]);
        const auto cb = static_cast<std::size_t>(out.chrom[b]);
        if (ca == cb) {
            const auto d = static_cast<std::size_t>(
                std::abs(out.position[a] - out.position[b]));
            // per unordered pair at distance d
            out.cis[ca][d] += (upper || a <= b) ? value : 0.0;
        } else {
            out.trans[ca * n_chrom + cb] += value;
            if (upper) {
                out.trans[cb * n_chrom + ca] += value;
            }
        }
    });
    // Divide by the number of valid pairs.
    std::vector<std::vector<char>> valid_in(n_chrom);
    std::vector<double> valid_count(n_chrom, 0.0);
    for (std::size_t c = 0; c < n_chrom; ++c) {
        valid_in[c].assign(static_cast<std::size_t>(length[c]), 0);
    }
    for (std::size_t i = 0; i < n; ++i) {
        if (balancing.valid[i]) {
            valid_in[static_cast<std::size_t>(out.chrom[i])]
                    [static_cast<std::size_t>(out.position[i])] = 1;
            valid_count[static_cast<std::size_t>(out.chrom[i])] += 1.0;
        }
    }
    for (std::size_t c = 0; c < n_chrom; ++c) {
        const auto L = static_cast<std::size_t>(length[c]);
        for (std::size_t d = 0; d < L; ++d) {
            double pairs = 0.0;
            for (std::size_t p = 0; p + d < L; ++p) {
                pairs += (valid_in[c][p] && valid_in[c][p + d]) ? 1.0 : 0.0;
            }
            out.cis[c][d] = pairs > 0.0 ? out.cis[c][d] / pairs : 0.0;
        }
        for (std::size_t c2 = 0; c2 < n_chrom; ++c2) {
            if (c2 != c) {
                const double pairs = valid_count[c] * valid_count[c2];
                out.trans[c * n_chrom + c2] =
                    pairs > 0.0 ? out.trans[c * n_chrom + c2] / pairs : 0.0;
            }
        }
    }
    return out;
}

CsrMatrix correct(const CsrMatrix& matrix, const std::vector<CutInterval>& bins,
                  const Balancing& balancing, double c, double phi, double scale) {
    if (!(phi < 1.0)) {
        throw std::runtime_error("the random-ligation fraction must be below 1");
    }
    const Expected expected = expected_values(matrix, bins, balancing);
    const auto n_chrom = static_cast<std::size_t>(expected.n_chrom);
    const auto rows = static_cast<std::size_t>(matrix.rows());
    std::vector<std::int64_t> indptr(rows + 1, 0);
    std::vector<std::int32_t> indices;
    std::vector<double> data;
    indices.reserve(matrix.indices().size());
    data.reserve(matrix.data().size());
    const auto& in_ptr = matrix.indptr();
    const auto& in_idx = matrix.indices();
    const auto& in_val = matrix.data();
    for (std::size_t i = 0; i < rows; ++i) {
        if (balancing.valid[i]) {
            const auto ci = static_cast<std::size_t>(expected.chrom[i]);
            for (auto k = in_ptr[i]; k < in_ptr[i + 1]; ++k) {
                const auto j = static_cast<std::size_t>(in_idx[static_cast<std::size_t>(k)]);
                if (!balancing.valid[j]) {
                    continue;
                }
                const auto cj = static_cast<std::size_t>(expected.chrom[j]);
                const double e =
                    ci == cj ? expected.cis[ci][static_cast<std::size_t>(std::abs(
                                   expected.position[i] - expected.position[j]))]
                             : expected.trans[ci * n_chrom + cj];
                // Share of the pixel that is signal in expectation.
                const double keep = e > c ? 1.0 - c / e : 0.0;
                const double b = in_val[static_cast<std::size_t>(k)] * balancing.weights[i] *
                                 balancing.weights[j];
                const double v = b * keep / (1.0 - phi) * scale;
                if (v > 0.0) {
                    indices.push_back(static_cast<std::int32_t>(j));
                    data.push_back(v);
                }
            }
        }
        indptr[i + 1] = static_cast<std::int64_t>(data.size());
    }
    CsrMatrix out(matrix.rows(), matrix.cols(), std::move(indptr), std::move(indices),
                  std::move(data), "float64");
    out.set_symmetry(matrix.symmetry());
    return out;
}

}  // namespace hicx::random_ligation
