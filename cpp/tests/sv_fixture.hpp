// Synthetic balanced coolers for the hicMatrixStructuralVariants tests (test only, not shipped).
//
// Three chromosomes (chrA 40 Mb, chrB 30 Mb, chrC 30 Mb). The mean contact count
// of a pair of 50 kb bins is A / (distance in bins + 1) in cis and T in trans.
// Events are inserted by raising the mean of the pixels around the junction corner
// to A / (derivative distance + 1), the contacts of a joined sequence. Raw counts are
// Poisson draws scaled by a per-bin bias, the balancing weight is 1 / bias, and a few
// bins have a NaN weight (masked). A coarse cooler (250 kb) is built from the same
// means. Both are written through hicx::write_cool.

#ifndef HICX_TESTS_SV_FIXTURE_HPP
#define HICX_TESTS_SV_FIXTURE_HPP

#include <cmath>
#include <cstdint>
#include <random>
#include <string>
#include <vector>

#include "hicx/cool_adapter.hpp"

namespace svfixture {

struct Breakend {
    int chrom;
    std::int64_t bin;  // fine (50 kb) bin within the chromosome
    char side;
};
struct Event {
    std::string name;
    Breakend a, b;
    std::int64_t max_db = -1;  // the joined sequence on side b is this many bins long (an insertion); -1: unlimited
};

inline const std::vector<std::string> kChroms = {"chrA", "chrB", "chrC"};
inline const std::vector<std::int64_t> kLengths = {40000000, 30000000, 30000000};
constexpr std::int64_t kFine = 50000;
constexpr std::int64_t kCoarse = 250000;

// Junction coordinates (0-based breakends) of an event, in bp.
inline std::int64_t pos_of(const Breakend& e) { return e.side == 'L' ? (e.bin + 1) * kFine - 1 : e.bin * kFine; }

inline std::vector<Event> events() {
    // every junction lies on a boundary between two 250 kb bins (a multiple of five 50 kb bins)
    return {
        {"recip1", {0, 204, 'L'}, {1, 245, 'R'}},
        {"recip2", {0, 205, 'R'}, {1, 244, 'L'}},
        {"oneside", {1, 404, 'L'}, {2, 305, 'R'}},
        {"del5Mb", {0, 559, 'L'}, {0, 660, 'R'}},
        {"inv3Mb_LL", {2, 149, 'L'}, {2, 209, 'L'}},
        {"inv3Mb_RR", {2, 150, 'R'}, {2, 210, 'R'}},
    };
}

// A 5 Mb segment (chrB bins 100 to 199) inserted into chrA between bins 599 and 600: two junctions.
inline std::vector<Event> insertion_events() {
    return {
        {"ins_left", {0, 599, 'L'}, {1, 100, 'R'}, 99},
        {"ins_right", {0, 600, 'R'}, {1, 199, 'L'}, 99},
    };
}

inline std::int64_t chrom_start(int chrom) {
    std::int64_t s = 0;
    for (int c = 0; c < chrom; ++c) s += kLengths[static_cast<std::size_t>(c)] / kFine;
    return s;
}

// Writes <prefix>.50000.cool and <prefix>.250000.cool.
// `artefacts` adds an isolated hot pixel (chrA 100 x chrC 400) and a narrow stripe (chrB bin 300 against
// chrC bins 200 to 259) that are not structural variants.
// `scenario` 1 inserts the segment of insertion_events() instead of events(); 2 adds a flat telomere-telomere contact block;
// 3 adds a copy-number loss and a gain (bins that scale all their contacts).
inline void write_pair(const std::string& prefix, bool with_events, std::uint64_t seed, bool artefacts = false, int scenario = 0) {
    const std::int64_t nf = chrom_start(3);
    std::vector<int> chrom_of(static_cast<std::size_t>(nf));
    for (int c = 0; c < 3; ++c) {
        for (std::int64_t b = chrom_start(c); b < chrom_start(c + 1); ++b) chrom_of[static_cast<std::size_t>(b)] = c;
    }
    const double A = 300.0, T = 0.15;
    std::vector<double> mean(static_cast<std::size_t>(nf * nf), 0.0);
    auto at = [&](std::int64_t i, std::int64_t j) -> double& {
        return mean[static_cast<std::size_t>(std::min(i, j) * nf + std::max(i, j))];
    };
    for (std::int64_t i = 0; i < nf; ++i) {
        for (std::int64_t j = i; j < nf; ++j) {
            at(i, j) = chrom_of[static_cast<std::size_t>(i)] == chrom_of[static_cast<std::size_t>(j)]
                           ? A / static_cast<double>(j - i + 1)
                           : T;
        }
    }
    if (with_events) {
        const std::int64_t W = 400;  // 20 Mb: the field fades into the background without an edge
        for (const Event& e : (scenario == 1 ? insertion_events() : events())) {
            // contact scale of the joined sequence: the near-diagonal scale in cis, weaker in trans
            const double Ae = e.a.chrom == e.b.chrom ? A : 40.0;
            const std::int64_t ia = chrom_start(e.a.chrom) + e.a.bin;
            const std::int64_t ib = chrom_start(e.b.chrom) + e.b.bin;
            for (std::int64_t da = 0; da <= W; ++da) {
                for (std::int64_t db = 0; db <= W; ++db) {
                    const std::int64_t i = ia + (e.a.side == 'L' ? -da : da);
                    const std::int64_t j = ib + (e.b.side == 'L' ? -db : db);
                    if ((e.max_db >= 0 && db > e.max_db) || da + db > W || i < 0 || j < 0 || i >= nf || j >= nf) continue;
                    if (chrom_of[static_cast<std::size_t>(i)] != e.a.chrom || chrom_of[static_cast<std::size_t>(j)] != e.b.chrom) continue;
                    double& m = at(i, j);
                    m = std::max(m, Ae / static_cast<double>(da + db + 1));
                }
            }
        }
    }
    if (scenario == 3) {
        // a heterozygous loss of chrA bins 560 to 659 (the segment that del5Mb removes from one copy) and a gain of one
        // copies (4 instead of 2) of chrC bins 400 to 499: all contacts of the bins scale with their copy number
        const std::int64_t d0 = chrom_start(0) + 560, d1 = chrom_start(0) + 660;
        const std::int64_t g0 = chrom_start(2) + 400, g1 = chrom_start(2) + 500;
        const auto copies = [&](std::int64_t b) { return (b >= d0 && b < d1) ? 0.5 : ((b >= g0 && b < g1) ? 2.0 : 1.0); };
        for (std::int64_t i = 0; i < nf; ++i) {
            for (std::int64_t j = i; j < nf; ++j) {
                // cis contacts of a segment scale with its copy number (they join sequence of one homologue), trans with both
                const bool cis = chrom_of[static_cast<std::size_t>(i)] == chrom_of[static_cast<std::size_t>(j)];
                at(i, j) *= cis ? std::sqrt(copies(i) * copies(j)) : copies(i) * copies(j);
            }
        }
    }
    if (scenario == 2) {
        // contacts between the first 1.5 Mb of chrA, the last 1.5 Mb of chrB and the first 1.5 Mb of chrC
        const std::int64_t span = 30;
        for (std::int64_t u = 0; u < span; ++u) {
            for (std::int64_t v = 0; v < span; ++v) {
                at(chrom_start(0) + u, chrom_start(1) + (chrom_start(2) - chrom_start(1)) - 1 - v) = 4.0;
                at(chrom_start(0) + u, chrom_start(2) + v) = 4.0;
                at(chrom_start(1) + (chrom_start(2) - chrom_start(1)) - 1 - u, chrom_start(2) + v) = 4.0;
            }
        }
    }
    if (artefacts) {
        at(chrom_start(0) + 100, chrom_start(2) + 400) = 600.0;
        for (std::int64_t k = 200; k < 260; ++k) at(chrom_start(1) + 300, chrom_start(2) + k) = 40.0;
    }
    // masked bins (fine numbering): the start of chrA and a 4 bin gap standing in for a centromere
    auto masked_fine = [&](std::int64_t b) { return b < 3 || (b >= 380 && b < 384); };

    for (const std::int64_t res : {kFine, kCoarse}) {
        const std::int64_t f = res / kFine;
        std::vector<std::int64_t> bins_of;  // bins per chromosome at this resolution
        std::int64_t n = 0;
        for (int c = 0; c < 3; ++c) {
            bins_of.push_back(kLengths[static_cast<std::size_t>(c)] / res);
            n += bins_of.back();
        }
        std::mt19937_64 rng(seed + static_cast<std::uint64_t>(res));
        std::normal_distribution<double> norm(0.0, 0.25);
        std::vector<double> bias(static_cast<std::size_t>(n));
        for (double& b : bias) b = std::exp(norm(rng));
        std::vector<char> masked(static_cast<std::size_t>(n), 0);
        for (std::int64_t b = 0; b < n; ++b) {
            for (std::int64_t k = 0; k < f; ++k) {
                if (b < bins_of[0] && masked_fine(b * f + k)) masked[static_cast<std::size_t>(b)] = 1;
            }
        }
        // the first bin of every chromosome pair of coarse bins mean is the sum of the fine means
        hicx::MatrixData data;
        std::vector<std::int32_t> row, col;
        std::vector<double> value;
        std::vector<double> weight(static_cast<std::size_t>(n));
        for (std::int64_t b = 0; b < n; ++b) {
            weight[static_cast<std::size_t>(b)] = masked[static_cast<std::size_t>(b)] ? std::nan("") : 1.0 / bias[static_cast<std::size_t>(b)];
        }
        // fine bin offset of a coarse bin: chromosome starts are multiples of f
        auto fine_of = [&](std::int64_t b) {
            if (f == 1) return b;
            std::int64_t c = 0, acc = 0;
            while (c < 2 && b >= acc + bins_of[static_cast<std::size_t>(c)]) acc += bins_of[static_cast<std::size_t>(c++)];
            return chrom_start(static_cast<int>(c)) + (b - acc) * f;
        };
        for (std::int64_t i = 0; i < n; ++i) {
            if (masked[static_cast<std::size_t>(i)]) continue;
            for (std::int64_t j = i; j < n; ++j) {
                if (masked[static_cast<std::size_t>(j)]) continue;
                double m = 0;
                for (std::int64_t a = 0; a < f; ++a) {
                    for (std::int64_t b = 0; b < f; ++b) {
                        const std::int64_t fi = fine_of(i) + a, fj = fine_of(j) + b;
                        if (fi <= fj) m += at(fi, fj);
                        else m += at(fj, fi);
                    }
                }
                if (i == j) m = m / 2 + 0;  // symmetric double count on the diagonal bin
                m *= bias[static_cast<std::size_t>(i)] * bias[static_cast<std::size_t>(j)];
                std::poisson_distribution<int> poisson(m);
                const int count = poisson(rng);
                if (count > 0) {
                    row.push_back(static_cast<std::int32_t>(i));
                    col.push_back(static_cast<std::int32_t>(j));
                    value.push_back(count * weight[static_cast<std::size_t>(i)] * weight[static_cast<std::size_t>(j)]);
                }
            }
        }
        data.matrix = hicx::CsrMatrix::from_coo(n, n, row, col, std::move(value), "float64");
        std::int64_t b = 0;
        for (int c = 0; c < 3; ++c) {
            for (std::int64_t k = 0; k < bins_of[static_cast<std::size_t>(c)]; ++k, ++b) {
                data.cut_intervals.push_back(hicx::CutInterval{kChroms[static_cast<std::size_t>(c)], k * res, (k + 1) * res, 1.0, ""});
            }
        }
        data.correction_factors = weight;
        hicx::CoolSaveOptions options;
        options.enforce_integer = true;
        options.creation_date = "2026-11-11T00:00:00.000000";
        hicx::write_cool(prefix + "." + std::to_string(res) + ".cool", data, options);
    }
}

}  // namespace svfixture

#endif
