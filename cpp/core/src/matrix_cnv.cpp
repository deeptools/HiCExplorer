// Copy-number layer of hicMatrixStructuralVariants: see matrix_cnv.hpp and docs/tools/hicMatrixStructuralVariants.md.

#include "hicx/matrix_cnv.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>

#include "hicx/parallel.hpp"

namespace hicx::matrixcnv {

double Profile::log2_at(std::size_t chrom, std::int64_t bin) const {
    if (chrom >= segments.size()) return 0.0;
    for (const Segment& s : segments[chrom]) {
        if (bin >= s.first_bin && bin < s.end_bin) return s.log2;
    }
    return 0.0;
}

bool Profile::low_near(std::size_t chrom, std::int64_t bin, std::int64_t radius) const {
    if (chrom >= low.size()) return false;
    const std::vector<char>& v = low[chrom];
    for (std::int64_t b = std::max<std::int64_t>(0, bin - radius); b <= bin + radius && b < static_cast<std::int64_t>(v.size()); ++b) {
        if (v[static_cast<std::size_t>(b)]) return true;
    }
    return false;
}

double Profile::log2_at_bp(std::size_t chrom, std::int64_t pos) const {
    return log2_at(chrom, std::max<std::int64_t>(0, pos) / std::max<std::int64_t>(1, res));
}

std::vector<double> raw_marginals(const CoolFile& cool, unsigned threads) {
    const std::int64_t bins = cool.nbins();
    // a fixed number of row blocks, so that the sums do not depend on the threads
    constexpr std::int64_t kBlocks = 48;
    const std::int64_t rows = std::max<std::int64_t>(1, (bins + kBlocks - 1) / kBlocks);
    const std::size_t tasks = static_cast<std::size_t>((bins + rows - 1) / rows);
    std::vector<std::vector<double>> partial(tasks);
    parallel_for(tasks, threads, [&](std::size_t t) {
        const std::int64_t r0 = static_cast<std::int64_t>(t) * rows;
        const std::int64_t r1 = std::min(bins, r0 + rows);
        std::vector<double>& p = partial[t];
        p.assign(static_cast<std::size_t>(bins), 0.0);
        for_each_balanced_raw_pixel_chunk(cool, std::nullopt, r0, r1, r0, bins, [&](const RawBalancedChunk& chunk) {
            for (std::size_t k = 0; k < chunk.bin1.size(); ++k) {
                const std::int64_t i = chunk.bin1[k];
                const std::int64_t j = chunk.bin2[k];
                if (j < i) continue;
                p[static_cast<std::size_t>(i)] += chunk.raw[k];
                if (j != i) p[static_cast<std::size_t>(j)] += chunk.raw[k];
            }
        });
    });
    std::vector<double> total(static_cast<std::size_t>(bins), 0.0);
    for (const std::vector<double>& p : partial) {  // in task order
        for (std::size_t b = 0; b < total.size(); ++b) total[b] += p[b];
    }
    return total;
}

namespace {

double median_of(std::vector<double> v) {
    if (v.empty()) return 0.0;
    std::sort(v.begin(), v.end());
    const std::size_t m = v.size();
    return m % 2 ? v[m / 2] : 0.5 * (v[m / 2 - 1] + v[m / 2]);
}

struct Piece {
    std::int64_t a = 0, b = 0;  // indices into the valid-bin series [a, b)
    double sum = 0;
};

// Penalised least squares by optimal partitioning: the segmentation of y that minimises the sum of squared deviations
// from the segment means plus `penalty` per segment, with segments of at least `min_len` points.
std::vector<std::int64_t> optimal_partition(const std::vector<double>& y, double penalty, std::int64_t min_len) {
    const std::int64_t n = static_cast<std::int64_t>(y.size());
    std::vector<double> s1(static_cast<std::size_t>(n) + 1, 0.0), s2(static_cast<std::size_t>(n) + 1, 0.0);
    for (std::int64_t i = 0; i < n; ++i) {
        s1[static_cast<std::size_t>(i) + 1] = s1[static_cast<std::size_t>(i)] + y[static_cast<std::size_t>(i)];
        s2[static_cast<std::size_t>(i) + 1] = s2[static_cast<std::size_t>(i)] + y[static_cast<std::size_t>(i)] * y[static_cast<std::size_t>(i)];
    }
    const auto cost = [&](std::int64_t a, std::int64_t b) {
        const double len = static_cast<double>(b - a);
        const double sum = s1[static_cast<std::size_t>(b)] - s1[static_cast<std::size_t>(a)];
        return s2[static_cast<std::size_t>(b)] - s2[static_cast<std::size_t>(a)] - sum * sum / len;
    };
    std::vector<double> best(static_cast<std::size_t>(n) + 1, std::numeric_limits<double>::infinity());
    std::vector<std::int64_t> from(static_cast<std::size_t>(n) + 1, 0);
    best[0] = -penalty;
    for (std::int64_t t = min_len; t <= n; ++t) {
        double bv = std::numeric_limits<double>::infinity();
        std::int64_t bs = 0;
        for (std::int64_t s = 0; s + min_len <= t; ++s) {
            if (s != 0 && s < min_len) continue;
            const double f = best[static_cast<std::size_t>(s)];
            if (!std::isfinite(f)) continue;
            const double v = f + cost(s, t) + penalty;
            if (v < bv) {  // the earliest start wins a tie
                bv = v;
                bs = s;
            }
        }
        best[static_cast<std::size_t>(t)] = bv;
        from[static_cast<std::size_t>(t)] = bs;
    }
    std::vector<std::int64_t> cuts;  // segment starts, ascending
    for (std::int64_t t = n; t > 0; t = from[static_cast<std::size_t>(t)]) cuts.push_back(from[static_cast<std::size_t>(t)]);
    std::reverse(cuts.begin(), cuts.end());
    return cuts;
}

}  // namespace

Profile segment_coverage(const std::vector<double>& coverage, const std::vector<std::string>& names,
                         const std::vector<std::int64_t>& lengths, const std::vector<std::int64_t>& first_bin,
                         std::int64_t res, const Options& options, unsigned threads) {
    Profile profile;
    profile.res = res;
    profile.names = names;
    profile.lengths = lengths;
    const std::size_t nc = names.size();
    profile.segments.assign(nc, {});
    profile.low.assign(nc, {});
    std::vector<double> positive;
    for (const double c : coverage) {
        if (c > 0) positive.push_back(c);
    }
    const double median = median_of(positive);
    if (!(median > 0)) return profile;
    const double floor_cov = options.min_coverage * median;
    constexpr double kClipLo = -3.0, kClipHi = 4.0;

    // the log2 series of every chromosome over its valid bins
    struct Series {
        std::vector<std::int64_t> bin;  // chromosome-local
        std::vector<double> y;          // log2 relative to the genome median, not clipped
    };
    std::vector<Series> series(nc);
    std::vector<double> diffs;
    for (std::size_t c = 0; c < nc; ++c) {
        const std::int64_t n = first_bin[c + 1] - first_bin[c];
        for (std::int64_t b = 0; b < n; ++b) {
            const double cov = coverage[static_cast<std::size_t>(first_bin[c] + b)];
            if (cov < floor_cov) {
                profile.low[c].resize(static_cast<std::size_t>(n), 0);
                profile.low[c][static_cast<std::size_t>(b)] = 1;
                continue;
            }
            series[c].bin.push_back(b);
            series[c].y.push_back(std::log2(cov / median));
        }
        for (std::size_t k = 1; k < series[c].y.size(); ++k) {
            if (series[c].bin[k] == series[c].bin[k - 1] + 1) diffs.push_back(series[c].y[k] - series[c].y[k - 1]);
        }
    }
    // noise: the spread of the differences of neighbouring bins is not affected by steps
    {
        const double med = median_of(diffs);
        for (double& d : diffs) d = std::fabs(d - med);
        profile.sigma = std::max(0.02, 1.4826 * median_of(diffs) / std::sqrt(2.0));
    }
    double total_valid = 0;
    for (const Series& s : series) total_valid += static_cast<double>(s.y.size());
    const double penalty = options.penalty * profile.sigma * profile.sigma * std::log(std::max(2.0, total_valid));

    parallel_for(nc, threads, [&](std::size_t c) {
        const Series& s = series[c];
        const std::int64_t n = static_cast<std::int64_t>(s.y.size());
        const std::int64_t chrom_bins = first_bin[c + 1] - first_bin[c];
        std::vector<Segment>& out = profile.segments[c];
        if (n == 0) {
            out.push_back({0, chrom_bins, 0.0, 0});
            return;
        }
        std::vector<double> clipped(s.y.size());
        for (std::size_t k = 0; k < clipped.size(); ++k) clipped[k] = std::clamp(s.y[k], kClipLo, kClipHi);
        std::vector<std::int64_t> cuts = n >= 2 * options.min_bins ? optimal_partition(clipped, penalty, options.min_bins)
                                                                    : std::vector<std::int64_t>{0};
        std::vector<Piece> pieces;
        for (std::size_t k = 0; k < cuts.size(); ++k) {
            Piece p;
            p.a = cuts[k];
            p.b = k + 1 < cuts.size() ? cuts[k + 1] : n;
            for (std::int64_t i = p.a; i < p.b; ++i) p.sum += clipped[static_cast<std::size_t>(i)];
            pieces.push_back(p);
        }
        const auto mean = [](const Piece& p) { return p.sum / static_cast<double>(p.b - p.a); };
        // merge the neighbours with the smallest difference of the means while it is below the minimal step
        while (pieces.size() > 1) {
            std::size_t at = 0;
            double smallest = std::numeric_limits<double>::infinity();
            for (std::size_t k = 0; k + 1 < pieces.size(); ++k) {
                const double d = std::fabs(mean(pieces[k]) - mean(pieces[k + 1]));
                if (d < smallest) {
                    smallest = d;
                    at = k;
                }
            }
            if (smallest >= options.min_step) break;
            pieces[at].b = pieces[at + 1].b;
            pieces[at].sum += pieces[at + 1].sum;
            pieces.erase(pieces.begin() + static_cast<std::ptrdiff_t>(at) + 1);
        }
        for (std::size_t k = 0; k < pieces.size(); ++k) {
            Segment seg;
            // the bins between two segments (masked) are shared at the middle
            const std::int64_t first_valid = s.bin[static_cast<std::size_t>(pieces[k].a)];
            const std::int64_t last_valid = s.bin[static_cast<std::size_t>(pieces[k].b - 1)];
            if (k == 0) {
                seg.first_bin = 0;
            } else {
                const std::int64_t prev_last = s.bin[static_cast<std::size_t>(pieces[k - 1].b - 1)];
                seg.first_bin = prev_last + 1 + (first_valid - prev_last - 1) / 2;
            }
            seg.end_bin = chrom_bins;
            (void)last_valid;
            std::vector<double> v(s.y.begin() + pieces[k].a, s.y.begin() + pieces[k].b);
            seg.log2 = median_of(v);
            seg.valid_bins = pieces[k].b - pieces[k].a;
            out.push_back(seg);
        }
        for (std::size_t k = 0; k + 1 < out.size(); ++k) out[k].end_bin = out[k + 1].first_bin;
    });
    // the baseline of two copies: the median of the segment levels weighted by their valid bins
    std::vector<std::pair<double, std::int64_t>> levels;
    std::int64_t weight = 0;
    for (const auto& v : profile.segments) {
        for (const Segment& s : v) {
            levels.emplace_back(s.log2, s.valid_bins);
            weight += s.valid_bins;
        }
    }
    std::sort(levels.begin(), levels.end());
    double base = 0;
    std::int64_t run = 0;
    for (const auto& [lv, w] : levels) {
        run += w;
        if (2 * run >= weight) {
            base = lv;
            break;
        }
    }
    profile.baseline = base;
    profile.chrom_log2.assign(nc, 0.0);
    for (std::size_t c = 0; c < nc; ++c) {
        for (Segment& s : profile.segments[c]) s.log2 -= base;
        std::vector<std::pair<double, std::int64_t>> own;
        std::int64_t total = 0;
        for (const Segment& s : profile.segments[c]) {
            own.emplace_back(s.log2, s.valid_bins);
            total += s.valid_bins;
        }
        std::sort(own.begin(), own.end());
        std::int64_t acc = 0;
        for (const auto& [lv, w] : own) {
            acc += w;
            if (2 * acc >= total) {
                profile.chrom_log2[c] = lv;
                break;
            }
        }
    }
    return profile;
}

std::string to_bedgraph(const Profile& profile) {
    std::string out = "track type=bedGraph name=\"hicMatrixStructuralVariants_copy_ratio\" description=\"copy ratio relative to the genome median, bins of " +
                      std::to_string(profile.res) + " bp\"\n";
    char buf[64];
    for (std::size_t c = 0; c < profile.segments.size(); ++c) {
        for (const Segment& s : profile.segments[c]) {
            const std::int64_t start = s.first_bin * profile.res;
            const std::int64_t end = std::min(profile.lengths[c], s.end_bin * profile.res);
            std::snprintf(buf, sizeof buf, "%.4f", std::exp2(s.log2));
            out += profile.names[c] + "\t" + std::to_string(start) + "\t" + std::to_string(end) + "\t" + buf + "\n";
        }
    }
    return out;
}

}  // namespace hicx::matrixcnv
