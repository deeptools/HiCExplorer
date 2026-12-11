// hicMatrixStructuralVariants: see matrix_sv.hpp and docs/tools/hicMatrixStructuralVariants.md.

#include "hicx/matrix_sv.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <sstream>
#include <span>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

#include "hicx/cool_adapter.hpp"
#include "hicx/matrix_cnv.hpp"
#include "hicx/matrix_qc.hpp"
#include "hicx/parallel.hpp"
#include "hicx/read_bed.hpp"
#include "hicx/stats_ops.hpp"
#include "hicx/version.hpp"

namespace hicx::matrixsv {

namespace {

using std::int64_t;
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr int kL = 0;
constexpr int kR = 1;

// ---------------------------------------------------------------------------------------------
// Junction input

struct Junction {
    std::string chrom1;
    int64_t pos1 = 0;
    int side1 = kL;
    std::string chrom2;
    int64_t pos2 = 0;
    int side2 = kL;
    std::string type;
    int64_t support = 1;
    std::string partners1 = "NA";
    std::string partners2 = "NA";
    std::vector<std::string> extra;
};

struct JunctionTable {
    std::vector<Junction> junctions;
    std::vector<std::string> extra_names;
};

[[noreturn]] void fail(const std::string& message) { throw std::runtime_error(message); }

int64_t parse_int(const std::string& text, const std::string& what) {
    char* end = nullptr;
    const double value = std::strtod(text.c_str(), &end);
    if (end == text.c_str() || !std::isfinite(value)) {
        fail("cannot read " + what + " from '" + text + "'");
    }
    return static_cast<int64_t>(std::llround(value));
}

int parse_side(const std::string& text) {
    if (text == "L") return kL;
    if (text == "R") return kR;
    fail("a side must be L or R, found '" + text + "'");
}

char side_char(int side) { return side == kL ? 'L' : 'R'; }

JunctionTable read_junctions(const std::string& path, const std::string& format) {
    std::ifstream in(path);
    if (!in) {
        fail("cannot read the junction file " + path);
    }
    JunctionTable table;
    const bool bedpe = format == "bedpe";
    std::string line;
    std::vector<std::string> header;
    size_t line_number = 0;
    while (std::getline(in, line)) {
        ++line_number;
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (readbed::is_comment_line(line)) continue;
        const std::vector<std::string> f = readbed::split_line(line, false);
        const std::string where = path + " line " + std::to_string(line_number);
        if (!bedpe && f[0] == "chrom1") {
            header = f;
            continue;
        }
        Junction j;
        if (bedpe) {
            if (f.size() < 10) fail(where + ": a BEDPE line needs 10 columns");
            // A breakend at the interval of the pair: side L (strand +) is the bin end - 1,
            // side R (strand -) the interval start, so a one-base interval keeps its base.
            j.side1 = f[8] == "+" ? kL : (f[8] == "-" ? kR : -1);
            j.side2 = f[9] == "+" ? kL : (f[9] == "-" ? kR : -1);
            if (j.side1 < 0 || j.side2 < 0) fail(where + ": the strands must be + or -");
            j.chrom1 = f[0];
            j.chrom2 = f[3];
            j.pos1 = parse_int(j.side1 == kL ? f[2] : f[1], "a position");
            if (j.side1 == kL) --j.pos1;
            j.pos2 = parse_int(j.side2 == kL ? f[5] : f[4], "a position");
            if (j.side2 == kL) --j.pos2;
            double score = 1;
            char* end = nullptr;
            const double s = std::strtod(f[7].c_str(), &end);
            if (end != f[7].c_str() && std::isfinite(s)) score = s;
            j.support = static_cast<int64_t>(std::llround(score));
            j.type = "NA";
            j.extra.push_back(f[6]);
            for (size_t k = 10; k < f.size(); ++k) j.extra.push_back(f[k]);
            if (table.extra_names.empty()) {
                table.extra_names.push_back("name");
                for (size_t k = 10; k < f.size(); ++k) table.extra_names.push_back("bedpe" + std::to_string(k));
            }
        } else {
            if (f.size() < 8) fail(where + ": a junction line needs at least 8 columns");
            j.chrom1 = f[0];
            j.pos1 = parse_int(f[1], "pos1");
            j.side1 = parse_side(f[2]);
            j.chrom2 = f[3];
            j.pos2 = parse_int(f[4], "pos2");
            j.side2 = parse_side(f[5]);
            j.type = f[6];
            j.support = parse_int(f[7], "support_dedup");
            if (f.size() > 10) j.partners1 = f[10];
            if (f.size() > 11) j.partners2 = f[11];
            std::vector<size_t> passthrough = {8, 9};
            for (size_t k = 12; k < std::max<size_t>(f.size(), header.size()); ++k) passthrough.push_back(k);
            for (const size_t k : passthrough) {
                j.extra.push_back(k < f.size() ? f[k] : "NA");
            }
            if (table.extra_names.empty()) {
                for (const size_t k : passthrough) {
                    table.extra_names.push_back(k < header.size() && !header[k].empty()
                                                    ? header[k]
                                                    : (k == 8 ? "support_reads"
                                                              : (k == 9 ? "gap" : "extra" + std::to_string(k))));
                }
            }
        }
        table.junctions.push_back(std::move(j));
    }
    return table;
}

// ---------------------------------------------------------------------------------------------
// One resolution: layout, weights, expected values

struct Sums {
    double o = 0;  // balanced observed
    double e = 0;  // expected (balanced scale)
    double r = 0;  // raw observed
    double q = 0;  // expected on the raw scale
    double v = 0;  // valid pixel positions
};

Sums operator+(const Sums& a, const Sums& b) {
    return {a.o + b.o, a.e + b.e, a.r + b.r, a.q + b.q, a.v + b.v};
}
Sums operator-(const Sums& a, const Sums& b) {
    return {a.o - b.o, a.e - b.e, a.r - b.r, a.q - b.q, a.v - b.v};
}

struct Resolution {
    int64_t res = 0;
    std::string uri;
    std::shared_ptr<CoolFile> cool;
    matrixqc::Layout layout;
    std::optional<CoolCorrection> correction;
    std::vector<double> mult;     // balanced = raw * mult_i * mult_j; 0 for a masked bin
    std::vector<char> valid;
    std::vector<int> chrom_of_bin;
    std::vector<double> diag_expected;   // by offset in bins
    std::vector<double> trans_expected;  // chromosome a * nchrom + b
    int n = 5;
    int k = 1;  // the k x k pixels closest to the corner of a quadrant are left out of its statistics
    // A rescued resolution uses the bins that the balancing masked but whose raw coverage is sufficient, with a weight
    // that comes from the coverage; its pixels are read raw and balanced here (rescued: the correction is not used).
    bool rescued = false;

    // The chromosomes are numbered as in the matrix of the first (finest) resolution; a chromosome
    // that this file lacks has no bins.
    std::vector<int64_t> cfirst, cbins, clen;
    [[nodiscard]] size_t nchrom() const { return cbins.size(); }
    [[nodiscard]] int64_t chrom_bins(size_t c) const { return cbins[c]; }
    [[nodiscard]] int64_t first(size_t c) const { return cfirst[c]; }
    [[nodiscard]] int64_t length(size_t c) const { return clen[c]; }
};

struct Config {
    Options opt;
    std::vector<Resolution> res;  // ascending bin size
    std::vector<std::string> chroms;
    std::optional<matrixcnv::Profile> cn;  // copy-number segments; the chromosomes are numbered as in chroms

    // log2 ratio of the segment on the kept (kept = true) or on the lost side of a breakend; `bins` copy-number bins away
    // from it, which keeps a breakend that is a bin or two off the segment boundary on its side
    [[nodiscard]] double cn_side(int chrom, int64_t pos, int side, bool kept, int bins = 2) const {
        if (!cn.has_value() || chrom < 0 || static_cast<size_t>(chrom) >= cn->segments.size()) return std::numeric_limits<double>::quiet_NaN();
        const int64_t shift = bins * cn->res;
        const bool right = (side == kR) == kept;  // kept side R, or the lost side of a side L
        return cn->log2_at_bp(static_cast<size_t>(chrom), std::clamp<int64_t>(right ? pos + shift : pos - shift, 0, cn->lengths[static_cast<size_t>(chrom)] - 1));
    }
    // both breakends keep a segment that is a local gain: at least cnv_gain_log2 (log2) above the genome and above the
    // median level of its chromosome. A whole chromosome that is gained is not a local gain.
    [[nodiscard]] bool amplified(int ca, int64_t pa, int sa, int cb, int64_t pb, int sb) const {
        if (!cn.has_value()) return false;
        const auto gained = [&](int chrom, int64_t pos, int side) {
            const double kept = cn_side(chrom, pos, side, true);
            return std::isfinite(kept) && kept >= opt.cnv_gain_log2 && kept - cn->chrom_log2[static_cast<size_t>(chrom)] >= opt.cnv_gain_log2;
        };
        return gained(ca, pa, sa) && gained(cb, pb, sb);
    }
};

void load_resolution(Resolution& rd, const Options& opt, unsigned threads, const std::vector<std::string>& master) {
    rd.cool = std::make_shared<CoolFile>(rd.uri);
    const std::optional<matrixqc::Layout> layout = matrixqc::layout_of(*rd.cool);
    if (!layout.has_value()) fail(rd.uri + ": the bins are not of a fixed size");
    rd.layout = *layout;
    rd.res = layout->resolution;
    CoolLoadOptions load;
    load.correction_factor_table = opt.weight_column;
    rd.correction = cool_correction(*rd.cool, load);
    if (!rd.correction.has_value()) {
        fail(rd.uri + ": no balancing weights in the bin column '" + opt.weight_column +
             "'; hicMatrixStructuralVariants scores balanced matrices");
    }
    const int64_t bins = layout->bins();
    rd.mult.assign(static_cast<size_t>(bins), 0.0);
    rd.valid.assign(static_cast<size_t>(bins), 0);
    const bool divide = rd.correction->op == '/';
    for (int64_t b = 0; b < bins; ++b) {
        const double f = rd.correction->factors[static_cast<size_t>(b)];
        if (std::isfinite(f) && f > 0) {
            rd.mult[static_cast<size_t>(b)] = divide ? 1.0 / f : f;
            rd.valid[static_cast<size_t>(b)] = 1;
        }
    }
    const size_t nc = layout->names.size();
    const auto local_bins = [&](size_t c) { return layout->first_bin[c + 1] - layout->first_bin[c]; };
    rd.chrom_of_bin.assign(static_cast<size_t>(bins), 0);
    for (size_t c = 0; c < nc; ++c) {
        for (int64_t b = layout->first_bin[c]; b < layout->first_bin[c + 1]; ++b) {
            rd.chrom_of_bin[static_cast<size_t>(b)] = static_cast<int>(c);
        }
    }

    // Expected values. Row blocks of a size that depends only on the file (about 4e6 pixels), so that the sums, and with them the
    // output, do not depend on the number of threads.
    const double avg_px = static_cast<double>(std::max<int64_t>(1, rd.cool->nnz())) / static_cast<double>(std::max<int64_t>(1, bins));
    const int64_t kRows = std::clamp<int64_t>(static_cast<int64_t>(4.0e6 / std::max(1.0, avg_px)), 64, 8192);
    struct Task {
        size_t chrom;
        int64_t r0, r1;
    };
    std::vector<Task> tasks;
    for (size_t c = 0; c < nc; ++c) {
        for (int64_t r = layout->first_bin[c]; r < layout->first_bin[c + 1]; r += kRows) {
            tasks.push_back({c, r, std::min(r + kRows, layout->first_bin[c + 1])});
        }
    }
    struct Partial {
        std::vector<double> diag;
        std::vector<double> trans;
    };
    std::vector<Partial> partial(tasks.size());
    parallel_for(tasks.size(), threads, [&](size_t t) {
        const Task& task = tasks[t];
        Partial& p = partial[t];
        const int64_t first = layout->first_bin[task.chrom];
        p.diag.assign(static_cast<size_t>(local_bins(task.chrom)), 0.0);
        p.trans.assign(nc, 0.0);
        for_each_balanced_raw_pixel_chunk(
            *rd.cool, rd.correction, task.r0, task.r1, first, bins, [&](const RawBalancedChunk& chunk) {
                for (size_t k = 0; k < chunk.bin1.size(); ++k) {
                    const int64_t i = chunk.bin1[k];
                    const int64_t j = chunk.bin2[k];
                    if (j < i) continue;
                    const int cj = rd.chrom_of_bin[static_cast<size_t>(j)];
                    if (static_cast<size_t>(cj) == task.chrom) {
                        p.diag[static_cast<size_t>(j - i)] += chunk.balanced[k];
                    } else {
                        p.trans[static_cast<size_t>(cj)] += chunk.balanced[k];
                    }
                }
            });
    });
    std::vector<double> diag_sum;
    std::vector<double> trans_sum(nc * nc, 0.0);
    {
        size_t t = 0;
        for (size_t c = 0; c < nc; ++c) {
            std::vector<double> chrom_diag(static_cast<size_t>(local_bins(c)), 0.0);
            for (; t < tasks.size() && tasks[t].chrom == c; ++t) {
                for (size_t k = 0; k < chrom_diag.size(); ++k) chrom_diag[k] += partial[t].diag[k];
                for (size_t d = 0; d < nc; ++d) trans_sum[c * nc + d] += partial[t].trans[d];
            }
            if (diag_sum.size() < chrom_diag.size()) diag_sum.resize(chrom_diag.size(), 0.0);
            for (size_t k = 0; k < chrom_diag.size(); ++k) diag_sum[k] += chrom_diag[k];
        }
    }
    // Pixel positions with both bins valid, per offset: integers, so the order does not matter.
    const size_t longest = diag_sum.size();
    std::vector<int64_t> diag_count(longest, 0);
    constexpr size_t kOffsets = 512;
    const size_t slices = (longest + kOffsets - 1) / kOffsets;
    std::vector<std::vector<int64_t>> slice_count(slices);
    parallel_for(slices, threads, [&](size_t s) {
        const size_t k0 = s * kOffsets;
        const size_t k1 = std::min(longest, k0 + kOffsets);
        slice_count[s].assign(k1 - k0, 0);
        for (size_t c = 0; c < nc; ++c) {
            const char* v = rd.valid.data() + layout->first_bin[c];
            const size_t len = static_cast<size_t>(local_bins(c));
            for (size_t k = k0; k < k1 && k < len; ++k) {
                int64_t count = 0;
                for (size_t i = 0; i + k < len; ++i) count += v[i] & v[i + k];
                slice_count[s][k - k0] += count;
            }
        }
    });
    rd.diag_expected.assign(longest, 0.0);
    for (size_t s = 0; s < slices; ++s) {
        for (size_t k = 0; k < slice_count[s].size(); ++k) diag_count[s * kOffsets + k] = slice_count[s][k];
    }
    for (size_t k = 0; k < longest; ++k) {
        rd.diag_expected[k] = diag_count[k] > 0 ? diag_sum[k] / static_cast<double>(diag_count[k]) : 0.0;
    }
    std::vector<int64_t> valid_bins(nc, 0);
    for (size_t c = 0; c < nc; ++c) {
        for (int64_t b = layout->first_bin[c]; b < layout->first_bin[c + 1]; ++b) {
            valid_bins[c] += rd.valid[static_cast<size_t>(b)];
        }
    }
    std::vector<double> local_trans(nc * nc, 0.0);
    for (size_t a = 0; a < nc; ++a) {
        for (size_t b = a + 1; b < nc; ++b) {
            const double pairs = static_cast<double>(valid_bins[a]) * static_cast<double>(valid_bins[b]);
            local_trans[a * nc + b] = pairs > 0 ? trans_sum[a * nc + b] / pairs : 0.0;
        }
    }
    // renumber the chromosomes as in the master list
    const size_t mc = master.size();
    rd.cfirst.assign(mc, 0);
    rd.cbins.assign(mc, 0);
    rd.clen.assign(mc, 0);
    std::vector<int> local_of(mc, -1);
    for (size_t m = 0; m < mc; ++m) {
        for (size_t c = 0; c < nc; ++c) {
            if (layout->names[c] == master[m]) {
                local_of[m] = static_cast<int>(c);
                rd.cfirst[m] = layout->first_bin[c];
                rd.cbins[m] = local_bins(c);
                rd.clen[m] = layout->lengths[c];
            }
        }
    }
    rd.trans_expected.assign(mc * mc, 0.0);
    for (size_t a = 0; a < mc; ++a) {
        for (size_t b = 0; b < mc; ++b) {
            if (local_of[a] >= 0 && local_of[b] >= 0) {
                rd.trans_expected[a * mc + b] = local_trans[static_cast<size_t>(local_of[a]) * nc + static_cast<size_t>(local_of[b])];
            }
        }
    }
}

// The resolution with the bins that the balancing masked but whose coverage is at least `fraction` of the median
// coverage taken back: their multiplier is alpha / coverage, with alpha the median of multiplier x coverage over the
// bins of the balancing, which is what the balancing gives a bin of that coverage. The expected values stay those
// of the balanced bins. A copy loss, which the balancing masks, then keeps its quadrants.
Resolution make_rescued(const Resolution& rd, const std::vector<double>& coverage, double fraction) {
    Resolution out = rd;
    out.rescued = true;
    std::vector<double> cov_valid, ratio;
    for (size_t b = 0; b < coverage.size(); ++b) {
        if (coverage[b] > 0) cov_valid.push_back(coverage[b]);
        if (rd.valid[b] && coverage[b] > 0) ratio.push_back(rd.mult[b] * coverage[b]);
    }
    const auto median = [](std::vector<double>& v) {
        if (v.empty()) return 0.0;
        std::sort(v.begin(), v.end());
        return v[v.size() / 2];
    };
    const double med_cov = median(cov_valid);
    const double alpha = median(ratio);
    if (!(alpha > 0) || !(med_cov > 0)) return out;
    for (size_t b = 0; b < coverage.size(); ++b) {
        if (!rd.valid[b] && coverage[b] >= fraction * med_cov) {
            out.mult[b] = alpha / coverage[b];
            out.valid[b] = 1;
        }
    }
    return out;
}

// ---------------------------------------------------------------------------------------------
// Pixel rows held in memory (CSR), so that many windows of the same rows need one read

struct RowCache {
    int64_t row0 = 0, row1 = 0;
    std::vector<int64_t> indptr;  // row1 - row0 + 1
    std::vector<int32_t> col;     // sorted within a row
    std::vector<double> raw, bal;

    // f(row, col, raw, balanced) for the pixels in rows [r0, r1) and columns [c0, c1)
    template <class F>
    void visit(int64_t r0, int64_t r1, int64_t c0, int64_t c1, F&& f) const {
        for (int64_t r = std::max(r0, row0); r < std::min(r1, row1); ++r) {
            const size_t begin = static_cast<size_t>(indptr[static_cast<size_t>(r - row0)]);
            const size_t end = static_cast<size_t>(indptr[static_cast<size_t>(r - row0) + 1]);
            size_t k = static_cast<size_t>(std::lower_bound(col.begin() + static_cast<std::ptrdiff_t>(begin),
                                                             col.begin() + static_cast<std::ptrdiff_t>(end),
                                                             static_cast<int32_t>(c0)) -
                                           col.begin());
            for (; k < end && col[k] < c1; ++k) f(r, static_cast<int64_t>(col[k]), raw[k], bal[k]);
        }
    }
};

// f(row, column, raw, balanced) for the pixels of rows [r0, r1) with a column in [c0, c1), read through the cool layer.
// A rescued resolution reads the raw pixels and balances them with its own multipliers; a pixel of a bin that it
// still treats as masked is left out, as the balancing does.
template <class F>
void for_each_pixel(const Resolution& rd, int64_t r0, int64_t r1, int64_t c0, int64_t c1, F&& f) {
    if (!rd.rescued) {
        for_each_balanced_raw_pixel_chunk(*rd.cool, rd.correction, r0, r1, c0, c1, [&](const RawBalancedChunk& chunk) {
            for (size_t k = 0; k < chunk.bin1.size(); ++k) f(chunk.bin1[k], chunk.bin2[k], chunk.raw[k], chunk.balanced[k]);
        });
        return;
    }
    for_each_balanced_raw_pixel_chunk(*rd.cool, std::nullopt, r0, r1, c0, c1, [&](const RawBalancedChunk& chunk) {
        for (size_t k = 0; k < chunk.bin1.size(); ++k) {
            const int64_t i = chunk.bin1[k], j = chunk.bin2[k];
            if (!rd.valid[static_cast<size_t>(i)] || !rd.valid[static_cast<size_t>(j)]) continue;
            f(i, j, chunk.raw[k], chunk.raw[k] * rd.mult[static_cast<size_t>(i)] * rd.mult[static_cast<size_t>(j)]);
        }
    });
}

// The pixels of rows [r0, r1) with a column in [c0, c1), read through the cool layer.
RowCache load_rows(const Resolution& rd, int64_t r0, int64_t r1, int64_t c0, int64_t c1) {
    std::vector<int32_t> rr, cc;
    std::vector<double> rw, bl;
    for_each_pixel(rd, r0, r1, c0, c1, [&](int64_t i, int64_t j, double raw, double balanced) {
        rr.push_back(static_cast<int32_t>(i));
        cc.push_back(static_cast<int32_t>(j));
        rw.push_back(raw);
        bl.push_back(balanced);
    });
    RowCache c;
    c.row0 = r0;
    c.row1 = r1;
    c.indptr.assign(static_cast<size_t>(r1 - r0) + 1, 0);
    for (const int32_t r : rr) ++c.indptr[static_cast<size_t>(r - r0) + 1];
    for (size_t k = 1; k < c.indptr.size(); ++k) c.indptr[k] += c.indptr[k - 1];
    std::vector<int64_t> next(c.indptr.begin(), c.indptr.end() - 1);
    c.col.resize(rr.size());
    c.raw.resize(rr.size());
    c.bal.resize(rr.size());
    for (size_t k = 0; k < rr.size(); ++k) {
        const size_t at = static_cast<size_t>(next[static_cast<size_t>(rr[k] - r0)]++);
        c.col[at] = cc[k];
        c.raw[at] = rw[k];
        c.bal[at] = bl[k];
    }
    for (size_t r = 0; r + 1 < c.indptr.size(); ++r) {
        const size_t begin = static_cast<size_t>(c.indptr[r]);
        const size_t end = static_cast<size_t>(c.indptr[r + 1]);
        if (std::is_sorted(c.col.begin() + static_cast<std::ptrdiff_t>(begin), c.col.begin() + static_cast<std::ptrdiff_t>(end))) continue;
        std::vector<size_t> idx(end - begin);
        for (size_t k = 0; k < idx.size(); ++k) idx[k] = begin + k;
        std::stable_sort(idx.begin(), idx.end(), [&](size_t x, size_t y) { return c.col[x] < c.col[y]; });
        std::vector<int32_t> col2;
        std::vector<double> raw2, bal2;
        for (const size_t k : idx) {
            col2.push_back(c.col[k]);
            raw2.push_back(c.raw[k]);
            bal2.push_back(c.bal[k]);
        }
        std::copy(col2.begin(), col2.end(), c.col.begin() + static_cast<std::ptrdiff_t>(begin));
        std::copy(raw2.begin(), raw2.end(), c.raw.begin() + static_cast<std::ptrdiff_t>(begin));
        std::copy(bal2.begin(), bal2.end(), c.bal.begin() + static_cast<std::ptrdiff_t>(begin));
    }
    return c;
}

// ---------------------------------------------------------------------------------------------
// A dense block of one chromosome pair with prefix sums

struct Block {
    int64_t row0 = 0, col0 = 0, nr = 0, nc = 0;
    std::vector<Sums> prefix;  // (nr + 1) * (nc + 1)
    std::vector<Sums> cells;   // optional, nr * nc
    std::vector<float> obs_cell, exp_cell;  // optional compact cells (O, E), nr * nc

    [[nodiscard]] const Sums& at(int64_t r, int64_t c) const {
        return prefix[static_cast<size_t>(r * (nc + 1) + c)];
    }
    // The sum over the bins rows [r0, r1) and columns [c0, c1), clipped to the block.
    [[nodiscard]] Sums rect(int64_t r0, int64_t r1, int64_t c0, int64_t c1) const {
        r0 = std::clamp(r0 - row0, int64_t{0}, nr);
        r1 = std::clamp(r1 - row0, int64_t{0}, nr);
        c0 = std::clamp(c0 - col0, int64_t{0}, nc);
        c1 = std::clamp(c1 - col0, int64_t{0}, nc);
        if (r1 <= r0 || c1 <= c0) return {};
        return at(r1, c1) - at(r0, c1) - at(r1, c0) + at(r0, c0);
    }
};

double expected_at(const Resolution& rd, int ca, int cb, int64_t i, int64_t j) {
    if (ca == cb) {
        const int64_t k = j >= i ? j - i : i - j;
        return rd.diag_expected[static_cast<size_t>(k)];
    }
    return rd.trans_expected[static_cast<size_t>(ca) * rd.nchrom() + static_cast<size_t>(cb)];
}

// Rows [r0, r1) of chromosome ca, columns [c0, c1) of chromosome cb (global bins), ca <= cb.
// For a chromosome with itself only the upper triangle carries pixels.
Block build_block(const Resolution& rd, int ca, int cb, int64_t r0, int64_t r1, int64_t c0, int64_t c1,
                  bool keep_cells, bool keep_oe = false, const RowCache* cache = nullptr) {
    Block b;
    b.row0 = r0;
    b.col0 = c0;
    b.nr = r1 - r0;
    b.nc = c1 - c0;
    b.prefix.assign(static_cast<size_t>((b.nr + 1) * (b.nc + 1)), Sums{});
    const auto add = [&](int64_t i, int64_t j, double raw, double balanced) {
        Sums& s = b.prefix[static_cast<size_t>((i - r0 + 1) * (b.nc + 1) + (j - c0 + 1))];
        s.o += balanced;
        s.r += raw;
    };
    if (cache != nullptr) {
        cache->visit(r0, r1, c0, c1, add);
    } else {
        for_each_pixel(rd, r0, r1, c0, c1, add);
    }
    if (keep_cells) b.cells.assign(static_cast<size_t>(b.nr * b.nc), Sums{});
    if (keep_oe) {
        b.obs_cell.assign(static_cast<size_t>(b.nr * b.nc), 0.0F);
        b.exp_cell.assign(static_cast<size_t>(b.nr * b.nc), 0.0F);
    }
    for (int64_t r = 0; r < b.nr; ++r) {
        const int64_t gi = r0 + r;
        for (int64_t c = 0; c < b.nc; ++c) {
            const int64_t gj = c0 + c;
            Sums& s = b.prefix[static_cast<size_t>((r + 1) * (b.nc + 1) + c + 1)];
            if (rd.valid[static_cast<size_t>(gi)] && rd.valid[static_cast<size_t>(gj)] &&
                (ca != cb || gj >= gi)) {
                const double e = expected_at(rd, ca, cb, gi, gj);
                s.e = e;
                s.q = e / (rd.mult[static_cast<size_t>(gi)] * rd.mult[static_cast<size_t>(gj)]);
                s.v = 1.0;
            }
            if (keep_cells) b.cells[static_cast<size_t>(r * b.nc + c)] = s;
            if (keep_oe) {
                b.obs_cell[static_cast<size_t>(r * b.nc + c)] = static_cast<float>(s.o);
                b.exp_cell[static_cast<size_t>(r * b.nc + c)] = static_cast<float>(s.e);
            }
            s = s + b.prefix[static_cast<size_t>(r * (b.nc + 1) + c + 1)] +
                b.prefix[static_cast<size_t>((r + 1) * (b.nc + 1) + c)] -
                b.prefix[static_cast<size_t>(r * (b.nc + 1) + c)];
        }
    }
    return b;
}

// The four quadrants around the corner (i, j): index sa * 2 + sb. For a junction inside bin i
// (boundary false) side L holds the bins i - n + 1 .. i, side R the bins i .. i + n - 1. For a
// bin boundary i (boundary true; used by the discovery) side L holds the bins i - n .. i - 1
// and side R the bins i .. i + n - 1, so the sides share no bin.
// The k x k pixels of each quadrant that are closest to the corner are left out (the read pairs that make
// a junction fall there, so they are not independent evidence of it).
std::array<Sums, 4> quadrants(const Block& b, int64_t i, int64_t j, int n, bool boundary, int k) {
    std::array<Sums, 4> q;
    const int64_t shift = boundary ? 0 : 1;
    for (int sa = 0; sa < 2; ++sa) {
        const int64_t r0 = sa == kL ? i - n + shift : i;
        const int64_t kr0 = sa == kL ? (boundary ? i - k : i - k + 1) : i;
        for (int sb = 0; sb < 2; ++sb) {
            const int64_t c0 = sb == kL ? j - n + shift : j;
            const int64_t kc0 = sb == kL ? (boundary ? j - k : j - k + 1) : j;
            Sums sum = b.rect(r0, r0 + n, c0, c0 + n);
            if (k > 0) sum = sum - b.rect(kr0, kr0 + k, kc0, kc0 + k);
            q[static_cast<size_t>(sa * 2 + sb)] = sum;
        }
    }
    return q;
}

// The spread of the enrichment in the n x n quadrant with its first row r0 and column c0: the smaller of the
// fraction of its rows and the fraction of its columns whose obs/exp is above `level`. An isolated hot pixel
// or a narrow stripe fills one row or one column only.
double spread_of(const Block& b, int64_t r0, int64_t c0, int n, double level, int k, int sa, int sb) {
    // the corner block of the quadrant is left out: its rows and columns at the corner side
    const int64_t kr0 = sa == kL ? r0 + n - k : r0;
    const int64_t kc0 = sb == kL ? c0 + n - k : c0;
    int rows = 0, cols = 0;
    for (int t = 0; t < n; ++t) {
        Sums row = b.rect(r0 + t, r0 + t + 1, c0, c0 + n);
        Sums col = b.rect(r0, r0 + n, c0 + t, c0 + t + 1);
        if (k > 0 && r0 + t >= kr0 && r0 + t < kr0 + k) row = row - b.rect(r0 + t, r0 + t + 1, kc0, kc0 + k);
        if (k > 0 && c0 + t >= kc0 && c0 + t < kc0 + k) col = col - b.rect(kr0, kr0 + k, c0 + t, c0 + t + 1);
        if (row.e > 0 && row.o / row.e > level) ++rows;
        if (col.e > 0 && col.o / col.e > level) ++cols;
    }
    return static_cast<double>(std::min(rows, cols)) / static_cast<double>(n);
}

double oe_of(const Sums& s) { return s.e > 0 ? s.o / s.e : kNaN; }
double z_of(const Sums& s) { return s.q > 0 ? (s.r - s.q) / std::sqrt(s.q) : kNaN; }

// The decision on the four quadrants of a corner; sa, sb are the sides of the junction.
// The tested statistic of a corner is s = log(oe_pred) (floored at 0.1): its magnitude is the evidence.
// The step to the two adjacent quadrants, lr = log(oe_pred) - log(max(oe_adj)), is a separate filter.
constexpr double kFloorOe = 0.1;
constexpr double kSpreadLevel = 1.5;  // obs/exp above which a row or column of a quadrant counts as enriched

struct Decision {
    double oe_pred = kNaN, oe_adj = kNaN, oe_opp = kNaN, z = kNaN, s = kNaN, lr = kNaN;
    bool masked = false;
    bool testable = false;  // strict: all four quadrants are at least half valid and have an expectation
};

Decision decide(const std::array<Sums, 4>& q, int sa, int sb, int n, int k, bool strict) {
    Decision d;
    const Sums& pred = q[static_cast<size_t>(sa * 2 + sb)];
    const Sums& adj1 = q[static_cast<size_t>((1 - sa) * 2 + sb)];
    const Sums& adj2 = q[static_cast<size_t>(sa * 2 + (1 - sb))];
    const Sums& opp = q[static_cast<size_t>((1 - sa) * 2 + (1 - sb))];
    const double half = 0.5 * static_cast<double>(n * n - k * k);
    d.oe_pred = oe_of(pred);
    const double a1 = oe_of(adj1);
    const double a2 = oe_of(adj2);
    d.oe_adj = std::max(std::isnan(a1) ? 0.0 : a1, std::isnan(a2) ? 0.0 : a2);
    d.oe_opp = oe_of(opp);
    d.z = z_of(pred);
    d.masked = pred.v < half;
    d.testable = !d.masked && pred.e > 0;
    if (strict) d.testable = d.testable && adj1.v >= half && adj2.v >= half && adj1.e > 0 && adj2.e > 0;
    if (d.testable) {
        d.s = std::log(std::max(d.oe_pred, kFloorOe));
        d.lr = d.s - std::log(std::max(d.oe_adj, kFloorOe));
    }
    return d;
}

// ---------------------------------------------------------------------------------------------
// Empirical null (Efron): per class the bulk of the statistic is a normal with the median as its
// centre and 1.4826 x MAD as its scale.

constexpr int kClasses = 16;  // 0: trans; 1 + b: cis, corner distance in [2^b, 2^(b+1)) bins

int corner_class(bool cis, int64_t dist_bins) {
    if (!cis) return 0;
    int b = 0;
    while (b < kClasses - 2 && (int64_t{2} << b) <= dist_bins) ++b;
    return 1 + b;
}

struct NullFit {
    bool ok = false;
    double centre = 0, scale = 1;
};

constexpr double kScaleFloor = 0.02;

// -log10 of the upper normal tail at t, also where the tail is below the double range (capped at 1e5).
double minus_log10_tail(double t) {
    if (!std::isfinite(t)) return kNaN;
    if (t < 30.0) {
        const double p = stats::normal_sf(t);
        if (p > 1e-300) return std::min(1e5, -std::log10(p));
    }
    return std::min(1e5, (0.5 * t * t + std::log(t) + 0.9189385332046727) / 2.302585092994046);
}

double null_p(const NullFit& f, double s) {
    if (!f.ok || !std::isfinite(s)) return kNaN;
    return stats::normal_sf((s - f.centre) / f.scale);
}

NullFit fit_values(std::vector<double> v) {
    NullFit f;
    if (v.size() < 100) return f;
    std::sort(v.begin(), v.end());
    const auto median = [](const std::vector<double>& x) {
        const size_t m = x.size();
        return m % 2 ? x[m / 2] : 0.5 * (x[m / 2 - 1] + x[m / 2]);
    };
    f.centre = median(v);
    for (double& x : v) x = std::fabs(x - f.centre);
    std::sort(v.begin(), v.end());
    f.scale = std::max(kScaleFloor, 1.4826 * median(v));
    f.ok = true;
    return f;
}

constexpr double kHistLo = -6.0, kHistWidth = 0.005;
constexpr int kHistBins = 3200;  // s from -6 to 10, values outside are clamped

int hist_bin(double s) {
    return std::clamp(static_cast<int>(std::floor((s - kHistLo) / kHistWidth)), 0, kHistBins - 1);
}

// Class ids: 0 generic trans, 1..15 cis bands, 16 + a * nchrom + b the trans pair (a, b).
constexpr int kPairClass = kClasses;
using Hist = std::map<int, std::vector<uint64_t>>;

double hist_median(const std::vector<uint64_t>& h, uint64_t total, double lo) {
    const double target = 0.5 * static_cast<double>(total);
    uint64_t before = 0;
    for (size_t b = 0; b < h.size(); ++b) {
        if (static_cast<double>(before + h[b]) >= target && h[b] > 0) {
            return lo + (static_cast<double>(b) + (target - static_cast<double>(before)) / static_cast<double>(h[b])) * kHistWidth;
        }
        before += h[b];
    }
    return lo;
}

NullFit fit_hist(const std::vector<uint64_t>& h) {
    NullFit f;
    uint64_t total = 0;
    for (const uint64_t c : h) total += c;
    if (total < 1000) return f;
    f.centre = hist_median(h, total, kHistLo);
    std::vector<uint64_t> dev(h.size(), 0);
    for (size_t b = 0; b < h.size(); ++b) {
        if (h[b] == 0) continue;
        const double d = std::fabs(kHistLo + (static_cast<double>(b) + 0.5) * kHistWidth - f.centre);
        dev[std::min(h.size() - 1, static_cast<size_t>(d / kHistWidth))] += h[b];
    }
    f.scale = std::max(kScaleFloor, 1.4826 * hist_median(dev, total, 0.0));
    f.ok = true;
    return f;
}

// ---------------------------------------------------------------------------------------------
// Scoring

struct Score {
    bool done = false;
    double oe_pred = kNaN, oe_adj = kNaN, oe_opp = kNaN, z = kNaN, rho = kNaN;
    double s = kNaN, p = kNaN, q = kNaN, ratio = kNaN, spread = kNaN, nlogp = kNaN;
    int cls = 0;
    std::string status = "unscored";
};

// A junction with the lower end first: (chromosome index, bin position, side) twice.
struct Oriented {
    int ca = 0, cb = 0;
    int64_t pa = 0, pb = 0;
    int sa = kL, sb = kL;
};

Oriented orient(int c1, int64_t p1, int s1, int c2, int64_t p2, int s2) {
    if (c1 > c2 || (c1 == c2 && p1 > p2)) return {c2, c1, p2, p1, s2, s1};
    return {c1, c2, p1, p2, s1, s2};
}

double pearson(const std::vector<double>& x, const std::vector<double>& y) {
    const size_t n = x.size();
    double mx = 0, my = 0;
    for (size_t k = 0; k < n; ++k) {
        mx += x[k];
        my += y[k];
    }
    mx /= static_cast<double>(n);
    my /= static_cast<double>(n);
    double sxy = 0, sxx = 0, syy = 0;
    for (size_t k = 0; k < n; ++k) {
        sxy += (x[k] - mx) * (y[k] - my);
        sxx += (x[k] - mx) * (x[k] - mx);
        syy += (y[k] - my) * (y[k] - my);
    }
    return sxx > 0 && syy > 0 ? sxy / std::sqrt(sxx * syy) : kNaN;
}

// The statistics of one junction at one resolution; q and the status follow once the null is known.
Score score_core(const Resolution& rd, const Oriented& o, const RowCache* cache) {
    Score s;
    s.done = true;
    const int n = rd.n;
    const int64_t bins_a = rd.chrom_bins(static_cast<size_t>(o.ca));
    const int64_t bins_b = rd.chrom_bins(static_cast<size_t>(o.cb));
    if (o.pa < 0 || o.pb < 0 || o.pa / rd.res >= bins_a || o.pb / rd.res >= bins_b) {
        s.status = "out_of_range";
        return s;
    }
    const int64_t fa = rd.first(static_cast<size_t>(o.ca));
    const int64_t fb = rd.first(static_cast<size_t>(o.cb));
    const int64_t ia = fa + o.pa / rd.res;
    const int64_t ib = fb + o.pb / rd.res;
    s.cls = corner_class(o.ca == o.cb, ib - ia);
    if (o.ca == o.cb && ib - ia < 2 * n) {
        s.status = "below_resolution";
        return s;
    }
    const int64_t r0 = std::max(fa, ia - n + 1);
    const int64_t r1 = std::min(fa + bins_a, ia + n);
    const int64_t c0 = std::max(fb, ib - n + 1);
    const int64_t c1 = std::min(fb + bins_b, ib + n);
    const Block block = build_block(rd, o.ca, o.cb, r0, r1, c0, c1, true, false, cache);
    const std::array<Sums, 4> q = quadrants(block, ia, ib, n, false, rd.k);
    const Decision d = decide(q, o.sa, o.sb, n, rd.k, false);
    s.oe_pred = d.oe_pred;
    s.oe_adj = d.oe_adj;
    s.oe_opp = d.oe_opp;
    s.z = d.z;
    s.s = d.s;
    s.ratio = d.oe_adj > 0 ? d.oe_pred / d.oe_adj : (d.oe_pred > 0 ? std::numeric_limits<double>::infinity() : kNaN);
    s.spread = spread_of(block, o.sa == kL ? ia - n + 1 : ia, o.sb == kL ? ib - n + 1 : ib, n, kSpreadLevel, rd.k, o.sa, o.sb);
    // Spearman rho of obs/exp against the derivative distance from the corner.
    std::vector<double> dist, ratio;
    const int64_t pr0 = o.sa == kL ? ia - n + 1 : ia;
    const int64_t pc0 = o.sb == kL ? ib - n + 1 : ib;
    for (int64_t gi = std::max(pr0, r0); gi < std::min(pr0 + n, r1); ++gi) {
        for (int64_t gj = std::max(pc0, c0); gj < std::min(pc0 + n, c1); ++gj) {
            const Sums& cell = block.cells[static_cast<size_t>((gi - r0) * block.nc + (gj - c0))];
            if (cell.v > 0 && cell.e > 0 && !(std::llabs(gi - ia) < rd.k && std::llabs(gj - ib) < rd.k)) {
                dist.push_back(static_cast<double>(std::llabs(gi - ia) + std::llabs(gj - ib)));
                ratio.push_back(cell.o / cell.e);
            }
        }
    }
    if (dist.size() >= 3) s.rho = pearson(stats::rankdata_average(ratio), stats::rankdata_average(dist));
    s.status = d.masked ? "masked" : "pending";
    return s;
}

struct Item {
    Oriented o;
    Score sc;
    bool skip = false;  // unknown chromosome: nothing to compute
    bool rescue = false;  // scored with the rescued resolution (coverage weights for the masked bins)
    int null_class = -1;  // sampled corners: the class they belong to
};

// A request for the pixel rows [row_lo, row_hi) (relative to the chromosome) of chromosome `chrom`.
struct RowRequest {
    int chrom;
    int64_t row_lo, row_hi;
};

// Calls fn(request index, cache) for every request, with the pixels of its rows in memory. The requests
// are grouped by chromosome and block of rows, so that the rows of a block are read once.
template <class Fn>
void batch_rows(const Resolution& rd, const std::vector<RowRequest>& requests, unsigned threads, Fn&& fn) {
    const double avg = static_cast<double>(std::max<int64_t>(1, rd.cool->nnz())) / static_cast<double>(std::max<int64_t>(1, rd.layout.bins()));
    const int64_t block_rows = std::clamp<int64_t>(static_cast<int64_t>(3.0e6 / std::max(1.0, avg)), 16, 4096);
    struct Key {
        int chrom;
        int64_t block;
        size_t index;
    };
    std::vector<Key> keys;
    for (size_t k = 0; k < requests.size(); ++k) keys.push_back({requests[k].chrom, requests[k].row_lo / block_rows, k});
    std::sort(keys.begin(), keys.end(), [](const Key& x, const Key& y) { return std::tie(x.chrom, x.block, x.index) < std::tie(y.chrom, y.block, y.index); });
    std::vector<std::pair<size_t, size_t>> tasks;  // ranges of keys with the same chromosome and block
    for (size_t b = 0; b < keys.size();) {
        size_t e = b;
        while (e < keys.size() && keys[e].chrom == keys[b].chrom && keys[e].block == keys[b].block) ++e;
        tasks.emplace_back(b, e);
        b = e;
    }
    parallel_for(tasks.size(), threads, [&](size_t t) {
        int64_t lo = std::numeric_limits<int64_t>::max(), hi = 0;
        for (size_t k = tasks[t].first; k < tasks[t].second; ++k) {
            lo = std::min(lo, requests[keys[k].index].row_lo);
            hi = std::max(hi, requests[keys[k].index].row_hi);
        }
        const size_t chrom = static_cast<size_t>(keys[tasks[t].first].chrom);
        const int64_t fa = rd.first(chrom);
        lo = std::max<int64_t>(0, lo);
        hi = std::min<int64_t>(rd.chrom_bins(chrom), hi);
        if (hi <= lo) return;
        const RowCache cache = load_rows(rd, fa + lo, fa + hi, fa, rd.layout.bins());
        for (size_t k = tasks[t].first; k < tasks[t].second; ++k) fn(keys[k].index, cache);
    });
}

// Scores all items at one resolution; the pixels come from batch_rows.
void score_items(const Resolution& rd, std::vector<Item>& items, unsigned threads, bool rescue_group = false) {
    const int n = rd.n;
    std::vector<RowRequest> requests;
    std::vector<size_t> request_item;
    for (size_t k = 0; k < items.size(); ++k) {
        Item& it = items[k];
        if (it.skip || it.rescue != rescue_group) continue;
        const Oriented& o = it.o;
        const int64_t bins_a = rd.chrom_bins(static_cast<size_t>(o.ca));
        const int64_t bins_b = rd.chrom_bins(static_cast<size_t>(o.cb));
        if (o.pa < 0 || o.pb < 0 || o.pa / rd.res >= bins_a || o.pb / rd.res >= bins_b || (o.ca == o.cb && o.pb / rd.res - o.pa / rd.res < 2 * n)) {
            it.sc = score_core(rd, o, nullptr);  // out of range or below the resolution: no pixels needed
            continue;
        }
        const int64_t ia = o.pa / rd.res;
        requests.push_back({o.ca, ia - n + 1, ia + n});
        request_item.push_back(k);
    }
    batch_rows(rd, requests, threads, [&](size_t r, const RowCache& cache) {
        Item& it = items[request_item[r]];
        it.sc = score_core(rd, it.o, &cache);
    });
}

// A deterministic pseudo-random number generator (splitmix64), so that the sampled null does not
// depend on the standard library.
struct Rng {
    uint64_t x;
    uint64_t next() {
        x += 0x9E3779B97F4A7C15ULL;
        uint64_t z = x;
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
        return z ^ (z >> 31);
    }
    uint64_t below(uint64_t m) { return next() % m; }
};

// Random corners of every class: the null of the statistic at this resolution.
std::vector<Item> sample_corners(const Resolution& rd, const std::vector<std::pair<int, int>>& trans_pairs) {
    std::vector<Item> out;
    Rng rng{0x5EED0000ULL + static_cast<uint64_t>(rd.res)};
    const size_t nc = rd.nchrom();
    std::vector<int64_t> cum(nc + 1, 0);
    for (size_t c = 0; c < nc; ++c) cum[c + 1] = cum[c] + rd.chrom_bins(c);
    const int64_t total = cum[nc];
    if (total <= 0) return out;
    const auto pick = [&](int64_t& local) {
        const int64_t r = static_cast<int64_t>(rng.below(static_cast<uint64_t>(total)));
        const size_t c = static_cast<size_t>(std::upper_bound(cum.begin(), cum.end(), r) - cum.begin()) - 1;
        local = r - cum[c];
        return static_cast<int>(c);
    };
    const auto add = [&](int ca, int64_t ia, int cb, int64_t ib) {
        if (!rd.valid[static_cast<size_t>(rd.first(static_cast<size_t>(ca)) + ia)] || !rd.valid[static_cast<size_t>(rd.first(static_cast<size_t>(cb)) + ib)]) return;
        Item it;
        it.o = {ca, cb, ia * rd.res + rd.res / 2, ib * rd.res + rd.res / 2, static_cast<int>(rng.below(2)), static_cast<int>(rng.below(2))};
        out.push_back(it);
    };
    for (int k = 0; k < 8000; ++k) {  // trans
        int64_t ia = 0, ib = 0;
        int ca = pick(ia);
        int cb = pick(ib);
        if (ca == cb) continue;
        if (ca > cb) {
            std::swap(ca, cb);
            std::swap(ia, ib);
        }
        add(ca, ia, cb, ib);
    }
    for (const auto& [pa, pb] : trans_pairs) {  // trans, one pair
        const int64_t na = rd.chrom_bins(static_cast<size_t>(pa)), nb = rd.chrom_bins(static_cast<size_t>(pb));
        if (na < 2 * rd.n || nb < 2 * rd.n) continue;
        const size_t before = out.size();
        for (int k = 0; k < 300; ++k) {
            add(pa, static_cast<int64_t>(rng.below(static_cast<uint64_t>(na))), pb, static_cast<int64_t>(rng.below(static_cast<uint64_t>(nb))));
        }
        for (size_t m = before; m < out.size(); ++m) out[m].null_class = kPairClass + pa * static_cast<int>(rd.nchrom()) + pb;
    }
    for (int b = 0; b < kClasses - 1; ++b) {  // cis, distance in [2^b, 2^(b+1)) bins
        if ((int64_t{2} << b) <= 2 * rd.n) continue;
        for (int k = 0; k < 1500; ++k) {
            int64_t ia = 0;
            const int c = pick(ia);
            const int64_t d = (int64_t{1} << b) + static_cast<int64_t>(rng.below(static_cast<uint64_t>(int64_t{1} << b)));
            if (d < 2 * rd.n || rd.chrom_bins(static_cast<size_t>(c)) <= d + 1) continue;
            ia = static_cast<int64_t>(rng.below(static_cast<uint64_t>(rd.chrom_bins(static_cast<size_t>(c)) - d)));
            add(c, ia, c, ia + d);
        }
    }
    return out;
}

// ---------------------------------------------------------------------------------------------
// Discovery

struct Candidate {
    int ca = 0, cb = 0;
    int64_t i = 0, j = 0;  // coarse bin boundaries within the chromosomes: the first bin of side R
    int sa = kL, sb = kL;
    double s = 0, t = 0, p = 1, q = 1;
    double oe = 0, ratio = 0, spread = 0;
    double rank = 0;
    bool band = false;      // found by the cis band scan at the finest resolution
    bool confident = true;  // accepted by the calibration; else a proposal for the finest resolution
    double fine_rank = 0;   // the step x decay of the refined corner
    // refined breakends (bp), precision (bp)
    int64_t pos_a = 0, pos_b = 0, precision = 0;
    int64_t disc_res = 0;     // the resolution of the discovery
    bool cnv = false;         // proposed by the copy-number layer (and by no other scan)
    bool rescued = false;     // refined and scored with the coverage weights of the masked bins
    bool amplified = false;   // both breakends keep a copy-number gain: the quadrant need not decay
    int refine_bins = 0;      // 0: the default search window of the refinement, else this many bins of disc_res
};

// Spearman rho of obs/exp against the distance from the corner, in the predicted quadrant of
// the boundary corner (gi, gj) (global bins; the sides share no bin) of a block with cells.
double rho_from_cells(const Block& block, int64_t gi, int64_t gj, int sa, int sb, int n, int k) {
    std::vector<double> dist, ratio;
    const int64_t r0 = sa == kL ? gi - n : gi;
    const int64_t c0 = sb == kL ? gj - n : gj;
    for (int64_t r = r0; r < r0 + n; ++r) {
        for (int64_t kk = c0; kk < c0 + n; ++kk) {
            const size_t at = static_cast<size_t>((r - block.row0) * block.nc + (kk - block.col0));
            const double cell_o = block.cells.empty() ? block.obs_cell[at] : block.cells[at].o;
            const double cell_e = block.cells.empty() ? block.exp_cell[at] : block.cells[at].e;
            const int64_t da = sa == kL ? gi - 1 - r : r - gi;
            const int64_t db = sb == kL ? gj - 1 - kk : kk - gj;
            if (cell_e > 0 && !(da < k && db < k)) {
                dist.push_back(static_cast<double>(da + db));
                ratio.push_back(cell_o / cell_e);
            }
        }
    }
    if (dist.size() < 3) return kNaN;
    return pearson(stats::rankdata_average(ratio), stats::rankdata_average(dist));
}

// The calibration of the corner statistic across the genome: the fitted null of each class and the
// Benjamini-Hochberg q of every histogram bin, over all tested corners of all classes.
struct DiscTable {
    std::map<int, NullFit> fit;
    std::map<int, std::vector<double>> q;
    std::map<int, int> first_bin;  // lowest bin of the class with q <= the FDR
    uint64_t tests = 0;
    [[nodiscard]] int first_bin_of(int cls) const {
        const auto it = first_bin.find(cls);
        return it == first_bin.end() ? kHistBins : it->second;
    }
};

DiscTable make_table(const Hist& h, double fdr) {
    DiscTable t;
    std::vector<uint64_t> pooled_cis(kHistBins, 0), pooled_trans(kHistBins, 0);
    for (const auto& [cls, v] : h) {
        std::vector<uint64_t>& target = (cls >= 1 && cls < kClasses) ? pooled_cis : pooled_trans;
        for (size_t b = 0; b < v.size(); ++b) target[b] += v[b];
    }
    const NullFit cis_fit = fit_hist(pooled_cis);
    const NullFit trans_fit = fit_hist(pooled_trans);
    struct Entry {
        double p;
        int cls, bin;
        uint64_t count;
    };
    std::vector<Entry> entries;
    for (const auto& [cls, v] : h) {
        t.q[cls].assign(kHistBins, 1.0);
        NullFit f = fit_hist(v);
        if (!f.ok) f = (cls >= 1 && cls < kClasses) ? cis_fit : trans_fit;
        t.fit[cls] = f;
        for (int b = 0; b < kHistBins; ++b) {
            const uint64_t count = v[static_cast<size_t>(b)];
            if (count == 0) continue;
            t.tests += count;
            if (f.ok) entries.push_back({null_p(f, kHistLo + b * kHistWidth), cls, b, count});
        }
    }
    std::sort(entries.begin(), entries.end(), [](const Entry& x, const Entry& y) {
        return std::tie(x.p, x.cls, x.bin) < std::tie(y.p, y.cls, y.bin);
    });
    std::vector<double> f(entries.size());
    uint64_t cum = 0;
    for (size_t k = 0; k < entries.size(); ++k) {
        cum += entries[k].count;
        f[k] = entries[k].p * static_cast<double>(t.tests) / static_cast<double>(cum);
    }
    double running = 1.0;
    for (size_t k = entries.size(); k-- > 0;) {
        running = std::min(running, f[k]);
        t.q[entries[k].cls][static_cast<size_t>(entries[k].bin)] = running;
    }
    for (const auto& [cls, qv] : t.q) {
        for (int b = 0; b < kHistBins; ++b) {
            if (qv[static_cast<size_t>(b)] <= fdr) {
                t.first_bin[cls] = b;
                break;
            }
        }
    }
    return t;
}

// The corners of the rectangle [i_lo, i_hi] x [j_lo, j_hi] (bins within the chromosomes; ca == cb: j - i >=
// min_gap) of one chromosome pair. Pass 1 (table == nullptr) adds the statistic of every testable corner and
// orientation to `hist`; pass 2 adds to `found` the corners that the calibration accepts (or, for cis, proposes).
// `block` holds the rows and columns of the rectangle and n bins around it.
struct CornerScan {
    const Config& cfg;
    const Resolution& rd;
    int ca, cb;
    int64_t min_gap;
    Hist* hist;
    const DiscTable* table;
    double proposal_z;  // 0: only the corners that the calibration accepts
};

void scan_corners(const CornerScan& sc, const Block& block, int64_t i_lo, int64_t i_hi, int64_t j_lo, int64_t j_hi,
                  std::vector<Candidate>& found) {
    const Config& cfg = sc.cfg;
    const Resolution& rd = sc.rd;
    const int ca = sc.ca, cb = sc.cb;
    const int n = rd.n;
    const int64_t fa = rd.first(static_cast<size_t>(ca));
    const int64_t fb = rd.first(static_cast<size_t>(cb));
    const int kc = rd.k;
    const double half = 0.5 * static_cast<double>(n * n - kc * kc);
    const int trans_class = kPairClass + ca * static_cast<int>(rd.nchrom()) + cb;
    std::array<std::vector<uint64_t>*, kClasses> hist_of{};
    std::array<const NullFit*, kClasses> fit_of{};
    std::array<const std::vector<double>*, kClasses> q_of{};
    std::array<int, kClasses> first_of{};
    const auto class_slot = [&](int cls) { return ca == cb ? cls : 0; };
    for (int cls = 0; cls < kClasses; ++cls) {
        const int id = (cls == 0) ? trans_class : cls;
        if ((cls == 0) != (ca != cb)) continue;
        if (sc.table == nullptr) {
            std::vector<uint64_t>& v = (*sc.hist)[id];
            if (v.empty()) v.assign(kHistBins, 0);
            hist_of[static_cast<size_t>(cls)] = &v;
        } else {
            first_of[static_cast<size_t>(cls)] = sc.table->first_bin_of(id);
            const auto fi = sc.table->fit.find(id);
            if (fi != sc.table->fit.end()) {
                fit_of[static_cast<size_t>(cls)] = &fi->second;
                q_of[static_cast<size_t>(cls)] = &sc.table->q.at(id);
            }
        }
    }
    for (int64_t i = i_lo; i <= i_hi; ++i) {
        for (int64_t j = std::max<int64_t>(j_lo, ca == cb ? i + sc.min_gap : 0); j <= j_hi; ++j) {
            const std::array<Sums, 4> q = quadrants(block, fa + i, fb + j, n, true, kc);
            double lg[4], oe[4];
            bool ok = true;
            for (size_t k = 0; k < 4; ++k) {
                if (!(q[k].v >= half && q[k].e > 0)) {
                    ok = false;
                    break;
                }
                oe[k] = q[k].o / q[k].e;
                lg[k] = std::log(std::max(oe[k], kFloorOe));
            }
            if (!ok) continue;
            const int cls = class_slot(corner_class(ca == cb, j - i));
            for (int sa = 0; sa < 2; ++sa) {
                for (int sb = 0; sb < 2; ++sb) {
                    const double s = lg[sa * 2 + sb];
                    if (sc.table == nullptr) {
                        ++(*hist_of[static_cast<size_t>(cls)])[static_cast<size_t>(hist_bin(s))];
                        continue;
                    }
                    const int bin = hist_bin(s);
                    if (fit_of[static_cast<size_t>(cls)] == nullptr || oe[sa * 2 + sb] < cfg.opt.min_obs_exp) continue;
                    // A corner that the genome-wide calibration accepts is a candidate. A cis corner with a lower
                    // statistic (--proposalZ) is only proposed: the coarse bins smear a corner and the calibration
                    // of a distance band is dominated by the structure of the compartments, so the decision on a
                    // proposal is taken at the finest resolution, with the null of that resolution.
                    const NullFit& f = *fit_of[static_cast<size_t>(cls)];
                    const bool confident = bin >= first_of[static_cast<size_t>(cls)];
                    if (!confident && !(ca == cb && sc.proposal_z > 0 && (s - f.centre) / f.scale >= sc.proposal_z)) continue;
                    const double adj = std::max(oe[(1 - sa) * 2 + sb], oe[sa * 2 + (1 - sb)]);
                    if (oe[sa * 2 + sb] < cfg.opt.min_ratio * adj) continue;
                    Candidate c;
                    c.ca = ca;
                    c.cb = cb;
                    c.i = i;
                    c.j = j;
                    c.sa = sa;
                    c.sb = sb;
                    c.s = s;
                    c.confident = confident;
                    c.t = (s - f.centre) / f.scale;
                    c.p = stats::normal_sf(c.t);
                    c.q = (*q_of[static_cast<size_t>(cls)])[static_cast<size_t>(bin)];
                    c.oe = oe[sa * 2 + sb];
                    c.ratio = adj > 0 ? oe[sa * 2 + sb] / adj : std::numeric_limits<double>::infinity();
                    // A junction decays away from its corner (rho < 0); a flank of a hot region, or a square that
                    // straddles two hot quadrants, does not.
                    const double rho = rho_from_cells(block, fa + i, fb + j, sa, sb, n, kc);
                    // (a flat block of two gained segments has no decay: the corner is the edge of the block)
                    const bool flat = cfg.amplified(ca, i * rd.res, sa, cb, j * rd.res, sb);
                    if (!(rho < 0) && !flat) continue;
                    // the enrichment must be spread over the quadrant, not a hot pixel or a narrow stripe
                    c.spread = spread_of(block, fa + (sa == kL ? i - n : i), fb + (sb == kL ? j - n : j), n, kSpreadLevel, kc, sa, sb);
                    if (c.confident && c.spread < cfg.opt.min_spread) continue;
                    // ranking among the candidates of one hot region (not a test): the evidence, the step to the
                    // adjacent quadrants and the decay from the corner
                    const double step = c.oe > 1.0 ? 1.0 - std::clamp((c.oe / std::max(c.ratio, 1e-9) - 1.0) / (c.oe - 1.0), 0.0, 1.0) : 0.0;
                    const double decay = flat ? 1.0 : -rho;
                    c.amplified = flat;
                    c.rank = c.t * step * decay;
                    c.fine_rank = std::log(std::max(oe[sa * 2 + sb], kFloorOe)) - std::log(std::max(adj, kFloorOe));
                    c.fine_rank = c.fine_rank > 0 ? c.fine_rank * decay : 0.0;
                    found.push_back(c);
                }
            }
        }
    }
}

// Non-maximum suppression. The four corners of one square of n x n bins give the same predicted
// quadrant for four different orientations, and on a gradient a square shifted towards the hot
// corner does so too. So the candidates of all orientations are ranked; a candidate is dropped
// when a better one has the same orientation within +-n bins (in cis +-n/2), or, in trans, when the predicted
// quadrants overlap in two or more rows (columns) and lie within n bins of each other in the columns (rows):
// a flank of the same hot region. The two quadrants of a reciprocal translocation share one row
// and one column only and are both kept. In cis the corners of one hot region are merged after the
// refinement, and events that share a breakend stay apart.
std::vector<Candidate> suppress(std::vector<Candidate> all, int ca, int cb, int n) {
    std::vector<Candidate> out;
    std::stable_sort(all.begin(), all.end(), [](const Candidate& x, const Candidate& y) {
        if (x.rank != y.rank) return x.rank > y.rank;
        return std::tie(x.i, x.j, x.sa, x.sb) < std::tie(y.i, y.j, y.sa, y.sb);
    });
    const auto span = [&](int64_t at, int side) { return std::make_pair(side == kL ? at - n : at, side == kL ? at - 1 : at + n - 1); };
    const auto overlap = [](std::pair<int64_t, int64_t> a, std::pair<int64_t, int64_t> b) {
        return std::min(a.second, b.second) - std::max(a.first, b.first) + 1;
    };
    const int64_t radius = ca == cb ? std::max<int64_t>(1, n / 2) : n;
    for (const Candidate& c : all) {
        bool dropped = false;
        for (const Candidate& k : out) {
            const bool same = k.sa == c.sa && k.sb == c.sb && std::llabs(k.i - c.i) <= radius && std::llabs(k.j - c.j) <= radius;
            const int64_t rows = overlap(span(k.i, k.sa), span(c.i, c.sa));
            const int64_t cols = overlap(span(k.j, k.sb), span(c.j, c.sb));
            const bool flank = ca != cb && ((rows >= 2 && cols >= -n) || (cols >= 2 && rows >= -n));
            if (same || flank) {
                dropped = true;
                break;
            }
        }
        if (!dropped) out.push_back(c);
    }
    return out;
}

// All corners of one chromosome pair as one dense block.
std::vector<Candidate> scan_pair(const Config& cfg, const Resolution& rd, int ca, int cb, const RowCache& cache,
                                 Hist* hist, const DiscTable* table) {
    const int n = rd.n;
    const int64_t fa = rd.first(static_cast<size_t>(ca));
    const int64_t fb = rd.first(static_cast<size_t>(cb));
    const int64_t na = rd.chrom_bins(static_cast<size_t>(ca));
    const int64_t nb = rd.chrom_bins(static_cast<size_t>(cb));
    std::vector<Candidate> out;
    if (na < 2 * n || nb < 2 * n) return out;
    if (static_cast<double>(na) * static_cast<double>(nb) > 8.0e7) {
        fail("matrix-only detection at " + std::to_string(rd.res) +
             " bp would need a dense block of more than 8e7 pixels; use a coarser resolution or --noDetect");
    }
    const Block block = build_block(rd, ca, cb, fa, fa + na, fb, fb + nb, false, table != nullptr, &cache);
    const int64_t min_gap = ca == cb ? std::max<int64_t>(2 * n, (cfg.opt.min_cis_distance + rd.res - 1) / rd.res) : 0;
    const CornerScan sc{cfg, rd, ca, cb, min_gap, hist, table, cfg.opt.proposal_z};
    std::vector<Candidate> found;
    scan_corners(sc, block, n, na - n, n, nb - n, found);
    if (table == nullptr) return out;
    return suppress(std::move(found), ca, cb, n);
}

// Two passes over the genome at the coarse resolution: the statistic of every corner calibrates the
// null (pass 1), then the corners that the calibration accepts are collected (pass 2).
std::vector<Candidate> discover(const Config& cfg, const Resolution& rd, unsigned threads, DiscTable* table_out) {
    const size_t nc = rd.nchrom();
    std::vector<size_t> chroms;
    for (size_t a = 0; a < nc; ++a) {
        if (rd.chrom_bins(a) >= 2 * rd.n) chroms.push_back(a);
    }
    std::stable_sort(chroms.begin(), chroms.end(), [&](size_t x, size_t y) { return rd.chrom_bins(x) > rd.chrom_bins(y); });
    const auto run_pass = [&](const DiscTable* table, std::vector<Hist>& hists, std::vector<std::vector<Candidate>>& cands) {
        hists.assign(chroms.size(), Hist{});
        cands.assign(chroms.size(), {});
        parallel_for(chroms.size(), threads, [&](size_t t) {
            const size_t a = chroms[t];
            const int64_t fa = rd.first(a);
            const RowCache cache = load_rows(rd, fa, fa + rd.chrom_bins(a), fa, rd.layout.bins());
            for (const size_t b : chroms) {
                if (b < a) continue;
                std::vector<Candidate> c = scan_pair(cfg, rd, static_cast<int>(a), static_cast<int>(b), cache,
                                                     table == nullptr ? &hists[t] : nullptr, table);
                cands[t].insert(cands[t].end(), c.begin(), c.end());
            }
        });
    };
    std::vector<Hist> hists;
    std::vector<std::vector<Candidate>> cands;
    run_pass(nullptr, hists, cands);
    Hist total;
    for (const Hist& h : hists) {
        for (const auto& [cls, v] : h) {
            std::vector<uint64_t>& target = total[cls];
            if (target.empty()) target.assign(kHistBins, 0);
            for (size_t b = 0; b < v.size(); ++b) target[b] += v[b];
        }
    }
    DiscTable table = make_table(total, cfg.opt.detect_fdr);
    run_pass(&table, hists, cands);
    std::vector<Candidate> out;
    for (auto& v : cands) out.insert(out.end(), v.begin(), v.end());
    if (table_out != nullptr) *table_out = std::move(table);
    return out;
}

// side L: the last base before the boundary; side R: the first base after it
int64_t breakend_bp(const Resolution& rd, int chrom, int64_t boundary, int side) {
    const int64_t length = rd.length(static_cast<size_t>(chrom));
    return side == kL ? std::min(length, boundary * rd.res) - 1 : std::min(length - 1, boundary * rd.res);
}

// The cis band at the finest resolution: corners at a distance from --minCisDistance to --bandMaxDistance, in
// windows of rows, so that no dense block of a whole chromosome is needed. The coarse bins smear a corner, so an
// event with a weak signal at the coarse resolution is found here. Calibration, filters and suppression are those
// of the coarse scan.
std::vector<Candidate> discover_band(const Config& cfg, const Resolution& rd, unsigned threads, int64_t max_distance, int64_t window, double proposal_z) {
    const int64_t kWindow = window;
    const int n = rd.n;
    const int64_t min_gap = std::max<int64_t>(2 * n, (cfg.opt.min_cis_distance + rd.res - 1) / rd.res);
    // max_distance 0: up to the end of the chromosome
    const int64_t max_gap = max_distance > 0 ? (max_distance + rd.res - 1) / rd.res : std::numeric_limits<int64_t>::max() / 4;
    struct Task {
        int chrom;
        int64_t i0, i1;
    };
    std::vector<Task> tasks;
    for (size_t a = 0; a < rd.nchrom(); ++a) {
        const int64_t na = rd.chrom_bins(a);
        if (na < 2 * n + min_gap) continue;
        for (int64_t i0 = n; i0 <= na - n; i0 += kWindow) tasks.push_back({static_cast<int>(a), i0, std::min(i0 + kWindow - 1, na - n)});
    }
    const auto run_task = [&](const Task& t, Hist* hist, const DiscTable* table, std::vector<Candidate>& found) {
        const int64_t na = rd.chrom_bins(static_cast<size_t>(t.chrom));
        const int64_t fa = rd.first(static_cast<size_t>(t.chrom));
        const int64_t j_lo = std::max<int64_t>(n, t.i0 + min_gap);
        const int64_t j_hi = std::min<int64_t>(na - n, t.i1 + max_gap);
        if (j_hi < j_lo) return;
        const Block block = build_block(rd, t.chrom, t.chrom, fa + t.i0 - n, fa + t.i1 + n, fa + j_lo - n, fa + j_hi + n, false, table != nullptr, nullptr);
        const CornerScan sc{cfg, rd, t.chrom, t.chrom, min_gap, hist, table, proposal_z};
        scan_corners(sc, block, t.i0, t.i1, j_lo, j_hi, found);
    };
    std::vector<Hist> hists(tasks.size());
    parallel_for(tasks.size(), threads, [&](size_t k) {
        std::vector<Candidate> unused;
        run_task(tasks[k], &hists[k], nullptr, unused);
    });
    Hist total;
    for (const Hist& h : hists) {
        for (const auto& [cls, v] : h) {
            std::vector<uint64_t>& target = total[cls];
            if (target.empty()) target.assign(kHistBins, 0);
            for (size_t b = 0; b < v.size(); ++b) target[b] += v[b];
        }
    }
    const DiscTable table = make_table(total, cfg.opt.detect_fdr);
    std::vector<std::vector<Candidate>> found(tasks.size());
    parallel_for(tasks.size(), threads, [&](size_t k) { run_task(tasks[k], nullptr, &table, found[k]); });
    std::vector<Candidate> out;
    for (size_t a = 0; a < rd.nchrom(); ++a) {
        std::vector<Candidate> chrom;
        for (size_t k = 0; k < tasks.size(); ++k) {
            if (tasks[k].chrom == static_cast<int>(a)) chrom.insert(chrom.end(), found[k].begin(), found[k].end());
        }
        for (Candidate c : suppress(std::move(chrom), static_cast<int>(a), static_cast<int>(a), n)) {
            c.band = true;
            c.disc_res = rd.res;
            c.precision = rd.res;
            c.pos_a = breakend_bp(rd, c.ca, c.i, c.sa);
            c.pos_b = breakend_bp(rd, c.cb, c.j, c.sb);
            out.push_back(c);
        }
    }
    return out;
}

// ---------------------------------------------------------------------------------------------
// Copy-number layer: every boundary of the segmentation of the coverage is a candidate breakend. The corners of the
// pairs of boundaries (on one chromosome from --minCisDistance on, and across chromosomes) are tested at the
// resolution of the segmentation, in a window of a few bins around the two boundaries (the step of the coverage is a
// bin or two off the junction), with the statistics of the corner scan. `rd` is the rescued resolution, so that the
// masked bins of a lost segment are part of the quadrants.

constexpr int kCnvWindow = 2;  // bins around a boundary

struct Boundary {
    int chrom;
    int64_t bin;  // first bin of the segment to the right, within the chromosome
};

std::vector<Boundary> cnv_boundaries(const Config& cfg, const Resolution& rd) {
    std::vector<Boundary> out;
    if (!cfg.cn.has_value()) return out;
    for (size_t c = 0; c < cfg.cn->segments.size() && c < rd.nchrom(); ++c) {
        const auto& seg = cfg.cn->segments[c];
        for (size_t k = 1; k < seg.size(); ++k) {
            const int64_t b = seg[k].first_bin;
            if (b < rd.n || b > rd.chrom_bins(c) - rd.n) continue;
            // a step next to a gap or a centromere is the edge of the unmappable sequence, not a copy-number change
            if (cfg.cn->low_near(c, b, kCnvWindow + 1)) continue;
            out.push_back({static_cast<int>(c), b});
        }
    }
    return out;
}

// The candidate of the corner (i, j) (bins within the chromosomes) for the sides (sa, sb) of a block, or false when the
// quadrants do not pass the tests of a boundary pair: obs/exp, step to the adjacent quadrants, Poisson z of the raw
// counts and decay (not asked between two gained segments).
bool cnv_corner(const Config& cfg, const Resolution& rd, const Block& block, const std::array<Sums, 4>& q, int ca, int cb,
                int64_t i, int64_t j, int sa, int sb, Candidate& out) {
    const int n = rd.n;
    const Decision d = decide(q, sa, sb, n, rd.k, false);
    if (!d.testable || !(d.oe_pred >= cfg.opt.min_obs_exp) || !(d.oe_pred >= cfg.opt.min_ratio * d.oe_adj) || !(d.z >= cfg.opt.cnv_min_z)) return false;
    const bool flat = cfg.amplified(ca, i * rd.res, sa, cb, j * rd.res, sb);
    const double rho = rho_from_cells(block, rd.first(static_cast<size_t>(ca)) + i, rd.first(static_cast<size_t>(cb)) + j, sa, sb, n, rd.k);
    if (!(rho < 0) && !flat) return false;
    const double rank = d.lr * (flat ? 1.0 : -rho);
    if (!(rank > 0)) return false;
    Candidate c;
    c.ca = ca;
    c.cb = cb;
    c.i = i;
    c.j = j;
    c.sa = sa;
    c.sb = sb;
    c.s = d.s;
    c.oe = d.oe_pred;
    c.ratio = d.oe_adj > 0 ? d.oe_pred / d.oe_adj : std::numeric_limits<double>::infinity();
    c.rank = rank;
    c.fine_rank = rank;
    c.confident = false;
    c.cnv = true;
    c.rescued = true;
    c.amplified = flat;
    c.refine_bins = kCnvWindow + 1;
    out = c;
    return true;
}

std::vector<Candidate> cnv_candidates(const Config& cfg, const Resolution& rd, unsigned threads) {
    const std::vector<Boundary> bounds = cnv_boundaries(cfg, rd);
    const int n = rd.n;
    const int w = kCnvWindow;
    const int64_t min_gap = std::max<int64_t>(2 * (n + w), (cfg.opt.min_cis_distance + rd.res - 1) / rd.res);
    std::vector<std::vector<Candidate>> per(bounds.size());
    parallel_for(bounds.size(), threads, [&](size_t a) {
        const Boundary& A = bounds[a];
        const int64_t fa = rd.first(static_cast<size_t>(A.chrom));
        const int64_t r0 = fa + A.bin - w - n, r1 = fa + A.bin + w + n;
        const RowCache cache = load_rows(rd, r0, r1, 0, rd.layout.bins());
        for (size_t b = a + 1; b < bounds.size(); ++b) {
            const Boundary& B = bounds[b];
            if (B.chrom == A.chrom && B.bin - A.bin < min_gap) continue;
            const int64_t fb = rd.first(static_cast<size_t>(B.chrom));
            const int64_t c0 = fb + B.bin - w - n, c1 = fb + B.bin + w + n;
            const Block block = build_block(rd, A.chrom, B.chrom, r0, r1, c0, c1, false, true, &cache);
            Candidate best[4];
            double best_rank[4] = {0, 0, 0, 0};
            for (int64_t i = A.bin - w; i <= A.bin + w; ++i) {
                for (int64_t j = B.bin - w; j <= B.bin + w; ++j) {
                    const std::array<Sums, 4> q = quadrants(block, fa + i, fb + j, n, true, rd.k);
                    for (int sa = 0; sa < 2; ++sa) {
                        for (int sb = 0; sb < 2; ++sb) {
                            Candidate c;
                            if (!cnv_corner(cfg, rd, block, q, A.chrom, B.chrom, i, j, sa, sb, c) || c.rank <= best_rank[sa * 2 + sb]) continue;
                            best_rank[sa * 2 + sb] = c.rank;
                            best[sa * 2 + sb] = c;
                        }
                    }
                }
            }
            for (int k = 0; k < 4; ++k) {
                if (best_rank[k] > 0) per[a].push_back(best[k]);
            }
        }
        if (!cfg.opt.cnv_anchored) return;
        // One breakend at the boundary, the other anywhere on the chromosome (from --minCisDistance on, up or downstream):
        // the best corner of each orientation, and further ones that lie at least a quadrant away.
        for (int direction = 0; direction < 2; ++direction) {
            const int64_t nb = rd.chrom_bins(static_cast<size_t>(A.chrom));
            // direction 0: the partner is downstream (columns), the boundary is the row; 1: upstream, the boundary is the column
            const int64_t p_lo = direction == 0 ? A.bin - w + min_gap : n;
            const int64_t p_hi = direction == 0 ? nb - n : A.bin + w - min_gap;
            if (p_hi < p_lo) continue;
            const int64_t a0 = fa + A.bin - w - n, a1 = fa + A.bin + w + n;
            const int64_t p0 = fa + p_lo - n, p1 = fa + p_hi + n;
            const Block block = direction == 0 ? build_block(rd, A.chrom, A.chrom, a0, a1, p0, p1, false, true, &cache)
                                               : build_block(rd, A.chrom, A.chrom, p0, p1, a0, a1, false, true, nullptr);
            std::vector<Candidate> hits[4];
            for (int64_t t = A.bin - w; t <= A.bin + w; ++t) {
                for (int64_t u = p_lo; u <= p_hi; ++u) {
                    const int64_t i = direction == 0 ? t : u, j = direction == 0 ? u : t;
                    if (j - i < min_gap) continue;
                    const std::array<Sums, 4> q = quadrants(block, fa + i, fa + j, n, true, rd.k);
                    for (int sa = 0; sa < 2; ++sa) {
                        for (int sb = 0; sb < 2; ++sb) {
                            Candidate c;
                            if (cnv_corner(cfg, rd, block, q, A.chrom, A.chrom, i, j, sa, sb, c)) hits[sa * 2 + sb].push_back(c);
                        }
                    }
                }
            }
            for (auto& h : hits) {
                std::stable_sort(h.begin(), h.end(), [](const Candidate& x, const Candidate& y) {
                    if (x.rank != y.rank) return x.rank > y.rank;
                    return std::tie(x.i, x.j) < std::tie(y.i, y.j);
                });
                std::vector<Candidate> kept;
                for (const Candidate& c : h) {
                    bool near = false;
                    for (const Candidate& k : kept) {
                        const int64_t pc = direction == 0 ? c.j : c.i, pk = direction == 0 ? k.j : k.i;
                        const int64_t ac = direction == 0 ? c.i : c.j, ak = direction == 0 ? k.i : k.j;
                        if (std::llabs(pc - pk) < n && std::llabs(ac - ak) <= 2 * w) near = true;
                    }
                    if (!near && kept.size() < 3) kept.push_back(c);
                }
                per[a].insert(per[a].end(), kept.begin(), kept.end());
            }
        }
    });
    std::vector<Candidate> out;
    for (auto& v : per) out.insert(out.end(), v.begin(), v.end());
    return out;
}

// Refinement at the finest resolution: among the corners within one coarse bin of the coarse corner
// the one with the largest log(oe_pred / oe_adj) x -rho. Sets the breakends and the precision.
// The fine boundaries within one coarse bin of the coarse boundary.
// The coarse corner of a hot region can sit a few coarse bins from the sharpest corner of the region: one bin in
// trans, where the hot blocks of amplicons make a wider search pick corners inside the block, two in cis.
std::pair<int64_t, int64_t> refine_window(const Resolution& coarse, const Resolution& fine, int64_t boundary, int64_t chrom_bins,
                                          int64_t bins) {
    const int64_t n = fine.n;
    return {std::max<int64_t>(n, (boundary - bins) * coarse.res / fine.res), std::min(chrom_bins - n, (boundary + bins) * coarse.res / fine.res)};
}

int refine_bins_of(const Candidate& c, const Resolution& coarse) {
    if (c.refine_bins > 0) return c.refine_bins;
    return c.ca == c.cb ? coarse.n : 1;
}

void refine(const Resolution& coarse, const Resolution& fine, Candidate& c, const RowCache* cache) {
    const auto bp_of = breakend_bp;
    c.precision = coarse.res;
    c.disc_res = coarse.res;
    c.pos_a = bp_of(coarse, c.ca, c.i, c.sa);
    c.pos_b = bp_of(coarse, c.cb, c.j, c.sb);
    if (fine.res >= coarse.res) return;
    const int n = fine.n;
    const int64_t fa = fine.first(static_cast<size_t>(c.ca));
    const int64_t fb = fine.first(static_cast<size_t>(c.cb));
    const int64_t na = fine.chrom_bins(static_cast<size_t>(c.ca));
    const int64_t nb = fine.chrom_bins(static_cast<size_t>(c.cb));
    const auto [ia0, ia1] = refine_window(coarse, fine, c.i, na, refine_bins_of(c, coarse));
    const auto [ib0, ib1] = refine_window(coarse, fine, c.j, nb, refine_bins_of(c, coarse));
    if (ia1 < ia0 || ib1 < ib0) return;
    const Block block = build_block(fine, c.ca, c.cb, fa + ia0 - n, fa + ia1 + n, fb + ib0 - n, fb + ib1 + n, true, false, cache);
    double best = 0.0;
    int64_t bi = -1, bj = -1;
    for (int64_t i = ia0; i <= ia1; ++i) {
        for (int64_t j = ib0; j <= ib1; ++j) {
            if (c.ca == c.cb && j - i < 2 * n) continue;
            const std::array<Sums, 4> q = quadrants(block, fa + i, fb + j, n, true, fine.k);
            const Decision d = decide(q, c.sa, c.sb, n, fine.k, false);
            if (!(d.lr > 0)) continue;
            const double rho = rho_from_cells(block, fa + i, fb + j, c.sa, c.sb, n, fine.k);
            const double rank = c.amplified ? d.lr : (rho < 0 ? d.lr * -rho : 0.0);
            if (rank > best) {
                best = rank;
                bi = i;
                bj = j;
            }
        }
    }
    if (bi >= 0) {
        c.precision = fine.res;
        c.fine_rank = best;
        c.pos_a = bp_of(fine, c.ca, bi, c.sa);
        c.pos_b = bp_of(fine, c.cb, bj, c.sb);
    }
}

// Several proposals of one hot region can refine to the same corner, and the band scan can find what the coarse
// scan found: the best refined one stays. In cis a corner of another orientation whose predicted quadrant
// overlaps that of a better refined corner in two or more finest bins is a flank of the same hot region: the sharpest
// corner decides the orientation, not the coarse bins. `quadrant_bp` is the side of a coarse quadrant.
void merge_candidates(std::vector<Candidate>& candidates, int64_t radius_bp, int64_t quadrant_bp, int64_t min_overlap_bp) {
    const auto span = [&](int64_t at, int side) { return std::make_pair(side == kL ? at - quadrant_bp + 1 : at, side == kL ? at : at + quadrant_bp - 1); };
    const auto overlap = [](std::pair<int64_t, int64_t> a, std::pair<int64_t, int64_t> b) {
        return std::min(a.second, b.second) - std::max(a.first, b.first) + 1;
    };
    std::stable_sort(candidates.begin(), candidates.end(), [](const Candidate& x, const Candidate& y) {
        if (x.fine_rank != y.fine_rank) return x.fine_rank > y.fine_rank;
        return std::tie(x.ca, x.cb, x.pos_a, x.pos_b, x.sa, x.sb) < std::tie(y.ca, y.cb, y.pos_a, y.pos_b, y.sa, y.sb);
    });
    std::vector<Candidate> kept;
    for (const Candidate& c : candidates) {
        bool dup = false;
        for (Candidate& k : kept) {
            if (k.ca == c.ca && k.cb == c.cb && k.sa == c.sa && k.sb == c.sb && std::llabs(k.pos_a - c.pos_a) <= radius_bp &&
                std::llabs(k.pos_b - c.pos_b) <= radius_bp) {
                if (!c.cnv) k.cnv = false;  // a scan of the matrix found it as well
                dup = true;
                break;
            }
            if (c.ca == c.cb && k.ca == c.ca && k.cb == c.cb && (k.sa != c.sa || k.sb != c.sb)) {
                const int64_t rows = overlap(span(k.pos_a, k.sa), span(c.pos_a, c.sa));
                const int64_t cols = overlap(span(k.pos_b, k.sb), span(c.pos_b, c.sb));
                if ((rows >= min_overlap_bp && cols >= -quadrant_bp) || (cols >= min_overlap_bp && rows >= -quadrant_bp)) {
                    dup = true;
                    break;
                }
            }
        }
        if (!dup) kept.push_back(c);
    }
    candidates = std::move(kept);
}

void refine_all(const Resolution& coarse, const Resolution& fine, std::vector<Candidate>& candidates, unsigned threads) {
    std::vector<RowRequest> requests;
    for (Candidate& c : candidates) refine(coarse, coarse, c, nullptr);  // the coarse positions
    for (const Candidate& c : candidates) {
        const auto w = refine_window(coarse, fine, c.i, fine.chrom_bins(static_cast<size_t>(c.ca)), refine_bins_of(c, coarse));
        requests.push_back({c.ca, w.first - fine.n, w.second + fine.n});
    }
    batch_rows(fine, requests, threads, [&](size_t k, const RowCache& cache) { refine(coarse, fine, candidates[k], &cache); });
}

// ---------------------------------------------------------------------------------------------
// Output rows

struct Row {
    bool proposal = false;  // a matrix-only row from a proposal: it must also hold at the coarse resolution
    int c1 = 0, c2 = 0;
    std::string name1, name2;
    int64_t pos1 = 0, pos2 = 0;
    int side1 = kL, side2 = kL;
    std::string type;
    std::string support = "NA", partners1 = "NA", partners2 = "NA";
    std::string layer;
    std::string precision;
    std::vector<Score> scores;
    std::string nearest = "NA";
    int nearby = 0;
    bool blacklisted = false;
    size_t uid = 0;                    // position before the final sort
    int64_t end_distance = -1;         // of the nearer breakend to its chromosome end; -1 unknown
    size_t secondary_uid = static_cast<size_t>(-1);
    double score = kNaN;  // -log10 p of s at the finest resolution where the row is supported
    std::vector<std::string> extra;
    Oriented o;
    bool rescued = false;    // scored with the coverage weights of the masked bins
    bool cnv_only = false;   // proposed by the copy-number layer alone
    bool amplified = false;  // both breakends keep a copy-number gain: no decay is asked
    int64_t disc_res = 0;    // resolution of the discovery; 0: a read junction
    bool in_region = false;  // a breakend lies in an interval (only reported with intervals)
    bool in_problem = false; // a breakend lies in a problem region (only reported with problem regions)
};

std::string num(double v, const char* fmt) {
    if (std::isinf(v) && v > 0) return "Inf";
    if (!std::isfinite(v)) return "NA";
    char buf[64];
    std::snprintf(buf, sizeof buf, fmt, v);
    return buf;
}

std::string derive_type(int c1, int64_t p1, int s1, int c2, int64_t p2, int s2) {
    if (c1 != c2) return "interchromosomal";
    const bool forward = p1 <= p2;
    const int sa = forward ? s1 : s2;
    const int sb = forward ? s2 : s1;
    if (sa == kL && sb == kR) return "deletion_like";
    if (sa == kR && sb == kL) return "duplication_like";
    return "inversion_like";
}

std::vector<std::pair<int64_t, std::string>> all_resolutions(const Options& opt) {
    std::vector<std::pair<int64_t, std::string>> all;
    for (const std::string& path : opt.matrices) {
        if (path.find("::") != std::string::npos) {
            const CoolFile cool(path);
            const json::Value* bs = cool.info_value("bin-size");
            all.emplace_back(bs != nullptr && bs->is_number() ? static_cast<int64_t>(bs->as_double()) : 0, path);
            continue;
        }
        for (auto& entry : matrixqc::cool_uris(path)) {
            if (entry.first == 0) {
                const CoolFile cool(entry.second);
                const json::Value* bs = cool.info_value("bin-size");
                if (bs != nullptr && bs->is_number()) entry.first = static_cast<int64_t>(bs->as_double());
            }
            all.push_back(entry);
        }
    }
    std::sort(all.begin(), all.end());
    for (size_t k = 1; k < all.size(); ++k) {
        if (all[k].first == all[k - 1].first) fail("two matrices have the resolution " + std::to_string(all[k].first));
    }
    return all;
}

std::vector<std::pair<int64_t, std::string>> select_resolutions(const Options& opt) {
    const std::vector<std::pair<int64_t, std::string>> all = all_resolutions(opt);
    std::vector<std::pair<int64_t, std::string>> chosen;
    if (!opt.resolutions.empty()) {
        for (const int64_t want : opt.resolutions) {
            const auto it = std::find_if(all.begin(), all.end(), [&](const auto& e) { return e.first == want; });
            if (it == all.end()) fail("no matrix has the resolution " + std::to_string(want));
            chosen.push_back(*it);
        }
    } else if (all.size() <= 2) {
        chosen = all;
    } else {
        for (const int64_t want : {int64_t{10000}, int64_t{100000}}) {
            const std::pair<int64_t, std::string>* best = nullptr;
            for (const auto& e : all) {
                if (std::find(chosen.begin(), chosen.end(), e) != chosen.end()) continue;
                if (best == nullptr || std::llabs(e.first - want) < std::llabs(best->first - want)) best = &e;
            }
            chosen.push_back(*best);
        }
    }
    std::sort(chosen.begin(), chosen.end());
    chosen.erase(std::unique(chosen.begin(), chosen.end()), chosen.end());
    return chosen;
}

int chrom_index(const Config& cfg, const std::string& name) {
    for (size_t c = 0; c < cfg.chroms.size(); ++c) {
        if (cfg.chroms[c] == name) return static_cast<int>(c);
    }
    const std::string alt = name.rfind("chr", 0) == 0 ? name.substr(3) : "chr" + name;
    for (size_t c = 0; c < cfg.chroms.size(); ++c) {
        if (cfg.chroms[c] == alt) return static_cast<int>(c);
    }
    return -1;
}

}  // namespace

Result run(const Options& options) {
    const auto t0 = std::chrono::steady_clock::now();
    const auto log = [&](const std::string& what) {
        std::fprintf(stderr, "hicMatrixStructuralVariants: %s (%.0f s)\n", what.c_str(),
                     std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
    };
    if (options.matrices.empty()) fail("no matrix given");
    Config cfg;
    cfg.opt = options;
    const unsigned threads = std::max(1U, options.threads);
    const auto chosen = select_resolutions(options);
    if (chosen.empty()) fail("no resolution selected");
    cfg.res.resize(chosen.size());
    // the first (finest) resolution defines the numbering of the chromosomes
    cfg.chroms = CoolFile(chosen[0].second).chrom_names();
    for (size_t k = 0; k < chosen.size(); ++k) {
        cfg.res[k].uri = chosen[k].second;
        load_resolution(cfg.res[k], options, threads, cfg.chroms);
        log("expected values of resolution " + std::to_string(cfg.res[k].res));
    }
    // Search modes and resources: intervals and problem regions against the header of the matrix.
    sv::SelectedResources selected;
    {
        const sv::SelectionRequest& wanted = options.selection;
        if (!wanted.region_files.empty() || !wanted.problem_files.empty() || !wanted.resources.empty()) {
            std::vector<int64_t> lengths;
            for (size_t c = 0; c < cfg.chroms.size(); ++c) lengths.push_back(cfg.res.front().length(c));
            selected = sv::select_resources(wanted, cfg.chroms, lengths);
            if (!selected.sequences.empty()) fail("sequence resources are not used by hicMatrixStructuralVariants");
        }
        if (options.region_min_support > 0 && !selected.has_regions) {
            fail("--regionMinSupport needs intervals (--regionsFile or a region resource)");
        }
        if (options.problem_mode != "add" && options.problem_mode != "replace") fail("--problemMode must be add or replace");
        if (options.drop_problem_regions && !selected.has_problem) {
            fail("--dropProblemRegions needs problem regions (--problemFile or a resource of the role problem)");
        }
    }
    const bool has_regions = selected.has_regions;
    const bool has_problem = selected.has_problem;
    const bool restrict_to_regions = has_regions && options.regions_mode != "relax";
    // A breakend is in a set when its bin of the finest resolution overlaps an interval.
    const auto bin_in = [&](const sv::RegionSet& set, int chrom, int64_t pos) {
        if (chrom < 0 || static_cast<size_t>(chrom) >= cfg.chroms.size()) return false;
        const int64_t bin = cfg.res.front().res;
        const int64_t begin = std::max<int64_t>(0, pos) / bin * bin;
        return set.overlaps(cfg.chroms[static_cast<size_t>(chrom)], begin, begin + bin);
    };
    const auto pair_in = [&](const sv::RegionSet& set, int c1, int64_t p1, int c2, int64_t p2) {
        return bin_in(set, c1, p1) || bin_in(set, c2, p2);
    };
    Result result;
    result.messages = selected.messages;
    result.has_regions = has_regions;
    result.has_problem = has_problem;

    for (size_t k = 0; k < cfg.res.size(); ++k) {
        cfg.res[k].n = options.quadrant_bins > 0 ? static_cast<int>(options.quadrant_bins)
                                                 : (k + 1 == cfg.res.size() && cfg.res.size() > 1 ? 5
                                                    : (cfg.res.size() == 1 ? 5 : 10));
    }
    for (Resolution& rd : cfg.res) {
        // k x k pixels at the corner: about --excludeCornerBp, at least one bin, at most half of a quadrant side
        rd.k = options.exclude_corner_bp <= 0 ? 0
               : static_cast<int>(std::clamp<int64_t>((options.exclude_corner_bp + rd.res - 1) / rd.res, 1, rd.n / 2));
    }
    const Resolution& coarse = cfg.res.back();
    const Resolution& fine = cfg.res.front();

    const auto set_defaults = [&](Resolution& rd) {
        rd.n = options.quadrant_bins > 0 ? static_cast<int>(options.quadrant_bins) : 10;
        rd.k = options.exclude_corner_bp <= 0 ? 0
               : static_cast<int>(std::clamp<int64_t>((options.exclude_corner_bp + rd.res - 1) / rd.res, 1, rd.n / 2));
    };
    // The copy-number layer: the coverage of the resolution closest to --cnvResolution, its segments, and the rescued
    // resolutions (every scored resolution and the one of the segmentation).
    std::optional<Resolution> cn_rescued;
    std::vector<Resolution> rescued;
    if (options.cnv) {
        const auto all = all_resolutions(options);
        const auto* pick = &all.front();
        for (const auto& e : all) {
            if (std::llabs(e.first - options.cnv_resolution) < std::llabs(pick->first - options.cnv_resolution)) pick = &e;
        }
        Resolution cn_rd;
        cn_rd.uri = pick->second;
        load_resolution(cn_rd, options, threads, cfg.chroms);
        set_defaults(cn_rd);
        const std::vector<double> cov = matrixcnv::raw_marginals(*cn_rd.cool, threads);
        matrixcnv::Options co;
        co.penalty = options.cnv_penalty;
        co.min_step = options.cnv_min_step;
        co.min_bins = options.cnv_min_bins;
        matrixcnv::Profile prof = matrixcnv::segment_coverage(cov, cn_rd.layout.names, cn_rd.layout.lengths, cn_rd.layout.first_bin,
                                                              cn_rd.res, co, threads);
        result.copy_ratio = matrixcnv::to_bedgraph(prof);
        // renumber as the chromosomes of the first resolution
        matrixcnv::Profile master = prof;
        master.names = cfg.chroms;
        master.lengths.assign(cfg.chroms.size(), 0);
        master.segments.assign(cfg.chroms.size(), {});
        master.low.assign(cfg.chroms.size(), {});
        for (size_t m = 0; m < cfg.chroms.size(); ++m) {
            for (size_t c = 0; c < prof.names.size(); ++c) {
                if (prof.names[c] == cfg.chroms[m]) {
                    master.lengths[m] = prof.lengths[c];
                    master.segments[m] = prof.segments[c];
                    master.low[m] = prof.low[c];
                }
            }
        }
        cfg.cn = std::move(master);
        size_t segments = 0;
        for (const auto& v : cfg.cn->segments) segments += v.size();
        log("copy number at " + std::to_string(cn_rd.res) + " bp: " + std::to_string(segments) + " segments, noise " + num(cfg.cn->sigma, "%.3f") + " log2");
        cn_rescued = make_rescued(cn_rd, cov, options.cnv_rescue_coverage);
        for (const Resolution& rd : cfg.res) {
            rescued.push_back(make_rescued(rd, matrixcnv::raw_marginals(*rd.cool, threads), options.cnv_rescue_coverage));
        }
        log("coverage of the scored resolutions");
    }

    // Extra resolutions of the cis discovery
    std::vector<Resolution> extra;
    if (options.detect) {
        const auto all = all_resolutions(options);
        for (const int64_t want : options.discovery_resolutions) {
            if (want <= 0 || want == coarse.res || want == fine.res) continue;
            const auto it = std::find_if(all.begin(), all.end(), [&](const auto& e) { return e.first == want; });
            if (it == all.end() || it->first <= fine.res) continue;
            Resolution rd;
            rd.uri = it->second;
            load_resolution(rd, options, threads, cfg.chroms);
            set_defaults(rd);
            // the quadrants of the extra resolutions are about as wide as 250 kb, so that the events of a cluster stay apart
            if (options.quadrant_bins <= 0) {
                rd.n = static_cast<int>(std::max<int64_t>(5, 250000 / rd.res));
                rd.k = options.exclude_corner_bp <= 0 ? 0
                       : static_cast<int>(std::clamp<int64_t>((options.exclude_corner_bp + rd.res - 1) / rd.res, 1, rd.n / 2));
            }
            log("expected values of resolution " + std::to_string(rd.res));
            extra.push_back(std::move(rd));
        }
    }
    JunctionTable table;
    if (!options.junctions.empty()) table = read_junctions(options.junctions, options.junction_format);

    // Read junctions: scored when the support is high enough.
    struct ReadJ {
        const Junction* j;
        int c1, c2;
        bool scored;
    };
    std::vector<ReadJ> reads;
    for (const Junction& j : table.junctions) {
        const int c1 = chrom_index(cfg, j.chrom1), c2 = chrom_index(cfg, j.chrom2);
        bool scored = true;
        if (has_regions) {
            const bool inside = pair_in(selected.regions, c1, j.pos1, c2, j.pos2);
            const int64_t threshold = (options.region_min_support > 0 && inside)
                                          ? std::min(options.min_support, options.region_min_support)
                                          : options.min_support;
            scored = j.support >= threshold;
            if (restrict_to_regions && !inside) {
                if (scored) ++result.outside_regions;
                scored = false;
            }
        } else {
            scored = j.support >= options.min_support;
        }
        reads.push_back({&j, c1, c2, scored});
    }
    std::vector<Row> rows;
    std::vector<size_t> row_of_read(reads.size(), static_cast<size_t>(-1));
    for (size_t k = 0; k < reads.size(); ++k) {
        if (!reads[k].scored) continue;
        const Junction& j = *reads[k].j;
        Row r;
        r.c1 = reads[k].c1;
        r.c2 = reads[k].c2;
        r.name1 = j.chrom1;
        r.name2 = j.chrom2;
        r.pos1 = j.pos1;
        r.pos2 = j.pos2;
        r.side1 = j.side1;
        r.side2 = j.side2;
        r.type = j.type;
        r.support = std::to_string(j.support);
        r.partners1 = j.partners1;
        r.partners2 = j.partners2;
        r.precision = "bp";
        r.extra = j.extra;
        r.scores.assign(cfg.res.size(), Score{});
        if (r.c1 >= 0 && r.c2 >= 0) {
            r.o = orient(r.c1, j.pos1, j.side1, r.c2, j.pos2, j.side2);
            r.amplified = cfg.amplified(r.o.ca, r.o.pa, r.o.sa, r.o.cb, r.o.pb, r.o.sb);
        } else {
            for (Score& s : r.scores) s.status = "unknown_chromosome";
        }
        row_of_read[k] = rows.size();
        rows.push_back(std::move(r));
    }
    // Chromosome index of an unknown chromosome is kept sortable
    for (Row& r : rows) {
        if (r.c1 < 0) r.c1 = static_cast<int>(cfg.chroms.size());
        if (r.c2 < 0) r.c2 = static_cast<int>(cfg.chroms.size());
    }

    // Discovery
    std::vector<Candidate> candidates;
    if (options.detect) {
        candidates = discover(cfg, coarse, threads, nullptr);
        log("detection: " + std::to_string(candidates.size()) + " candidates");
        if (fine.res < coarse.res) {
            refine_all(coarse, fine, candidates, threads);
        } else {
            for (Candidate& c : candidates) refine(coarse, fine, c, nullptr);
        }
        log("refined");
        if (options.band_max_distance > 0 && fine.res < coarse.res) {
            std::vector<Candidate> band = discover_band(cfg, fine, threads, options.band_max_distance, 256, options.band_proposal_z);
            log("cis band at " + std::to_string(fine.res) + " bp: " + std::to_string(band.size()) + " candidates");
            candidates.insert(candidates.end(), band.begin(), band.end());
        }
        for (const Resolution& rd : extra) {
            std::vector<Candidate> found = discover_band(cfg, rd, threads, 0, 128, options.discovery_proposal_z);
            log("cis scan at " + std::to_string(rd.res) + " bp: " + std::to_string(found.size()) + " candidates");
            refine_all(rd, fine, found, threads);
            candidates.insert(candidates.end(), found.begin(), found.end());
        }
        if (cn_rescued.has_value() && !rescued.empty()) {
            std::vector<Candidate> found = cnv_candidates(cfg, *cn_rescued, threads);
            log("copy-number boundaries: " + std::to_string(found.size()) + " candidate corners");
            refine_all(*cn_rescued, rescued.front(), found, threads);
            candidates.insert(candidates.end(), found.begin(), found.end());
        }
        // (candidates that no scan of the matrix and no copy-number layer reached keep their flags)
        merge_candidates(candidates, coarse.res, static_cast<int64_t>(coarse.n) * coarse.res, 2 * fine.res);
        if (restrict_to_regions) {
            // The scans calibrate their null over all corners of the genome, so they are not restricted: the candidates
            // are the subset of the unrestricted ones with a breakend in an interval.
            const size_t before = candidates.size();
            candidates.erase(std::remove_if(candidates.begin(), candidates.end(),
                                            [&](const Candidate& c) { return !pair_in(selected.regions, c.ca, c.pos_a, c.cb, c.pos_b); }),
                             candidates.end());
            result.outside_regions += before - candidates.size();
        }
    }

    // Merge: a candidate that matches a read junction of enough support belongs to it.
    std::vector<std::string> nearest_for_read;
    for (const Candidate& c : candidates) {
        int best_read = -1;
        int64_t best_dist = std::numeric_limits<int64_t>::max();
        bool absorbed = false;
        for (size_t k = 0; k < reads.size(); ++k) {
            if (reads[k].c1 < 0 || reads[k].c2 < 0) continue;
            const Junction& j = *reads[k].j;
            const Oriented o = orient(reads[k].c1, j.pos1, j.side1, reads[k].c2, j.pos2, j.side2);
            if (o.ca != c.ca || o.cb != c.cb || o.sa != c.sa || o.sb != c.sb) continue;
            const int64_t da = std::llabs(o.pa / coarse.res - (c.sa == kL ? c.i - 1 : c.i));
            const int64_t db = std::llabs(o.pb / coarse.res - (c.sb == kL ? c.j - 1 : c.j));
            if (da > options.match_tolerance || db > options.match_tolerance) continue;
            if (reads[k].scored) {
                absorbed = true;
                break;
            }
            if (da + db < best_dist) {
                best_dist = da + db;
                best_read = static_cast<int>(k);
            }
        }
        if (absorbed) continue;
        Row r;
        r.c1 = c.ca;
        r.c2 = c.cb;
        r.name1 = cfg.chroms[static_cast<size_t>(c.ca)];
        r.name2 = cfg.chroms[static_cast<size_t>(c.cb)];
        r.pos1 = c.pos_a;
        r.pos2 = c.pos_b;
        r.side1 = c.sa;
        r.side2 = c.sb;
        r.type = derive_type(c.ca, c.pos_a, c.sa, c.cb, c.pos_b, c.sb);
        r.layer = "matrix_only";
        r.proposal = !c.confident && !c.band && !c.cnv;
        r.rescued = c.rescued;
        r.cnv_only = c.cnv;
        r.disc_res = c.disc_res;
        r.precision = std::to_string(c.precision);
        r.o = {c.ca, c.cb, c.pos_a, c.pos_b, c.sa, c.sb};
        r.amplified = cfg.amplified(c.ca, c.pos_a, c.sa, c.cb, c.pos_b, c.sb);
        r.scores.assign(cfg.res.size(), Score{});
        if (best_read >= 0) {
            const Junction& j = *reads[static_cast<size_t>(best_read)].j;
            r.nearest = j.chrom1 + ":" + std::to_string(j.pos1) + ":" + side_char(j.side1) + "-" + j.chrom2 + ":" +
                        std::to_string(j.pos2) + ":" + side_char(j.side2) + ":" + std::to_string(j.support);
        }
        rows.push_back(std::move(r));
    }

    // The panel of normals: a row whose two breakends are both within --matchTolerance coarse bins of an
    // entry is an artefact and is never supported.
    if (has_regions || has_problem) {
        for (Row& r : rows) {
            if (has_regions) r.in_region = pair_in(selected.regions, r.c1, r.pos1, r.c2, r.pos2);
            if (has_problem) r.in_problem = pair_in(selected.problem, r.c1, r.pos1, r.c2, r.pos2);
        }
    }
    // Problem regions are an exclusion input like the panel of normals: their events are artefacts. --problemMode
    // replace uses them instead of --excludeJunctions.
    if (has_problem) {
        for (Row& r : rows) {
            if (r.in_problem) r.blacklisted = true;
        }
    }
    if (!options.exclude_junctions.empty() && !(has_problem && options.problem_mode == "replace")) {
        struct Entry {
            int c1, c2;
            int64_t lo1, hi1, lo2, hi2;
        };
        std::vector<Entry> entries;
        std::ifstream in(options.exclude_junctions);
        if (!in) fail("cannot read " + options.exclude_junctions);
        std::string line;
        while (std::getline(in, line)) {
            if (!line.empty() && line.back() == '\r') line.pop_back();
            if (readbed::is_comment_line(line)) continue;
            const std::vector<std::string> f = readbed::split_line(line, false);
            if (f.size() < 6) fail(options.exclude_junctions + ": a BEDPE line needs at least 6 columns");
            const int c1 = chrom_index(cfg, f[0]), c2 = chrom_index(cfg, f[3]);
            if (c1 < 0 || c2 < 0) continue;
            entries.push_back({c1, c2, parse_int(f[1], "start1"), parse_int(f[2], "end1"), parse_int(f[4], "start2"), parse_int(f[5], "end2")});
        }
        const int64_t slack = options.match_tolerance * coarse.res;
        const auto within = [&](int64_t pos, int64_t lo, int64_t hi) { return pos >= lo - slack && pos <= hi + slack; };
        for (Row& r : rows) {
            for (const Entry& e : entries) {
                const bool same = e.c1 == r.c1 && e.c2 == r.c2 && within(r.pos1, e.lo1, e.hi1) && within(r.pos2, e.lo2, e.hi2);
                const bool swapped = e.c1 == r.c2 && e.c2 == r.c1 && within(r.pos2, e.lo1, e.hi1) && within(r.pos1, e.lo2, e.hi2);
                if (same || swapped) {
                    r.blacklisted = true;
                    break;
                }
            }
        }
    }

    // Score everything at every resolution, with the empirical null of that resolution.
    for (size_t k = 0; k < cfg.res.size(); ++k) {
        const Resolution& rd = cfg.res[k];
        std::vector<Item> items;
        for (const Row& r : rows) {
            Item it;
            it.o = r.o;
            it.skip = r.scores[k].status == "unknown_chromosome";
            it.rescue = r.rescued && !rescued.empty();
            items.push_back(it);
        }
        const size_t row_items = items.size();
        std::vector<std::pair<int, int>> trans_pairs;
        for (const Item& it : items) {
            if (!it.skip && it.o.ca != it.o.cb) trans_pairs.emplace_back(it.o.ca, it.o.cb);
        }
        std::sort(trans_pairs.begin(), trans_pairs.end());
        trans_pairs.erase(std::unique(trans_pairs.begin(), trans_pairs.end()), trans_pairs.end());
        const std::vector<Item> samples = sample_corners(rd, trans_pairs);
        items.insert(items.end(), samples.begin(), samples.end());
        score_items(rd, items, threads);
        if (!rescued.empty()) score_items(rescued[k], items, threads, true);
        log("scored " + std::to_string(row_items) + " rows and " + std::to_string(samples.size()) + " sampled corners at " + std::to_string(rd.res));
        const int nchrom = static_cast<int>(rd.nchrom());
        const auto class_of = [&](const Item& it) {
            if (it.null_class >= 0) return it.null_class;
            return it.o.ca != it.o.cb ? kPairClass + it.o.ca * nchrom + it.o.cb : it.sc.cls;
        };
        std::map<int, std::vector<double>> null_values;
        std::vector<double> pooled_cis;
        for (size_t m = row_items; m < items.size(); ++m) {
            if (!std::isfinite(items[m].sc.s)) continue;
            const int cls = class_of(items[m]);
            null_values[cls].push_back(items[m].sc.s);
            if (cls >= 1 && cls < kClasses) pooled_cis.push_back(items[m].sc.s);
        }
        const NullFit cis_fit = fit_values(pooled_cis);
        const NullFit trans_fit = fit_values(null_values[0]);
        std::map<int, NullFit> fit;
        for (const auto& [cls, v] : null_values) {
            NullFit f = fit_values(v);
            if (!f.ok) f = (cls >= 1 && cls < kClasses) ? cis_fit : trans_fit;
            fit[cls] = f;
        }
        const auto null_of = [&](const Item& it) -> NullFit {
            const auto f = fit.find(class_of(it));
            if (f != fit.end() && f->second.ok) return f->second;
            return it.o.ca == it.o.cb ? cis_fit : trans_fit;
        };
        std::vector<size_t> tested;
        std::vector<double> pvalues;
        for (size_t m = 0; m < row_items; ++m) {
            if (items[m].skip) continue;
            Score sc = items[m].sc;
            sc.p = sc.status == "pending" ? null_p(null_of(items[m]), sc.s) : kNaN;
            if (std::isfinite(sc.p)) {
                const NullFit nf = null_of(items[m]);
                sc.nlogp = minus_log10_tail((sc.s - nf.centre) / nf.scale);
            }
            rows[m].scores[k] = sc;
            if (std::isfinite(sc.p)) {
                tested.push_back(m);
                pvalues.push_back(sc.p);
            }
        }
        const std::vector<double> qvalues = stats::benjamini_hochberg_adjusted(pvalues);
        for (size_t m = 0; m < tested.size(); ++m) rows[tested[m]].scores[k].q = qvalues[m];
        for (size_t m = 0; m < row_items; ++m) {
            Score& sc = rows[m].scores[k];
            if (sc.status != "pending") continue;
            if (rows[m].blacklisted) {
                sc.status = "blacklisted";
                continue;
            }
            const bool strong = sc.oe_pred >= options.min_obs_exp && sc.oe_pred >= options.min_ratio * sc.oe_adj &&
                                (sc.rho < 0 || rows[m].amplified) && sc.spread >= options.min_spread;
            sc.status = strong && std::isfinite(sc.q) && sc.q <= options.score_fdr ? "supported" : "not_supported";
        }
    }
    // A matrix-only candidate stays only when the junction scoring supports it at the finest
    // resolution (which includes the spread of its predicted quadrant, --minSpread).
    // A proposal (a coarse corner below the calibration) must also show the step at the coarsest resolution
    // (obs/exp, ratio, decay and q); the spread of a corner that the coarse bins smear is not asked there.
    const auto coarse_step = [&](const Row& r) {
        const Score& sc = r.scores.back();
        return sc.oe_pred >= options.min_obs_exp && sc.oe_pred >= options.min_ratio * sc.oe_adj && (sc.rho < 0 || r.amplified) &&
               std::isfinite(sc.q) && sc.q <= options.score_fdr;
    };
    rows.erase(std::remove_if(rows.begin(), rows.end(),
                              [&](const Row& r) {
                                  return r.layer == "matrix_only" &&
                                         (r.scores.front().status != "supported" || (r.proposal && !coarse_step(r)));
                              }),
               rows.end());
    if (has_problem) {
        for (const Row& r : rows) result.in_problem += r.in_problem ? 1 : 0;
        if (options.drop_problem_regions) {
            rows.erase(std::remove_if(rows.begin(), rows.end(), [](const Row& r) { return r.in_problem; }), rows.end());
        }
    }
    for (Row& r : rows) {
        if (r.layer.empty()) {
            const bool supported = std::any_of(r.scores.begin(), r.scores.end(),
                                               [](const Score& s) { return s.status == "supported"; });
            r.layer = supported ? "both" : "read_only";
        }
        for (const Score& sc : r.scores) {
            if (sc.status == "supported") {
                r.score = sc.nlogp;
                break;
            }
        }
    }
    // Distance of the nearer breakend to its chromosome end. A matrix-only candidate with both breakends within
    // --minEndDistance of a chromosome end is a contact of telomeres (a 3D feature), not a candidate.
    for (size_t m = 0; m < rows.size(); ++m) {
        Row& r = rows[m];
        r.uid = m;
        if (r.c1 >= static_cast<int>(cfg.chroms.size()) || r.c2 >= static_cast<int>(cfg.chroms.size())) continue;
        const auto to_end = [&](int c, int64_t pos) {
            return std::max<int64_t>(0, std::min(pos, cfg.res[0].length(static_cast<size_t>(c)) - 1 - pos));
        };
        const int64_t d1 = to_end(r.c1, r.pos1), d2 = to_end(r.c2, r.pos2);
        r.end_distance = std::min(d1, d2);
        if (r.layer == "matrix_only" && std::max(d1, d2) <= options.min_end_distance) r.layer = "matrix_subtelomeric";
    }
    // Secondary corners: the derivative block of an event is its predicted quadrant up to --secondaryWindow
    // from the corner. A weaker matrix-only candidate of the same chromosome pair whose corner and predicted
    // quadrant (n bins of the coarsest resolution) lie inside the block of a stronger event is secondary to it.
    if (options.secondary_window > 0) {
        std::vector<size_t> order;
        for (size_t m = 0; m < rows.size(); ++m) {
            if (rows[m].layer == "both" || rows[m].layer == "matrix_only") order.push_back(m);
        }
        const auto support_of = [](const Row& r) { return r.support == "NA" ? int64_t{-1} : std::strtoll(r.support.c_str(), nullptr, 10); };
        std::stable_sort(order.begin(), order.end(), [&](size_t x, size_t y) {
            const Row& a = rows[x];
            const Row& b = rows[y];
            const double sa = std::isfinite(a.score) ? a.score : -1.0, sb = std::isfinite(b.score) ? b.score : -1.0;
            if (sa != sb) return sa > sb;
            if (support_of(a) != support_of(b)) return support_of(a) > support_of(b);
            return std::tie(a.c1, a.pos1, a.c2, a.pos2) < std::tie(b.c1, b.pos1, b.c2, b.pos2);
        });
        const int64_t window = options.secondary_window;
        const int64_t quadrant = static_cast<int64_t>(coarse.n) * coarse.res;
        const int64_t slack = options.match_tolerance * coarse.res;
        const auto extent = [](int64_t pos, int side, int64_t length) {
            return side == kL ? std::make_pair(pos - length, pos) : std::make_pair(pos, pos + length);
        };
        std::vector<size_t> primaries;
        for (const size_t m : order) {
            Row& x = rows[m];
            if (x.layer == "matrix_only") {
                for (const size_t p : primaries) {
                    const Row& primary = rows[p];
                    if (primary.o.ca != x.o.ca || primary.o.cb != x.o.cb) continue;
                    const auto block_a = extent(primary.o.pa, primary.o.sa, window);
                    const auto block_b = extent(primary.o.pb, primary.o.sb, window);
                    const auto xa = extent(x.o.pa, x.o.sa, quadrant);
                    const auto xb = extent(x.o.pb, x.o.sb, quadrant);
                    if (xa.first >= block_a.first - slack && xa.second <= block_a.second + slack &&
                        xb.first >= block_b.first - slack && xb.second <= block_b.second + slack) {
                        x.layer = "matrix_secondary";
                        x.secondary_uid = primary.uid;
                        break;
                    }
                }
            }
            if (x.layer != "matrix_secondary") primaries.push_back(m);
        }
    }
    for (Row& r : rows) {
        if (r.layer == "matrix_only" && r.cnv_only) r.layer = "matrix_cnv";
    }
    for (const Row& r : rows) {
        if (r.layer == "both") ++result.both;
        else if (r.layer == "matrix_cnv") ++result.matrix_cnv;
        else if (r.layer == "read_only") ++result.read_only;
        else if (r.layer == "matrix_only") ++result.matrix_only;
        else if (r.layer == "matrix_secondary") ++result.matrix_secondary;
        else if (r.layer == "matrix_subtelomeric") ++result.matrix_subtelomeric;
    }
    result.read_junctions = reads.size();
    for (const ReadJ& rj : reads) result.skipped_junctions += rj.scored ? 0 : 1;

    // Other junctions within two coarse bins at both breakends, to explain a neighbour that
    // enriches the adjacent quadrant.
    {
        struct NearKey {
            int ca, cb;
            int64_t a, b;
            size_t row;
        };
        std::vector<NearKey> keys;
        for (size_t m = 0; m < rows.size(); ++m) {
            const Oriented& o = rows[m].o;
            if (rows[m].c1 >= static_cast<int>(cfg.chroms.size()) || rows[m].c2 >= static_cast<int>(cfg.chroms.size())) continue;
            keys.push_back({o.ca, o.cb, o.pa / coarse.res, o.pb / coarse.res, m});
        }
        std::sort(keys.begin(), keys.end(), [](const NearKey& x, const NearKey& y) {
            return std::tie(x.ca, x.cb, x.a, x.b, x.row) < std::tie(y.ca, y.cb, y.a, y.b, y.row);
        });
        for (size_t k = 0; k < keys.size(); ++k) {
            int count = 0;
            for (size_t m = k; m-- > 0;) {
                if (keys[m].ca != keys[k].ca || keys[m].cb != keys[k].cb || keys[k].a - keys[m].a > 2) break;
                if (std::llabs(keys[m].b - keys[k].b) <= 2) ++count;
            }
            for (size_t m = k + 1; m < keys.size(); ++m) {
                if (keys[m].ca != keys[k].ca || keys[m].cb != keys[k].cb || keys[m].a - keys[k].a > 2) break;
                if (std::llabs(keys[m].b - keys[k].b) <= 2) ++count;
            }
            rows[keys[k].row].nearby = count;
        }
    }

    // Sort: chromosome order of the matrix, then position.
    std::stable_sort(rows.begin(), rows.end(), [](const Row& a, const Row& b) {
        return std::tie(a.c1, a.pos1, a.c2, a.pos2, a.side1, a.side2) <
               std::tie(b.c1, b.pos1, b.c2, b.pos2, b.side1, b.side2);
    });

    // Output
    std::string& out = result.tsv;
    out += std::string("# hicMatrixStructuralVariants ") + kVersion + "\n";
    out += "# matrix: ";
    for (size_t k = 0; k < options.matrices.size(); ++k) out += (k ? "," : "") + options.matrices[k];
    out += "\n# resolutions:";
    for (const Resolution& rd : cfg.res) out += " " + std::to_string(rd.res) + "(n=" + std::to_string(rd.n) + ")";
    out += "\n";
    char thr[900];
    std::snprintf(thr, sizeof thr,
                  "# thresholds: minObsExp=%g minRatio=%g minSpread=%g scoreFDR=%g detectFDR=%g excludeCornerBp=%lld minSupport=%lld "
                  "minCisDistance=%lld matchTolerance=%lld minEndDistance=%lld secondaryWindow=%lld proposalZ=%g bandMaxDistance=%lld detect=%s "
                  "cnv=%s cnvResolution=%lld cnvPenalty=%g cnvMinStep=%g cnvMinBins=%lld cnvGainLog2=%g\n",
                  options.min_obs_exp, options.min_ratio, options.min_spread, options.score_fdr, options.detect_fdr,
                  static_cast<long long>(options.exclude_corner_bp),
                  static_cast<long long>(options.min_support), static_cast<long long>(options.min_cis_distance),
                  static_cast<long long>(options.match_tolerance), static_cast<long long>(options.min_end_distance),
                  static_cast<long long>(options.secondary_window), options.proposal_z,
                  static_cast<long long>(options.band_max_distance), options.detect ? "yes" : "no", options.cnv ? "yes" : "no",
                  static_cast<long long>(cfg.cn.has_value() ? cfg.cn->res : 0), options.cnv_penalty, options.cnv_min_step,
                  static_cast<long long>(options.cnv_min_bins), options.cnv_gain_log2);
    out += thr;
    if (has_regions || has_problem) {
        out += "# regions: mode=" + std::string(has_regions ? options.regions_mode : "none") + " intervals=" +
               std::to_string(selected.regions.size()) + " regionMinSupport=" + std::to_string(options.region_min_support) +
               " problemRegions=" + std::to_string(selected.problem.size()) + " problemMode=" + options.problem_mode +
               " dropProblemRegions=" + (options.drop_problem_regions ? "yes" : "no") + "\n";
    }
    std::vector<std::string> header = {"id",   "chrom1", "pos1",     "side1",   "chrom2",     "pos2",
                                       "side2", "type",   "size",     "support_dedup", "partners1",
                                       "partners2", "layer", "position_precision"};
    for (const Resolution& rd : cfg.res) {
        const std::string s = std::to_string(rd.res);
        for (const char* m : {"oe_pred_", "oe_adj_max_", "oe_opp_", "ratio_", "spread_", "z_", "p_", "q_", "rho_", "status_"}) header.push_back(m + s);
    }
    header.push_back("nearest_read_junction");
    header.push_back("nearby_junctions");
    header.push_back("score");
    header.push_back("artefact_blacklist");
    header.push_back("end_distance");
    header.push_back("secondary_of");
    for (const char* name : {"discovery_resolution", "cn_ratio1", "cn_ratio2", "cn_step1", "cn_step2"}) header.push_back(name);
    if (has_regions) header.push_back("in_region");
    if (has_problem) header.push_back("in_problem_region");
    const std::set<std::string> taken(header.begin(), header.end());
    for (const std::string& name : table.extra_names) {
        header.push_back(taken.count(name) ? "input_" + name : name);
    }
    for (size_t k = 0; k < header.size(); ++k) out += (k ? "\t" : "") + header[k];
    out += "\n";
    std::string bedpe;
    std::vector<std::pair<double, std::string>> ranked;
    std::vector<size_t> id_of(rows.size());
    for (size_t k = 0; k < rows.size(); ++k) id_of[rows[k].uid] = k + 1;
    size_t id = 0;
    for (const Row& r : rows) {
        ++id;
        char idbuf[32];
        std::snprintf(idbuf, sizeof idbuf, "SV%05zu", id);
        const std::string& n1 = r.name1;
        const std::string& n2 = r.name2;
        std::string size = "NA";
        if (r.c1 == r.c2) size = std::to_string(std::llabs(r.pos2 - r.pos1));
        std::string line = std::string(idbuf) + "\t" + n1 + "\t" + std::to_string(r.pos1) + "\t" + side_char(r.side1) +
                           "\t" + n2 + "\t" + std::to_string(r.pos2) + "\t" + side_char(r.side2) + "\t" + r.type + "\t" +
                           size + "\t" + r.support + "\t" + r.partners1 + "\t" + r.partners2 + "\t" + r.layer + "\t" +
                           r.precision;
        for (const Score& s : r.scores) {
            line += "\t" + num(s.oe_pred, "%.4g") + "\t" + num(s.oe_adj, "%.4g") + "\t" + num(s.oe_opp, "%.4g") + "\t" + num(s.ratio, "%.4g") + "\t" + num(s.spread, "%.2f") + "\t" +
                    num(s.z, "%.3f") + "\t" + num(s.p, "%.3g") + "\t" + num(s.q, "%.3g") + "\t" + num(s.rho, "%.3f") + "\t" + s.status;
        }
        line += "\t" + r.nearest + "\t" + std::to_string(r.nearby) + "\t" + num(r.score, "%.2f") + "\t" + (r.blacklisted ? "yes" : "no") +
                "\t" + (r.end_distance < 0 ? std::string("NA") : std::to_string(r.end_distance));
        if (r.secondary_uid == static_cast<size_t>(-1)) {
            line += "\tNA";
        } else {
            char sec[32];
            std::snprintf(sec, sizeof sec, "SV%05zu", id_of[r.secondary_uid]);
            line += std::string("\t") + sec;
        }
        line += "\t" + (r.disc_res > 0 ? std::to_string(r.disc_res) : std::string("NA"));
        {
            const bool known = cfg.cn.has_value() && r.c1 < static_cast<int>(cfg.chroms.size()) && r.c2 < static_cast<int>(cfg.chroms.size());
            double kept[2] = {kNaN, kNaN}, lost[2] = {kNaN, kNaN};
            if (known) {
                kept[0] = cfg.cn_side(r.c1, r.pos1, r.side1, true);
                lost[0] = cfg.cn_side(r.c1, r.pos1, r.side1, false);
                kept[1] = cfg.cn_side(r.c2, r.pos2, r.side2, true);
                lost[1] = cfg.cn_side(r.c2, r.pos2, r.side2, false);
            }
            for (int e = 0; e < 2; ++e) line += "\t" + num(std::exp2(kept[e]), "%.3f");
            for (int e = 0; e < 2; ++e) line += "\t" + num(kept[e] - lost[e], "%.3f");
        }
        if (has_regions) line += r.in_region ? "\t1" : "\t0";
        if (has_problem) line += r.in_problem ? "\t1" : "\t0";
        for (size_t k = 0; k < table.extra_names.size(); ++k) {
            line += "\t" + (k < r.extra.size() ? r.extra[k] : std::string("NA"));
        }
        out += line + "\n";
        if (r.layer == "matrix_only" || r.layer == "matrix_cnv") ranked.emplace_back(std::isfinite(r.score) ? r.score : -1.0, line + "\n");
        bedpe += n1 + "\t" + std::to_string(r.pos1) + "\t" + std::to_string(r.pos1 + 1) + "\t" + n2 + "\t" +
                 std::to_string(r.pos2) + "\t" + std::to_string(r.pos2 + 1) + "\t" + idbuf + "\t" +
                 (r.support == "NA" ? "0" : r.support) + "\t" + (r.side1 == kL ? "+" : "-") + "\t" +
                 (r.side2 == kL ? "+" : "-") + "\n";
    }
    result.bedpe = bedpe;
    std::stable_sort(ranked.begin(), ranked.end(), [](const auto& a, const auto& b) { return a.first > b.first; });
    {
        // the comment lines and the header of the main file, then the matrix_only rows by score
        std::istringstream in(out);
        std::string line;
        std::string head;
        while (std::getline(in, line)) {
            head += line + "\n";
            if (line.rfind("id\t", 0) == 0) break;
        }
        result.ranked = head;
        for (const auto& [score, text] : ranked) result.ranked += text;
    }
    return result;
}

}  // namespace hicx::matrixsv
