// hicMatrixSV: see matrix_sv.hpp and docs/tools/hicMatrixSV.md.

#include "hicx/matrix_sv.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <span>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

#include "hicx/cool_adapter.hpp"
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
             "'; hicMatrixSV scores balanced matrices");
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

    // Expected values. Row blocks of a fixed size, so that the sums, and with them the
    // output, do not depend on the number of threads.
    constexpr int64_t kRows = 256;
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
                  bool keep_cells, bool keep_oe = false) {
    Block b;
    b.row0 = r0;
    b.col0 = c0;
    b.nr = r1 - r0;
    b.nc = c1 - c0;
    b.prefix.assign(static_cast<size_t>((b.nr + 1) * (b.nc + 1)), Sums{});
    for_each_balanced_raw_pixel_chunk(
        *rd.cool, rd.correction, r0, r1, c0, c1, [&](const RawBalancedChunk& chunk) {
            for (size_t k = 0; k < chunk.bin1.size(); ++k) {
                Sums& s = b.prefix[static_cast<size_t>((chunk.bin1[k] - r0 + 1) * (b.nc + 1) +
                                                       (chunk.bin2[k] - c0 + 1))];
                s.o += chunk.balanced[k];
                s.r += chunk.raw[k];
            }
        });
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
std::array<Sums, 4> quadrants(const Block& b, int64_t i, int64_t j, int n, bool boundary) {
    std::array<Sums, 4> q;
    const int64_t shift = boundary ? 0 : 1;
    for (int sa = 0; sa < 2; ++sa) {
        const int64_t r0 = sa == kL ? i - n + shift : i;
        for (int sb = 0; sb < 2; ++sb) {
            const int64_t c0 = sb == kL ? j - n + shift : j;
            q[static_cast<size_t>(sa * 2 + sb)] = b.rect(r0, r0 + n, c0, c0 + n);
        }
    }
    return q;
}

double oe_of(const Sums& s) { return s.e > 0 ? s.o / s.e : kNaN; }
double z_of(const Sums& s) { return s.q > 0 ? (s.r - s.q) / std::sqrt(s.q) : kNaN; }

// The decision on the four quadrants of a corner; sa, sb are the sides of the junction.
struct Decision {
    double oe_pred = kNaN, oe_adj = kNaN, oe_opp = kNaN, z = kNaN;
    bool masked = false;
    bool pass = false;
};

Decision decide(const std::array<Sums, 4>& q, int sa, int sb, int n, double min_obs_exp, double min_ratio,
                double min_z) {
    Decision d;
    const Sums& pred = q[static_cast<size_t>(sa * 2 + sb)];
    const Sums& adj1 = q[static_cast<size_t>((1 - sa) * 2 + sb)];
    const Sums& adj2 = q[static_cast<size_t>(sa * 2 + (1 - sb))];
    const Sums& opp = q[static_cast<size_t>((1 - sa) * 2 + (1 - sb))];
    d.oe_pred = oe_of(pred);
    const double a1 = oe_of(adj1);
    const double a2 = oe_of(adj2);
    d.oe_adj = std::max(std::isnan(a1) ? 0.0 : a1, std::isnan(a2) ? 0.0 : a2);
    d.oe_opp = oe_of(opp);
    d.z = z_of(pred);
    d.masked = pred.v < 0.5 * static_cast<double>(n) * static_cast<double>(n);
    d.pass = !d.masked && d.oe_pred >= min_obs_exp && d.oe_pred >= min_ratio * d.oe_adj && d.z >= min_z;
    return d;
}

// ---------------------------------------------------------------------------------------------
// Scoring

struct Score {
    bool done = false;
    double oe_pred = kNaN, oe_adj = kNaN, oe_opp = kNaN, z = kNaN, rho = kNaN;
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

Score score_at(const Config& cfg, const Resolution& rd, const Oriented& o) {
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
    if (o.ca == o.cb && ib - ia < 2 * n) {
        s.status = "below_resolution";
        return s;
    }
    const int64_t r0 = std::max(fa, ia - n + 1);
    const int64_t r1 = std::min(fa + bins_a, ia + n);
    const int64_t c0 = std::max(fb, ib - n + 1);
    const int64_t c1 = std::min(fb + bins_b, ib + n);
    const Block block = build_block(rd, o.ca, o.cb, r0, r1, c0, c1, true);
    const std::array<Sums, 4> q = quadrants(block, ia, ib, n, false);
    const Decision d = decide(q, o.sa, o.sb, n, cfg.opt.min_obs_exp, cfg.opt.min_ratio, cfg.opt.min_z);
    s.oe_pred = d.oe_pred;
    s.oe_adj = d.oe_adj;
    s.oe_opp = d.oe_opp;
    s.z = d.z;
    // Spearman rho of obs/exp against the derivative distance from the corner.
    std::vector<double> dist, ratio;
    const int64_t pr0 = o.sa == kL ? ia - n + 1 : ia;
    const int64_t pc0 = o.sb == kL ? ib - n + 1 : ib;
    for (int64_t gi = std::max(pr0, r0); gi < std::min(pr0 + n, r1); ++gi) {
        for (int64_t gj = std::max(pc0, c0); gj < std::min(pc0 + n, c1); ++gj) {
            const Sums& cell = block.cells[static_cast<size_t>((gi - r0) * block.nc + (gj - c0))];
            if (cell.v > 0 && cell.e > 0) {
                dist.push_back(static_cast<double>(std::llabs(gi - ia) + std::llabs(gj - ib)));
                ratio.push_back(cell.o / cell.e);
            }
        }
    }
    if (dist.size() >= 3) {
        s.rho = pearson(stats::rankdata_average(ratio), stats::rankdata_average(dist));
    }
    if (d.masked) {
        s.status = "masked";
    } else if (d.pass) {
        s.status = "supported";
    } else {
        s.status = "not_supported";
    }
    return s;
}

// ---------------------------------------------------------------------------------------------
// Discovery

struct Candidate {
    int ca = 0, cb = 0;
    int64_t i = 0, j = 0;  // coarse bin boundaries within the chromosomes: the first bin of side R
    int sa = kL, sb = kL;
    double z = 0;
    double oe = 0;
    double ratio = 0;  // oe of the predicted quadrant over the larger adjacent one
    double rank = 0;   // z weighted by the step to the adjacent quadrants and by -rho
    Decision decision;
    // refined breakends (bp), precision (bp)
    int64_t pos_a = 0, pos_b = 0, precision = 0;
};

// Spearman rho of obs/exp against the distance from the corner, in the predicted quadrant of
// the boundary corner (gi, gj) (global bins; the sides share no bin) of a block with cells.
double rho_from_cells(const Block& block, int64_t gi, int64_t gj, int sa, int sb, int n) {
    std::vector<double> dist, ratio;
    const int64_t r0 = sa == kL ? gi - n : gi;
    const int64_t c0 = sb == kL ? gj - n : gj;
    for (int64_t r = r0; r < r0 + n; ++r) {
        for (int64_t k = c0; k < c0 + n; ++k) {
            const size_t at = static_cast<size_t>((r - block.row0) * block.nc + (k - block.col0));
            const double cell_o = block.cells.empty() ? block.obs_cell[at] : block.cells[at].o;
            const double cell_e = block.cells.empty() ? block.exp_cell[at] : block.cells[at].e;
            if (cell_e > 0) {
                dist.push_back(static_cast<double>((sa == kL ? gi - 1 - r : r - gi) + (sb == kL ? gj - 1 - k : k - gj)));
                ratio.push_back(cell_o / cell_e);
            }
        }
    }
    if (dist.size() < 3) return kNaN;
    return pearson(stats::rankdata_average(ratio), stats::rankdata_average(dist));
}

// The rank of a corner: z weighted with the step to the adjacent quadrants and with -rho;
// zero when rho is not negative.
double corner_rank(const Decision& d, double rho) {
    if (!(rho < 0) || !std::isfinite(d.z)) return 0.0;
    const double excess = d.oe_pred > 1.0 ? std::clamp((d.oe_adj - 1.0) / (d.oe_pred - 1.0), 0.0, 1.0) : 0.0;
    return d.z * (1.0 - excess) * -rho;
}

std::vector<Candidate> discover_pair(const Config& cfg, const Resolution& rd, int ca, int cb) {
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
    const Block block = build_block(rd, ca, cb, fa, fa + na, fb, fb + nb, false, true);
    const int64_t min_gap = ca == cb ? std::max<int64_t>(2 * n, (cfg.opt.min_cis_distance + rd.res - 1) / rd.res) : 0;
    std::array<std::vector<Candidate>, 4> found;
    for (int64_t i = n; i <= na - n; ++i) {
        for (int64_t j = std::max<int64_t>(n, ca == cb ? i + min_gap : 0); j <= nb - n; ++j) {
            const std::array<Sums, 4> q = quadrants(block, fa + i, fb + j, n, true);
            bool any = false;
            for (const Sums& s : q) {
                if (s.e > 0 && s.q > 0 && s.o >= cfg.opt.min_obs_exp * s.e) any = true;
            }
            if (!any) continue;
            for (int sa = 0; sa < 2; ++sa) {
                for (int sb = 0; sb < 2; ++sb) {
                    const Decision d =
                        decide(q, sa, sb, n, cfg.opt.min_obs_exp, cfg.opt.min_ratio, cfg.opt.detect_min_z);
                    if (d.pass) {
                        Candidate c;
                        c.ca = ca;
                        c.cb = cb;
                        c.i = i;
                        c.j = j;
                        c.sa = sa;
                        c.sb = sb;
                        c.z = d.z;
                        c.oe = d.oe_pred;
                        c.decision = d;
                        c.ratio = d.oe_adj > 0 ? d.oe_pred / d.oe_adj : std::numeric_limits<double>::infinity();
                        found[static_cast<size_t>(sa * 2 + sb)].push_back(c);
                    }
                }
            }
        }
    }
    // Non-maximum suppression. The four corners of one square of n x n bins give the same
    // predicted quadrant (and so the same z) for four different orientations, and on a
    // gradient a square shifted towards the hot corner does so too. So the candidates of all
    // orientations are ranked by z weighted with the step to the adjacent quadrants, 1 - (oe_adj - 1) / (oe_pred - 1), and with -rho (equal rank: by the ratio to the adjacent quadrants, which is
    // largest at the true corner, where the adjacent quadrants are background); a candidate
    // is dropped when a better one has the same orientation within +-n bins, or when the
    // predicted quadrants overlap in two or more rows (columns) and lie within n bins of each
    // other in the columns (rows): a flank of the same hot region. The two quadrants of a
    // reciprocal translocation share one row and one column only and are kept.
    std::vector<Candidate> all;
    for (const std::vector<Candidate>& list : found) {
        for (Candidate c : list) {
            // A junction decays away from its corner (rho < 0); a flank of a hot region, or a square
            // that straddles two hot quadrants, does not. The rank is weighted with -rho.
            const double rho = rho_from_cells(block, fa + c.i, fb + c.j, c.sa, c.sb, n);
            if (!(rho < 0)) continue;
            c.rank = corner_rank(c.decision, rho);
            all.push_back(c);
        }
    }
    std::stable_sort(all.begin(), all.end(), [](const Candidate& x, const Candidate& y) {
        if (std::fabs(x.rank - y.rank) > 1e-9 * std::max(1.0, std::fabs(x.rank))) return x.rank > y.rank;
        if (x.ratio != y.ratio) return x.ratio > y.ratio;
        return std::tie(x.i, x.j, x.sa, x.sb) < std::tie(y.i, y.j, y.sa, y.sb);
    });
    const auto span = [&](int64_t at, int side) { return std::make_pair(side == kL ? at - n : at, side == kL ? at - 1 : at + n - 1); };
    // Overlap of two intervals in bins; negative: minus the gap between them.
    const auto overlap = [](std::pair<int64_t, int64_t> a, std::pair<int64_t, int64_t> b) {
        return std::min(a.second, b.second) - std::max(a.first, b.first) + 1;
    };
    for (const Candidate& c : all) {
        bool dropped = false;
        for (const Candidate& k : out) {
            const bool same = k.sa == c.sa && k.sb == c.sb && std::llabs(k.i - c.i) <= n && std::llabs(k.j - c.j) <= n;
            const int64_t rows = overlap(span(k.i, k.sa), span(c.i, c.sa));
            const int64_t cols = overlap(span(k.j, k.sb), span(c.j, c.sb));
            // shifted along one axis by at most n bins beyond contact, overlapping in the other
            const bool flank = (rows >= 2 && cols >= -n) || (cols >= 2 && rows >= -n);
            if (same || flank) {
                dropped = true;
                break;
            }
        }
        if (!dropped) out.push_back(c);
    }
    return out;
}

// Refinement at the finest resolution: the corner with the largest rank (corner_rank) within one
// coarse bin of the coarse corner. Sets the breakends and the precision.
void refine(const Resolution& coarse, const Resolution& fine, Candidate& c) {
    // side L: the last base before the boundary; side R: the first base after it
    auto bp_of = [&](const Resolution& rd, int chrom, int64_t boundary, int side) {
        const int64_t length = rd.length(static_cast<size_t>(chrom));
        return side == kL ? std::min(length, boundary * rd.res) - 1 : std::min(length - 1, boundary * rd.res);
    };
    c.precision = coarse.res;
    c.pos_a = bp_of(coarse, c.ca, c.i, c.sa);
    c.pos_b = bp_of(coarse, c.cb, c.j, c.sb);
    if (fine.res >= coarse.res) return;
    const int n = fine.n;
    const int64_t fa = fine.first(static_cast<size_t>(c.ca));
    const int64_t fb = fine.first(static_cast<size_t>(c.cb));
    const int64_t na = fine.chrom_bins(static_cast<size_t>(c.ca));
    const int64_t nb = fine.chrom_bins(static_cast<size_t>(c.cb));
    // the fine boundaries within one coarse bin of the coarse boundary
    const auto window = [&](int64_t boundary, int64_t chrom_bins) {
        const int64_t lo = std::max<int64_t>(n, (boundary - 1) * coarse.res / fine.res);
        const int64_t hi = std::min(chrom_bins - n, (boundary + 1) * coarse.res / fine.res);
        return std::make_pair(lo, hi);
    };
    const auto [ia0, ia1] = window(c.i, na);
    const auto [ib0, ib1] = window(c.j, nb);
    if (ia1 < ia0 || ib1 < ib0) return;
    const int64_t r0 = ia0 - n;
    const int64_t r1 = ia1 + n;
    const int64_t c0 = ib0 - n;
    const int64_t c1 = ib1 + n;
    const Block block = build_block(fine, c.ca, c.cb, fa + r0, fa + r1, fb + c0, fb + c1, true);
    double best = 0.0;
    int64_t bi = -1, bj = -1;
    for (int64_t i = ia0; i <= ia1; ++i) {
        for (int64_t j = ib0; j <= ib1; ++j) {
            if (c.ca == c.cb && j - i < 2 * n) continue;
            const std::array<Sums, 4> q = quadrants(block, fa + i, fb + j, n, true);
            const Decision d = decide(q, c.sa, c.sb, n, 0.0, 0.0, -std::numeric_limits<double>::infinity());
            const double rank = corner_rank(d, rho_from_cells(block, fa + i, fb + j, c.sa, c.sb, n));
            if (rank > best) {
                best = rank;
                bi = i;
                bj = j;
            }
        }
    }
    if (bi >= 0) {
        c.precision = fine.res;
        c.pos_a = bp_of(fine, c.ca, bi, c.sa);
        c.pos_b = bp_of(fine, c.cb, bj, c.sb);
    }
}

// ---------------------------------------------------------------------------------------------
// Output rows

struct Row {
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
    std::vector<std::string> extra;
    Oriented o;
};

std::string num(double v, const char* fmt) {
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

std::vector<std::pair<int64_t, std::string>> select_resolutions(const Options& opt) {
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
    }
    for (size_t k = 0; k < cfg.res.size(); ++k) {
        cfg.res[k].n = options.quadrant_bins > 0 ? static_cast<int>(options.quadrant_bins)
                                                 : (k + 1 == cfg.res.size() && cfg.res.size() > 1 ? 5
                                                    : (cfg.res.size() == 1 ? 5 : 10));
    }
    const Resolution& coarse = cfg.res.back();
    const Resolution& fine = cfg.res.front();

    Result result;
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
        reads.push_back({&j, chrom_index(cfg, j.chrom1), chrom_index(cfg, j.chrom2), j.support >= options.min_support});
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
        const size_t nc = coarse.nchrom();
        std::vector<std::pair<int, int>> pairs;
        for (size_t a = 0; a < nc; ++a) {
            for (size_t b = a; b < nc; ++b) {
                if (a == b && coarse.chrom_bins(a) < 2 * coarse.n) continue;
                pairs.emplace_back(static_cast<int>(a), static_cast<int>(b));
            }
        }
        // Largest blocks first keeps the threads busy; the order of the results is by pair.
        std::vector<size_t> order(pairs.size());
        for (size_t k = 0; k < order.size(); ++k) order[k] = k;
        std::stable_sort(order.begin(), order.end(), [&](size_t x, size_t y) {
            const auto size = [&](size_t k) {
                return coarse.chrom_bins(static_cast<size_t>(pairs[k].first)) *
                       coarse.chrom_bins(static_cast<size_t>(pairs[k].second));
            };
            return size(x) > size(y);
        });
        std::vector<std::vector<Candidate>> per_pair(pairs.size());
        parallel_for(order.size(), threads, [&](size_t t) {
            const size_t k = order[t];
            per_pair[k] = discover_pair(cfg, coarse, pairs[k].first, pairs[k].second);
        });
        for (std::vector<Candidate>& list : per_pair) {
            candidates.insert(candidates.end(), list.begin(), list.end());
        }
        parallel_for(candidates.size(), threads, [&](size_t k) { refine(coarse, fine, candidates[k]); });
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
        r.precision = std::to_string(c.precision);
        r.o = {c.ca, c.cb, c.pos_a, c.pos_b, c.sa, c.sb};
        r.scores.assign(cfg.res.size(), Score{});
        if (best_read >= 0) {
            const Junction& j = *reads[static_cast<size_t>(best_read)].j;
            r.nearest = j.chrom1 + ":" + std::to_string(j.pos1) + ":" + side_char(j.side1) + "-" + j.chrom2 + ":" +
                        std::to_string(j.pos2) + ":" + side_char(j.side2) + ":" + std::to_string(j.support);
        }
        rows.push_back(std::move(r));
    }

    // Score everything at every resolution.
    parallel_for(rows.size() * cfg.res.size(), threads, [&](size_t t) {
        Row& r = rows[t / cfg.res.size()];
        const size_t k = t % cfg.res.size();
        if (r.scores[k].status == "unknown_chromosome") return;
        r.scores[k] = score_at(cfg, cfg.res[k], r.o);
    });
    // A matrix-only candidate stays only when the junction scoring supports it at the finest
    // resolution (the coarse detection alone leaves weak calls on the flanks of strong events).
    rows.erase(std::remove_if(rows.begin(), rows.end(),
                              [](const Row& r) { return r.layer == "matrix_only" && r.scores.front().status != "supported"; }),
               rows.end());
    for (Row& r : rows) {
        if (r.layer.empty()) {
            const bool supported = std::any_of(r.scores.begin(), r.scores.end(),
                                               [](const Score& s) { return s.status == "supported"; });
            r.layer = supported ? "both" : "read_only";
        }
        if (r.layer == "both") ++result.both;
        else if (r.layer == "read_only") ++result.read_only;
        else ++result.matrix_only;
    }
    result.read_junctions = reads.size();
    for (const ReadJ& rj : reads) result.skipped_junctions += rj.scored ? 0 : 1;

    // Sort: chromosome order of the matrix, then position.
    std::stable_sort(rows.begin(), rows.end(), [](const Row& a, const Row& b) {
        return std::tie(a.c1, a.pos1, a.c2, a.pos2, a.side1, a.side2) <
               std::tie(b.c1, b.pos1, b.c2, b.pos2, b.side1, b.side2);
    });

    // Output
    std::string& out = result.tsv;
    out += std::string("# hicMatrixSV ") + kVersion + "\n";
    out += "# matrix: ";
    for (size_t k = 0; k < options.matrices.size(); ++k) out += (k ? "," : "") + options.matrices[k];
    out += "\n# resolutions:";
    for (const Resolution& rd : cfg.res) out += " " + std::to_string(rd.res) + "(n=" + std::to_string(rd.n) + ")";
    out += "\n";
    char thr[256];
    std::snprintf(thr, sizeof thr,
                  "# thresholds: minObsExp=%g minRatio=%g minZ=%g detectMinZ=%g minSupport=%lld "
                  "minCisDistance=%lld matchTolerance=%lld detect=%s\n",
                  options.min_obs_exp, options.min_ratio, options.min_z, options.detect_min_z,
                  static_cast<long long>(options.min_support), static_cast<long long>(options.min_cis_distance),
                  static_cast<long long>(options.match_tolerance), options.detect ? "yes" : "no");
    out += thr;
    std::vector<std::string> header = {"id",   "chrom1", "pos1",     "side1",   "chrom2",     "pos2",
                                       "side2", "type",   "size",     "support_dedup", "partners1",
                                       "partners2", "layer", "position_precision"};
    for (const Resolution& rd : cfg.res) {
        const std::string s = std::to_string(rd.res);
        for (const char* m : {"oe_pred_", "oe_adj_max_", "oe_opp_", "z_", "rho_", "status_"}) header.push_back(m + s);
    }
    header.push_back("nearest_read_junction");
    const std::set<std::string> taken(header.begin(), header.end());
    for (const std::string& name : table.extra_names) {
        header.push_back(taken.count(name) ? "input_" + name : name);
    }
    for (size_t k = 0; k < header.size(); ++k) out += (k ? "\t" : "") + header[k];
    out += "\n";
    std::string bedpe;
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
            line += "\t" + num(s.oe_pred, "%.4g") + "\t" + num(s.oe_adj, "%.4g") + "\t" + num(s.oe_opp, "%.4g") + "\t" +
                    num(s.z, "%.3f") + "\t" + num(s.rho, "%.3f") + "\t" + s.status;
        }
        line += "\t" + r.nearest;
        for (size_t k = 0; k < table.extra_names.size(); ++k) {
            line += "\t" + (k < r.extra.size() ? r.extra[k] : std::string("NA"));
        }
        out += line + "\n";
        bedpe += n1 + "\t" + std::to_string(r.pos1) + "\t" + std::to_string(r.pos1 + 1) + "\t" + n2 + "\t" +
                 std::to_string(r.pos2) + "\t" + std::to_string(r.pos2 + 1) + "\t" + idbuf + "\t" +
                 (r.support == "NA" ? "0" : r.support) + "\t" + (r.side1 == kL ? "+" : "-") + "\t" +
                 (r.side2 == kL ? "+" : "-") + "\n";
    }
    result.bedpe = bedpe;
    return result;
}

}  // namespace hicx::matrixsv
