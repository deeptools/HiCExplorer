// See hicx/mhic.hpp.

#include "hicx/mhic.hpp"

#include <boost/math/special_functions/beta.hpp>

#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <numeric>
#include <set>
#include <stdexcept>
#include <tuple>
#include <unordered_set>

#include "hicx/gz_text.hpp"
#include "hicx/math/smoothing_spline.hpp"
#include "hicx/parallel.hpp"

namespace hicx::mhic {

// ---------------------------------------------------------------------------
// text helpers
// ---------------------------------------------------------------------------

int version_compare(std::string_view a, std::string_view b) {
    std::size_t i = 0;
    std::size_t j = 0;
    while (i < a.size() && j < b.size()) {
        const bool da = std::isdigit(static_cast<unsigned char>(a[i])) != 0;
        const bool db = std::isdigit(static_cast<unsigned char>(b[j])) != 0;
        if (da && db) {
            std::size_t ie = i;
            std::size_t je = j;
            while (ie < a.size() && std::isdigit(static_cast<unsigned char>(a[ie])) != 0) {
                ++ie;
            }
            while (je < b.size() && std::isdigit(static_cast<unsigned char>(b[je])) != 0) {
                ++je;
            }
            std::size_t is = i;
            std::size_t js = j;
            while (is < ie - 1 && a[is] == '0') {
                ++is;
            }
            while (js < je - 1 && b[js] == '0') {
                ++js;
            }
            const std::size_t la = ie - is;
            const std::size_t lb = je - js;
            if (la != lb) {
                return la < lb ? -1 : 1;
            }
            const int c = std::memcmp(a.data() + is, b.data() + js, la);
            if (c != 0) {
                return c < 0 ? -1 : 1;
            }
            i = ie;
            j = je;
        } else {
            const unsigned char ca = static_cast<unsigned char>(a[i]);
            const unsigned char cb = static_cast<unsigned char>(b[j]);
            if (ca != cb) {
                return ca < cb ? -1 : 1;
            }
            ++i;
            ++j;
        }
    }
    if (i < a.size()) {
        return 1;
    }
    if (j < b.size()) {
        return -1;
    }
    return 0;
}

namespace {

// Python str() of a float that is a multiple of 0.5.
std::string half_text(std::int64_t twice) {
    std::string out = std::to_string(twice / 2);
    out += (twice % 2 != 0) ? ".5" : ".0";
    return out;
}

using Key = std::tuple<std::int32_t, std::int64_t, char, std::int32_t, std::int64_t, char>;

Key key_of(const PairRow& r) {
    return Key{r.chrom1, r.pos1x2, r.strand1, r.chrom2, r.pos2x2, r.strand2};
}

std::string rest_text(const PairRow& r, const std::vector<std::string>& names, const char* type) {
    std::string t;
    t += r.strand1;
    t += "\tNA\t";
    t += std::to_string(r.bin1);
    t += '\t';
    t += names[static_cast<std::size_t>(r.chrom2)];
    t += '\t';
    t += half_text(r.pos2x2);
    t += '\t';
    t += r.strand2;
    t += "\tNA\t";
    t += std::to_string(r.bin2);
    t += '\t';
    t += (r.chrom1 == r.chrom2) ? half_text(std::llabs(r.pos1x2 - r.pos2x2)) : std::string("InterChrom");
    t += '\t';
    t += type;
    return t;
}

bool bin_pair_less_v(const BinPair& a, const BinPair& b, const std::vector<std::string>& names) {
    int c = version_compare(names[static_cast<std::size_t>(a.chrom1)], names[static_cast<std::size_t>(b.chrom1)]);
    if (c != 0) {
        return c < 0;
    }
    if (a.bin1 != b.bin1) {
        return a.bin1 < b.bin1;
    }
    c = version_compare(names[static_cast<std::size_t>(a.chrom2)], names[static_cast<std::size_t>(b.chrom2)]);
    if (c != 0) {
        return c < 0;
    }
    if (a.bin2 != b.bin2) {
        return a.bin2 < b.bin2;
    }
    return std::tie(a.chrom1, a.chrom2) < std::tie(b.chrom1, b.chrom2);
}

std::string pair_key_text(const BinPair& p, const std::vector<std::string>& names) {
    std::string t = names[static_cast<std::size_t>(p.chrom1)];
    t += '_';
    t += std::to_string(p.bin1);
    t += '_';
    t += names[static_cast<std::size_t>(p.chrom2)];
    t += '_';
    t += std::to_string(p.bin2);
    return t;
}

}  // namespace

std::string python_repr(double value) {
    if (std::isnan(value)) {
        return "nan";
    }
    if (std::isinf(value)) {
        return value > 0 ? "inf" : "-inf";
    }
    if (value == 0.0) {
        return std::signbit(value) ? "-0.0" : "0.0";
    }
    char buffer[64];
    const auto result = std::to_chars(buffer, buffer + sizeof(buffer), value, std::chars_format::scientific);
    std::string sci(buffer, result.ptr);  // d.ddde+XX
    bool negative = false;
    std::size_t at = 0;
    if (sci[0] == '-') {
        negative = true;
        at = 1;
    }
    const std::size_t epos = sci.find('e');
    std::string digits;
    for (std::size_t i = at; i < epos; ++i) {
        if (sci[i] != '.') {
            digits += sci[i];
        }
    }
    const int exponent = std::atoi(sci.c_str() + epos + 1);
    std::string out = negative ? "-" : "";
    if (exponent < -4 || exponent >= 16) {
        out += digits[0];
        if (digits.size() > 1) {
            out += '.';
            out += digits.substr(1);
        }
        char ebuf[16];
        std::snprintf(ebuf, sizeof(ebuf), "e%c%02d", exponent < 0 ? '-' : '+', std::abs(exponent));
        out += ebuf;
        return out;
    }
    if (exponent >= 0) {
        const std::size_t int_digits = static_cast<std::size_t>(exponent) + 1;
        if (digits.size() <= int_digits) {
            out += digits;
            out.append(int_digits - digits.size(), '0');
            out += ".0";
        } else {
            out += digits.substr(0, int_digits);
            out += '.';
            out += digits.substr(int_digits);
        }
    } else {
        out += "0.";
        out.append(static_cast<std::size_t>(-exponent - 1), '0');
        out += digits;
    }
    return out;
}

// ---------------------------------------------------------------------------
// step 4
// ---------------------------------------------------------------------------

Tables build_tables(const TableInput& in) {
    const std::vector<PairRow>& rows = *in.rows;
    const std::vector<std::string>& names = *in.chrom_names;
    std::vector<char> allowed(names.size(), in.allowed_chroms.empty() ? 1 : 0);
    for (const std::int32_t c : in.allowed_chroms) {
        allowed[static_cast<std::size_t>(c)] = 1;
    }
    const auto row_allowed = [&](const PairRow& r) {
        return allowed[static_cast<std::size_t>(r.chrom1)] != 0 && allowed[static_cast<std::size_t>(r.chrom2)] != 0;
    };

    Tables out;

    // 4.1 unique alignments: one per distinct alignment pair.
    struct UniEntry {
        Key key;
        BinPair bins;
    };
    std::vector<UniEntry> uni;
    std::vector<std::uint32_t> multi_index;
    for (std::size_t i = 0; i < rows.size(); ++i) {
        const PairRow& r = rows[i];
        if (!row_allowed(r)) {
            continue;
        }
        if (r.uni) {
            uni.push_back({key_of(r), BinPair{r.chrom1, r.bin1, r.chrom2, r.bin2}});
        } else {
            multi_index.push_back(static_cast<std::uint32_t>(i));
        }
    }
    std::sort(uni.begin(), uni.end(), [](const UniEntry& a, const UniEntry& b) { return a.key < b.key; });
    uni.erase(std::unique(uni.begin(), uni.end(), [](const UniEntry& a, const UniEntry& b) { return a.key == b.key; }),
              uni.end());
    out.unique_rows = static_cast<std::int64_t>(uni.size());

    // 4.1 multi alignments in the order of `sort -k2,2V -k3,3n -k4 ... -k1` of the per
    // chromosome files, concatenated in the order of the file names.
    std::vector<std::size_t> rank(names.size());
    {
        std::vector<std::size_t> order(names.size());
        std::iota(order.begin(), order.end(), std::size_t{0});
        std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
            return names[a] + ".MULTI" < names[b] + ".MULTI";
        });
        for (std::size_t i = 0; i < order.size(); ++i) {
            rank[order[i]] = i;
        }
    }
    const auto name_of = [&](std::uint32_t read) -> const std::string& { return in.read_names->at(read); };
    std::sort(multi_index.begin(), multi_index.end(), [&](std::uint32_t ia, std::uint32_t ib) {
        const PairRow& a = rows[ia];
        const PairRow& b = rows[ib];
        const std::size_t ra = rank[static_cast<std::size_t>(a.chrom1)];
        const std::size_t rb = rank[static_cast<std::size_t>(b.chrom1)];
        if (ra != rb) {
            return ra < rb;
        }
        if (a.pos1x2 != b.pos1x2) {
            return a.pos1x2 < b.pos1x2;
        }
        const int c = rest_text(a, names, "MULTI").compare(rest_text(b, names, "MULTI"));
        if (c != 0) {
            return c < 0;
        }
        return name_of(a.read) < name_of(b.read);
    });
    // awk: keep a row when it differs from the previous printed row.
    std::vector<std::uint32_t> kept;
    for (const std::uint32_t i : multi_index) {
        if (!kept.empty()) {
            const PairRow& p = rows[kept.back()];
            const PairRow& r = rows[i];
            if (p.chrom1 == r.chrom1 && p.chrom2 == r.chrom2 && p.pos1x2 == r.pos1x2 && p.pos2x2 == r.pos2x2 &&
                p.strand1 == r.strand1 && p.strand2 == r.strand2) {
                continue;
            }
        }
        kept.push_back(i);
    }
    // Reads that share an alignment pair with a unique read are removed with all their rows.
    std::unordered_set<std::uint32_t> removed;
    for (const std::uint32_t i : kept) {
        const Key k = key_of(rows[i]);
        const auto it = std::lower_bound(uni.begin(), uni.end(), k,
                                         [](const UniEntry& e, const Key& key) { return e.key < key; });
        if (it != uni.end() && it->key == k) {
            removed.insert(rows[i].read);
        }
    }
    out.duplicate_of_unique.assign(removed.begin(), removed.end());
    std::sort(out.duplicate_of_unique.begin(), out.duplicate_of_unique.end());
    std::vector<std::uint32_t> survivors;
    for (const std::uint32_t i : kept) {
        if (removed.count(rows[i].read) == 0) {
            survivors.push_back(i);
        }
    }
    out.multi_rows = static_cast<std::int64_t>(survivors.size());

    // 4.2 bin pairs per read: a row repeating the previous row's read and bin pair is dropped.
    struct Flat {
        std::uint32_t read;
        BinPair bins;
    };
    std::vector<Flat> flat;
    for (const std::uint32_t i : survivors) {
        const PairRow& r = rows[i];
        if (!flat.empty()) {
            const Flat& p = flat.back();
            if (p.read == r.read && p.bins.chrom1 == r.chrom1 && p.bins.chrom2 == r.chrom2 && p.bins.bin1 == r.bin1 &&
                p.bins.bin2 == r.bin2) {
                continue;
            }
        }
        flat.push_back({r.read, BinPair{r.chrom1, r.bin1, r.chrom2, r.bin2}});
    }
    std::unordered_map<std::uint32_t, std::uint32_t> row_count;
    for (const Flat& f : flat) {
        ++row_count[f.read];
    }
    std::vector<Flat> multi_rows;
    std::vector<BinPair> uni_bins;
    uni_bins.reserve(uni.size() + flat.size());
    for (const UniEntry& e : uni) {
        uni_bins.push_back(e.bins);
    }
    for (const Flat& f : flat) {
        if (row_count[f.read] > 1) {
            multi_rows.push_back(f);
        } else {
            uni_bins.push_back(f.bins);
            out.reduced.emplace_back(f.read, f.bins);
        }
    }
    std::sort(multi_rows.begin(), multi_rows.end(), [&](const Flat& a, const Flat& b) {
        const std::string& na = name_of(a.read);
        const std::string& nb = name_of(b.read);
        const int c = version_compare(na, nb);
        if (c != 0) {
            return c < 0;
        }
        const auto line = [&](const Flat& f) {
            std::string t = name_of(f.read);
            t += '\t';
            t += names[static_cast<std::size_t>(f.bins.chrom1)];
            t += '\t';
            t += std::to_string(f.bins.bin1);
            t += '\t';
            t += names[static_cast<std::size_t>(f.bins.chrom2)];
            t += '\t';
            t += std::to_string(f.bins.bin2);
            return t;
        };
        return line(a) < line(b);
    });
    for (const Flat& f : multi_rows) {
        if (out.multi.empty() || out.multi.back().read != f.read) {
            out.multi.push_back(MultiRead{f.read, {}, {}});
        }
        out.multi.back().pairs.push_back(f.bins);
    }

    // The unique bin pair counts.
    std::sort(uni_bins.begin(), uni_bins.end(),
              [&](const BinPair& a, const BinPair& b) { return bin_pair_less_v(a, b, names); });
    for (const BinPair& p : uni_bins) {
        if (!out.unique.empty() && out.unique.back().pair == p) {
            ++out.unique.back().count;
        } else {
            out.unique.push_back({p, 1});
        }
    }
    return out;
}

// ---------------------------------------------------------------------------
// step 5
// ---------------------------------------------------------------------------

namespace {

enum class Type : std::uint8_t { Inter, InRange, Short, Long };

bool in_range(std::int64_t distance, std::int64_t low, std::int64_t up) {
    return (low == -1 || distance > low) && (up == -1 || distance <= up);
}

struct Contact {
    Type type;
    std::int64_t distance;
    std::int64_t count;
};

struct DistanceBin {
    std::int64_t lb = 0;
    std::int64_t ub = 0;
    std::int64_t pairs = 0;       // [1]
    std::int64_t contacts = 0;    // [2]
    double distance_sum = 0.0;    // [3]
    std::vector<std::int64_t> distances;  // [6]
    std::int64_t pairs_proper = 0;  // [7]
};

struct PassResult {
    std::vector<std::int64_t> spline_x;
    std::vector<double> spline_y;
    std::vector<std::int64_t> outlier_lines;  // lines flagged in this pass, ascending
    std::vector<std::int64_t> outlier_dists;
};

double binomial_survival(double k, std::int64_t n, double p) {
    // scipy.special.bdtrc(k, n, p): P(X > k) for X ~ Binomial(n, p).
    const double kk = std::floor(k);
    if (p < 0.0 || p > 1.0) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    if (kk < 0.0) {
        return 1.0;
    }
    if (static_cast<double>(n) < kk) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    if (kk == static_cast<double>(n)) {
        return 0.0;
    }
    const double dn = static_cast<double>(n) - kk;
    if (kk == 0.0) {
        if (p < 0.01) {
            return -std::expm1(dn * std::log1p(-p));
        }
        return 1.0 - std::pow(1.0 - p, dn);
    }
    return boost::math::ibeta(kk + 1.0, dn, p);
}

}  // namespace

Prior fit_prior(const std::vector<BinPairCount>& unique, const std::vector<ChromBins>& chroms, const BiasTable* bias,
                const PriorOptions& opt, unsigned int threads) {
    constexpr double kDistScaling = 1000000.0;
    const std::int64_t res = opt.resolution;
    if (res <= 0) {
        throw std::runtime_error("prior: the resolution must be positive");
    }
    const std::int64_t low = opt.low;
    const std::int64_t up = opt.up;

    std::vector<Contact> contacts(unique.size());
    for (std::size_t i = 0; i < unique.size(); ++i) {
        const BinPair& p = unique[i].pair;
        Contact c;
        c.count = unique[i].count;
        if (p.chrom1 != p.chrom2) {
            c.type = Type::Inter;
            c.distance = 0;
        } else {
            c.distance = std::llabs(p.bin1 - p.bin2);
            if (in_range(c.distance, low, up)) {
                c.type = Type::InRange;
            } else if (low > -1 && c.distance <= low) {
                c.type = Type::Short;
            } else {
                c.type = Type::Long;
            }
        }
        contacts[i] = c;
    }

    // chromosomes in the byte order of their names (sorted(allFragsDic.keys()))
    std::vector<const ChromBins*> sorted_chroms;
    for (const ChromBins& c : chroms) {
        sorted_chroms.push_back(&c);
    }
    std::sort(sorted_chroms.begin(), sorted_chroms.end(),
              [](const ChromBins* a, const ChromBins* b) { return a->name < b->name; });
    struct FragInfo {
        std::int64_t n;
        double max_frag;
    };
    std::vector<FragInfo> frag_info;
    std::int64_t frags_total = 0;
    for (const ChromBins* c : sorted_chroms) {
        const std::int64_t end = (c->length % res == 0) ? c->length : ((c->length + res) / res) * res;
        const std::int64_t n = end / res;
        if (n <= 0) {
            continue;
        }
        const std::int64_t last_mid = (n - 1) * res + res / 2;
        frag_info.push_back({n, static_cast<double>(last_mid) - static_cast<double>(res) / 2.0});
        frags_total += n;
    }
    if (frag_info.empty()) {
        throw std::runtime_error("prior: no chromosome bins");
    }

    PassResult pass;
    std::vector<std::int64_t> outlier_lines;  // SortedList of line indices (duplicates kept)
    std::vector<std::int64_t> outlier_dists;
    std::int64_t last_outliers = 0;
    int passes = std::max(1, opt.passes);

    for (int pass_no = 1; pass_no <= passes; ++pass_no) {
        // read_Interactions
        std::map<std::int64_t, std::int64_t> main_dic;
        std::int64_t observed_in_range = 0;
        {
            std::size_t octr = 0;
            std::int64_t linectr = 0;
            for (std::size_t line = 0; line < contacts.size(); ++line) {
                if (pass_no > 1 && octr < outlier_lines.size()) {
                    if (linectr == outlier_lines[octr]) {
                        ++linectr;
                        ++octr;
                        continue;
                    }
                }
                const Contact& c = contacts[line];
                if (c.type == Type::InRange) {
                    main_dic[c.distance] += c.count;
                    observed_in_range += c.count;
                }
                ++linectr;
            }
        }
        if (main_dic.empty()) {
            throw std::runtime_error("prior: no intra-chromosomal contact of the unique read pairs in the distance range");
        }

        // makeBinsFromInteractions
        std::vector<DistanceBin> bins;
        {
            std::int64_t termination = 0;
            std::int64_t total_so_far = 0;
            std::vector<std::int64_t> dists_in_bin;
            bool bin_full = false;
            double desired = static_cast<double>(observed_in_range) / opt.bins;
            int n = 0;
            for (const auto& [dist, count] : main_dic) {
                total_so_far += count;
                if (static_cast<double>(count) >= desired) {
                    dists_in_bin.push_back(dist);
                    termination = 0;
                    bin_full = true;
                } else if (static_cast<double>(termination + count) >= desired) {
                    dists_in_bin.push_back(dist);
                    termination = 0;
                    bin_full = true;
                } else {
                    dists_in_bin.push_back(dist);
                    termination += count;
                }
                if (bin_full) {
                    ++n;
                    if (n < opt.bins) {
                        desired = 1.0 * static_cast<double>(observed_in_range - total_so_far) / (opt.bins - n);
                    }
                    DistanceBin b;
                    b.distances = dists_in_bin;
                    bins.push_back(std::move(b));
                    termination = 0;
                    bin_full = false;
                    dists_in_bin.clear();
                }
            }
        }
        for (std::size_t i = 0; i < bins.size(); ++i) {
            bins[i].lb = (i == 0) ? 0 : bins[i - 1].distances.back() + 1;
            bins[i].ub = bins[i].distances.back();
            for (const std::int64_t d : bins[i].distances) {
                bins[i].contacts += main_dic[d];
            }
        }
        if (bins.empty()) {
            throw std::runtime_error("prior: too few distinct contact distances for the distance bins");
        }
        const auto locate = [&](std::size_t& tracker, std::int64_t d) {
            while (!(bins[tracker].lb <= d && d <= bins[tracker].ub)) {
                ++tracker;
                if (tracker >= bins.size()) {
                    tracker = bins.size() - 1;
                    break;
                }
            }
        };
        if (pass_no > 1) {
            std::size_t tracker = 0;
            for (const std::int64_t d : outlier_dists) {
                locate(tracker, d);
                bins[tracker].pairs_proper -= 1;
                bins[tracker].pairs -= 1;
            }
        }

        // generate_FragPairs
        std::int64_t possible_in_range = 0;
        for (const FragInfo& f : frag_info) {
            std::size_t tracker = 0;
            std::int64_t d = 0;
            const std::int64_t limit = static_cast<std::int64_t>(f.max_frag + 1.0);
            for (std::int64_t distance = 0; distance < limit; distance += res) {
                const std::int64_t npairs = f.n - d;
                ++d;
                if (!in_range(distance, low, up)) {
                    continue;
                }
                possible_in_range += npairs;
                locate(tracker, distance);
                bins[tracker].pairs_proper += npairs;
                bins[tracker].pairs += npairs;
                bins[tracker].distance_sum +=
                    static_cast<double>(distance) / kDistScaling * static_cast<double>(npairs);
            }
        }
        (void)frags_total;

        // calculateProbabilities
        std::vector<double> x;
        std::vector<double> y;
        for (const DistanceBin& b : bins) {
            if (b.pairs == 0 || b.pairs_proper == 0) {
                throw std::runtime_error("prior: a distance bin has no possible fragment pair");
            }
            const double avg_cc = (1.0 * static_cast<double>(b.contacts) / static_cast<double>(b.pairs)) /
                                  static_cast<double>(observed_in_range);
            const double avg_dist = kDistScaling * (b.distance_sum / static_cast<double>(b.pairs_proper));
            y.push_back(avg_cc);
            x.push_back(avg_dist);
        }

        // fit_Spline
        for (std::size_t i = 1; i < x.size(); ++i) {
            if (x[i] <= x[i - 1]) {
                throw std::runtime_error("prior: the binned distances are not increasing (erroneous data)");
            }
        }
        if (x.size() < 4) {
            throw std::runtime_error("prior: fewer than 4 distance bins");
        }
        const double min_y = *std::min_element(y.begin(), y.end());
        const math::SmoothingSpline spline = math::fit_smoothing_spline(x, y, min_y * min_y);
        const double min_x = x.front();
        const double max_x = x.back();
        pass.spline_x.clear();
        std::vector<double> spline_y;
        for (const auto& kv : main_dic) {
            const double d = static_cast<double>(kv.first);
            if (min_x <= d && d <= max_x) {
                pass.spline_x.push_back(kv.first);
                spline_y.push_back(math::evaluate(spline, d));
            }
        }
        pass.spline_y = math::isotonic_non_increasing(spline_y);
        if (pass.spline_x.empty()) {
            throw std::runtime_error("prior: no contact distance inside the range of the distance bins");
        }

        // p values of the contacts, outliers
        const double outlier_threshold = 1.0 / static_cast<double>(possible_in_range);
        std::vector<char> flagged(contacts.size(), 0);
        const std::size_t chunk = 4096;
        const std::size_t chunks = (contacts.size() + chunk - 1) / chunk;
        parallel_for(chunks, threads, [&](std::size_t ci) {
            const std::size_t begin = ci * chunk;
            const std::size_t end = std::min(contacts.size(), begin + chunk);
            for (std::size_t line = begin; line < end; ++line) {
                const Contact& c = contacts[line];
                const BinPair& bp = unique[line].pair;
                double bias1 = 1.0;
                double bias2 = 1.0;
                if (bias != nullptr && !bias->empty()) {
                    const auto c1 = bias->find(bp.chrom1);
                    if (c1 != bias->end()) {
                        const auto b1 = c1->second.find(bp.bin1);
                        if (b1 != c1->second.end()) {
                            bias1 = b1->second;
                        }
                    }
                    const auto c2 = bias->find(bp.chrom2);
                    if (c2 != bias->end()) {
                        const auto b2 = c2->second.find(bp.bin2);
                        if (b2 != c2->second.end()) {
                            bias2 = b2->second;
                        }
                    }
                }
                double p_val = 1.0;
                if ((bias1 < 0 || bias2 < 0) && c.type != Type::Inter) {
                    p_val = 1.0;
                } else if (c.type == Type::InRange) {
                    double lookup = std::max(static_cast<double>(c.distance), min_x);
                    lookup = std::min(lookup, max_x);
                    std::size_t i = static_cast<std::size_t>(
                        std::lower_bound(pass.spline_x.begin(), pass.spline_x.end(), lookup,
                                         [](std::int64_t a, double b) { return static_cast<double>(a) < b; }) -
                        pass.spline_x.begin());
                    i = std::min(i, pass.spline_x.size() - 1);
                    const double prior_p = pass.spline_y[i] * (bias1 * bias2);
                    p_val = binomial_survival(static_cast<double>(c.count) - 1.0, observed_in_range, prior_p);
                }
                if (p_val < outlier_threshold) {
                    flagged[line] = 1;
                }
            }
        });
        pass.outlier_lines.clear();
        pass.outlier_dists.clear();
        for (std::size_t line = 0; line < contacts.size(); ++line) {
            if (flagged[line] != 0) {
                pass.outlier_lines.push_back(static_cast<std::int64_t>(line));
                pass.outlier_dists.push_back(contacts[line].distance);
            }
        }
        // SortedList.add: sorted, duplicates kept
        for (const std::int64_t l : pass.outlier_lines) {
            outlier_lines.insert(std::upper_bound(outlier_lines.begin(), outlier_lines.end(), l), l);
        }
        for (const std::int64_t d : pass.outlier_dists) {
            outlier_dists.insert(std::upper_bound(outlier_dists.begin(), outlier_dists.end(), d), d);
        }
        last_outliers = static_cast<std::int64_t>(outlier_lines.size());
    }

    Prior prior;
    for (std::size_t i = 0; i < pass.spline_x.size(); ++i) {
        if (pass.spline_y[i] > 0.0000000000000099999) {
            char buffer[64];
            std::snprintf(buffer, sizeof(buffer), "%.15f", pass.spline_y[i]);
            prior.distance.push_back(pass.spline_x[i]);
            prior.probability.push_back(std::strtod(buffer, nullptr));
        }
    }
    if (prior.distance.empty()) {
        throw std::runtime_error("prior: all spline values are zero");
    }
    prior.inter = *std::min_element(prior.probability.begin(), prior.probability.end()) / 2.0;
    prior.outliers = last_outliers;
    return prior;
}

std::string format_prior(const Prior& prior) {
    std::string out;
    char buffer[96];
    for (std::size_t i = 0; i < prior.distance.size(); ++i) {
        std::snprintf(buffer, sizeof(buffer), "%lld\t%.15f\n", static_cast<long long>(prior.distance[i]),
                      prior.probability[i]);
        out += buffer;
    }
    return out;
}

Prior read_prior(const std::string& path) {
    Prior prior;
    text::LineReader lines(path);
    std::string line;
    while (lines.next(line)) {
        if (line.empty()) {
            continue;
        }
        const std::size_t tab = line.find_first_of(" \t");
        if (tab == std::string::npos) {
            throw std::runtime_error("prior file '" + path + "': a line has fewer than 2 columns");
        }
        prior.distance.push_back(std::atoll(line.c_str()));
        prior.probability.push_back(std::strtod(line.c_str() + tab + 1, nullptr));
    }
    if (prior.distance.empty()) {
        throw std::runtime_error("prior file '" + path + "' is empty");
    }
    prior.inter = *std::min_element(prior.probability.begin(), prior.probability.end()) / 2.0;
    return prior;
}

// ---------------------------------------------------------------------------
// derivative chromosomes
// ---------------------------------------------------------------------------

Rearrangement::Rearrangement(std::vector<Junction> junctions, std::int64_t window)
    : junctions_(std::move(junctions)), window_(window) {
    for (std::size_t i = 0; i < junctions_.size(); ++i) {
        by_chrom_[junctions_[i].a.chrom].push_back({junctions_[i].a.pos, static_cast<std::uint32_t>(i), true});
        by_chrom_[junctions_[i].b.chrom].push_back({junctions_[i].b.pos, static_cast<std::uint32_t>(i), false});
    }
    for (auto& kv : by_chrom_) {
        std::sort(kv.second.begin(), kv.second.end(), [](const End& a, const End& b) {
            return std::tie(a.pos, a.junction, a.first) < std::tie(b.pos, b.junction, b.first);
        });
    }
}

namespace {

// Distance of x to the breakend when x lies on its retained side, within the window; -1 otherwise.
std::int64_t retained_offset(const JunctionEnd& end, std::int64_t x, std::int64_t window) {
    const std::int64_t d = (end.side == 'L') ? end.pos - x : x - end.pos;
    return (d >= 0 && d <= window) ? d : -1;
}

}  // namespace

std::int64_t Rearrangement::distance(std::int32_t chrom1, std::int64_t pos1, std::int32_t chrom2,
                                     std::int64_t pos2) const {
    const auto it = by_chrom_.find(chrom1);
    if (it == by_chrom_.end()) {
        return -1;
    }
    const std::vector<End>& ends = it->second;
    const auto lo = std::lower_bound(ends.begin(), ends.end(), pos1 - window_,
                                     [](const End& e, std::int64_t v) { return e.pos < v; });
    std::int64_t best = -1;
    for (auto e = lo; e != ends.end() && e->pos <= pos1 + window_; ++e) {
        const Junction& j = junctions_[e->junction];
        const JunctionEnd& here = e->first ? j.a : j.b;
        const JunctionEnd& there = e->first ? j.b : j.a;
        if (there.chrom != chrom2) {
            continue;
        }
        const std::int64_t d1 = retained_offset(here, pos1, window_);
        if (d1 < 0) {
            continue;
        }
        const std::int64_t d2 = retained_offset(there, pos2, window_);
        if (d2 < 0) {
            continue;
        }
        const std::int64_t d = d1 + d2 + 1;
        if (best < 0 || d < best) {
            best = d;
        }
    }
    return best;
}

std::vector<Junction> load_junctions(const std::vector<std::string>& paths,
                                     const std::unordered_map<std::string, std::int32_t>& ids,
                                     std::int64_t min_support, std::int64_t region_min_support,
                                     const std::function<bool(std::int32_t, std::int64_t)>& in_region) {
    std::vector<Junction> out;
    for (const std::string& path : paths) {
        text::LineReader lines(path);
        std::string line;
        while (lines.next(line)) {
            if (line.empty() || line[0] == '#' || line.rfind("chrom1", 0) == 0) {
                continue;
            }
            std::vector<std::string> f;
            std::size_t start = 0;
            for (;;) {
                const std::size_t at = line.find('\t', start);
                if (at == std::string::npos) {
                    f.push_back(line.substr(start));
                    break;
                }
                f.push_back(line.substr(start, at - start));
                start = at + 1;
            }
            if (f.size() < 8) {
                throw std::runtime_error("junction table '" + path + "': a line has fewer than 8 columns");
            }
            const auto number = [&](const std::string& s) {
                char* end = nullptr;
                const long long v = std::strtoll(s.c_str(), &end, 10);
                if (s.empty() || *end != '\0') {
                    throw std::runtime_error("junction table '" + path + "': not an integer: '" + s + "'");
                }
                return static_cast<std::int64_t>(v);
            };
            if (number(f[7]) < min_support) {
                // Inside an interval the threshold is the smaller of --minSupport and --regionMinSupport.
                if (!(region_min_support > 0 && in_region && number(f[7]) >= region_min_support && f.size() > 4)) {
                    continue;
                }
                const auto ja = ids.find(f[0]);
                const auto jb = ids.find(f[3]);
                if (ja == ids.end() || jb == ids.end() ||
                    !(in_region(ja->second, number(f[1])) || in_region(jb->second, number(f[4])))) {
                    continue;
                }
            }
            const auto all_digits = [](const std::string& s) {
                return !s.empty() && std::all_of(s.begin(), s.end(), [](unsigned char c) { return std::isdigit(c) != 0; });
            };
            if (f.size() > 11 && all_digits(f[10]) && all_digits(f[11]) && (number(f[10]) > 3 || number(f[11]) > 3)) {
                continue;  // hub breakend (ligation, repeat)
            }
            const auto ia = ids.find(f[0]);
            const auto ib = ids.find(f[3]);
            if (ia == ids.end() || ib == ids.end()) {
                throw std::runtime_error("junction table '" + path + "': a breakend lies on a chromosome that is not in the BAM header");
            }
            Junction j;
            j.a = JunctionEnd{ia->second, number(f[1]), f[2].empty() ? 'L' : f[2][0]};
            j.b = JunctionEnd{ib->second, number(f[4]), f[5].empty() ? 'L' : f[5][0]};
            j.support = number(f[7]);
            out.push_back(j);
        }
    }
    return out;
}

// ---------------------------------------------------------------------------
// step 6
// ---------------------------------------------------------------------------

PriorLookup::PriorLookup(const Prior& prior, const Rearrangement* rearrangement)
    : prior_(&prior), rearrangement_(rearrangement) {}

double PriorLookup::operator()(const BinPair& pair) const {
    std::int64_t dist = -1;
    if (pair.chrom1 == pair.chrom2) {
        dist = std::llabs(pair.bin2 - pair.bin1);
    }
    if (rearrangement_ != nullptr && !rearrangement_->empty()) {
        const std::int64_t d = rearrangement_->distance(pair.chrom1, pair.bin1, pair.chrom2, pair.bin2);
        const std::int64_t d2 = rearrangement_->distance(pair.chrom2, pair.bin2, pair.chrom1, pair.bin1);
        std::int64_t derivative = d;
        if (derivative < 0 || (d2 >= 0 && d2 < derivative)) {
            derivative = d2;
        }
        if (derivative >= 0 && (dist < 0 || derivative < dist)) {
            dist = derivative;
        }
    }
    return prior_at_distance(*prior_, dist);
}

double prior_at_distance(const Prior& prior, std::int64_t dist) {
    if (dist < 0) {
        return prior.inter;
    }
    const auto& keys = prior.distance;
    const auto it = std::lower_bound(keys.begin(), keys.end(), dist);
    const std::size_t index = std::min<std::size_t>(static_cast<std::size_t>(it - keys.begin()), keys.size() - 1);
    return prior.probability[index];
}

EmResult run_em(const std::vector<MultiRead>& reads, const std::vector<BinPairCount>& unique,
                const std::vector<std::string>& names, const Prior& prior, const Rearrangement* rearrangement,
                const EmOptions& opt) {
    EmResult result;
    const std::size_t n_reads = reads.size();
    if (n_reads == 0) {
        return result;
    }
    // distinct bin pairs, in the order of `sort -u` of their text keys
    std::vector<std::pair<std::string, BinPair>> distinct;
    {
        std::unordered_map<std::string, BinPair> seen;
        for (const MultiRead& r : reads) {
            for (const BinPair& p : r.pairs) {
                seen.emplace(pair_key_text(p, names), p);
            }
            for (const std::vector<BinPair>& list : r.extra) {
                for (const BinPair& p : list) {
                    seen.emplace(pair_key_text(p, names), p);
                }
            }
        }
        distinct.assign(seen.begin(), seen.end());
        std::sort(distinct.begin(), distinct.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
    }
    const std::size_t n_pairs = distinct.size();
    std::unordered_map<std::string, std::uint32_t> pair_index;
    pair_index.reserve(n_pairs * 2);
    for (std::size_t i = 0; i < n_pairs; ++i) {
        pair_index.emplace(distinct[i].first, static_cast<std::uint32_t>(i));
    }

    // Z (per read: distinct pairs, first seen order) and Zrev (per pair: reads, a read repeated per row)
    std::vector<std::uint64_t> z_offset(n_reads + 1, 0);
    std::vector<std::uint32_t> z_pair;
    std::vector<std::uint32_t> zrev_count(n_pairs, 0);
    std::vector<std::vector<std::uint32_t>> row_pair(n_reads);
    for (std::size_t r = 0; r < n_reads; ++r) {
        std::vector<std::uint32_t>& ids = row_pair[r];
        for (const BinPair& p : reads[r].pairs) {
            ids.push_back(pair_index.at(pair_key_text(p, names)));
        }
        for (const std::uint32_t id : ids) {
            ++zrev_count[id];
        }
        std::vector<std::uint32_t> distinct_ids;
        for (const std::uint32_t id : ids) {
            if (std::find(distinct_ids.begin(), distinct_ids.end(), id) == distinct_ids.end()) {
                distinct_ids.push_back(id);
            }
        }
        z_pair.insert(z_pair.end(), distinct_ids.begin(), distinct_ids.end());
        z_offset[r + 1] = z_pair.size();
    }
    std::vector<std::uint64_t> zrev_offset(n_pairs + 1, 0);
    for (std::size_t i = 0; i < n_pairs; ++i) {
        zrev_offset[i + 1] = zrev_offset[i] + zrev_count[i];
    }
    std::vector<std::uint32_t> zrev(zrev_offset[n_pairs]);
    {
        std::vector<std::uint64_t> fill(zrev_offset.begin(), zrev_offset.end() - 1);
        for (std::size_t r = 0; r < n_reads; ++r) {
            for (const std::uint32_t id : row_pair[r]) {
                zrev[fill[id]++] = static_cast<std::uint32_t>(r);
            }
        }
    }
    row_pair.clear();
    row_pair.shrink_to_fit();

    // prior, pi, unique counts
    std::vector<double> prior_p(n_pairs);
    const PriorLookup lookup(prior, rearrangement);
    for (std::size_t i = 0; i < n_pairs; ++i) {
        prior_p[i] = lookup(distinct[i].second);
    }
    std::vector<double> pi = prior_p;
    std::vector<std::int64_t> uni_count(n_pairs, 0);
    std::int64_t total_read_number = static_cast<std::int64_t>(n_reads) - 1;
    for (const BinPairCount& c : unique) {
        const auto it = pair_index.find(pair_key_text(c.pair, names));
        if (it != pair_index.end()) {
            uni_count[it->second] = c.count;
            total_read_number += c.count;
        }
    }
    result.total_read_number = total_read_number;

    // Reads with further anchors (hicAllocateMultimappers --walks). The weight of a candidate is the product of
    // the pi of its bin pairs; the responsibility goes to every one of them. With one bin pair per candidate this
    // is the iteration below.
    bool has_extra = false;
    for (const MultiRead& r : reads) {
        for (const std::vector<BinPair>& list : r.extra) {
            has_extra = has_extra || !list.empty();
        }
    }
    if (has_extra) {
        std::vector<std::uint64_t> ex_offset(z_pair.size() + 1, 0);
        std::vector<std::uint32_t> ex_pair;
        std::vector<double> multiplicity(z_pair.size(), 1.0);
        for (std::size_t r = 0; r < n_reads; ++r) {
            const MultiRead& read = reads[r];
            for (std::uint64_t k = z_offset[r]; k < z_offset[r + 1]; ++k) {
                std::size_t rows_of_slot = 0;
                bool first = true;
                for (std::size_t j = 0; j < read.pairs.size(); ++j) {
                    if (pair_index.at(pair_key_text(read.pairs[j], names)) != z_pair[k]) {
                        continue;
                    }
                    ++rows_of_slot;
                    if (first && j < read.extra.size()) {
                        for (const BinPair& e : read.extra[j]) {
                            ex_pair.push_back(pair_index.at(pair_key_text(e, names)));
                        }
                    }
                    first = false;
                }
                multiplicity[k] = static_cast<double>(rows_of_slot);
                ex_offset[k + 1] = ex_pair.size();
            }
        }
        std::vector<double> prob(z_pair.size(), 0.0);
        std::vector<double> weight(z_pair.size(), 0.0);
        std::vector<double> next(n_pairs, 0.0);
        for (int iter = 0; iter < opt.max_iterations; ++iter) {
            std::int64_t selection_change = 0;
            std::fill(next.begin(), next.end(), 0.0);
            for (std::size_t r = 0; r < n_reads; ++r) {
                double sum = 0.0;
                for (std::uint64_t k = z_offset[r]; k < z_offset[r + 1]; ++k) {
                    double w = pi[z_pair[k]];
                    for (std::uint64_t e = ex_offset[k]; e < ex_offset[k + 1]; ++e) {
                        w *= pi[ex_pair[e]];
                    }
                    weight[k] = w;
                    sum += w;
                }
                for (std::uint64_t k = z_offset[r]; k < z_offset[r + 1]; ++k) {
                    const double p = weight[k] / sum;
                    if ((prob[k] - opt.threshold) * (p - opt.threshold) < 0) {
                        ++selection_change;
                    }
                    prob[k] = p;
                    const double share = p * multiplicity[k];
                    next[z_pair[k]] += share;
                    for (std::uint64_t e = ex_offset[k]; e < ex_offset[k + 1]; ++e) {
                        next[ex_pair[e]] += share;
                    }
                }
            }
            double diff = 0.0;
            for (std::size_t i = 0; i < n_pairs; ++i) {
                const double updated =
                    next[i] + static_cast<double>(uni_count[i]) + static_cast<double>(total_read_number) * prior_p[i];
                diff += (pi[i] - updated) * (pi[i] - updated);
                next[i] = updated;
            }
            pi.swap(next);
            result.iterations = iter + 1;
            result.last_difference = std::sqrt(diff);
            result.last_selection_changes = selection_change;
            if (std::sqrt(diff) < opt.diff_threshold && selection_change < opt.selection_change) {
                break;
            }
        }
        result.keys.resize(n_reads);
        result.posterior.resize(n_reads);
        for (std::size_t r = 0; r < n_reads; ++r) {
            for (std::uint64_t k = z_offset[r]; k < z_offset[r + 1]; ++k) {
                result.keys[r].push_back(distinct[z_pair[k]].second);
                result.posterior[r].push_back(prob[k]);
            }
        }
        return result;
    }

    std::vector<double> align_prob(z_pair.size(), 0.0);
    std::vector<double> sum_pi(n_reads, 0.0);
    std::vector<double> next_pi(n_pairs, 0.0);
    std::vector<double> contribution(n_pairs, 0.0);
    constexpr std::size_t kChunk = 2048;
    const std::size_t read_chunks = (n_reads + kChunk - 1) / kChunk;
    const std::size_t pair_chunks = (n_pairs + kChunk - 1) / kChunk;
    std::vector<std::int64_t> chunk_changes(read_chunks, 0);

    for (int iter = 0; iter < opt.max_iterations; ++iter) {
        parallel_for(read_chunks, opt.threads, [&](std::size_t ci) {
            const std::size_t begin = ci * kChunk;
            const std::size_t end = std::min(n_reads, begin + kChunk);
            std::int64_t changes = 0;
            for (std::size_t r = begin; r < end; ++r) {
                double sum = 0.0;
                for (std::uint64_t k = z_offset[r]; k < z_offset[r + 1]; ++k) {
                    sum += pi[z_pair[k]];
                }
                for (std::uint64_t k = z_offset[r]; k < z_offset[r + 1]; ++k) {
                    const double prob = pi[z_pair[k]] / sum;
                    if ((align_prob[k] - opt.threshold) * (prob - opt.threshold) < 0) {
                        ++changes;
                    }
                    align_prob[k] = prob;
                }
                sum_pi[r] = sum;
            }
            chunk_changes[ci] = changes;
        });
        std::int64_t selection_change = 0;
        for (const std::int64_t c : chunk_changes) {
            selection_change += c;
        }
        parallel_for(pair_chunks, opt.threads, [&](std::size_t ci) {
            const std::size_t begin = ci * kChunk;
            const std::size_t end = std::min(n_pairs, begin + kChunk);
            for (std::size_t i = begin; i < end; ++i) {
                double sum = 0.0;
                for (std::uint64_t k = zrev_offset[i]; k < zrev_offset[i + 1]; ++k) {
                    sum += 1.0 / sum_pi[zrev[k]];
                }
                const double updated = sum * pi[i] + static_cast<double>(uni_count[i]) +
                                       static_cast<double>(total_read_number) * prior_p[i];
                contribution[i] = (pi[i] - updated) * (pi[i] - updated);
                next_pi[i] = updated;
            }
        });
        double diff = 0.0;
        for (std::size_t i = 0; i < n_pairs; ++i) {
            diff += contribution[i];
        }
        pi.swap(next_pi);
        result.iterations = iter + 1;
        result.last_difference = std::sqrt(diff);
        result.last_selection_changes = selection_change;
        if (std::sqrt(diff) < opt.diff_threshold && selection_change < opt.selection_change) {
            break;
        }
    }

    result.keys.resize(n_reads);
    result.posterior.resize(n_reads);
    for (std::size_t r = 0; r < n_reads; ++r) {
        for (std::uint64_t k = z_offset[r]; k < z_offset[r + 1]; ++k) {
            result.keys[r].push_back(distinct[z_pair[k]].second);
            result.posterior[r].push_back(align_prob[k]);
        }
    }
    return result;
}

}  // namespace hicx::mhic
