// See hicx/math/smoothing_spline.hpp. Arrays are indexed from 1 as in the
// description of the algorithm in Dierckx (1993); element 0 is unused.

#include "hicx/math/smoothing_spline.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>

namespace hicx::math {

namespace {

constexpr int kK = 3;
constexpr int kK1 = kK + 1;
constexpr int kK2 = kK + 2;
constexpr double kTol = 0.001;
constexpr int kMaxIter = 20;

// Givens rotation that annihilates piv against the diagonal element ww.
void givens(double piv, double& ww, double& cs, double& sn) {
    const double store = std::fabs(piv);
    double dd;
    if (store >= ww) {
        dd = store * std::sqrt(1.0 + (ww / piv) * (ww / piv));
    } else {
        dd = ww * std::sqrt(1.0 + (piv / ww) * (piv / ww));
    }
    cs = ww / dd;
    sn = piv / dd;
    ww = dd;
}

void rotate(double cs, double sn, double& a, double& b) {
    const double stor1 = a;
    const double stor2 = b;
    b = cs * stor2 + sn * stor1;
    a = cs * stor1 - sn * stor2;
}

// The k + 1 cubic B-splines that are not zero at x, t(l) <= x < t(l+1).
void bspline_values(const std::vector<double>& t, double x, int l, std::array<double, kK1 + 1>& h) {
    std::array<double, kK1 + 1> hh{};
    h[1] = 1.0;
    for (int j = 1; j <= kK; ++j) {
        for (int i = 1; i <= j; ++i) {
            hh[i] = h[i];
        }
        h[1] = 0.0;
        for (int i = 1; i <= j; ++i) {
            const int li = l + i;
            const int lj = li - j;
            if (t[li] == t[lj]) {
                h[i + 1] = 0.0;
            } else {
                const double f = hh[i] / (t[li] - t[lj]);
                h[i] += f * (t[li] - x);
                h[i + 1] = f * (x - t[lj]);
            }
        }
    }
}

// Jumps of the third derivative of the B-splines at the interior knots.
void discontinuities(const std::vector<double>& t, int n, std::vector<std::array<double, kK2 + 1>>& b) {
    const int nk1 = n - kK1;
    const int nrint = nk1 - kK;
    const double fac = static_cast<double>(nrint) / (t[nk1 + 1] - t[kK1]);
    std::array<double, 2 * kK1 + 1> h{};
    for (int l = kK2; l <= nk1; ++l) {
        const int lmk = l - kK1;
        for (int j = 1; j <= kK1; ++j) {
            const int ik = j + kK1;
            const int lj = l + j;
            const int lk = lj - kK2;
            h[j] = t[l] - t[lk];
            h[ik] = t[l] - t[lj];
        }
        int lp = lmk;
        for (int j = 1; j <= kK2; ++j) {
            int jk = j;
            double prod = h[j];
            for (int i = 1; i <= kK; ++i) {
                ++jk;
                prod = prod * h[jk] * fac;
            }
            const int lk = lp + kK1;
            b[lmk][j] = (t[lk] - t[lp]) / prod;
            ++lp;
        }
    }
}

// Back substitution for the upper triangular band matrix a (n rows, k columns).
template <class Matrix>
void back_substitute(const Matrix& a, const std::vector<double>& z, int n, int k, std::vector<double>& c) {
    const int k1 = k - 1;
    c[n] = z[n] / a[n][1];
    int i = n - 1;
    if (i == 0) {
        return;
    }
    for (int j = 2; j <= n; ++j) {
        double store = z[i];
        const int i1 = (j <= k1) ? j - 1 : k1;
        int m = i;
        for (int l = 1; l <= i1; ++l) {
            ++m;
            store -= c[m] * a[i][l + 1];
        }
        c[i] = store / a[i][1];
        --i;
    }
}

// Rational interpolation step for the root of f(p) = s.
double rational_step(double& p1, double& f1, double p2, double f2, double& p3, double& f3) {
    double p;
    if (p3 <= 0.0) {
        p = (p1 * (f1 - f3) * f2 - p2 * (f2 - f3) * f1) / ((f1 - f2) * f3);
    } else {
        const double h1 = f1 * (f2 - f3);
        const double h2 = f2 * (f3 - f1);
        const double h3 = f3 * (f1 - f2);
        p = -(p1 * p2 * h3 + p2 * p3 * h1 + p3 * p1 * h2) / (p1 * h1 + p2 * h2 + p3 * h3);
    }
    if (f2 < 0.0) {
        p3 = p2;
        f3 = f2;
    } else {
        p1 = p2;
        f1 = f2;
    }
    return p;
}

// Adds a knot in the interval with the largest residual that still has interior
// data points, at the middle one of them.
bool add_knot(const std::vector<double>& x, std::vector<double>& t, int& n, std::vector<double>& fpint,
              std::vector<int>& nrdata, int& nrint) {
    double fpmax = 0.0;
    int jbegin = 1;
    int jx = 0;
    int number = 0;
    for (int j = 1; j <= nrint; ++j) {
        const int jpoint = nrdata[j];
        if (!(fpmax >= fpint[j] || jpoint == 0)) {
            fpmax = fpint[j];
            jx = jbegin;
            number = j;
        }
        jbegin += jpoint + 1;
    }
    if (number == 0) {
        return false;
    }
    const int jpoint = nrdata[number];
    const int ihalf = jpoint / 2 + 1;
    const double xnew = x[jx + ihalf];
    // Insert the knot: the interval number + 1 and the following ones move up.
    ++nrint;
    for (int j = nrint; j > number + 1; --j) {
        fpint[j] = fpint[j - 1];
        nrdata[j] = nrdata[j - 1];
    }
    // t(number + k + 1) is the new knot, later knots move up by one.
    for (int j = n; j >= number + kK + 1; --j) {
        t[j + 1] = t[j];
    }
    t[number + kK + 1] = xnew;
    ++n;
    nrdata[number] = ihalf - 1;
    nrdata[number + 1] = jpoint - ihalf;
    // the residual of the old interval is shared in proportion to the data points
    const double am = jpoint;
    fpint[number] = fpmax * static_cast<double>(nrdata[number]) / am;
    fpint[number + 1] = fpmax * static_cast<double>(nrdata[number + 1]) / am;
    return true;
}

}  // namespace

SmoothingSpline fit_smoothing_spline(const std::vector<double>& xs, const std::vector<double>& ys, double s) {
    const int m = static_cast<int>(xs.size());
    if (m < kK1 || ys.size() != xs.size() || !(s >= 0.0)) {
        throw std::invalid_argument("smoothing spline: need at least 4 points and s >= 0");
    }
    for (int i = 1; i < m; ++i) {
        if (!(xs[i] > xs[i - 1])) {
            throw std::invalid_argument("smoothing spline: x must be strictly increasing");
        }
    }
    const int nmin = 2 * kK1;
    const int nmax = m + kK1;
    // SciPy's UnivariateSpline first fits with nest = max(m / 2, 2 * (k + 1)) knots at most (the interpolating
    // spline, s = 0, with nmax) and, when that is too small (ier = 1), continues the same fit with nest = m + k + 1
    // from the knots it has (FITPACK iopt = 1). The knot schedule of the second call restarts with one added knot,
    // so the two calls are needed for the knots of SciPy.
    const int nest_first = (s > 0.0) ? std::max(m / 2, 2 * kK1) : nmax;
    const int nest_max = std::max(m + kK + 1, 2 * kK + 3);
    int nest = std::min(nest_first, nest_max);
    const double acc = kTol * s;

    std::vector<double> x(m + 1), y(m + 1);
    for (int i = 0; i < m; ++i) {
        x[i + 1] = xs[i];
        y[i + 1] = ys[i];
    }
    const double xb = x[1];
    const double xe = x[m];

    std::vector<double> t(nest_max + 2, 0.0), c(nest_max + 2, 0.0), fpint(nest_max + 2, 0.0), z(nest_max + 2, 0.0);
    std::vector<int> nrdata(nest_max + 2, 0);
    std::vector<std::array<double, kK1 + 1>> a(nest_max + 2), q(m + 1);
    std::vector<std::array<double, kK2 + 1>> g(nest_max + 2), b(nest_max + 2);

    int n = nmin;
    int ier = -2;
    double fp = 0.0, fp0 = 0.0, fpold = 0.0;
    int nplus = 0;
    nrdata[1] = m - 2;
    int nrint = 0;
    bool accepted = false;      // |fp - s| < acc, or fp < s reached in stage 2 entry
    bool smoothing = false;     // go to part 2
    double fpms = 0.0;

    auto set_interpolation_knots = [&]() {
        // not-a-knot interpolation: the interior knots are data points x(3) ... x(m-2)
        for (int i = 1; i <= m - kK1; ++i) {
            t[kK1 + i] = x[i + (kK + 1) / 2];
        }
    };

    t[kK1] = xb;
    t[nmin - kK] = xe;
    if (!(s > 0.0)) {
        // s = 0: spline interpolation, the knots are located as for interpolation.
        n = nmax;
        set_interpolation_knots();
    }
    for (int call = 0; call < 2; ++call) {
        if (call == 1) {
            // Second call of FITPACK (iopt = 1) with nest = m + k + 1: fpint and nrdata are resized by cycling their
            // contents (numpy.resize), then the fit goes on from the knots of the first call.
            const int old_nest = nest;
            nest = nest_max;
            for (int p = old_nest + 1; p <= nest; ++p) {
                fpint[p] = fpint[(p - 1) % old_nest + 1];
                nrdata[p] = nrdata[(p - 1) % old_nest + 1];
            }
            accepted = false;
            bool restart_from_polynomial = (n == nmin);
            if (!restart_from_polynomial) {
                fp0 = fpint[n];
                fpold = fpint[n - 1];
                nplus = nrdata[n];
                restart_from_polynomial = !(fp0 > s);
            }
            if (restart_from_polynomial) {
                n = nmin;
                fpold = 0.0;
                nplus = 0;
                nrdata[1] = m - 2;
            }
            // ier is 1 on entry, as SciPy passes the code of the first call.
        }
        for (int iter = 1; iter <= m + 1; ++iter) {
            if (n == nmin) {
                ier = -2;
            }
            nrint = n - nmin + 1;
            const int nk1 = n - kK1;
            {
                int i = n;
                for (int j = 1; j <= kK1; ++j) {
                    t[j] = xb;
                    t[i] = xe;
                    --i;
                }
            }
            // Least-squares spline: observation matrix reduced by Givens rotations.
            fp = 0.0;
            for (int i = 1; i <= nk1; ++i) {
                z[i] = 0.0;
                for (int j = 1; j <= kK1; ++j) {
                    a[i][j] = 0.0;
                }
            }
            int l = kK1;
            std::array<double, kK1 + 1> h{};
            for (int it = 1; it <= m; ++it) {
                const double xi = x[it];
                double yi = y[it];
                while (!(xi < t[l + 1] || l == nk1)) {
                    ++l;
                }
                bspline_values(t, xi, l, h);
                for (int i = 1; i <= kK1; ++i) {
                    q[it][i] = h[i];
                }
                int j = l - kK1;
                for (int i = 1; i <= kK1; ++i) {
                    ++j;
                    const double piv = h[i];
                    if (piv == 0.0) {
                        continue;
                    }
                    double cs, sn;
                    givens(piv, a[j][1], cs, sn);
                    rotate(cs, sn, yi, z[j]);
                    if (i == kK1) {
                        break;
                    }
                    int i2 = 1;
                    for (int i1 = i + 1; i1 <= kK1; ++i1) {
                        ++i2;
                        rotate(cs, sn, h[i1], a[j][i2]);
                    }
                }
                fp += yi * yi;
            }
            if (ier == -2) {
                fp0 = fp;
            }
            fpint[n] = fp0;
            fpint[n - 1] = fpold;
            nrdata[n] = nplus;
            back_substitute(a, z, nk1, kK1, c);

            fpms = fp - s;
            if (std::fabs(fpms) < acc) {
                accepted = true;
                break;
            }
            if (fpms < 0.0) {
                smoothing = true;
                break;
            }
            if (n == nmax) {
                ier = -1;
                accepted = true;
                break;
            }
            if (n == nest) {
                ier = 1;
                accepted = true;
                break;
            }
            // Number of knots to add.
            if (ier == 0) {
                int npl1 = nplus * 2;
                const double rn = nplus;
                if (fpold - fp > acc) {
                    npl1 = static_cast<int>(rn * fpms / (fpold - fp));
                }
                nplus = std::min(nplus * 2, std::max({npl1, nplus / 2, 1}));
            } else {
                nplus = 1;
                ier = 0;
            }
            fpold = fp;
            // Squared residuals per knot interval.
            {
                double fpart = 0.0;
                int i = 1;
                int ll = kK2;
                bool fresh = false;
                for (int it = 1; it <= m; ++it) {
                    if (!(x[it] < t[ll] || ll > nk1)) {
                        fresh = true;
                        ++ll;
                    }
                    double term = 0.0;
                    int l0 = ll - kK2;
                    for (int j = 1; j <= kK1; ++j) {
                        ++l0;
                        term += c[l0] * q[it][j];
                    }
                    term = (term - y[it]) * (term - y[it]);
                    fpart += term;
                    if (fresh) {
                        const double store = term * 0.5;
                        fpint[i] = fpart - store;
                        ++i;
                        fpart = store;
                        fresh = false;
                    }
                }
                fpint[nrint] = fpart;
            }
            bool reached_nmax = false;
            for (int add = 1; add <= nplus; ++add) {
                if (!add_knot(x, t, n, fpint, nrdata, nrint)) {
                    throw std::runtime_error("smoothing spline: no interval can take another knot");
                }
                if (n == nmax) {
                    set_interpolation_knots();
                    reached_nmax = true;
                    break;
                }
                if (n == nest) {
                    break;
                }
            }
            (void)reached_nmax;
        }
        if (!(call == 0 && ier == 1 && accepted && nest < nest_max)) {
            break;
        }
    }

    if (!accepted) {
        smoothing = true;
    }
    SmoothingSpline result;
    const int nk1 = n - kK1;
    if (accepted || (smoothing && ier == -2)) {
        // acceptable least-squares spline (or the polynomial)
    } else if (smoothing) {
        // Part 2: the smoothing spline sp(x), root of f(p) = s by rational interpolation.
        discontinuities(t, n, b);
        double p1 = 0.0, f1 = fp0 - s, p3 = -1.0, f3 = fpms;
        double p = 0.0;
        for (int i = 1; i <= nk1; ++i) {
            p += a[i][1];
        }
        p = static_cast<double>(nk1) / p;
        int ich1 = 0, ich3 = 0;
        const int n8 = n - nmin;
        for (int iter = 1; iter <= kMaxIter; ++iter) {
            const double pinv = 1.0 / p;
            for (int i = 1; i <= nk1; ++i) {
                c[i] = z[i];
                g[i][kK2] = 0.0;
                for (int j = 1; j <= kK1; ++j) {
                    g[i][j] = a[i][j];
                }
            }
            std::array<double, kK2 + 1> hrow{};
            for (int it = 1; it <= n8; ++it) {
                for (int i = 1; i <= kK2; ++i) {
                    hrow[i] = b[it][i] * pinv;
                }
                double yi = 0.0;
                for (int j = it; j <= nk1; ++j) {
                    double piv = hrow[1];
                    int i2 = kK1;
                    if (j > n8) {
                        i2 = nk1 - j;
                    }
                    if (piv != 0.0) {
                        double cs, sn;
                        givens(piv, g[j][1], cs, sn);
                        rotate(cs, sn, yi, c[j]);
                        if (i2 == 0) {
                            break;
                        }
                        for (int i = 1; i <= i2; ++i) {
                            const int i1 = i + 1;
                            rotate(cs, sn, hrow[i1], g[j][i1]);
                            hrow[i] = hrow[i1];
                        }
                        hrow[i2 + 1] = 0.0;
                    } else {
                        if (i2 == 0) {
                            break;
                        }
                        for (int i = 1; i <= i2; ++i) {
                            hrow[i] = hrow[i + 1];
                        }
                        hrow[i2 + 1] = 0.0;
                    }
                }
            }
            back_substitute(g, c, nk1, kK2, c);
            fp = 0.0;
            int l = kK2;
            for (int it = 1; it <= m; ++it) {
                if (!(x[it] < t[l] || l > nk1)) {
                    ++l;
                }
                int l0 = l - kK2;
                double term = 0.0;
                for (int j = 1; j <= kK1; ++j) {
                    ++l0;
                    term += c[l0] * q[it][j];
                }
                fp += (term - y[it]) * (term - y[it]);
            }
            fpms = fp - s;
            if (std::fabs(fpms) < acc) {
                ier = 0;
                break;
            }
            if (iter == kMaxIter) {
                ier = 3;
                break;
            }
            const double p2 = p;
            const double f2 = fpms;
            if (ich3 == 0) {
                if (!((f2 - f3) > acc)) {
                    p3 = p2;
                    f3 = f2;
                    p *= 0.04;
                    if (p <= p1) {
                        p = p1 * 0.9 + p2 * 0.1;
                    }
                    continue;
                }
                if (f2 < 0.0) {
                    ich3 = 1;
                }
            }
            if (ich1 == 0) {
                if (!((f1 - f2) > acc)) {
                    p1 = p2;
                    f1 = f2;
                    p /= 0.04;
                    if (p3 < 0.0) {
                        continue;
                    }
                    if (p >= p3) {
                        p = p2 * 0.1 + p3 * 0.9;
                    }
                    continue;
                }
                if (f2 > 0.0) {
                    ich1 = 1;
                }
            }
            if (f2 >= f1 || f2 <= f3) {
                ier = 2;
                break;
            }
            p = rational_step(p1, f1, p2, f2, p3, f3);
        }
    }
    result.knots.assign(t.begin() + 1, t.begin() + 1 + n);
    result.coefficients.assign(c.begin() + 1, c.begin() + 1 + nk1);
    result.residual = fp;
    result.status = ier;
    return result;
}

double evaluate(const SmoothingSpline& spline, double xv) {
    const int n = static_cast<int>(spline.knots.size());
    const int nk1 = n - kK1;
    std::vector<double> t(n + 2);
    for (int i = 0; i < n; ++i) {
        t[i + 1] = spline.knots[i];
    }
    double arg = std::min(std::max(xv, t[kK1]), t[nk1 + 1]);
    int l = kK1;
    while (!(arg < t[l + 1] || l == nk1)) {
        ++l;
    }
    std::array<double, kK1 + 1> h{};
    bspline_values(t, arg, l, h);
    double value = 0.0;
    for (int j = 1; j <= kK1; ++j) {
        value += spline.coefficients[l - kK1 + j - 1] * h[j];
    }
    return value;
}

std::vector<double> isotonic_non_increasing(const std::vector<double>& y) {
    struct Block {
        double sum;
        double count;
        std::size_t length;
    };
    std::vector<Block> blocks;
    blocks.reserve(y.size());
    for (const double value : y) {
        blocks.push_back({value, 1.0, 1});
        while (blocks.size() > 1) {
            Block& last = blocks[blocks.size() - 1];
            Block& prev = blocks[blocks.size() - 2];
            if (prev.sum / prev.count < last.sum / last.count) {
                prev.sum += last.sum;
                prev.count += last.count;
                prev.length += last.length;
                blocks.pop_back();
            } else {
                break;
            }
        }
    }
    std::vector<double> out;
    out.reserve(y.size());
    for (const Block& block : blocks) {
        const double mean = block.sum / block.count;
        for (std::size_t i = 0; i < block.length; ++i) {
            out.push_back(mean);
        }
    }
    return out;
}

}  // namespace hicx::math
