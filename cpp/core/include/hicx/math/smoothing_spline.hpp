// Cubic smoothing spline with a residual budget, and monotone regression.
//
// The mHi-C prior (hicAllocateMultimappers) is the Fit-Hi-C null model: a cubic
// smoothing spline through the binned contact probabilities by genomic distance,
// followed by a non-increasing isotonic regression. mHi-C fits it with
// scipy.interpolate.UnivariateSpline(x, y, k=3, s=min(y)**2), which runs the
// routine curfit/fpcurf of FITPACK (Dierckx, "Curve and surface fitting with
// splines", 1993, section 5.2): knots are added until the least-squares spline
// has a residual sum of squares below s, then the smoothing parameter p of the
// penalised spline is found by rational interpolation so that the residual
// equals s.
//
// This is a translation of fpcurf, fpknot, fpback, fpbspl, fpdisc, fpgivs, fprota
// and fprati of FITPACK as distributed in SciPy 1.11.4 (BSD 3-Clause, see
// THIRD_PARTY_NOTICES.md), in the order of its floating point operations, and of
// the way UnivariateSpline calls it: a first call with at most
// max(m / 2, 2 * (k + 1)) knots and, when that is too few, a second call with
// m + k + 1 that goes on from the knots of the first (iopt = 1; the schedule of
// the added knots restarts there, which is part of the result). Knots,
// coefficients and values equal those of SciPy bit for bit (compiled without
// floating point contraction). Unit weights, degree 3, the data range as the
// spline range, tolerance 0.001 and 20 iterations.

#ifndef HICX_MATH_SMOOTHING_SPLINE_HPP
#define HICX_MATH_SMOOTHING_SPLINE_HPP

#include <vector>

namespace hicx::math {

struct SmoothingSpline {
    std::vector<double> knots;         // n knots, cubic, repeated at both ends
    std::vector<double> coefficients;  // n - 4 coefficients
    double residual = 0.0;             // sum of squared residuals of the fit
    int status = 0;                    // 0 normal, -2 polynomial, -1 interpolating, > 0 not converged
};

// x strictly increasing, at least 4 points, s >= 0 (s = 0 interpolates).
[[nodiscard]] SmoothingSpline fit_smoothing_spline(const std::vector<double>& x, const std::vector<double>& y,
                                                   double s);

// Value at x (clamped to the data range of the fit).
[[nodiscard]] double evaluate(const SmoothingSpline& spline, double x);

// Least-squares non-increasing fit (pool adjacent violators), unit weights.
[[nodiscard]] std::vector<double> isotonic_non_increasing(const std::vector<double>& y);

}  // namespace hicx::math

#endif  // HICX_MATH_SMOOTHING_SPLINE_HPP
