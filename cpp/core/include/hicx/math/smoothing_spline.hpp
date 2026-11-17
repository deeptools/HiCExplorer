// Cubic smoothing spline with a residual budget, and monotone regression.
//
// The mHi-C prior (hicAllocateMultimappers) is the Fit-Hi-C null model: a cubic
// smoothing spline through the binned contact probabilities by genomic distance,
// followed by a non-increasing isotonic regression. The spline is the one of
// Dierckx, "Curve and surface fitting with splines" (1993), section 5.2: knots
// are added one data point at a time until the least-squares spline has a
// residual sum of squares below s, then the smoothing parameter p of the
// penalised spline is found by rational interpolation so that the residual
// equals s. The implementation here is written from that algorithm in C++; it
// uses no code of SciPy or FITPACK.
//
// Differences to a general spline library are on purpose: unit weights, degree 3,
// the data range as the spline range, and the tolerance 0.001 and 20 iterations
// of the reference implementation, so that the knots and the coefficients are the
// ones the published method obtains.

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
