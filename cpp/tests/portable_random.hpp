// Random draws that are the same with every C++ standard library.
//
// std::mt19937_64 itself is fully specified, but std::normal_distribution and
// std::poisson_distribution are not: libstdc++ (Linux) and libc++ (macOS) turn
// the same engine output into different numbers. Synthetic test data drawn with
// them therefore differed between the platforms, and so did the calls of the
// tools on that data. These draws use only the engine output and the C math
// library.

#ifndef HICX_TESTS_PORTABLE_RANDOM_HPP
#define HICX_TESTS_PORTABLE_RANDOM_HPP

#include <cmath>
#include <cstdint>
#include <random>

namespace hicx_test {

// uniform on [0, 1) from the upper 53 bits of one engine output
inline double uniform01(std::mt19937_64& rng) {
    return static_cast<double>(rng() >> 11) * 0x1.0p-53;
}

// normal(mean, sd) by the Box-Muller transform, one pair of uniforms per draw
inline double normal(std::mt19937_64& rng, double mean, double sd) {
    double u1 = uniform01(rng);
    while (u1 <= 0.0) {
        u1 = uniform01(rng);
    }
    const double u2 = uniform01(rng);
    return mean + sd * std::sqrt(-2.0 * std::log(u1)) * std::cos(6.283185307179586 * u2);
}

// Poisson(lambda): multiplication of uniforms below 10 (Knuth), above it the
// transformed rejection with squeeze of Hoermann (1993), the method of numpy.
inline std::int64_t poisson(std::mt19937_64& rng, double lambda) {
    if (!(lambda > 0.0)) {
        return 0;
    }
    if (lambda < 10.0) {
        const double limit = std::exp(-lambda);
        double product = uniform01(rng);
        std::int64_t k = 0;
        while (product > limit) {
            ++k;
            product *= uniform01(rng);
        }
        return k;
    }
    const double slam = std::sqrt(lambda);
    const double loglam = std::log(lambda);
    const double b = 0.931 + 2.53 * slam;
    const double a = -0.059 + 0.02483 * b;
    const double invalpha = 1.1239 + 1.1328 / (b - 3.4);
    const double vr = 0.9277 - 3.6224 / (b - 2.0);
    for (;;) {
        const double u = uniform01(rng) - 0.5;
        const double v = uniform01(rng);
        const double us = 0.5 - std::fabs(u);
        const double k = std::floor((2.0 * a / us + b) * u + lambda + 0.43);
        if (us >= 0.07 && v <= vr) {
            return static_cast<std::int64_t>(k);
        }
        if (k < 0.0 || (us < 0.013 && v > us)) {
            continue;
        }
        if (std::log(v) + std::log(invalpha) - std::log(a / (us * us) + b) <=
            -lambda + k * loglam - std::lgamma(k + 1.0)) {
            return static_cast<std::int64_t>(k);
        }
    }
}

}  // namespace hicx_test

#endif  // HICX_TESTS_PORTABLE_RANDOM_HPP
