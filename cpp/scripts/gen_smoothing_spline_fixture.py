#!/usr/bin/env python
"""Writes cpp/tests/fixtures/sv_multimap/spline_oracle.tsv, the oracle of
hicx::math::fit_smoothing_spline (hicAllocateMultimappers, step 5 of mHi-C).

mHi-C fits scipy.interpolate.UnivariateSpline(x, y, k=3, s=min(y)**2). The
fixture holds the data, the budget s, the code ier of FITPACK, the knots and
the values of the spline at x for a set of generated cases (decaying contact
curves with noise, the polynomial case, interpolation, a budget that cannot be
reached). Numbers are written with 17 significant digits, so that they are the
doubles SciPy computed. The C++ fit has to give the same knots and the same
values bit for bit.

    ~/miniconda3/envs/comp_mhic/bin/python cpp/scripts/gen_smoothing_spline_fixture.py

Reference: SciPy 1.11.4 (first line of the file). Records, tab separated:
  case <name> <s> <m> <ier>
  x <m values>
  y <m values>
  knots <n values>
  fit <m values>
"""
import os
import sys

import numpy as np
import scipy
from scipy.interpolate import UnivariateSpline


def decaying(rng, m, noise, scale=1e5):
    x = np.cumsum(rng.uniform(0.5, 3, m)) * scale
    y = (x / x.mean() + 0.3) ** -rng.uniform(0.6, 1.4) * np.exp(rng.normal(0, noise, m)) * 1e-6
    return x, y


def main():
    rng = np.random.default_rng(20261124)
    cases = []
    for name, m, noise in [("hic_20", 20, 0.2), ("hic_33", 33, 0.15), ("hic_60", 60, 0.1),
                           ("hic_150", 150, 0.05), ("hic_9", 9, 0.3), ("hic_5", 5, 0.2)]:
        x, y = decaying(rng, m, noise)
        cases.append((name, x, y, float(y.min() ** 2)))
    for name, m in [("hic_noisy_100", 100), ("hic_noisy_200", 200)]:
        x, y = decaying(rng, m, 0.4)
        cases.append((name, x, y, float(y.min() ** 2)))
    x, y = decaying(rng, 40, 0.1)
    cases.append(("polynomial", x, y, 1.0))
    x, y = decaying(rng, 25, 0.2)
    cases.append(("interpolation", x, y, 0.0))
    x, y = decaying(rng, 25, 0.2)
    y[7] = 0.0
    cases.append(("zero_value_min", x, y, float(y.min() ** 2)))
    x = np.arange(1.0, 61.0)
    y = np.sin(x / 9.0) + rng.normal(0, 0.05, 60)
    cases.append(("sine", x, y, 0.15))
    x, y = decaying(rng, 80, 0.3)
    cases.append(("tiny_budget", x, y, float(y.min() ** 2) * 1e-8))
    out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "tests", "fixtures", "sv_multimap",
                       "spline_oracle.tsv")
    with open(out, "w") as f:
        f.write("version\tscipy %s\n" % scipy.__version__)
        for name, x, y, s in cases:
            sp = UnivariateSpline(x, y, k=3, s=s)
            ier = sp._data[-1]
            f.write("case\t%s\t%.17g\t%d\t%d\n" % (name, s, len(x), ier))
            f.write("x\t" + "\t".join("%.17g" % v for v in x) + "\n")
            f.write("y\t" + "\t".join("%.17g" % v for v in y) + "\n")
            f.write("knots\t" + "\t".join("%.17g" % v for v in sp._eval_args[0]) + "\n")
            f.write("fit\t" + "\t".join("%.17g" % v for v in sp(x)) + "\n")
    print("wrote", os.path.normpath(out), "(%d cases)" % len(cases), file=sys.stderr)


if __name__ == "__main__":
    main()
