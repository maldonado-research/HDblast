"""Check design.csv without the scattering solver or a binomial CDF library.

For each count k, set the mass at the binomial mode to one. Generate the
masses on either side by recurrence, then normalize. Stop 13 standard
deviations plus 70 counts away. Beyond each last retained mass the successive
ratios can only decrease, giving a geometric bound on the omitted mass in
exact arithmetic. This check uses floating point and supplies no roundoff
certificate. It checks the nominal minimum for the printed probabilities.
"""
import argparse
import csv
from decimal import Decimal, localcontext, ROUND_CEILING
from pathlib import Path

import numpy as np


def cdf_below(n, p, k):
    """Return P(X < k) and an estimate of the truncation bound."""
    x = np.longdouble(p)
    y = 1 - x
    mode = int(np.floor((n + 1)*x))
    radius = int(np.ceil(13*np.sqrt(n*x*y))) + 70
    lo, hi = max(0, mode - radius), min(n, mode + radius)
    left = np.arange(mode, lo, -1, dtype=np.longdouble)
    right = np.arange(mode, hi, dtype=np.longdouble)
    lower = np.cumprod((left*y)/((n-left+1)*x))[::-1]
    upper = np.cumprod(((n-right)*x)/((right+1)*y))
    prob = np.r_[lower, np.longdouble(1), upper]
    cutoff = min(len(prob), max(0, k-lo))
    a = lo*y/((n-lo+1)*x)
    b = (n-hi)*x/((hi+1)*y)
    assert 0 <= a < 1 and 0 <= b < 1
    omitted = prob[0]*a/(1-a) + prob[-1]*b/(1-b)
    total = prob.sum()
    return prob[:cutoff].sum()/total, omitted/total


def error(n, p, q):
    """Equal-prior binary decision error from the printed probabilities."""
    with localcontext() as ctx:
        ctx.prec = 45
        low, high = sorted((Decimal(p), Decimal(q)))
        slope = (high/low).ln()
        c = ((1-low)/(1-high)).ln()
        k = int((n*c/(c+slope)).to_integral_value(rounding=ROUND_CEILING))
    l, dl = cdf_below(n, str(low), k)
    h, dh = cdf_below(n, str(high), k)
    return float((1-l+h)/2), float((dl+dh)/2)


def verify(path):
    peak = omitted = 0.
    finite = censored = 0
    with path.open(encoding="utf-8") as f:
        for row in csv.DictReader(f):
            p, q, n = row["plus"], row["minus"], int(row["n"])
            if n == -1:
                value, tail = error(10**9, p, q)
                assert value > .05
                omitted = max(omitted, tail)
                censored += 1
                continue
            u, du = error(n, p, q)
            v, dv = error(n-1, p, q)
            assert u <= .05 < v, (row["test"], row["width"], n, u, v)
            peak = max(peak, abs(u-float(row["err"])), abs(v-float(row["prev"])))
            omitted = max(omitted, du, dv)
            finite += 1
    assert (finite, censored) == (25, 3)
    assert peak < 1.e-11 and omitted < 1.e-28
    print(f"Verified {finite} finite minima and {censored} cases above one billion")
    print(f"Maximum absolute error difference {peak:.5g}")
    print(f"Largest estimated truncation bound {omitted:.5g}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", nargs="?", type=Path,
                        default=Path(__file__).resolve().with_name("design.csv"))
    verify(parser.parse_args().csv)
