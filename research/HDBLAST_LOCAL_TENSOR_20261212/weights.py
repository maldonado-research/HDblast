"""Shell powers for a compact axial TT field on the unit three-sphere."""
from __future__ import annotations

import argparse
from fractions import Fraction
import json
from math import pi, sqrt
from pathlib import Path

import numpy as np
from scipy.special import roots_legendre


def scaled_weight(ell):
    """225 pi times the multiplier of the squared radial integral."""
    return (ell - 1) * ell**2 * (ell + 1)**2 * (ell + 2)**2 * (ell + 3)


def bounds(a):
    """Analytic bounds from smooth.md, with rational checks for the headline values."""
    a = Fraction(str(a))
    fine = range(1000, 1049)
    assert 0 < a <= Fraction(146, 100000)

    def lower(ell):
        return 1 - (ell - 2) * (ell + 4) * a*a / 14

    assert lower(1048) > 0
    b = scaled_weight(2) + scaled_weight(256)
    f = sum(scaled_weight(ell) * lower(ell)**2 for ell in fine)
    r2 = b / f
    # 3.14159 is a rational lower bound on pi.
    share = (2 * a**9 * sum(scaled_weight(ell) for ell in fine)
             / (441 * (1 - a*a/6)**6 * 225 * Fraction("3.14159")))
    assert r2 < Fraction("0.000671")**2
    assert share < Fraction("0.000012")
    return {"broad_to_fine_upper_nonnegative_profile": sqrt(float(r2)),
            "fine_fraction_upper_any_profile": float(share)}


def _spectrum(a, n, L):
    """Return squared coefficients normalized by the full spatial norm squared."""
    if not (0 < a <= 0.00146 and n >= 2 and L >= 2):
        raise ValueError("Use 0 < a <= 0.00146, n >= 2, L >= 2")
    v, w = roots_legendre(n)
    t = (1 + v) / 2
    w *= a / 2
    chi = a*t
    s = np.sin(chi)
    h = 1 / (1 - t*t)
    f = s*s * np.exp(1 - h)
    fp = f * (2 / np.tan(chi) - 2 * t * h*h / a)
    norm2 = w @ (2*f*f + 0.5*(s*fp + 2*np.cos(chi)*f)**2)
    norm2_alt = w @ (3*f*f + 0.5*(s*fp)**2)
    integrand = w * s**4 * f
    poly = np.ones_like(s)
    diff = np.zeros_like(s)
    u = 4 * np.sin(chi/2)**2
    c2 = np.zeros(L + 1)
    for ell in range(2, L + 1):
        c2[ell] = scaled_weight(ell) * (integrand @ poly)**2 / (225*pi*norm2)
        # Update the difference first to avoid cancellation close to cos(chi) = 1.
        diff = ((ell - 2)*diff - (ell + 1)*u*poly) / (ell + 4)
        poly += diff
    return c2, float(norm2), float(norm2_alt)


def weights(a, n=128, L=1048):
    """Array of squared coefficients indexed by ell=0,...,L, with zeros at 0 and 1.

    Summing the array retains the fraction of the FULL squared norm through L.
    """
    return _spectrum(a, n, L)[0]


def example(a, n, L):
    c2, norm2, alt = _spectrum(a, n, L)
    fine = float(c2[1000:1049].sum())
    broad = float(c2[2] + c2[256])
    assert fine > 0 and broad > 0 and c2.sum() <= 1 + 1e-10
    assert abs(alt/norm2 - 1) < 1e-10
    return {
        "nodes": n,
        "norm_squared": norm2,
        "relative_norm_identity_error": abs(alt/norm2 - 1),
        "broad_to_fine": sqrt(broad/fine),
        "fine_fraction": fine,
        "broad_fraction": broad,
        "peak_order_through_cutoff": int(c2.argmax()),
        "cumulative_fraction": {str(k): float(c2[:k + 1].sum()) for k in
                                sorted({999, 1048, 2048, 4096, 8192, 16384, 32768, L}) if k <= L},
        "fraction_above_cutoff": float(1 - c2.sum()),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cutoff", type=int, default=65536)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if args.cutoff < 1048:
        parser.error("cutoff must include the complete 1000–1048 band")
    data = {"cutoff": args.cutoff, "caps": []}
    for a in (0.001, 0.00146):
        rows = [example(a, n, args.cutoff) for n in (96, 192)]
        for key in ("norm_squared", "fine_fraction", "broad_fraction", "broad_to_fine"):
            assert abs(rows[0][key]/rows[1][key] - 1) < 1e-10
        data["caps"].append({"radius": a, "bounds": bounds(a), "quadrature": rows})
    result = json.dumps(data, indent=2, allow_nan=False) + "\n"
    if args.output:
        args.output.write_text(result, encoding="utf-8")
    else:
        print(result, end="")


if __name__ == "__main__":
    main()
