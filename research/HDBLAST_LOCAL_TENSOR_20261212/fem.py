"""Continuous linear finite elements for the j=2 axial Dirichlet problem."""
import argparse
import json
from math import pi
from pathlib import Path

import numpy as np
from scipy.linalg import eigvalsh, solveh_banded


def axial(intervals, radius=0.00146, quadrature=4):
    """Solve the weak problem independently of any analytic Green formula."""
    if intervals < 2 or quadrature < 1 or not 0 < radius < pi:
        raise ValueError("Use two or more intervals, positive quadrature and 0 < radius < pi")
    # Global modes sin(r)^3 C^3_{n-3}(cos r) are normalized in L2([0,pi]).
    n = np.arange(1001, 1050, dtype=float)
    norm2 = (pi / 128) * (n**2 - 1) * (n**2 - 4)
    alpha = np.sqrt((n**2 - 1) / norm2)
    # The two rows contain the upper off-diagonal and diagonal of the
    # stiffness matrix restricted to interior nodes. Add gradients exactly.
    h = radius / intervals
    nodes = np.arange(intervals)
    ku = np.zeros((2, intervals - 1))
    ku[1] = 2 / h
    ku[0, 1:] = -1 / h
    source = np.zeros((intervals - 1, len(n)))
    z, w = np.polynomial.legendre.leggauss(quadrature)
    for t, weight in zip((1 + z) / 2, w * h / 2):
        # Neither the potential nor the weak loads sample the singular end.
        r = h * (nodes + t)
        v = weight * (6 / np.sin(r)**2 - 1)
        ku[1] += (1 - t)**2 * v[1:] + t**2 * v[:-1]
        ku[0, 1:] += (1 - t) * t * v[1:-1]
        # Build all 49 loads using a three-term recurrence in the degree k.
        x = np.cos(r)
        a, b = np.ones_like(x), 6 * x
        scale = weight * np.sin(r)**3
        for k in range(2, int(n[-1]) - 2):
            a, b = b, (2 * (k + 2) * x * b - (k + 4) * a) / k
            if k >= n[0] - 3:
                j = k + 3 - int(n[0])
                values = scale * alpha[j] * b
                source[:, j] += (1 - t) * values[1:] + t * values[:-1]
    solution = solveh_banded(ku, source)
    gram = source.T @ solution
    top = eigvalsh(gram)
    residual = np.max(abs(gram - gram.T))
    return dict(intervals=intervals, nodes_per_element=quadrature, largest=float(top[-1]),
                second=float(top[-2]), trace=float(np.trace(gram)), asymmetry=float(residual))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--intervals", nargs="+", type=int,
                        default=[500, 1000, 2000, 4000, 8000, 16000])
    parser.add_argument("--quadrature", type=int, default=4)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    results = [axial(m, quadrature=args.quadrature) for m in args.intervals]
    report = json.dumps(results, indent=2, allow_nan=False) + "\n"
    if args.output:
        args.output.write_text(report, encoding="utf-8")
    else:
        print(report, end="")
