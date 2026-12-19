"""Recompute the table, sensitivity tests and two-sided equation residuals."""
from pathlib import Path
import runpy

import numpy as np


def sibling(name):
    return runpy.run_path(str(Path(__file__).with_name(name)))


if not __debug__:
    raise SystemExit("Run without -O")
model = sibling("evolve.py")
solve, T = model["solve"], model["T6"]
checks = sibling("check.py")
weyl = sibling("curvature.py")["solve"]
checks["controls"]()


def front(data, side):
    D = data["D"]
    R = data["R"][0]
    b = np.sqrt(1+1.8**2-8/1.8**2) if side == 1 else -np.hypot(1., 1.8)
    x = (R-1.8)/b

    def du(field):
        y = data[field]
        return (D@y+data["H"]*(y@D.T)/(2*data["J"]))[0]

    err = np.max(abs(np.array([data["h"][0], data["w"][0], data["psi"][0],
                               du("h"), du("psi")-b*data["m"][0]/(2*R),
                               data["m"][0]-(-3 if side == 1 else 1)*x])))
    print("Front", side, "maximum mismatch %.3g" % err)
    assert err < 2e-9


for n in (13, 19, 25, 35):
    result, grids = solve(n)
    for sign, grid in zip((1, -1), grids):
        errors = checks["norms"](grid)
        print(n, sign, "peak background/linear residuals", *errors.max(axis=1))
        assert errors.max() < 1e-6
        front(grid, sign)
    for field in ("mismatch", "core_error"):
        assert max(abs(result[field])) < 1e-8

for ell in (2, 3, 4):
    for rate in (1, 3):
        r, _ = solve(25, ell, rate)
        b = weyl(21, ell, rate)
        largest = max(max(abs(np.polynomial.chebyshev.Chebyshev.fit(
            r["t"], r[k], 24)(b["t"])-b[k])) for k in b)
        assert largest < 3e-9
        print("degree", ell, "rate", rate, "max difference", largest)
        cols = "X K Z E M P Wgap Wcore".split()
        print(*["%s=%+.12g" % (k, r[k][-1]) for k in cols])
        fit = np.polynomial.chebyshev.Chebyshev.fit(r["t"], r["Wgap"], 24)
        # Ignore the ill-conditioned cubic zero at the launch itself.
        for z in fit.roots():
            if abs(z.imag) < 1e-10 and .002 < z.real < T:
                root = z.real
                left, right = (solve(19, ell, rate, root+d)[0]["Wgap"][-1]
                               for d in (-1e-6, 1e-6))
                print("post-launch zero %.9f, flanking values" % root, left, right)
                assert left*right < 0

r, _ = solve()
r0, _ = solve(frozen=True)
for key in ("X", "K"):
    print(key, "frozen", r0[key][-1], "relative change in magnitude (%)",
          100*(abs(r[key][-1]/r0[key][-1])-1))
assert abs(r0["X"][-1]+.08490261) < 1e-8

for rate in (1.85, 1.86):
    w = solve(25, 4, rate)[0]["Wgap"][-1]
    alt = weyl(21, 4, rate)["Wgap"][-1]
    print("degree 4, rate", rate, "gap tide", w, alt)
    assert abs(w-alt) < 1e-10 and w*(1.855-rate) > 0
