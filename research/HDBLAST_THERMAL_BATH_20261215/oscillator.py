"""Check an oscillator replacement on archived HDblast target histories."""
import csv
from fractions import Fraction as Q
from hashlib import sha256
from math import factorial, sqrt
from pathlib import Path

INPUTS = {
    "match": "39ae8f0c4ed99f9894137c3fa49fe19e525bc69b218ddde158baac51e2308626",
    "retimed": "0c02af56d0a2db2cad7bcbe401a77a2a14abb69d942cf5fcf582fa59a5eb6b39",
}


def window_bound():
    """Exact rational margins in the two-window argument in oscillator.md."""
    m, g = Q(".03"), Q(".30")
    lo, hi = Q(".09"), Q(".16")
    # z^2, u/m, w, acceleration and log(c^4 u) growth on the first 20 e-folds.
    assert Q(".144")**2 - Q(2, 3)*m*m*20 > lo**2
    assert lo > (3*hi + g)/9
    assert g*(m/3)**2 < 4*lo*Q("1e-4")
    assert lo**2 > 2*((m/3)**2 + Q("1e-4"))
    assert 4*lo-g > 0
    # e > 2 and exp(1.1) > 3 by positive Taylor terms.
    assert sum(Q("1.1")**k/factorial(k) for k in range(6)) > 3
    vmin, vmax = 40-Q("1.1"), 40+Q("1.1")
    r = (hi/lo)/2**40
    s = (hi/lo)**2/2**30
    static = (vmin-r*vmax)/(vmin+2+r*(vmax+2))
    rapid = (1-s)/(1+s)
    assert min(static, rapid) > Q(".951")
    return min(static, rapid)


def run(previous_dir):
    """Use the published decimal states without recomputing the early launch."""
    if not __debug__:
        raise SystemExit("Enable assertions")
    limit = window_bound()
    rows = []
    for source, digest in INPUTS.items():
        path = Path(previous_dir)/(source+".csv")
        assert sha256(path.read_bytes()).hexdigest() == digest
        with path.open() as stream:
            states = list(csv.DictReader(stream))
        for row in states:
            m, g, p, u, w, a = (Q(row[k]) for k in ("m","g","p","u","fluid","a"))
            n, stretch = int(row["n"]), int(row.get("stretch", 1))
            assert 0 < m <= Q(".03") and 0 < g <= Q(".3")
            assert m/9 < u < m/3 and 0 < w < Q("1e-4")
            # Enclose z and the positive post-match GR rate using rational numbers.
            offset = m*(p-Q(".0012")*stretch-Q(".000015"))
            zlo, zhi = Q(".15949")-offset, Q(".15950")-offset
            assert Q(".15949")**2 < Q(".02544") < Q(".15950")**2
            assert offset > 0 and zlo > Q(".144")
            assert zhi**2 + u*u + 2*w < Q(".16")**2

            c = a/Q("4.7")
            # Inclusive upper bound 101 on the example spectrum's total weight.
            # Here the oscillator coupling satisfies A^2 = g.
            b = g*u*u*c**4/(2*w)
            force2 = 101/b
            if n == 6:
                assert b > Q("7.85e9") and force2 < Q(".000114")**2
            else:
                assert n == 7 and b > Q("4.23e11") and force2 < Q(".00001546")**2
            # At one instant a single mode aligned with the force saturates
            # the bound. The required Y would cost b/101 times the budget.
            y2 = 2*w*c**4
            assert g*101*y2/c**8 == (g*u)**2*force2
            rows.append(dict(source=source, case=row["case"], stretch=stretch,
                             m=float(m), g=float(g), n=n, c=float(c),
                             u=float(u), w=float(w), B_min=float(b),
                             force_fraction_cap=sqrt(float(force2)),
                             required_energy_ratio=float(b/101),
                             peak_error_floor=float(limit)))
    assert len(rows) == 32 and sum(r["n"] == 7 for r in rows) == 16
    return rows


if __name__ == "__main__":
    import sys
    previous = (Path(sys.argv[1]) if len(sys.argv) > 1 else
                Path(__file__).resolve().parent.parent/"HDBLAST_SCALAR_POWER_20261214")
    for state in run(previous):
        print(state)
