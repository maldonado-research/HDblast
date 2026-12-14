"""Rational upper bounds for stress and the retarded tensor field on a moving shell."""
from fractions import Fraction as F
from functools import lru_cache
from importlib.util import module_from_spec, spec_from_file_location
from math import comb, factorial
from pathlib import Path


PRIOR = Path(__file__).resolve().parent.parent / "HDBLAST_FRONT_DETECTION_20261214"


def load(name):
    spec = spec_from_file_location(name, PRIOR / (name + ".py"))
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


design = load("design")
envelope = load("envelope")
RHO = design.RHO
A_MIN, A_MAX = F("4.56"), F("4.65")
PI_LO = F("3.14159")
LIMITS = (3_073, 24_577, 27_000_000_000, 27_000_000_000_000_000)


@lru_cache(None)
def spatial(p, k):
    """Divide the exact spatial norm by (2 pi / 5) N_p^2."""
    c = sum(a * design.norm2(p, k - i) for i, a in enumerate((1, -6, 9, -4)))
    assert c > 0
    return c


@lru_cache(None)
def time_peak(r):
    """Bound max W(tau) tau^r / r! by monotonicity on 256 taper panels."""
    half = F(".012")
    def taper(u):
        return (1-u)**6 * sum(comb(5+j, 5) * u**j for j in range(6))
    knots = [F(i, 256) for i in range(257)]
    assert taper(knots[0]) == 1 and taper(knots[-1]) == 0
    peak = max(taper(l) * (half * (1+h))**r for l, h in zip(knots, knots[1:]))
    return peak / factorial(r)


@lru_cache(None)
def bessel_factor(s, N):
    """DLMF 10.49.17–18. Upper envelope for z^2 j_s(z)^2 at z >= N rho."""
    return sum(F(comb(2*b, b)*factorial(s+b), 4**b*factorial(s-b)) / (N*RHO)**(2*b)
               for b in range(s+1))


def moment(p, k, N, j):
    """Bound sum_{n>=N} n^j Phi_{p,k,n} / Phi_{p,k}."""
    alpha = 2*p - 2*k + 1 - j
    assert N >= 3073 and alpha > 0
    coefficient = 2 * (2**p * factorial(p))**2 * RHO**(2-2*p)
    return coefficient * bessel_factor(p+1, N) / (PI_LO * spatial(p, k) * alpha * (N-1)**alpha)


def response(p, k, m, N):
    r = m + k - 3
    correction = 1 + F(2*k+1, 4) * F(".03") * F(".024")
    gain = 9 * correction**2 * time_peak(r)**2 / A_MIN**(2*k+4)
    gain *= A_MAX**(3+2*k) / (2 * PI_LO**2 * design.time2(r))
    return {
        "stress_upper": moment(p, k, N, 0),
        "H2_upper": 25 * gain * moment(p, k, N, -2),
        "gradient_upper": 25 * gain * moment(p, k, N, 0),
        "velocity_upper": F(25, 16) * gain * moment(p, k, N, 1),
    }


def check_constants():
    # Deliberately loose high-n constants in tails.md.
    n = LIMITS[0]
    assert RHO == F(2, 235) and n >= 3073
    assert F(".96") * n*n > 501**2
    assert 1 - F("7.5")/501 > F(".985")
    assert 10 * F("1.16")/F(".985") < 12
    flux = 10 + (F("7.5")+F(".13"))*25/(2*n)
    flux += F(".12") * (F(".6")+F(256,501)) * 12
    assert flux < 12
    assert 256 + F("1.001")*n*n < F("1.002")*n*n
    assert F(".12") * F("1.002") * 48 / 4 < F("1.21")**2
    assert 1 + (F("7.5") + F("1.5") * A_MAX * F(".03"))*5/n < F(".04")*55
    assert n > 55**2


def run():
    check_constants()
    rows = []
    for p, m in ((12, 6), (6, 2)):
        last = {}
        for N in LIMITS:
            parts = [response(p, k, m, N) for k in (3, 4)]
            row = dict(p=p, m=m, n_min=N)
            for key in parts[0]:
                upper = max(part[key] for part in parts)
                assert upper > 0 and (key not in last or upper < last[key])
                last[key] = upper
                row[key] = envelope.decimal_upper(upper)
                assert F(row[key]) >= upper
            rows.append(row)
    return rows


if __name__ == "__main__":
    import csv
    import sys
    records = run()
    writer = csv.DictWriter(sys.stdout, fieldnames=list(records[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(records)
