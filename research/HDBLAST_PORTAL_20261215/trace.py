"""Bounds for a gapped Yukawa field and reversible two-body decays.

Use --write to regenerate trace.csv. Supply --source for a separate checkout
of the earlier crossing data. The default is the sibling research directory.
"""
import argparse
import csv
from itertools import product
from math import e, exp, fsum, isclose, log, pi, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "HDBLAST_CROSSING_20261215"
KEYS = ("case", "stretch", "drag", "q0")
COUNTS = (36, 64, 200)
N = 160
G = 5.1e-7
H = sqrt(8 * pi * G / N)
MU = .01
DEGREES = 106.75
EPS = .002
BNU = (4 / 7) * 10.75 * (10.75 / DEGREES)**(1 / 3)
ZETA2 = pi**2 / 6
# Includes all four particle, antiparticle and spin states.
LAMBDA = (15 * 4 * N / (pi**4 * DEGREES)) * (9 * ZETA2 / (2 * e))


def require(ok, what):
    if not ok:
        raise ValueError(what)


def polynomial():
    """Exact integer interpolation test with the additional gas trace D."""
    # Coordinates S, U, y, F and D. The individual degrees in both
    # expressions are at most 4, 3, 3, 1 and 1 respectively.
    count = 0
    for s, u, y, f, defect in product(range(-2, 3), range(-1, 3), range(-1, 3),
                                      (0, 1), (0, 1)):
        du = -s - 3*y*u - f
        dy2 = 4*s*s - 2*u*u + 2*s*f + defect - 4*y*y
        j2 = 2*y*y + 4*y*s*u + 2*(y*y + u*u)*s*s - s**4
        dsj2 = 4*y*u + 4*(y*y + u*u)*s - 4*s**3
        duj2 = 4*y*s + 4*u*s*s
        dyj = 2*y + 2*s*u + 2*y*s*s
        direct = 4*y*j2 + u*dsj2 + du*duj2 + dy2*dyj
        rhs = 4*y*s*s*(1 + s*s - 2*u*u + s*f) + dyj*defect
        require(direct == rhs, "trace polynomial")
        count += 1
    print("Exact derivative comparison on", count, "integer tuples")


def read(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def key(row):
    return tuple(row[k] for k in KEYS)


def fit(limit):
    """Recover the exit amplitude in units of the scalar mass from cap.csv."""
    require(float(limit["start"]) == 0 and float(limit["end"]) == 1
            and int(limit["N_max"]) == N and float(limit["tolerance"]) == .01,
            "wrong static input")
    budget = float(limit["sum_h4_max"])
    amplitude2 = 4*pi*pi*.01 / (budget / (2*e))
    xi = MU**2 / (H**2 * amplitude2)
    offset = xi * log(xi)
    slope = (1 + xi) * log(1 + xi) - offset
    arg = exp(slope - 1) - xi
    gap = offset + slope*arg - (arg + xi)*log(arg + xi)
    err = N * H**4 * amplitude2 * gap / (8*pi*pi)
    require(0 < arg < 1 and 0 < gap <= 1/e and
            0 < err <= N * H**4 / budget * .01 < .01, "static comparison")
    return err


def response(terms, weights, rate):
    """Accumulate the Gronwall bound in both directions."""
    # weights[j] already bounds the integral from crossing j to the end.
    direct = fsum(term * exp(rate*w) for term, w in zip(terms, weights, strict=True))
    other = 0.
    for term, left, right in zip(terms, weights, weights[1:] + [0.], strict=True):
        require(left > right >= 0, "weight ordering")
        other = (other + term) * exp(rate * (left - right))
    require(isclose(direct, other, rel_tol=2e-13), "response")
    return direct


def calculate(row, force):
    u, y, w, mass = (float(row[k]) for k in ("U_star", "y_star", "hidden", "mass_GeV"))
    require(0 < y < 2/3 and u > 0 and w > 0 and mass > 0 and
            isclose(y*y, u*u + w, rel_tol=1e-10), "first zero")
    delta = BNU * w/u**2
    require(isclose(delta, float(row["delta_instant"]), rel_tol=1e-10), "first excess")
    beta = sqrt(6) * 2.435e18 * H / mass
    c = 1.5 * y
    alpha = 1.5 * EPS / (1 - c)
    nu = 1 - alpha
    p = (3 + alpha) / 2
    zmax = (1 + c) * w / (u*u + (1 + c)*w)
    gain = (3 - 1.5*EPS - zmax) / 2
    require(0 < nu < 1 and gain > 0, "bootstrap parameters")
    terms, starts = [], []
    tmin = tmax = extra = times = 0.

    def amin():
        return (1 + p*u*tmin/sqrt(1 + c))**(1/p)

    for j in range(1, max(COUNTS) + 1):
        Y = 1 / (1/y + gain*tmin)
        cj = 1.5 * Y
        K = (1 + cj) / (1 - cj)
        d = 1 if j == 1 else 2
        speed = u if j == 1 else Y
        terms.append(N * H**2 / pi**3 * d**1.5 * (1 + cj) *
                     sqrt(1.5*d/pi + beta*speed/(1 - cj)))
        starts.append((amin(), extra, times))
        tmin += pi / (1 + cj + EPS / (2*(1 - EPS)))
        arc = pi / (1 - cj)
        tmax += arc
        extra += arc * Y * (K**1.5 - 1)
        times += arc * K
        if j not in COUNTS:
            continue
        A = (1 + 1.5*sqrt(u*u/(1 - c) + w)*tmax)**(2/3)
        gap_test = A**(2*alpha)
        require(1 < amin() < A and gap_test < 3, "gap envelope")
        weights = [LAMBDA * (beta*(log(A/a0) + extra - e0) +
                             MU * A**alpha * (times - t0)) for a0, e0, t0 in starts]
        limits = [response(terms, weights, rate) for rate in (0, 1e-10, 1e-8, 1e-6, 1e-4)]
        require(0 < min(limits) and sorted(limits) == limits and max(limits) < EPS,
                "bootstrap")
        lo = delta * (1 - c) / A
        hi = delta * (1 + c) / amin()**nu
        ybound = sqrt(w * (1 + BNU/lo)) / amin()**2
        any_time = hi * (1 + ybound + ybound**2)
        require(0 < lo < hi < any_time < .1 and 0 < ybound < y, "dilution")
        yield dict(zip(KEYS, key(row))) | dict(
            passages=j, beta=beta, force_error=force, a_min=amin(), a_max=A,
            gap_test=gap_test, exponent_max=weights[0]*1e-4, no_inverse=limits[0],
            rate_1em10=limits[1], rate_1em8=limits[2], rate_1em6=limits[3], rate_1em4=limits[4],
            y_max=ybound, flash_min=lo, flash_max=hi, flash_later=any_time)


def main(source, write):
    polynomial()
    stars = [r for r in read(source / "crossings.csv") if float(r["drag"]) == .3]
    fits = {key(r): fit(r) for r in read(source / "cap.csv")
            if float(r["drag"]) == .3 and float(r["start"]) == 0}
    require(len(stars) == len(set(map(key, stars))) == len(fits) == 40, "inputs")
    out = [entry for row in stars for entry in calculate(row, fits[key(row)])]
    require(len(out) == 120, "bounds")
    for n, ppm in zip(COUNTS, (379, 535, 1060), strict=True):
        group = [r for r in out if r["passages"] == n]
        maximum = {k: max(r[k] for r in group) for k in list(out[0])[5:]}
        print("Passages", n, "column maxima", maximum)
        require(len(group) == 40 and maximum["rate_1em4"] <= ppm * 1e-6, "group bound")
        if n <= 64:
            require(3*maximum["rate_1em4"] < EPS, "threefold envelope")
        if n == 36:
            require(maximum["flash_later"] < .099253, "zero 37")
        if n == 64:
            require(maximum["flash_later"] < .067788, "zero 65")
    csv_path = HERE / "trace.csv"
    if write:
        with csv_path.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(out[0]), lineterminator="\n")
            writer.writeheader()
            for row in out:
                writer.writerow({k: v if isinstance(v, str) else format(v, ".14g")
                                 for k, v in row.items()})
    for expected, saved in zip(out, read(csv_path), strict=True):
        require(list(saved) == list(expected), "columns")
        for k, v in expected.items():
            require(saved[k] == v if isinstance(v, str)
                    else isclose(float(saved[k]), v, rel_tol=1e-11), ("trace.csv", k))
    print("Verified", len(out), "trace and inverse bounds")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=SOURCE)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    main(args.source, args.write)
