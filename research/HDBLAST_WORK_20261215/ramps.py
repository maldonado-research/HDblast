"""Reproduce fixed-duration switching moments per parent divided by eta."""

import argparse
import csv
from functools import lru_cache
from math import expm1, isclose, log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.special import roots_legendre


HERE = Path(__file__).resolve().parent
OUTPUT = HERE / "ramps.csv"
FIELDS = (
    "T alpha tau N E R Delta ratio scaled_Delta slope_N coeff_Delta "
    "slope_Delta refinement"
).split()
G, QI, MU = 5.1e-7, 20., .01
KAPPA = sqrt(1 - 4 * MU * MU)


def horizons(source):
    with (source / "HDBLAST_PLASMA_20261215" / "duration.csv").open() as f:
        rows = list(csv.DictReader(f))
    if [float(r["eta"]) for r in rows] != [1e-10, 1e-8, 1e-6, 1e-4]:
        raise ValueError("Unexpected calibration rows in duration.csv")
    return [float(r["horizon"]) for r in rows]


@lru_cache(None)
def grid(n):
    u, w = roots_legendre(n)
    return (u + 1) / 2, w / 2


def panels(width):
    """Include both ramp joins, grading the interior near short ramps."""
    if width >= 1:
        return np.array([0., 1.])
    edges = [0., min(width, 1 - width)]
    while edges[-1] < .25:
        edges.append(min(.5, edges[-1] * 3))
    if edges[-1] < .5:
        edges.append(.5)
    return np.array(edges + [1 - x for x in edges[-2::-1]])


def profile(n, cuts, P, U, span, L, width):
    """Return nodes, weights, hV and -i d(hV)/dr in r=t/L coordinates."""
    x, w = grid(n)
    w = (w * 6 * x * (1 - x) * np.diff(cuts)[:, None]).ravel()
    r = (cuts[:-1, None] + np.diff(cuts)[:, None] * x**2 * (3 - 2*x)).ravel()

    def gate(y):
        z = np.minimum(y/width, 1.)
        return z*z*(3 - 2*z), 6*z*(1 - z)/width

    on, op = gate(r)
    off, xp = gate(1 - r)
    h = on * off
    hp = op * off - on * xp
    u = U - span
    m = MU * (u + span*r)**2
    om = np.hypot(P, m)
    gap = m*m/(om + P)
    b = np.stack((np.sqrt((om + P)/om), m/np.sqrt((om + P)*om)), axis=1)
    dm = 2 * MU * span * (u + span*r)
    bp = np.array([-1., 1.]) * (P*m*dm/(2 * om**3))[:, None]/b

    # Integrate the binomial expansion of the gap. Use log1p for young ages.
    phi = 0.
    c = P * L * u
    for j in range(1, 9):
        c *= (1.5 - j)/j * (MU*u*u/P)**2
        phi += c*np.expm1((4*j + 1)*np.log1p(span*r/u))/(span*(4*j + 1))
    wave = np.exp(1j*phi)[:, None]
    A = wave*b*h[:, None]
    D = (L*gap)[:, None]*A - 1j*wave*(bp*h[:, None] + b*hp[:, None])
    return r, w, A, D


def birth(T, age, alpha, n):
    """Single parent at fractional age L/Lmax=age, with tau/Lmax=alpha."""
    d = expm1(T/2)
    U = 1 + d
    span = age*d
    P = KAPPA/2 * (U - span)**2
    L = 2*span/(G*QI)
    width = alpha/age
    args = (panels(width), P, U, span, L, width)
    r, v, A, D = profile(n, *args)
    s, w, C, F = profile(n + 1, *args)

    # Distinct node orders avoid sampling the diagonal in the antisymmetrized PV.
    kernel = np.outer(v, w)/(4*pi*(r[:, None] - s))
    Y = kernel @ np.column_stack([C, F])
    q, z = Y[:, :2], Y[:, 2:]

    def J(a, b, x, y):
        local = .5*v @ (a.conj()*b).real
        return local - (a.conj()*y - x.conj()*b).imag.sum(axis=0)

    m0 = J(A, A, q, q)
    m1 = J(A, D, q, z)
    m2 = J(D, D, z, z)
    if min(m0) <= 0 or min(m1) <= 0 or min(m2) <= 0:
        raise ArithmeticError("Nonpositive spectral moment")
    count = .5*m1.sum() + P*L*m0[1]
    shifted = .5/L*m2.sum() + P*m1[1]
    gap = (MU*U*U)**2/(np.hypot(P, MU*U*U) + P)
    return np.array([count, P*count + shifted, (P + gap)*count, shifted - gap*count])


def population(T, alpha, n, m):
    """Average over fractional ages, splitting where ramps detach or meet."""
    d = expm1(T/2)
    U = 1 + d
    x, w = grid(m)
    cut = [0., min(1., alpha)]
    while cut[-1] < 1:
        cut.append(min(1., cut[-1]*2))
    total = np.zeros(4)
    norm = 0.
    for a, b in zip(cut, cut[1:]):
        for age, q in zip(a + (b - a)*x, w*(b - a)):
            weight = q*6*d*(U - d*age)**5/expm1(3*T)
            total += birth(T, age, alpha, n)*weight
            norm += weight
    np.testing.assert_allclose(norm, 1., atol=1e-12, rtol=0)
    return total


def log_coefficient(T):
    """Average the predicted logarithmic coefficient of Delta over births."""
    r, w = roots_legendre(48)
    d = expm1(T/2)
    U = 1 + d
    u = 1 + d*(r + 1)/2
    P = KAPPA/2*u**2
    O1 = np.hypot(P, MU*U**2)
    O0 = .5*u*u
    d0 = (MU*u*u)**2/(O0 + P)
    d1 = (MU*U*U)**2/(O1 + P)
    coeff = (2*d0 + P*(d0/O0 + d1/O1))/(2*pi)
    B = w*3*d*u**5/expm1(3*T)
    np.testing.assert_allclose(sum(B), 1., atol=1e-12, rtol=0)
    return B @ coeff


def calculate(times):
    ref = birth(times[0], 1., .2, 52)
    np.testing.assert_allclose(ref[[0, 3]], [6.973065631, 1.56497603118193e-5],
                               rtol=5e-10, atol=0)
    age = 1e-6
    young = birth(times[-1], age, 1., 30)
    L = 2*age*expm1(times[-1]/2)/(G*QI)
    np.testing.assert_allclose(young[[0, 3]]*[1., L]/age**8, [9/(16*pi), 27/35],
                               rtol=5e-5, atol=0)
    rows = []
    for T in times:
        Lmax = 2*expm1(T/2)/(G*QI)
        c = log_coefficient(T)
        prev = None
        for k in (0, 2, 4, 8, 12, 16):
            alpha = 2.**(-k)
            tau = Lmax * alpha
            coarse = population(T, alpha, 18, 12)
            fine = population(T, alpha, 26, 18)
            N, E, R, delta = fine
            err = max(abs(coarse/fine - 1))
            if not (abs(E - R - delta) < 1e-12*E and err < 2e-6):
                raise ArithmeticError(f"Balance or refinement failed at {T=}, {alpha=}")
            residual = delta - 1.2/tau
            ns = es = 0.
            if prev is not None:
                old, Nold, xold = prev
                step = (k - old)*log(2)
                ns = (N - Nold)*pi/step
                es = (residual - xold)/(step*c)
            prev = k, N, residual
            rows.append([T, alpha, tau, N, E, R, delta, E/R, delta*tau/1.2,
                         ns, c, es, err])
    return rows


def refine(rows):
    """Check the impact of increased quadrature order on the small excess slope."""
    largest, sensitivity = 0., 0.
    prev = None
    for row in rows:
        T, alpha, tau = row[:3]
        finer = population(T, alpha, 32, 24)
        largest = max(largest, max(abs(finer/row[3:7] - 1)))
        residual = finer[3] - 1.2/tau
        if alpha < 1.:
            old, xold = prev
            slope = (residual - xold)/(log(old/alpha)*row[10])
            sensitivity = max(sensitivity, abs(slope - row[11]))
        prev = alpha, residual
    if largest > 2e-8 or sensitivity > 2e-5:
        raise ArithmeticError("Additional refinement failed")
    print(f"Higher order relative change {largest:.4g}, "
          f"absolute excess slope change {sensitivity:.4g}")


def check(rows):
    with OUTPUT.open() as f:
        reader = csv.reader(f)
        if next(reader) != FIELDS:
            raise ValueError("Unexpected ramps.csv header")
        saved = list(reader)
    for i, (ref, row) in enumerate(zip(saved, rows, strict=True), 2):
        for field, a, b in zip(FIELDS, ref, row, strict=True):
            atol = {"refinement": 1e-10, "slope_Delta": 2e-6}.get(field, 1e-14)
            if not isclose(float(a), b, abs_tol=atol, rel_tol=2e-8):
                raise ValueError(f"ramps.csv line {i}, {field}, saved {a}, computed {b}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=HERE.parent,
                        help="research root containing HDBLAST_PLASMA_20261215")
    parser.add_argument("--write", action="store_true", help="regenerate ramps.csv")
    parser.add_argument("--refine", action="store_true", help="test higher-order slopes")
    args = parser.parse_args()
    rows = calculate(horizons(args.source))
    if args.refine:
        refine(rows)
    if args.write:
        with OUTPUT.open("w", newline="") as f:
            out = csv.writer(f, lineterminator="\n")
            out.writerow(FIELDS)
            for row in rows:
                out.writerow([format(v, ".13g") for v in row])
    check(rows)
    print(f"Verified {len(rows)} rows, largest relative refinement {max(r[-1] for r in rows):.4g}")


if __name__ == "__main__":
    main()
