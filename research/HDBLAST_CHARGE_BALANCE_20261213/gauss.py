"""Manufactured test on S^3. Coefficients refer to unit-volume-RMS fields."""

from itertools import pairwise
from pathlib import Path

import numpy as np
from numpy import pi

# Deliberately large angular speed and electric fields for a constraint test.
SIGMA = 0.2
C = SIGMA * np.array([3.0, 12.0, 0.0, 0.0])
G = 0.45
K = np.sqrt([168.0, 224.0])
M = 0.28611890789888017
S, W = np.polynomial.legendre.leggauss(4)
S, W = (S + 1) / 2, W / 2


def check(ok, reason):
    if not ok:
        raise ArithmeticError(reason)


def dot(a, b):
    return np.einsum("ij,ij->i", a, b)


def norm(a):
    return np.sqrt(dot(a, a))


def frames(q):
    a, b, c, d = q.T
    return np.array([[-b, a, -d, c], [-c, d, a, -b], [-d, -c, b, a]]).transpose(2, 0, 1)


def cross(q, a, b):
    frame = frames(q)

    def comp(v):
        return np.einsum("nik,nk->ni", frame, v)

    return np.einsum("ni,nik->nk", np.cross(comp(a), comp(b)), frame)


def h(q):
    z, t = q[:, 0] + 1j * q[:, 1], q[:, 2] + 1j * q[:, 3]
    b = (z**11 * t).real
    return np.stack([np.sqrt(312) * b, np.sqrt(15 / 13) * (-156 + 182 * abs(z) ** 2) * b], axis=1)


def fields(q):
    f = frames(q)
    z, t = q[:, 0] + 1j * q[:, 1], q[:, 2] + 1j * q[:, 3]

    def transverse(c):
        return c.real[:, None] * f[:, 1] - c.imag[:, None] * f[:, 2]

    b = (z**11 * t).real
    dz, dt = 11 * z**10 * t, z**11
    v = np.stack([dz.real, -dz.imag, dt.real, -dt.imag], axis=1)
    g = np.zeros_like(q)
    g[:, :2] = 2 * q[:, :2]

    def tang(u):
        return u - dot(u, q)[:, None] * q

    return np.stack(
        [
            transverse(np.sqrt(2) * z),
            transverse(np.sqrt(11) * z**10),
            np.sqrt(312) * tang(v) / K[0],
            np.sqrt(15 / 13)
            * tang((-156 + 182 * abs(z) ** 2)[:, None] * v + 182 * b[:, None] * g)
            / K[1],
        ],
        axis=1,
    )


def apply(y, U):
    return np.einsum("k,nki->ni", y, U)


def project(U, v):
    return np.einsum("nki,ni->nk", U, v)


def arc(q, v, dt):
    speed = norm(v)
    n = v / np.where(speed, speed, 1)[:, None]
    theta = (SIGMA * dt * speed)[:, None]

    def advance(u):
        a = np.cos(theta * u)
        b = np.sin(theta * u)
        return a * q + b * n, a * n - b * q

    z, tangent = advance(1.0)
    U = np.zeros((len(q), 4, 4))
    for u, w in zip(S, W):
        r, t = advance(u)
        b = fields(r)
        U += w * (b + project(b, t)[:, :, None] * (n - t)[:, None, :])
    # Exact component along the path for both gradients, even on short arcs.
    dx = np.sinc(theta / pi) * n - 0.5 * theta * np.sinc(theta / (2 * pi)) ** 2 * q

    def pair(a):
        return a[:, 0] + 1j * a[:, 1], a[:, 2] + 1j * a[:, 3]

    u0, v0 = pair(q)
    u1, v1 = pair(z)
    du, dv = pair(dx)
    # (u1^11-u0^11)/(u1-u0), without dividing by a possibly zero difference.
    d11 = sum(u1**i * u0 ** (10 - i) for i in range(11))
    db = (du * d11 * v1 + u0**11 * dv).real
    dr = ((u0 + u1).conjugate() * du).real
    dh = np.stack(
        [
            np.sqrt(312) * db,
            np.sqrt(15 / 13) * ((-156 + 182 * abs(u1) ** 2) * db + 182 * dr * (u0**11 * v0).real),
        ],
        axis=1,
    )
    along = dh / K
    U[:, 2:] += (along - project(U[:, 2:], n))[:, :, None] * n[:, None, :]
    return z, n, tangent, U, advance(0.5)


def sites(n, m):
    ts, weights = np.polynomial.legendre.leggauss(n)
    q, w = [], []
    for t, r in zip((ts + 1) / 2, weights / 2):
        for j in range(m):
            for k in range(m):
                a = 2 * pi * (j + 0.25) / m / 9
                b = 2 * pi * (k + 0.25) / m - 11 * a
                q.append(
                    [
                        np.sqrt(t) * np.cos(a),
                        np.sqrt(t) * np.sin(a),
                        np.sqrt(1 - t) * np.cos(b),
                        np.sqrt(1 - t) * np.sin(b),
                    ]
                )
                w.append(r / m**2)
    return np.array(q), np.array(w)


def test(steps, nr=8, nangle=2):
    dt = 2.4 / steps
    r, weights = sites(nr, nangle)
    points = len(r)
    b = fields(r)
    gram = np.einsum("a,aki,ali->kl", weights, b, b)
    check(np.max(abs(gram - np.eye(4))) < 1e-12, gram)
    check(np.max(abs((h(r).T * weights) @ h(r) - np.eye(2))) < 1e-12, "scalar basis")
    x = np.array([0.05, 0.01, 0.0, 0.0])
    y = np.array([0.45, 0.32, 0.0, 0.0])
    initial = 0.5 * (x @ x + y @ y)
    q = p = np.empty((0, 4))
    wt = sign = np.empty(0)
    total_pol = np.zeros(2)
    mid_defect = np.zeros(2)
    work = 0.0
    errors = np.zeros(7)
    loops = 0
    for _ in range(steps):
        old = len(q)
        q = np.vstack([q, r, r])
        p = np.vstack([p, np.zeros_like(r), np.zeros_like(r)])
        sign = np.r_[sign, np.ones(points), -np.ones(points)]
        time = np.full(len(q), dt)
        time[old:] *= 0.5
        x1, y1, p1 = x.copy(), y.copy(), p.copy()
        energy = np.sqrt(M * M + dot(p, p))
        for iteration in range(100):
            xm, ym = (x + x1) / 2, (y + y1) / 2
            e = apply(ym, b)
            F = norm(e)
            dn = (
                (dt * weights)
                * 0.303**2
                / (2 * pi**3)
                * F**2
                * np.exp(-pi * M**2 / np.maximum(F, 1e-100))
            )
            mass = np.r_[wt, dn / 2, dn / 2]
            birth = (M * dn / np.maximum(F * F, 1e-200)) @ project(b, e)
            v = (p + p1) / (energy + np.sqrt(M * M + dot(p1, p1)))[:, None]
            z, n, t, U, (half, t0) = arc(q, v, time)
            a = p + (sign * time)[:, None] * (apply(ym, U) + cross(q, v, -apply(xm, U)))
            free = (time * sign * mass) @ project(U, v)
            X = x + dt * C * ym
            Y = y + dt * (G - C) * xm - free - birth
            defect = max(np.max(abs(a - p1)), max(abs(X - x1)), max(abs(Y - y1)))
            x1, y1, p1 = X, Y, a
            if defect < 2e-14:
                break
        else:
            raise ArithmeticError(("iteration", defect))
        loops = max(loops, iteration + 1)
        work += dt * G * (xm @ ym)
        total_pol += SIGMA * K * birth[2:]
        # Current obtained by sampling each path only at its midpoint.
        vmid = norm(v)[:, None] * t0
        alt = (time * sign * mass) @ project(fields(half)[:, 2:], vmid)
        mid_defect += SIGMA * K * (alt - free[2:])
        p = p1 + dot(p1, n)[:, None] * (t - n)
        q, wt, x, y = z, mass, x1, y1
        charge = (sign * wt) @ h(q)
        gap = -SIGMA * K * y[2:] - charge
        matter = wt @ np.sqrt(M * M + dot(p, p))
        balance = 0.5 * (x @ x + y @ y) + matter - initial - work
        errors = np.maximum(
            errors,
            [
                abs(balance),
                max(abs(gap - total_pol)),
                max(abs(gap)),
                max(abs(mid_defect)),
                max(abs(dot(q, p))),
                max(abs(norm(q) - 1)),
                abs(sign @ wt),
            ],
        )
    check(max(errors[[0, 1, 4, 5, 6]]) < 3e-13, "invariant")
    check(errors[2] > 1e-8 and errors[3] > 1e-15, "negative controls")
    print(nr, nangle, steps, loops, *(f"{value:.6g}" for value in [*errors, matter]))
    # Compare resolved diagnostics. Roundoff residuals are checked above.
    rows = Path(__file__).with_name("results.txt").read_text().splitlines()
    (row,) = [
        line.split() for line in rows if line.split()[:3] == list(map(str, (nr, nangle, steps)))
    ]
    expected = np.array([float(row[j]) for j in (6, 7, 11)])
    check(np.allclose([errors[2], errors[3], matter], expected, rtol=1e-5, atol=1e-15), "reference")
    return np.r_[x, y, matter], errors


if __name__ == "__main__":
    print(
        "radial phases steps iterations energy Gauss no-polarization midpoint tangency sphere net-charge particle-energy"
    )
    samples = [test(n) for n in (12, 24, 48, 96)]
    changes = [norm((a[0] - b[0])[None, :])[0] for a, b in pairwise(samples)]
    print("successive state differences", *changes)
    test(24, 8, 4)
    test(24, 12, 4)
    for a, b in pairwise(changes):
        check(3.8 < a / b < 4.2, "time refinement")
    for a, b in pairwise(samples):
        check(3.6 < a[1][3] / b[1][3] < 4.4, "midpoint refinement")
