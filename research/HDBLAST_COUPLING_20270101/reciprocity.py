"""Reproduce the local checks in reciprocity.md using the standard library."""

from fractions import Fraction as Fr
from itertools import product
from math import isclose, sqrt


GAMMA = Fr(10)
EXTRA = Fr(1, 20)
TARGET = (GAMMA - EXTRA) / (GAMMA + EXTRA)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def close(x, y):
    assert isclose(x, y, rel_tol=2e-13, abs_tol=2e-13), (x, y)


def junction(beta, k, z, v):
    """One bulk port and one bath port, both open to test signals."""
    n = (sqrt((1 + beta) / 2), sqrt((1 - beta) / 2))
    q = 2 * dot(n, z) - k * v
    y = tuple(q * ni - zi for ni, zi in zip(n, z, strict=True))
    return y, k * q


def check_junction(beta, k):
    g = k**2
    _, c = junction(beta, k, (1, 0), 0)
    close(c**2, 2 * g * (1 + beta))
    trials = []
    for drive, h, v in product((-1, 0, 1), repeat=3):
        z = (drive, h)
        y, force = junction(beta, k, z, v)
        close(dot(z, z) - dot(y, y), force * v)
        if h == 0:
            close(y[0], beta * drive - c * v / 2)
            close(y[1], sqrt(1 - beta**2) * drive - k * sqrt((1 - beta) / 2) * v)
            close(force, c * drive - g * v)
            close(y[1]**2, drive**2 - y[0]**2 - force * v)
        effort = (drive + y[0], h + y[1], -force)
        flow = (drive - y[0], h - y[1], v)
        trials.append((effort, flow))

    for (e1, j1), (e2, j2) in product(trials, repeat=2):
        close(dot(e1, j2), dot(e2, j1))

    if beta > -1:
        drive = c / (2 * (1 + beta))
        y, _ = junction(beta, k, (drive, 0), 1)
        close(y[1], 0)


def check_spectrum():
    """Use exact rational arithmetic with both endpoints and a mixed input."""
    s = (Fr(-1), Fr(-3, 5), Fr(0), Fr(0), Fr(4, 5), Fr(1))
    u = (Fr(1, 3),) * 5 + (Fr(2, 3),)
    assert dot(u, u) == 1
    reflected = tuple(si * ui for si, ui in zip(s, u, strict=True))
    beta = dot(u, reflected)
    assert beta**2 < dot(reflected, reflected)
    coupling = tuple(3 * (1 + si) * ui for si, ui in zip(s, u, strict=True))
    modes = tuple(zip(s, coupling, strict=True))
    cost = sum(ci**2 / (2 * (1 + si)) for si, ci in modes if si > -1)
    assert dot(coupling, u)**2 == 2 * cost * (1 + beta)

    def heat(a, v, g):
        out = tuple(si * ai - ci * v / 2 for (si, ci), ai in zip(modes, a, strict=True))
        return dot(a, a) - dot(out, out) - (dot(coupling, a) - g * v) * v

    for a in product((-1, 0, 1), repeat=len(s)):
        for v in (-1, 0, 1):
            squares = sum((1 - si**2) * (ai - ci * v / (2 * (1 + si)))**2
                          for (si, ci), ai in zip(modes, a, strict=True) if si > -1)
            assert heat(a, v, cost + EXTRA) == squares + EXTRA * v**2 >= 0
    optimum = tuple(3 * ui / 2 for ui in u)
    assert heat(optimum, 1, cost) == 0
    assert heat(optimum, 1, cost - EXTRA) == -EXTRA


def check_faces():
    even = (1 / sqrt(2),) * 2
    coupling = (sqrt(GAMMA),) * 2
    close(dot(coupling, even), sqrt(2 * GAMMA))
    close(dot(coupling, coupling) / 4, GAMMA / 2)
    forces = []
    for p, q in product((-1, 1), repeat=2):
        a = (p * even[0], q * even[1])
        close(dot(a, a), 1)
        force = dot(coupling, a)
        close(force, p * sqrt(2 * GAMMA) if p == q else 0)
        forces.append(force)
        swapped = a[::-1]
        close(dot(a, swapped), p * q)
        close(dot(swapped, swapped), 1)
    close(sum(forces), 0)


def check():
    assert TARGET == Fr(199, 201)
    assert Fr(98019, 100000) < TARGET**2 < Fr(98020, 100000)
    for beta in (-1, -.5, 0, .5, float(TARGET), 1):
        for k in (0, -sqrt(GAMMA), sqrt(GAMMA), sqrt(GAMMA + EXTRA)):
            check_junction(beta, k)
    check_spectrum()
    check_faces()
    for g in (GAMMA, GAMMA + EXTRA):
        eta = sqrt(g / (2 * GAMMA))
        beta = 2 * GAMMA / g - 1
        prompt, c = junction(beta, sqrt(g), (1, 0), 0)
        free, _ = junction(beta, sqrt(g), (0, 0), 1)
        close(c, 2 * sqrt(GAMMA))
        close(prompt[0]**2, beta**2)
        close(free[0]**2, GAMMA)
        close(free[1]**2 + (GAMMA + EXTRA - g), EXTRA)
        print(f'g={float(g):.2f}  matched eta_max={eta:.9f}  '
              f'eta=1 requires beta>={beta}  prompt power fraction>={beta**2}')
    print('Reciprocal junction checks passed')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    check()
