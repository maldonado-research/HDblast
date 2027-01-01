"""Exact local checks for the line endpoint guides in guide.md."""

from fractions import Fraction as Fr
from itertools import product

S = Fr(3, 2)  # square root of the impedance


def dot(x, y):
    return sum(xi*yi for xi, yi in zip(x, y, strict=True))


def step(a, v, tangent, slope, speed, offset, clock_rate):
    """Instantaneous boundary solution. slope is the angle derivative in T."""
    c, p = tangent
    dn = (-p*slope, c*slope)
    qt = tuple(speed*ni + offset*di for ni, di in zip(tangent, dn, strict=True))
    assert dot(tangent, tangent) == 1 and dot(tangent, dn) == 0

    # Impose n.(j - s v 1) = 0 with j = 2a - e and e = n Xdot + Q_T Tdot.
    free = tuple(2*ai - S*v - qi*clock_rate for ai, qi in zip(a, qt, strict=True))
    xdot = dot(tangent, free)
    e = tuple(ni*xdot + qi*clock_rate for ni, qi in zip(tangent, qt, strict=True))
    y = tuple(ei - ai for ei, ai in zip(e, a, strict=True))
    w = tuple(ai - yi - S*v for ai, yi in zip(a, y, strict=True))
    force = S*sum(e)
    torque = dot(qt, w)
    assert dot(tangent, w) == 0 and torque == offset*dot(dn, w)
    assert dot(a, a) - dot(y, y) == force*v + torque*clock_rate
    return y, force, xdot, torque


def check():
    directions = [(Fr(3, 5), Fr(4, 5)), (Fr(4, 5), Fr(-3, 5)), (1, 0), (0, -1)]
    for n, slope, speed in product(directions, (-2, 0, 1), (-3, 0, 2)):
        incident, q = speed*n[0], speed*n[1]
        v = (incident-q)/S
        # A stationary curve has Q_T = 0. The clocked guide keeps X = 0.
        for clocked in (False, True):
            args = (n, slope, speed if clocked else 0, 0, int(clocked))
            result = step((incident, 0), v, *args)
            assert result == ((0, q), S*(incident+q), 0 if clocked else speed, 0)

    count = 0
    signs = set()
    for n, a, v, x, rate in product(directions, product((-1, 2), repeat=2),
                                    (-1, 0, 1), (-2, 0, 1), (-1, 0, 2)):
        y, force, dx, torque = step(a, v, n, 2, 3, x, rate)
        signs.add((torque*rate > 0) - (torque*rate < 0))
        # Under reversal X and T are odd. The slope changes sign.
        reverse = step(y, -v, n, -2, 3, -x, rate)
        assert reverse == (a, force, dx, -torque)
        count += 1
    assert signs == {-1, 0, 1}
    print(f'Target checks passed. Clock power and reversal passed for {count} trials.')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    check()
