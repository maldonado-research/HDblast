"""Stationary three-port boundary action. Run with python3 -IB junction.py."""

from collections import deque
from fractions import Fraction
from itertools import product

# Port order is bulk, mechanical, bath. The boundary term is -Q^T G Qdot / 2.
G = ((0, -1, -1), (1, 0, -1), (1, 1, 0))
PORTS = range(3)


def solve(matrix, rhs):
    """Solve a nonsingular 3 by 3 system exactly, including row exchanges."""
    rows = [[*map(Fraction, row), Fraction(y)]
            for row, y in zip(matrix, rhs, strict=True)]
    for i in PORTS:
        p = next(j for j in range(i, 3) if rows[j][i])
        rows[i], rows[p] = rows[p], rows[i]
        rows[i] = [x / rows[i][i] for x in rows[i]]
        for j in PORTS:
            if j != i:
                rows[j] = [x - rows[j][i] * y
                           for x, y in zip(rows[j], rows[i], strict=True)]
    return tuple(row[-1] for row in rows)


def scatter(a, bias=1):
    # From j = bias G e and e+j = 2a, solve for e, then b = e-a.
    matrix = [[int(i == j) + bias * G[i][j] for j in PORTS] for i in PORTS]
    e = solve(matrix, [2 * x for x in a])
    return tuple(e[i] - a[i] for i in PORTS)


def check_junction():
    assert all(G[i][j] == -G[j][i] for i, j in product(PORTS, repeat=2))
    for a in product((-1, 0, 2), repeat=3):
        b = scatter(a)
        assert b == (a[2], -a[0], -a[1])
        assert scatter(b, bias=-1) == a
        assert sum(x*x for x in a) == sum(x*x for x in b)
    assert scatter((1, 0, 0)) != scatter((1, 0, 0), bias=-1)


def check_endpoint():
    # At d=0 the mechanical equation fixes j_M, with no line on that port.
    matrix = [[int(i == j and i != 1) + G[i][j] for j in PORTS] for i in PORTS]
    for root, incident, v, h in product((1, Fraction(3, 2)), (-1, 0, 3),
                                        (-2, 0, 1, 2, 3), (-1, 0, 2)):
        eb, em, ed = solve(matrix, (2*incident, root*v, 2*h))
        bulk, bath, force = eb - incident, ed - h, -root * em
        assert bulk == h
        assert bath == incident - root*v
        assert force == 2*root*incident - root**2*v
        assert incident**2 + h**2 == bulk**2 + bath**2 + force*v


def check_line(d):
    """Piecewise constant pulses with unit time bins. The queues hold each ray."""
    root = Fraction(3, 2)  # square root of the impedance
    incident = (2, -3, 0, 1, 1, 0, -1, 0)
    speed = (0, 0, 1, -1, 0, 1, 0, 0)

    def sample(history, n):
        return history[n] if 0 <= n < len(history) else 0

    outward, inward = deque([0]*d), deque([0]*d)

    def stored():
        return sum(x*x for q in (outward, inward) for x in q)

    supplied = work = deposited = 0
    for n in range(len(incident) + 2*d):
        energy = stored()
        wave, v = sample(incident, n), sample(speed, n)
        bulk, sent, bath = scatter((wave, inward.popleft(), 0))
        arriving = outward.popleft()
        reflected = root*v + arriving  # q'_M(d) = reflected - arriving
        force = -root*(arriving + reflected)
        outward.append(sent)
        inward.append(reflected)

        assert bulk == 0
        assert force == 2*root*sample(incident, n-d) - root**2*v
        assert bath == sample(incident, n-2*d) - root*sample(speed, n-d)
        assert stored() - energy == wave**2 - force*v - bath**2
        supplied += wave**2
        work += force*v
        deposited += bath**2
    assert stored() == 0 and supplied == work + deposited
    if d in (1, 2):
        assert supplied == 16 and 4*work == {1: -51, 2: 45}[d]
    print(f'd = {d}    input {supplied}    work {work}    bath {deposited}')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    check_junction()
    check_endpoint()
    for delay in (1, 2, 5):
        check_line(delay)
    print('Both bias directions, zero length and finite line balances passed.')
