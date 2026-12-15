"""Split energy averages at the sixth onset. See numerics.md."""

import numpy as np
from scipy.special import roots_legendre
from twoenv import Model, GAPS
import time
from basis import LEVELS

GRIDS = [
    (36, 0.72, 2.3, 78, 10, 8),
    (46, 0.85, 2.6, 94, 12, 11),
    (54, 0.70, 2.7, 100, 12, 13),
]

LO, HI = 4.999, 5.001


def quadrature(order, edge=None):
    x, w = roots_legendre(order)
    if edge is None:
        yield from zip(5 + 0.001 * x, w / 2)
        return
    t = (1 + x) / 2
    # Square-root variable on both sides, including the closed side.
    for b in (LO, HI):
        yield from zip(edge + (b - edge) * t**2, w * t * abs(b - edge) / (HI - LO))


def packets(n, a, p, order, sites, energy):
    model = Model(n, a, p, order, sites)
    table = np.zeros((len(GAPS), 14))
    ic = np.zeros((len(GAPS), 2))
    st = time.time()
    for indices, edge in [
        ([0], LEVELS[0, -1]),
        ([1], LEVELS[1, -1]),
        ([2], LEVELS[2, -1]),
        (range(3, len(GAPS)), None),
    ]:
        for E, w in quadrature(energy, edge):
            model.set_energy(E)
            for i in indices:
                R, T, Y, it = model.run(GAPS[i])
                table[i] += w * np.r_[R, T, Y.ravel()]
                ic[i] = np.maximum(ic[i], [abs(1 - R - T - Y.sum()), it])
        for i in indices:
            R, T = table[i, :2]
            Y = table[i, 2:].reshape(2, 6)
            print(
                f"{time.time() - st:.1f}s gap {GAPS[i]:.2f} total {Y.sum():.11g} A {Y[0].sum():.10g} defect {1 - R - T - Y.sum():.3g} max {ic[i, 0]:.3g} iterations {ic[i, 1]:.0f}",
                flush=True,
            )
    return table, ic
