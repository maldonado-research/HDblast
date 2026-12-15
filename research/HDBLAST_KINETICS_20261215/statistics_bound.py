"""Bound forward and net statistical factors on a fixed background."""

from math import factorial
from fractions import Fraction as F
from pathlib import Path
import runpy

p = runpy.run_path(str(Path(__file__).resolve().with_name("pauli.py")))
if not __debug__:
    raise RuntimeError("Keep assertions enabled")
p["main"]()
A, C, B0, B1, L0, L1, W0, LOG = (
    p[k] for k in ("A", "C", "B0", "B1", "L0", "L1", "W0", "LOG")
)
t = F(".001")
b = F(3, 5) * A * t**3
lf = 40 * B1 / 12 * 4 * C * t**2 / (W0**2 * 4 * L0)
# Coordinates y are in physical mass units at emission, k=e^t y.
# The scalar density is w(y)=2(R-y)/W². Omit losses and use w<=2/W.
upper_bose = 2 / W0 * 10 * B1 * 4 * C * t * t / W0 / L0
print("lepton upper, mean scalar upper", float(lf), float(upper_bose))
assert lf < F(".000262") and upper_bose < F(".00628")


def enhancements(m, stop):
    # integrate from y=L1 to y=stop L1 at time t. The same lower
    # bounds on w apply at each past birth and to the test pair.
    dy = L1 / m
    assert L1 * stop / (1 - t) < F(".5") - L1
    unweighted = inv = 0
    for j in range(m, m * stop):
        left, r = j * dy, (j + 1) * dy
        w = 8 * (F(".5") - L1 - r / (1 - t))
        z = b / left
        expmin = sum((-z) ** i / factorial(i) for i in range(12))
        assert w > 0 and expmin > 0
        # Lower bound f_H(t,e^t y) >= coeff/y². The e^{-2u}
        # and e^{-2t} each give 1-2t. Apply Jensen to attenuation.
        coeff = 10 * B0 * 2 * C * t**2 * w * (1 - 2 * t) ** 2 * expmin
        unweighted += w * coeff * (1 / left - 1 / r)
        inv += w * coeff * (1 / left**2 - 1 / r**2) / 2
    denominator = 2 * LOG / W0
    return unweighted, inv / denominator


mean, weighted = enhancements(64, 12)
upper = 1 + upper_bose
for parent in (F(1), F(".01")):
    # For a fixed occupation at least 'parent' and reciprocal channel
    # weights, G = 1-f_L+f_H(1-f_L/P). P=1 gives the forward-only case.
    assert lf < parent
    event = 1 - lf + mean * (1 - lf / parent)
    inverse = 1 - lf + weighted * (1 - lf / parent)
    print(
        "Minimum parent, event lower, inverse lower, normalized lower",
        *(float(x) for x in (parent, event, inverse, inverse / upper)),
    )
    if parent == 1:
        assert event > F("1.00252") and inverse > F("1.667")
        assert inverse / upper > F("1.656")
    else:
        assert event > F("1.0024") and inverse > F("1.649")
        assert inverse / upper > F("1.639")
