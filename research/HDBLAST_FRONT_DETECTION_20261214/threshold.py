"""Exact box-aperture threshold controls. Angular distances here are nanoradians."""
from fractions import Fraction as F
from math import sqrt

H = 2_000_000
W = 2*H
Q = F(35, 2)
LOW, MID, HIGH = F(1), F(5, 4), F(3, 2)
LAUNCH = (F(0), F('.030'))
CENTER = (F(0), F('.03000000214'))
CLOCKS = (F('.036'), F('.096'))
RADIUS = F(2, 235)
SCALE = 10**9


def squared_level(d, gain2):
    """Integrate the power on 0 to d before squaring. Q=p+1 and p=16.5."""
    assert 0 <= d <= min(W, 2*H)
    return gain2 * (F(d, W)**33) * (d/(2*H*Q))**2


def crossing(theta2, gain2):
    """All chosen roots are on the 0.001 nrad lattice. Verify exact equality."""
    unit = 1000
    left, right = 0, min(2*H, W)*unit
    while left < right:
        mid = (left+right)//2
        if squared_level(F(mid, unit), gain2) >= theta2:
            right = mid
        else:
            left = mid+1
    d = F(left, unit)
    assert 0 < d < min(2*H, W) and squared_level(d, gain2) == theta2
    return d


def correction_bound():
    """Conservative error in a signed gap for the calibration example."""
    eps = noise = F(1, 10**7)
    low, high = 1-F('1.15e-8'), 1+F('1.15e-8')
    assert low**35 <= ((1-noise)/(1+eps))**2
    assert high**35 >= ((1+noise)/(1-eps))**2
    eta = F('.02')
    assert HIGH*low > high
    bmax = (1_000_004 + 2*eta)/(HIGH*low-high)
    total = 2*((HIGH+1)*eta + HIGH*bmax*(high-low))/(HIGH-1)
    assert total < F('.477') < F('.543229')
    return total


def run():
    if not __debug__:
        raise RuntimeError('Keep assertions enabled.')
    limit = correction_bound()
    rows = []
    for label in ('differential', 'shared', 'matched'):
        nominal = H if label == 'differential' else H//2
        low2 = squared_level(F(nominal), F(1))
        for j, t in enumerate(CLOCKS):
            true = [(x+RADIUS+t-e)*SCALE for x, e in zip(CENTER, LAUNCH)]
            gap = true[0]-true[1]
            assert gap == F('-2.14')
            if label == 'differential':
                delta = (F('.44'), F('5.74'))[j]
                gains2 = [F(1), (1+delta/H)**(-35)]
                expected = (F('-1.70'), F('3.60'))[j]
            else:
                a2 = F(1, 2**(35*j))
                loss = F('1.5e-6') if label == 'shared' else F(0)
                gains2 = [a2, a2*(1+loss)**(-35)]
                expected = (F('-.64'), F('.86'))[j] if label == 'shared' else gap
            readings = []
            for X, g2 in zip(true, gains2):
                z = [X+H-crossing(low2*s**35, g2) for s in (LOW, MID, HIGH)]
                assert z[0] > z[1] > z[2] and z[0]-z[2] <= 1_000_004
                assert z[0]-2*z[1]+z[2] == 0
                assert (HIGH*z[0]-z[2])/(HIGH-1) == X+H
                readings.append(z)
            lo, mid, hi = [a-b for a, b in zip(*readings)]
            assert lo == expected
            corrected = (HIGH*lo-hi)/(HIGH-1)
            assert corrected == gap
            rows.append(dict(control=label, clock=float(t), low_level=sqrt(low2),
                             gain_earlier=sqrt(gains2[0]), gain_later=sqrt(gains2[1]),
                             true_nrad=float(gap), low_nrad=float(lo), mid_nrad=float(mid),
                             high_nrad=float(hi), recovered_nrad=float(corrected),
                             calibration_bound_nrad=float(limit)))
    return rows
