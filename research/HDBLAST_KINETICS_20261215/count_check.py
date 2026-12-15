"""Check the chart by direct momentum quadrature and count-constrained removal.

Run python3 -I -B count_check.py next to kinetics.csv. Standard library only.
This numerical audit is independent of the exponential-series certificate.
"""
from bisect import bisect_left
from csv import DictReader
from math import exp, expm1, fsum, isclose, pi
from pathlib import Path


BETA = 1.4773856488888
K = 160 * BETA / (8 * pi**2)
FIELDS = ('c', 'energy', 'thermal_count', 'total_cap', 'processed_cap',
          'total_distance', 'processed_distance')

# Positive abscissas and weights for the eight-point Gauss-Legendre rule.
HALF = ((.183434642495649805, .362683783378361983),
        (.525532409916328986, .313706645877887287),
        (.796666477413626740, .222381034453374471),
        (.960289856497536232, .101228536290376259))
RULE = tuple((sign*x, w) for x, w in HALF for sign in (-1, 1))


def moments(left, right):
    """Direct integrals of x² f and x³ f on one panel, x = physical momentum / T."""
    if right == left:
        return 0., 0.
    mid, scale = (left+right)/2, (right-left)/2
    number = energy = 0.
    for offset, weight in RULE:
        x = mid + scale*offset
        f = 28/expm1(x) + 90/(exp(x)+1)
        term = weight*x*x*f
        number += term
        energy += x*term
    return scale*number, scale*energy


class Spectrum:
    def __init__(self, panels):
        # Above 64 both omitted integrals are below 6e-21, by f < 119 exp(-x).
        assert 119*exp(-64)*(64**3 + 3*64**2 + 6*64 + 6) < 6e-21
        self.h = 64/panels
        parts = [moments(i*self.h, (i+1)*self.h) for i in range(panels)]
        self.N, self.E = [0.], [0.]
        for number, energy in parts:
            self.N.append(self.N[-1]+number)
            self.E.append(self.E[-1]+energy)
        self.number, self.energy = map(fsum, zip(*parts))
        assert isclose(self.number, 2*95.5*1.2020569031595943, rel_tol=5e-14)
        assert isclose(self.energy, 106.75*pi**4/15, rel_tol=5e-14)

    def distance(self, ratio):
        """Remove the cheapest energy per particle first, restoring energy at infinity."""
        assert ratio > 0
        if ratio >= 1:
            return 0.
        target = (1-ratio)*self.number
        panel = bisect_left(self.N, target)-1
        start = lo = self.h*panel
        hi = start+self.h
        for _ in range(39):
            x = (lo+hi)/2
            if self.N[panel]+moments(start, x)[0] < target:
                lo = x
            else:
                hi = x
        dn, de = moments(start, (lo+hi)/2)
        assert abs((self.N[panel]+dn-target)/self.number) < 1e-12
        return (self.E[panel]+de)/self.energy

    def row(self, index):
        c = (300+index)/100000
        scale = c**3/(2*pi**2*K)
        count, energy = scale*self.number, scale*c*self.energy
        caps = (2.90e-7, 4.85*energy)
        return c, energy, count, *caps, *(self.distance(cap/count) for cap in caps)


def check(path):
    with path.open(newline='', encoding='utf-8') as f:
        reader = DictReader(f)
        assert tuple(reader.fieldnames) == FIELDS
        rows = list(reader)
    assert len(rows) == 581
    coarse, fine = Spectrum(256), Spectrum(512)
    change = gap = 0.
    for i, raw in enumerate(rows):
        assert None not in raw
        saved = tuple(float(raw[name]) for name in FIELDS)
        ref, old = fine.row(i), coarse.row(i)
        for name, val, expected in zip(FIELDS[:5], saved[:5], ref[:5], strict=True):
            assert isclose(val, expected, rel_tol=1e-11), (i, name, val, expected)
        for j in (5, 6):
            change = max(change, abs(ref[j]-old[j]))
            gap = max(gap, ref[j]-saved[j])
            assert 0 <= saved[j] <= 1
            assert -2e-12 <= ref[j]-saved[j] <= 3e-6, (i, FIELDS[j], saved[j], ref[j])
    assert change < 2e-12
    print('Checked', len(rows), 'rows and both energy distances')
    print('Maximum panel refinement change', change)
    print('Maximum gap above the tabulated lower bound', gap)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    check(Path(__file__).with_name('kinetics.csv'))
