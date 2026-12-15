"""Aligned and refreshed bath labels on the massive B grid.

Run python3 -I -B stationary.py from this study. Option --source points to
the directory containing grid_exact.py. Every proof test uses integers or
rational numbers. Only the reported decimal approximations use floats.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
from math import lcm
from pathlib import Path
from runpy import run_path

SAMPLES = (16, 30, 64, 400)
CUTOFF = 4096
ERROR = F(1, 10**16)  # per stationary mean, see stationary.md
RANGES = (2, 20, 13, 20)  # pairs, daughter energy, donor loss, reservoir draw


def reachable(start, rows, active):
    queue, seen = [start], {start}
    assert active(start)
    for i in queue:
        for j, h in rows[i]:
            if h and j not in seen and active(j):
                queue.append(j)
                seen.add(j)
    return seen


def zero_level(delta):
    """Recognize exact zero detunings in the enumeration of grid_exact."""
    zero = []
    for k in (None, -1, 0, 1):
        for ell in (None, -1, 0, 1):
            for p in range(-11, 12):
                r = -(k or 0)-(ell or 0)-p
                if abs(p) < (8 if k is None else 12) and abs(r) < (8 if ell is None else 12):
                    zero.append(not k and not ell and abs(p) == abs(r) == 3)
                if k is not None and ell is not None and abs(p) <= 1:
                    zero.append(False)
    assert [d == 0 for d in delta] == zero
    assert all(d == 0 or abs(d) > 320 for d in delta)


class Bath:
    def __init__(self, exact, scattering):
        s = self.s = exact['S']
        self.start, self.rows, delta, obs = exact['system'](scattering)
        self.h = (20*s)**2
        self.weights = [(20*s-d)**2 for d in delta]
        self.values = [obs[0], obs[6], [obs[2][self.start]-x for x in obs[2]], delta]
        assert self.weights[self.start] == self.h
        assert all(abs(x)+320 < 20*s for label in self.values for x in label)
        assert all(-7*s+160 < d < 13*s-160 for d in delta)
        # Every vertex in the zero and negative detuning subgraph is
        # reachable. Higher vertices admit strictly descending paths.
        zero_level(delta)
        sites = reachable(self.start, self.rows, lambda i: True)
        low = reachable(self.start, self.rows, lambda i: delta[i] <= 0)
        assert low == {i for i in sites if delta[i] <= 0}
        for i in sites-low:
            assert any(h and delta[j]+320 < delta[i] for j, h in self.rows[i])
        m, k = len(sites), len(low)
        assert (m, k) == ((331, 123) if scattering else (16, 9))
        for j, (label, width) in enumerate(zip(self.values, RANGES)):
            values = [label[i] for i in sites]
            assert max(values)-min(values)+(640 if j else 0) <= width*s

        # Midpoint and normalized-weight bounds for all n >= 16.
        self.a = F('.50' if scattering else '.28')
        self.b = F('.68' if scattering else '.54')
        assert sum(F(1, j) for j in range(k+1, m+1)) < 2*self.a
        z = sum(F(self.weights[i], self.h)-F(32, s) for i in sites)
        assert m/(2*z-F(m, 16)) < self.b
        assert F(320+20*m*32, s) < ERROR  # aligned layer movement
        assert F(320, s)+2*20*m*F(32, s)/z < ERROR  # refreshed normalization

        # Group equal nominal weights and precompute sums for each group
        # and means over all groups at or above it. A common denominator
        # makes repeated finite-n evaluations inexpensive.
        groups = {}
        for i in sites:
            groups.setdefault(self.weights[i], []).append(i)
        self.factor = lcm(*range(1, m+1))
        self.data = []
        tail = [sum(label[i] for i in sites) for label in self.values]
        left = m
        for w, group in sorted(groups.items()):
            local = [sum(label[i] for i in group) for label in self.values]
            layer = [v*(self.factor//left) for v in tail]
            self.data.append((w, len(group), local, layer))
            tail = [x-y for x, y in zip(tail, local)]
            left -= len(group)
        assert not left and not any(tail)

    def rounded(self, n, w):
        # Floor n*w+1/2, checking the entire interval at once. The
        # uncertainty in w/h is at most 32/s.
        q = 2*n*w+self.h
        err = 2*n*32*(self.h//self.s)
        low = (q-err)//(2*self.h)
        assert low >= 2 and low == (q+err)//(2*self.h)
        return low

    def means(self, n):
        """Evaluate finite multiplicities, or the n->infinity limit."""
        denom = self.h if n is None else n
        prev = total = 0
        a, b = [0]*4, [0]*4
        for w, size, local, layer in self.data:
            d = w if n is None else self.rounded(n, w)
            cap = min(denom, d)
            for j in range(4):
                a[j] += (cap-prev)*layer[j]
                b[j] += d*local[j]
            prev = cap
            total += size*d
        assert prev == denom
        return ([F(v, self.s*self.factor*denom) for v in a],
                [F(v, self.s*total) for v in b])

    def direct(self, n):
        # Independent breadth-first search for each initial label.
        d = [self.rounded(n, w) for w in self.weights]
        assert d[self.start] == n
        a = [F(0)]*4
        for ell in range(1, n+1):
            active = reachable(self.start, self.rows, lambda i: d[i] >= ell)
            for j, values in enumerate(self.values):
                a[j] += F(sum(values[i] for i in active), n*len(active)*self.s)
        all_sites = reachable(self.start, self.rows, lambda i: d[i] > 0)
        b = [F(sum(d[i]*values[i] for i in all_sites),
               self.s*sum(d[i] for i in all_sites)) for values in self.values]
        return a, b


def difference(on, off):
    return [x-y for x, y in zip(on, off)]


def report(n, mode, row):
    print('limit' if n is None else n, mode, *(f'{float(x):.10f}' for x in row))


def verify(off, on, n):
    left, right = off.means(n), on.means(n)
    if n in SAMPLES:
        assert off.direct(n) == left and on.direct(n) == right
    changes = []
    slack = []
    for j, label in enumerate(('aligned', 'refreshed')):
        change = difference(right[j], left[j])
        if n in SAMPLES or n is None:
            report(n, label+' off', left[j])
            report(n, label+' on', right[j])
            report(n, label+' change', change)
        assert abs(change[1]-change[2]-change[3]) < 6*ERROR
        constant = (off.a+on.a, off.b+on.b)[j]
        eps = [2*ERROR+(r*constant/CUTOFF if n is None else 0) for r in RANGES]
        assert all(x > e for x, e in zip(change, eps))
        assert change[3]-eps[3] > 2*(change[2]+eps[2])
        changes.append(change)
        slack.append(eps)
    gap = difference(changes[1], changes[0])
    for j, threshold in enumerate((F('.003'), F('.15'), 0, F('.15'))):
        sign = -1 if n == 30 and j == 2 else 1
        assert sign*gap[j] > threshold+slack[0][j]+slack[1][j]


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, default=Path(__file__).resolve().parents[1]
                        / 'HDBLAST_TRANSFER_20261215')
    exact = run_path(str(parser.parse_args().source/'grid_exact.py'))
    off, on = Bath(exact, False), Bath(exact, True)
    print('n pairing scattering N E_daughters donor_loss reservoir_draw')
    for n in range(16, CUTOFF):
        verify(off, on, n)
    verify(off, on, None)
    print('All integer multiplicities >=16 covered, tail from', CUTOFF)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    main()
