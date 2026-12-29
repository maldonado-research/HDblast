"""Trace-distance witnesses for the 1+4+9 field. No nonstandard imports."""
import csv
import sys
from collections import defaultdict
from fractions import Fraction
from math import comb
from pathlib import Path

root = Path(__file__).resolve().parent
cut = 60


def singlets(m):
    # Each column records the degrees in the vector and traceless tensor.
    generators = [(0, k) for k in (2, 3, 4)] + [(2, k) for k in range(4)]
    dim = [[0] * (m + 1) for _ in range(m + 1)]
    dim[0][0] = 1
    for u, v in generators:
        for i in range(u, m + 1):
            for j in range(v, m + 1):
                dim[i][j] += dim[i-u][j-v]
    return dim


def character_check(dim):
    # Spin(4) = SU(2) x SU(2). Measure each C weight in spin units.
    weights = [defaultdict(int) for _ in range(cut+1)]
    weights[0][0, 0] = 1
    for left in (-1, 0, 1):
        for right in (-1, 0, 1):
            for j in range(1, cut+1):
                for (x, y), d in weights[j-1].items():
                    weights[j][x+left, y+right] += d
    for j, w in enumerate(weights):
        assert sum(w.values()) == comb(j+8, 8)
        so = 0
        for i in range(0, cut-j+1, 2):
            k = i//2
            so += w[k, k] - w[k+1, k] - w[k, k+1] + w[k+1, k+1]
            axial = dim[i-4][j-6] if i >= 4 and j >= 6 else 0
            assert so == dim[i][j] + axial


def sectors():
    singlet = singlets(cut)
    character_check(singlet)
    out = {}
    for n in range(0, cut+1, 2):
        for x in range(0, 2*n+1, 2):
            r = full = inv = 0
            for t3 in range(max(0, x-n), x//2 + 1):
                t2 = x - 2*t3
                r += int(t3 % 2 == 0)
                full += comb(t2+3, 3) * comb(t3+8, 8)
                inv += singlet[t2][t3]
            assert full >= inv >= r >= 1
            assert not x or full >= 19*r
            if x == 2:
                assert (r, full, inv) == (1, 19, 1)
            if x == 4 and n >= 4:
                assert (r, full, inv) == (2, 170, 3)
            out[n, x] = (r, full, inv)
    return out


def load(path):
    groups = defaultdict(dict)
    with path.open() as f:
        for row in csv.DictReader(f):
            t = tuple(int(row['t'+k]) for k in '123')
            p = Fraction(row['p'])
            group = groups[row['run'], row['stage']]
            assert t not in group and all(k >= 0 and not k % 2 for k in t)
            assert sum(t) <= cut and 0 <= p <= 1
            group[t] = p
    assert len(groups) == 12
    for key, group in groups.items():
        assert len(group) == comb(cut//2+3, 3)
        block = defaultdict(Fraction)
        for (a, b, c), p in group.items():
            block[a+b+c, b+2*c] += p
        assert 0 < sum(block.values()) <= 1
        yield key, block


def witness(histogram):
    # b = r / D. Maximize a continuous piecewise-linear function of a.
    slope = sum(p/b for b, p in histogram.items())
    total = sum(histogram.values())
    base = best = threshold = Fraction()
    for b, p in sorted(histogram.items()):
        base += p
        slope -= p/b
        value = base + b*(slope-total)
        if value > best:
            best, threshold = value, b
    assert slope == 0 and base == total
    assert best == sum(p*(min(1, threshold/b)-threshold) for b, p in histogram.items())
    fixed = sum(p*(1-b) for b, p in histogram.items())
    assert 0 <= best <= fixed
    return best, threshold, fixed


def floor_string(value):
    n, rest = divmod(value * 10**10, 1)
    assert 0 <= rest < 1
    return f'{n//10**10}.{n%10**10:010d}'


def compute(path):
    counts = sectors()
    for (run, stage), block in load(path):
        assert counts.keys() == block.keys()
        row = dict(run=run, stage=stage)
        for name, i in [('flat', 1), ('singlet', 2)]:
            hist = defaultdict(Fraction)
            for key, p in block.items():
                record = counts[key]
                hist[Fraction(record[0], record[i])] += p
            bound, threshold, fixed = witness(hist)
            row[name] = floor_string(bound)
            row[name+'_a'] = str(threshold)
            row[name+'_fixed'] = floor_string(fixed)
            if i == 1:
                assert bound >= sum(p*18/19 for (n, x), p in block.items() if x)
        w = sum(p for (n, x), p in block.items() if x == 2)
        p0, p2, p4 = (block[2,x] for x in (0, 2, 4))
        assert p2 > p0 and p4 > p0
        row['p22'] = floor_string(p0)
        row['p24'] = floor_string(p2)
        row['p26'] = floor_string(p4)
        row['inversion'] = floor_string((p2+p4-2*p0)/3)
        row['excited_even'] = floor_string(sum(p for (n, x), p in block.items() if n)/2)
        row['pair_weight'] = floor_string(w)
        row['level2_coherent'] = floor_string(32*w/37)
        row['level2_thermal'] = floor_string(19683*w/20707)
        yield row


if __name__ == '__main__':
    assert __debug__
    path = root/'weights.csv'
    rows = list(compute(path))
    target = root/'obstruction.csv'
    if '--write' in sys.argv:
        with target.open('w', newline='') as f:
            out = csv.DictWriter(f, rows[0], lineterminator='\n')
            out.writeheader()
            out.writerows(rows)
    with target.open() as f:
        assert rows == list(csv.DictReader(f))
    print('Trace-distance witnesses matched for', len(rows), 'preparations.')
