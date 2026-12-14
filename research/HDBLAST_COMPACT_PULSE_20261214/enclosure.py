"""Conformal and proper flight leads from interval-valued shell data."""
import csv
from fractions import Fraction as F
from hashlib import sha256
from math import ceil, floor
from pathlib import Path

if not __debug__:
    raise RuntimeError('Keep assertions enabled.')

ARCHIVE = Path(__file__).resolve().parent.parent/'HDBLAST_ECHO_GEOMETRY_20261213'/'windows.csv'
DIGEST = 'a476426e080a2d49ad7e26b484824d682b900ec91a76079498ca78e8683c2869'
KEY = ('case', 'R_min', 'R_max', 'refinement')
D_MIN = F('0.1') / F('4.7')
D_MAX = F('0.1') / F('4.699999')


def archive():
    data = ARCHIVE.read_bytes()
    assert sha256(data).hexdigest() == DIGEST
    groups = {}
    for row in csv.DictReader(data.decode('ascii').splitlines()):
        group = groups.setdefault(tuple(row[key] for key in KEY), {})
        window = (F(row['s0'])*10, F(row['s1'])*10)
        assert window not in group
        group[window] = row
    assert len(groups) == 56 and all(len(g) == 61 for g in groups.values())
    return groups


def band(row, key):
    return F(row[key+'_min']), F(row[key+'_max'])


def moments(widths, amplitudes):
    """Degree two and four terms of PS - L^2, with I piecewise linear."""
    assert len(widths) == len(amplitudes)
    m = [F(0)]*5
    left = F(0)
    for width, a in zip(widths, amplitudes):
        assert a > 0 and width > 0
        right = left + width*a
        for j in range(1, 6):
            m[j-1] += (right**j - left**j)/(a*j)
        left = right
    assert m[0] == sum(widths)
    v2 = m[0]*m[2] - m[1]**2
    v4 = (m[0]*m[4] - 4*m[1]*m[3] + 3*m[2]**2)/12
    assert v2 > 0 and v4 > 0
    return v2, v4


def bounds(group, far, delta=F(0)):
    n, q = (5, F(23, 235)) if far else (1, F(3, 235))
    q += delta
    window = group[34, 34+n]
    panels = [group[i, i+1] for i in range(34, 34+n)]
    for row in [window, *panels]:
        assert F('4.699999') < F(row['a0']) < F('4.7')
        for tag, lower, upper in [('A', '.008', '.034'), ('a', '4.56', '4.65'),
                                  ('M', '9.4', '9.5'), ('B', '1', '1.03'), ('Q', '-2', '0')]:
            low, high = band(row, tag)
            assert F(lower) < low <= high < F(upper)
    a, b = band(window, 'A')
    lo = [max(a, band(row, 'A')[0]) for row in panels]
    hi = [min(b, band(row, 'A')[1]) for row in panels]
    assert all(u <= v for u, v in zip(lo, hi))
    # The lead is positive, so L < q. The cubic bound puts the landing in panel n.
    coarse = F('.042') * b**2 * q**3
    earliest = q - coarse
    assert (n-1)*D_MAX < earliest < q < n*D_MIN
    wlo = [D_MIN]*(n-1) + [earliest-(n-1)*D_MAX]
    whi = [D_MAX]*(n-1) + [q-(n-1)*D_MIN]
    vlo, tlo = moments(wlo, lo)
    vhi, thi = moments(whi, hi)
    assert vlo <= vhi and tlo <= thi
    fhi = vhi + thi / (1-(b*q)**2/30)
    upper = fhi / (2*earliest)
    lower = (vlo+tlo) / (2*q+upper) - F('.0077')*b**2*q**5
    old_lower = F('.041')*a**2*earliest**3
    assert old_lower < lower < upper < coarse
    radius = band(panels[-1], 'a')
    return (lower, upper), (lower*radius[0], upper*radius[1]), (coarse-old_lower)/(upper-lower)


def put(row, name, pair):
    scale = 10**15
    row[name+'_min'] = floor(pair[0]*scale)
    row[name+'_max'] = ceil(pair[1]*scale)


def differential(group, far, near):
    # A common radius in [.38/47,.42/47] changes both edge distances by
    # at most 1/2350. Each individual conformal lead increases with distance.
    h = F(1, 2350)
    nlo = bounds(group, False, -h)[0][0]
    nhi = bounds(group, False, h)[0][1]
    flo = bounds(group, True, -h)[0][0]
    fhi = bounds(group, True, h)[0][1]
    center = far[0]-near[1], far[1]-near[0]
    wide = flo-nhi, fhi-nlo
    assert 0 < wide[0] < center[0] < center[1] < wide[1]
    return center, wide


def hulls(rows, field):
    # Pool the two partial reflection bands per sign, both input grids
    # and both refinements. Keep the two incident histories distinct.
    classes = [('-1.0',), ('-0.316', '-0.3'), ('0.0',), ('0.299', '0.31'), ('1.0',)]
    intervals = []
    for family in classes:
        for history in ('1', '0'):
            picks = [r for r in rows if r['R_min'] in family and r['case'].split('-')[0] == history]
            assert len(picks) == len(family)*4
            intervals.append((min(r[field+'_min'] for r in picks), max(r[field+'_max'] for r in picks)))
    return intervals


def run():
    # A constant coefficient gives V_2 = a^2 L^4/12 and V_4 = a^4 L^6/360.
    s = F(1, 47)
    a = F('.024')
    assert moments([s, 2*s], [a, a]) == (a*a*(3*s)**4/12, a**4*(3*s)**6/360)
    rows = []
    for key, group in archive().items():
        row = dict(zip(KEY, key))
        near, pn, gn = bounds(group, False)
        far, pf, gf = bounds(group, True)
        for name, pair in [('near', near), ('far', far), ('near_proper', pn), ('far_proper', pf)]:
            put(row, name, pair)
        center, wide = differential(group, far, near)
        put(row, 'differential', center)
        put(row, 'robust', wide)
        row['near_gain_milli'] = floor(gn*1000)
        row['far_gain_milli'] = floor(gf*1000)
        rows.append(row)
    assert min(r['near_gain_milli'] for r in rows) >= 1270
    assert min(r['far_gain_milli'] for r in rows) >= 3023
    for field in ('near', 'far', 'near_proper', 'far_proper', 'differential', 'robust'):
        bands = hulls(rows, field)
        gap = min(right[0] - left[1] for left, right in zip(bands, bands[1:]))
        assert gap > 0
        if field == 'differential':
            assert gap == 400571
        if field == 'robust':
            assert gap == 235412
    return rows
