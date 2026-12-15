"""Stationary bounds with a finite energy reservoir on the model B grid."""
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

GRID = run_path(str(Path(__file__).resolve().parents[1]/'HDBLAST_TRANSFER_20261215'/'grid_exact.py'))
S = GRID['S']
ERR = F(1, 10**17)
RADII = (F('0.1'), 1, 2, 5, 10, 20, 100)
# Order: change in N, E_out, donor loss, W, then W_off, W_on.
ROOT = [None, ('8.54799175358', '8.54799175359'), None,
        ('9.44371352050', '9.44371352051'),
        ('2.20313567558', '2.20313567559'),
        ('8.37138432559', '8.37138432560')]
ROOT = [tuple(map(F, item)) if item else None for item in ROOT]


def connected(start, rows, permitted):
    assert permitted(start)
    queue, found = [start], {start}
    for i in queue:
        for j, h in rows[i]:
            if h and j not in found and permitted(j):
                queue.append(j)
                found.add(j)
    return found


def zero_shell(d):
    # Independent labels in grid_exact.system order. Each zero site has
    # |p|=3, |r|=3 and either stationary or absent bosons. With M=1 and
    # E_a(3)=1+E(3), every such site is exactly at the starting energy.
    labels = []
    for k in (None, -1, 0, 1):
        for ell in (None, -1, 0, 1):
            for p in range(-11, 12):
                r = -(k or 0)-(ell or 0)-p
                if abs(p)<(8 if k is None else 12) and abs(r)<(8 if ell is None else 12):
                    labels.append((k, ell, p, r))
                if k is not None and ell is not None and abs(p)<=1:
                    labels.append((k, ell, p, r))
    assert len(d) == len(labels)
    for x, (k, ell, p, r) in zip(d, labels):
        zero = abs(p) == abs(r) == 3 and not k and not ell
        assert (x == 0) == zero and (zero or abs(x)>320)


def component(lam):
    start, rows, delta, obs = GRID['system'](lam)
    zero_shell(delta)
    all_sites = connected(start, rows, lambda j: True)
    assert len(all_sites) == (331 if lam else 16)
    low = connected(start, rows, lambda j: delta[j]<=0)
    assert low == {j for j in all_sites if delta[j]<=0}
    for j in all_sites-low:
        assert any(h and delta[k]+320<delta[j] for k, h in rows[j])
    assert -sum(delta[j] for j in low)>2*S
    labels = [obs[0], obs[6], [obs[2][start]-a for a in obs[2]], delta]
    assert all(max(map(abs, v))+320<20*S for v in labels)
    for r in RADII:
        assert min(abs(r*S-z) for z in delta)>160
        support = connected(start, rows, lambda j: delta[j]<r*S)
        assert support == {j for j in all_sites if delta[j]<r*S}
    return [(delta[j], [v[j] for v in labels]) for j in sorted(all_sites)]


def pieces(data, r):
    # In a fixed open interval of nominal detunings all means are affine
    # ratios in r. A pair (a,b) represents a+b*r. W=mean detuning.
    sites = [(d, v) for d, v in data if d<r*S]
    den = (-S*sum(d for d, v in sites), S*S*len(sites))
    num = [(-sum(v[j]*d for d, v in sites), S*sum(v[j] for d, v in sites))
           for j in range(4)]
    return num, den, len(sites)


def moments(data, r):
    num, (c, h), n = pieces(data, r)
    out = [F(a+r*b, c+r*h) for a, b in num]
    assert abs(out[1]-out[2]-out[3])<ERR
    return n, out


def product(x, y):
    a, b = x
    c, d = y
    return a*c, a*d+b*c, b*d


def positive(p, l, r):
    a, b, c = p
    left = a+l*(b+c*l)
    slope = b+2*l*c
    if r is None:
        assert min(left, slope, c)>0
    else:
        right = a+r*(b+c*r)
        assert min(left, right, left+(r-l)*slope/2)>0


def global_test(off, on):
    # The denominator never approaches zero, including as R -> 0+.
    assert F(320+2*20*331*160, S)<ERR
    assert all(site in on for site in off)
    knots = {F(d, S) for d, _ in on if d>=0}
    for limits in ROOT:
        if limits is not None:
            a, b = limits
            assert all(d<a*S-160 or d>b*S+160 for d, _ in on)
            knots.update(limits)
    knots = sorted(knots)
    for left, right in zip(knots, knots[1:]+[None]):
        probe = (left+right)/2 if right is not None else left+1
        x, dx, _ = pieces(off, probe)
        y, dy, _ = pieces(on, probe)
        den = product(dx, dy)
        num = [tuple(a-b for a, b in zip(product(j, dx), product(i, dy)))
               for i, j in zip(x, y)]
        num += [product(x[-1], dy), product(y[-1], dx)]
        for i, limits in enumerate(ROOT):
            if limits and (left, right)==limits:
                continue
            sign = -1 if limits and probe<limits[0] else 1
            margin = {0: F('0.017'), 2: F('0.16')}.get(i, F(0))
            p = [sign*v-(2*ERR+margin)*z for v, z in zip(num[i], den)]
            positive(p, left, right)
    print('All-radius comparison passed, intervals:', len(knots))
    print('Crossing brackets (in order E_out change, W change, W_off, W_on):')
    for limits in filter(None, ROOT):
        print(*(f'{float(r):.11f}' for r in limits))


def main():
    off, on = map(component, (False, True))
    print('R,case,vertices,N,E_out,donor_loss,W')
    for r in RADII:
        n, x = moments(off, r)
        m, y = moments(on, r)
        for name, count, values in [('off', n, x), ('on', m, y),
                                    ('change', m-n, [j-i for i, j in zip(x, y)])]:
            print(float(r), name, count, *(f'{float(v):.10f}' for v in values), sep=',')
    global_test(off, on)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    main()
