"""Independent forward proof for the three finite bath sizes.

Run python3 -I -B tail.py. Standard library only. All tests use integers
and fractions. Only the printed lower bounds are converted to decimals.
See tail.md for subprobability rounding and the contraction argument.
"""
from fractions import Fraction as F
from math import factorial
from pathlib import Path
from runpy import run_path

GRID = run_path(str(Path(__file__).resolve().parents[1] /
                    'HDBLAST_TRANSFER_20261215' / 'grid_exact.py'))
S = GRID['S']
K = 200
SPANS = (2, 20, 13)  # N, daughter energy and donor loss
DEN = 2304          # common denominator of all squared amplitudes


def multiplicity(delta, n):
    """Round only when both endpoints imply the same positive integer."""
    def rounded(x):
        return (2*n*(20*S-x)**2+(20*S)**2)//(2*(20*S)**2)
    assert delta+320 < 20*S
    d = rounded(delta+320)
    assert d == rounded(delta-320) and d > 0
    return d


def read_grid(scattering):
    start, adj, delta, obs = GRID['system'](scattering)
    rows = []
    for row in adj:
        rates = []
        for j, h in row:
            # grid_exact uses h = floor(S sqrt(u/2304)). The interval
            # contains one admissible integer u, checked without rounding.
            u = DEN*h*h//(S*S)+1
            if u*S*S >= DEN*(h+1)**2:
                u -= 1
            assert DEN*h*h <= u*S*S < DEN*(h+1)**2
            assert u > 0 and DEN*(2*h+1) < S*S
            # Uniformization at rate 2 gives h_true^2/(1+4 h_true^2).
            rates.append((j, F(u, DEN+4*u)))
        rows.append(rates)
    values = list(zip(obs[0], obs[6], [obs[2][start]-v for v in obs[2]]))
    return start, rows, delta, values


def component(root, rows, d, label):
    """Use label zero for the refreshed model, positive for a fixed label."""
    sites, index = [root], {root: 0}
    trans = []
    for i in sites:
        row = {}
        for j, p in rows[i]:
            if d[j] < label:
                continue
            if not label:
                p *= F(min(d[i], d[j]), d[i])
            if j not in index:
                index[j] = len(sites)
                sites.append(j)
            row[index[j]] = p
        stay = 1-sum(row.values())
        assert stay > 0
        row[index[i]] = stay
        trans.append(row)
    weights = [1 if label else d[i] for i in sites]
    for i, row in enumerate(trans):
        for j, p in row.items():
            assert weights[i]*p == weights[j]*trans[j][i]
    return sites, trans, weights


def trace(sites, trans, weights, values):
    """Return forward moment numerators and stationary error intervals."""
    obs = [values[i] for i in sites]
    for col, span in zip(zip(*obs), SPANS):
        assert max(map(abs, col)) <= 20*S
        assert max(col)-min(col)+(640 if span != 2 else 0) <= span*S
    links = [(i, j, a.numerator, a.denominator)
             for i, row in enumerate(trans) for j, a in row.items()]
    mass = [S]+[0]*(len(sites)-1)
    moments = []
    for step in range(K+1):
        if step:
            nxt = [0]*len(sites)
            for i, j, num, den in links:
                nxt[j] += mass[i]*num//den
            mass = nxt
        count = energy = loss = 0
        for p, (a, b, c) in zip(mass, obs):
            count += p*a
            energy += p*b
            loss += p*c
        moments.append((count, energy, loss))
    missing = S-sum(mass)
    assert 0 <= missing <= K*len(links)
    # Missing mass is nondecreasing, so this bounds every earlier step too.
    error = 20*S*missing+320*S
    den = sum(weights)
    distance = sum(abs(den*p-S*w) for p, w in zip(mass, weights))
    tv = F(distance+missing*den, 2*den*S)
    intervals = []
    for col, span in zip(zip(*obs), SPANS):
        mean = F(sum(w*v for w, v in zip(weights, col)), den*S)
        intervals.append((mean, span*tv+F(320, S)))
    return moments, error, intervals


def mixture(graph, n, aligned):
    start, rows, delta, values = graph
    d = [multiplicity(x, n) for x in delta]
    assert d[start] == n
    totals = [[0, 0, 0] for _ in range(K+1)]
    err = 0
    stationary = [[F(0), F(0)] for _ in SPANS]
    last = 0
    for end in (sorted(set(x for x in d if x <= n)) if aligned else [n]):
        chain = component(start, rows, d, end if aligned else 0)
        points, error, intervals = trace(*chain, values)
        width = end-last
        last = end
        for row, vals in zip(totals, points):
            for i, val in enumerate(vals):
                row[i] += width*val
        err += width*error
        for pair, interval in zip(stationary, intervals):
            for i, x in enumerate(interval):
                pair[i] += F(width, n)*x
    assert last == n
    return totals, err, stationary


def crossing(delta, error, scale):
    """Bracket the positive zero using rational evaluations of the series."""
    grid = 10**9
    rem = F(40*10**(K+1), factorial(K+1))
    assert rem < F(1, 10**100)

    def sign(ticks):
        x = F(2*ticks, grid)
        assert 0 < x <= 10
        value = uncertainty = F(0)
        for k in range(K, -1, -1):
            value = delta[k] + x*value/(k+1)
            uncertainty = error + x*uncertainty/(k+1)
        assert abs(value) > uncertainty + scale*rem
        return 1 if value > 0 else -1

    lo, hi = grid, 5*grid
    assert sign(lo) < 0 and sign(hi) > 0
    while hi-lo > 1:
        mid = (lo+hi)//2
        if sign(mid) < 0:
            lo = mid
        else:
            hi = mid
    return lo, hi


def main():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    graphs = read_grid(False), read_grid(True)
    print('n model  lower margins N E_out L for k>=200   root times in 1e-9 units')
    for n in (16, 64, 400):
        for aligned in (True, False):
            off, on = (mixture(g, n, aligned) for g in graphs)
            points = [[y-x for x, y in zip(a, b)]
                      for a, b in zip(off[0], on[0])]
            error = off[1]+on[1]
            cut = 8 if aligned else 9
            for k, (count, energy, loss) in enumerate(points):
                if k >= 3:
                    assert energy*(-1 if k < cut else 1) > error
                if k >= 4:
                    assert min(count, loss) > error
            margins = [(b-eb)-(a+ea) for (a, ea), (b, eb) in zip(off[2], on[2])]
            assert all(x > t for x, t in zip(margins, (F('.08'), F('.64'), F('.17'))))
            lo, hi = crossing([row[1] for row in points], error, n*S*S)
            if aligned:
                assert hi < 3_700_000_000
            else:
                assert lo > 4_000_000_000
            print(n, 'aligned' if aligned else 'fresh',
                  *(f'{float(x):.7f}' for x in margins), lo, hi)


if __name__ == '__main__':
    main()
