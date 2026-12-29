"""Protected radial component and all-area inequalities, standard library only."""
from collections import defaultdict
import csv
from functools import lru_cache
from itertools import combinations, chain
from math import fsum, prod, sqrt
from pathlib import Path
import sys

root = Path(__file__).resolve().parent
probe = root.parent/'HDBLAST_PROBE_20261229'


def read(path):
    with path.open() as f:
        yield from csv.DictReader(f)


@lru_cache(None)
def radial(d, t):
    return prod((d+2*k)/(2+2*k) for k in range(t//2))


@lru_cache(None)
def dark(N, E):
    # t1 -> unnormalized component, real with alternating signs.
    lo, hi = max(0, 2*N-E), (3*N-E)//2
    v = {}
    for a in range(lo, hi+1, 2):
        b, c = 3*N-E-2*a, E-2*N+a
        v[a] = (-1)**(a//2)*sqrt(radial(1,a)*radial(4,b)*radial(9,c))
        if a > lo:
            f2 = .75*(a-1)*(1+(c-2)/9)*(b+4)*(b+2)
            g2 = .75*a*(c/9)*(b+4)*(b+6)
            x, y = sqrt(f2)*v[a-2], sqrt(g2)*v[a]
            assert abs(x+y) < 1e-13*abs(x)
    z = sqrt(fsum(x*x for x in v.values()))
    return {a: x/z for a, x in v.items()}


def projection(p, d, c, mode):
    lengths = [abs(d[a])*sqrt(p[a]) for a in d]
    upper = fsum(lengths)**2
    lower = max(0., 2*max(lengths)-fsum(lengths))**2
    w = fsum(p.values())
    if mode == 'dephased':
        D = fsum(x*x for x in lengths)
    else:
        u = {a: abs(x) if mode == 'shifted' else x for a, x in d.items()}
        D = fsum([x*x for x in lengths] +
                 [2*u[a]*u[b]*c[a,b].real for a,b in combinations(d,2)])
    assert lower - 5e-13*w <= D <= upper + 5e-13*w
    assert upper <= w*(1+5e-13)
    return min(w,max(0.,D))


def tail_max(q, D, w):
    # If state has overlap >=D with protected subspace with tail q.
    if D <= w*q:
        return w
    return (sqrt(q*D)+sqrt((1-q)*(w-D)))**2


def limits(N, E, p, c, mode):
    d = dark(N,E)
    assert d.keys() == p.keys()
    w = fsum(p.values())
    D = projection(p,d,c,mode)
    first, last = min(d), (3*N-E)//2
    mean = fsum(a*x for a,x in p.items())
    low = high = first*w - mean
    if len(d) == 1:
        return w, w, 0., 0.
    for k in range(first+1, last+1):
        q = min(1.,fsum(x*x for a,x in d.items() if a >= k))
        high += tail_max(q,D,w)
        low += w - tail_max(1-q,D,w)
    assert low <= 2e-12*w and high >= -2e-12*w
    return w, D, low, high


def results():
    weights = defaultdict(lambda: defaultdict(dict))
    overlaps = defaultdict(lambda: defaultdict(dict))
    for row in read(root/'weights.csv'):
        a,b,c = (int(row[k]) for k in ('t1','t2','t3'))
        N,E = a+b+c, a+2*b+3*c
        group = weights[row['run'],row['stage']][N,E]
        assert a not in group and min(a,b,c) >= 0 and not ((a|b|c)&1)
        group[a] = float(row['p'])
    for row in chain(read(root/'cross.csv'), read(root/'high.csv')):
        key = row['run'],row['stage']
        N,E,a,b = (int(row[k]) for k in ('N','E','left','right'))
        p = weights[key][N,E]
        z = complex(float(row['re']),float(row['im']))
        assert a<b and abs(z)**2 <= (1+5e-13)*p[a]*p[b]
        c = overlaps[key][N,E]
        assert (a,b) not in c
        c[a,b] = z
    means = {(r['run'].removesuffix('_150'),r['stage']):
             (float(r['X']),4*float(r['Y']),9*float(r['Z']))
             for r in read(probe/'correlations.csv') if r['run'].endswith('_150')}
    sectors = {(r['run'],r['stage'],int(r['N'])): r for r in read(probe/'sectors.csv')}
    assert len(weights) == 12
    for key, groups in weights.items():
        assert set(groups) == {(n,e) for n in range(0,61,2) for e in range(n,3*n+1,2)}
        levels = [(x,a,3*n-e-2*a,e-2*n+a)
                  for (n,e),p in groups.items() for a,x in p.items()]
        tail = 1 - fsum(v[0] for v in levels)
        r,s,t = (m - fsum(v[0]*v[j] for v in levels)
                 for j,m in enumerate(means[key],1))
        assert min(tail,r,s,t) >= 0 and r+s+t>=62*tail-1e-11
        linear, quadratic = [], []
        for (n,e),p in groups.items():
            d = dark(n,e)
            for (a,b),z in overlaps[key][n,e].items():
                linear.append(2*abs(d[a]*d[b]*z.imag)*(b-a))
                quadratic.append(abs(d[a]*d[b]*z.real)*(b-a)**2)
        for mode in ('prepared','dephased','shifted'):
            small, large = [], []
            for (n,e),p in groups.items():
                c = overlaps[key][n,e]
                w,D,u,v = limits(n,e,p,c,mode)
                if e == n+4 and (*key,n) in sectors and mode != 'shifted':
                    old = sectors[(*key,n)]['amp' if mode == 'prepared' else 'deph']
                    assert abs((w-D) - float(old)) < 1e-11
                (small if n <= 30 else large).append((w,D,u,v))
            w1,d1,u1,v1 = map(fsum,zip(*small))
            w2,d2,u2,v2 = map(fsum,zip(*large))
            assert abs(1 - tail - w1 - w2) < 2e-14
            L = fsum(linear) if mode != 'dephased' else 0.
            Q = fsum(quadratic) if mode != 'dephased' else 0.
            yield dict(run=key[0],stage=key[1],mode=mode,
                       mass_30=w1,dark_30=d1,mass_32_60=w2,
                       dark_32_60=d2,mass_over_60=tail,
                       odd_max=1-d1-d2,delta_min=u1+u2-min(r,t),delta_max=v1+v2+s/2,
                       odd_max_tail_30=tail+w2-d2,
                       delta_min_tail_30=u2-min(r,t),delta_max_tail_30=v2+s/2,
                       odd_max_tail_60=tail,delta_min_tail_60=-min(r,t),delta_max_tail_60=s/2,
                       phase_linear=L,phase_quadratic=Q,odd_max_phase15=1-d1-d2+.15*L+.15**2*Q)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Keep assertions enabled.')
    rows = list(results())
    path = root/'dark.csv'
    if '--write' in sys.argv:
        with path.open('w',newline='') as f:
            out = csv.DictWriter(f,rows[0],lineterminator='\n')
            out.writeheader()
            out.writerows(rows)
    for a,b in zip(rows,read(path),strict=True):
        assert a.keys() == b.keys()
        for k,v in a.items():
            if isinstance(v,str):
                assert v == b[k]
            else:
                assert abs(v-float(b[k])) < 5e-12
    print('Protected component bounds',len(rows),'rows verified')
