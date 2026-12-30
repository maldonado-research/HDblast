"""Peak work during four-level release and the subsequent spring experiment."""
import ast
import csv
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt, floor as round_down, ceil as round_up
from pathlib import Path
import sys

root = Path(__file__).resolve().parent
sys.path.insert(0, str(root.parent/'HDBLAST_PROBE_20261229'))
from clock import horizon, sqrt_up

D = sum(n*n for n in range(1, 5))
U = 40
g0 = 10
S = 10**7


def down(x):
    return round_down(x*S)/S


def up(x):
    return -down(-x)


def grids():
    # Read the literal parameters without importing any simulation dependencies.
    for s in ast.parse((root/'launch.py').read_text()).body:
        if isinstance(s, ast.Assign) and getattr(s.targets[0], 'id', '') == 'grids':
            return ast.literal_eval(s.value)
    raise ValueError('Missing launch grids')


def weighted_cap(initial, L):
    # The weighted oscillator inequality uses no radial truncation.
    A = 1 + 2*initial
    return (sqrt_up(A) + sqrt_up(A + 2*D*g0*L))**2/8 - F(1,2)


def release_grid(count=64):
    # Enclose cos(pi*j/count) by repeated half-angle formulas.
    cs = [(F(1),F(1)), (F(-1),F(-1))]
    while len(cs) <= count:
        left = []
        for a,b in cs[:-1]:
            lower = F(isqrt(int((1+a)*10**24/2)), 10**12)
            upper = min(F(1), sqrt_up((1+b)/2))
            left.append((lower, upper))
        cs = left+[(F(0), F(0))]+[(-b,-a) for a,b in reversed(left)]
    assert len(cs) == count+1
    return [(5*(1+a),5*(1+b)) for a,b in cs]


def canonical_cap(initial, pump, count=64):
    v = sqrt_up(1+2*initial)
    s = sqrt_up(1+2*pump)
    h = F(3,20*count)
    nodes = release_grid(count)
    for (_,a),(b,_) in zip(nodes, nodes[1:]):
        assert a > b >= 0
        alpha = 1-b/a
        c = 15*a*alpha**2
        z = (alpha*v-c*h)/2
        v += sqrt_up(z*z+c*(s+h*v))-z
        v = F(round_up(v*10**12),10**12)
        s += h*v
    return (v*v-1)/2


def positive(n, size, shift):
    # LDL pivots of f times the projected sum of squared coordinates minus shift.
    half = F(n*n,2)
    pivot = half - shift
    for k in range(1, size):
        if pivot <= 0:
            return False
        pivot = 2*k + half - shift - k*(k-1+half)/pivot
    return pivot > 0


def radius_floor(n, size, freq):
    # Certified lower limit to 1e-4 spacing. Use an upper bound on f.
    lo, hi = 0, 10000
    assert positive(n, size, 0) and not positive(n, size, freq)
    while hi-lo > 1:
        j = (lo+hi)//2
        if positive(n, size, j*freq/10000):
            lo = j
        else:
            hi = j
    return F(lo, 10000)


@lru_cache(None)
def radial_increment(L, floor, count=512):
    # On a <= g <= b, each g|Y|/omega_n is at most bL/omega_n(b,L).
    # Maximize c*y-a*floor*y^2, y=|Y|. Round up before summing.
    step = F(g0, count)
    total = 0
    scale = 10**10
    for j in range(count):
        a, w = j*step, (j+1)*step*L
        c = 0
        for n in range(1,5):
            lower = F(isqrt(int((n*n+w*w)*scale**2)), scale)
            c += n*n*w/(2*lower)
        y = min(L, c/(2*a*floor)) if a else L
        total += round_up(scale*step*y*(c-a*floor*y))
    return F(total, scale)


def spring(B, total, free, g):
    # Free field upper bound and pump+field upper bound may be independent.
    p = B-total
    assert p > U/2 and free >= 0
    limit = F(U,300)*(1-2*U*(p+free)/p**2)
    assert 0 <= g < limit
    a = 1-300*g/U
    q = (1+sqrt_up(1+2*a*free/U))/a
    reserve = p-U*q
    assert 0 < reserve < p-F(U,2)
    return limit, reserve


def analyze(r, w, config):
    tag, _ = r['run'].split('_')
    f = lambda name: F(r[name])
    _, _, L, sizes, _, _ = config
    L = F(L)
    floor = 0
    for n, size in enumerate(sizes, 1):
        freq = f('f'+str(n))
        fourth = n*n*(n*n+(225 if tag == 'shift' else 900))
        assert freq > 0 and abs(freq**4-fourth) < F(1,10**9)
        floor += radius_floor(n, size, max(freq, sqrt_up(sqrt_up(F(fourth)))))
    assert len(sizes) == 4 and floor >= F(3,8)
    c = 256*F(w['rho4'])
    B = 10000*c
    k, m = F(w['k4']), F(w['m4'])
    assert k > 0 and abs(k*k-((F(9,8)+c/256)**2-1-F(1,16)+m/256)) < F(1,10**10)
    lo, hi = horizon(m, c)
    assert F(50045,100000) < lo < hi < F(50047,100000)
    initial = f('ground')+f('H')
    assert f('ground') > 0 and abs(initial-f('chi4')-f('pump4')) < F(1,10**8)
    crude = initial+D*g0*L/2
    weighted = weighted_cap(initial, L)
    radial = initial+radial_increment(L, floor)
    assert radial < weighted < B < crude
    # A separate conditional calculation for a canonical pump at matching energies.
    canonical = canonical_cap(initial, f('pump4'))
    _, unboxed_reserve = spring(B, canonical, canonical+F(1,2), F(4,100))
    peak = radial
    guarantee, reserve = spring(B, peak, peak+F(1,2), F(4,100))
    end = f('K')+f('free')
    assert 0 < end < peak and f('K') >= -F(1,2)
    assert abs(sum(f('E'+str(n)) for n in range(1,5))-f('free')) < F(1,10**8)
    assert abs(end-f('H')-f('W')-f('defect')) < F(1,10**8)
    assert abs(f('defect')) < F(1,1000)
    actual, final = spring(B, end, f('free'), F(11,100))
    return dict(run=r['run'], wall=w['run'], horizon_low=down(lo), horizon_high=up(hi),
                delay15=down(lo-F(30,100)), delay20=down(lo-F(35,100)), B=down(B),
                crude_cap=up(crude), weighted_cap=up(weighted), radius_min=down(floor),
                radial_cap=up(radial), switch_floor=down(B-peak),
                g_limit=down(guarantee), p_floor_at_04=down(reserve),
                canonical_cap=up(canonical), canonical_floor_at_04=down(unboxed_reserve),
                endpoint_p=down(B-end), endpoint_g_limit=down(actual),
                endpoint_floor_at_11=down(final))


def read(name):
    with (root/name).open() as f:
        rows = list(csv.DictReader(f))
    data = {r['run']: r for r in rows}
    assert data and len(data) == len(rows)
    return data


def results():
    states, walls = read('states.csv'), read('wall.csv')
    pars = grids()
    assert set(states) == {tag+'_'+s for tag in pars for s in ('control','centered','offset')}
    assert set(walls) == {tag+b for tag in pars for b in '01'}
    for tag, config in pars.items():
        for b, stage in enumerate(('centered','offset')):
            wall = walls[tag+str(b)]
            assert int(wall['b']) == b
            for s in ('control', stage):
                yield analyze(states[tag+'_'+s], wall, config)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Keep assertions enabled')
    rows = list(results())
    path = root/'budget.csv'
    if '--write' in sys.argv:
        with path.open('w', newline='') as f:
            out = csv.DictWriter(f, rows[0], lineterminator='\n')
            out.writeheader()
            out.writerows(rows)
    with path.open() as f:
        for a,b in zip(rows, csv.DictReader(f), strict=True):
            assert {k:str(v) for k,v in a.items()} == b
    print(len(rows), 'clock checks')
    for name in ('horizon_low','horizon_high','B','weighted_cap','radius_min',
                 'radial_cap','switch_floor','g_limit','p_floor_at_04',
                 'canonical_cap','canonical_floor_at_04','endpoint_p',
                 'endpoint_g_limit','endpoint_floor_at_11'):
        values = [r[name] for r in rows]
        print(name, min(values), max(values))
