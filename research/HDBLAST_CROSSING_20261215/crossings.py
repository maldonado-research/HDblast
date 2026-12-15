"""Continue the charged endpoints to the first zero without a decay width."""
import csv
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
THERMAL = ROOT.parent / 'HDBLAST_THERMAL_BATH_20261215'
LATE = ROOT.parent / 'HDBLAST_DISCHARGE_20261215'
MPL = 2.435e18
HC = 1.973269804e-16
NU = 4/7 * 10.75 * (10.75/106.75)**(1/3)
LABELS = ('case', 'stretch', 'drag', 'q0')


def read(path):
    with path.open(newline='') as f:
        return [{k: v if k == 'case' else float(v) for k, v in row.items()}
                for row in csv.DictReader(f)]


def require(condition, msg):
    if not condition:
        raise ValueError(msg)


def key(d):
    return (d['case'], d['stretch'], d.get('g', d.get('drag')),
            round(d.get('q_initial', d.get('q0', 1/3)), 10))


def start():
    old = read(THERMAL/'remap.csv') + read(THERMAL/'variation.csv')
    lookup = {key(r): r for r in old}
    data = [s for s in read(LATE/'delayed.csv') if s['rate'] == .01]
    require(len(old) == len(lookup) == len(data) == 45 and
            set(lookup) == set(map(key, data)), 'endpoints')
    return [(d, lookup[key(d)]) for d in data]


def add(z, dz, h):
    return tuple(v+h*w for v, w in zip(z, dz, strict=True))


def step(z, h, w):
    def rhs(state):
        Z, U, x, _ = state
        E = Z*Z + U*U
        y = math.sqrt(E+w/x**4)
        return (-U, Z-3*y*U, x*y, x**4*y*(4*E-6*U*U))
    a = rhs(z)
    b = rhs(add(z, a, h/2))
    c = rhs(add(z, b, h/2))
    d = rhs(add(z, c, h))
    return add(z, (v+2*t+2*u+r for v,t,u,r in zip(a,b,c,d)), h/6)


def evolve(d, t, h):
    R, beta = d['H_end_over_mass'], t['beta_end']
    w = R**2*beta
    z = R*math.sqrt((2-beta)/3), R*math.sqrt((1-2*beta)/3), 1., R*R
    n = 0
    while (q := step(z, h, w))[0] > 0:
        z = q
        n += 1
        require(n*h < 5, 'missing zero')
    lo, hi = 0., h
    for _ in range(48):
        mid = (lo+hi)/2
        if step(z, mid, w)[0] > 0:
            lo = mid
        else:
            hi = mid
    Z, U, x, work = step(z, hi, w)
    hidden = w/x**4
    y = math.sqrt(U*U+hidden)
    require(abs(Z) < 1e-13 and abs(work/(y*y*x**4)-1) < 1e-9, 'trace')
    return dict({k:d[k] for k in LABELS}, mass_GeV=.02*HC/t['L_m'],
                sigma_star=n*h+hi, x_star=x, U_star=U, y_star=y, hidden=hidden,
                delta_instant=NU*hidden/U**2)


def compare(path, rows, write, tol):
    if write:
        with path.open('w', newline='') as f:
            writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator='\n')
            writer.writeheader()
            for d in rows:
                writer.writerow({k: format(v,'.14g') if isinstance(v,float) else v
                                 for k,v in d.items()})
    for a,b in zip(rows, read(path), strict=True):
        require(list(a) == list(b), 'columns')
        for k,v in a.items():
            require(v == b[k] if isinstance(v, str) else math.isclose(
                v, b[k], rel_tol=tol), (path.name,key(a),k,v,b[k]))
    print('Verified', len(rows), path.name)


def main(write):
    rows = []
    for d,t in start():
        coarse = evolve(d,t,.005)
        fine = evolve(d,t,.0025)
        for k in ('sigma_star','U_star','y_star','x_star','hidden','delta_instant'):
            require(math.isclose(coarse[k],fine[k],rel_tol=1e-8), k)
        rows.append(fine)
    compare(ROOT/'crossings.csv', rows, write, 1e-10)


if __name__ == '__main__':
    main('--write' in sys.argv)
