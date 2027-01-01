"""Conditional pair counts and launch-frame energy in a test channel."""
import csv
from functools import lru_cache
from math import asin, cos, fsum, isclose, pi, sin, sqrt
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
control = runpy.run_path(str(HERE.parent/'HDBLAST_BACKSCATTER_20261230'/'front.py'))
model = runpy.run_path(str(HERE/'decay.py'))
gauss, F = lru_cache(None)(model['gauss']), model['factor']
points, advance = control['points'], control['background_step']
rows = control['launch'](HERE.parent/'HDBLAST_BACKSCATTER_20261230'/'launch.csv')
H = (.1, 1.)


def cuts(mu, h, n):
    """Integrate the ordered energy w (soft) and polar angle a (soft).

    A and B denote both and at least one, respectively. The harder
    daughter has the smaller angle. Remove the corner at sin(a)=1
    and square the distance from the point where the hard cut opens.
    """
    s = sqrt((1-mu)*(1+mu))
    pivot = s/(1+s)
    a0 = asin(s)
    both, anyhit, energy = 0., 0., 0.
    for i, wi in gauss(n):
        c = sin(pi*i/2)**2
        for w, jac, top in ((pivot*c, pivot, True),
                            (pivot+(.5-pivot)*c, .5-pivot, False)):
            if not jac:
                continue
            E = 1-w
            weight = wi*pi*sin(pi*i)*jac  # includes the daughter interchange
            a1 = pi/2 if top else asin(min(1., s*E/w))

            def integral(a, b):
                val = 0.
                for x, wx in gauss(n):
                    angle = a+x*(b-a)
                    q = w*cos(angle)
                    p = sqrt(1-2*w+q*q)
                    val += wx*(w*sin(angle))**2*F(p, h)*F(q, h)/p
                return weight*(b-a)*val

            A = integral(0., a0)
            extra = integral(a0, a1)
            both += A
            anyhit += A+extra
            energy += A+E*extra
    return both, anyhit, energy


def edge(h, Z, n):
    # Coefficients in the small angular aperture s, before time convolution.
    out = [0., 0., 0.]
    for x, dx in gauss(n):
        w, E = x/2, 1-x/2
        t = dx*F(w, h)*F(E, h)/(3*Z*w*E)
        for i, val in enumerate((w**3, E**3, w**4+E**4)):
            out[i] += t*val
    return out


def start(v, steps, scale):
    j = int(v*scale)
    u, (dt, L, w, dL, dw), _, before, after = steps[j]
    f = (v-u)/dt
    assert -1e-9 <= f <= 1+1e-9
    state, _ = advance(before, v-u, L, w, f*dL, f*dw)
    remaining = u+dt-v
    _, stages = advance(state, remaining, L+f*dL, w+f*dw, (1-f)*dL, (1-f)*dw)
    k, C = points(state)[5:7]
    return (j+1, remaining, stages, after), 1/state[3], 9/8+state[4]+k, C


def endpoint(data, mu, steps, end, verify=False):
    (i, dt, stages, after), z, H0, _ = data
    lam = H0*sqrt((1-mu)/(1+mu))
    while True:
        (a, m), (b, n), (c, o), (e, p) = stages
        k1 = a*(1+z*z*(1-m*z*z)-lam*lam)/2
        j1 = a*z*(1-2*m*z*z)*lam
        r, t = z+dt*k1/2, lam+dt*j1/2
        k2 = b*(1+r*r*(1-n*r*r)-t*t)/2
        j2 = b*r*(1-2*n*r*r)*t
        r, t = z+dt*k2/2, lam+dt*j2/2
        k3 = c*(1+r*r*(1-o*r*r)-t*t)/2
        j3 = c*r*(1-2*o*r*r)*t
        r, t = z+dt*k3, lam+dt*j3
        k4 = e*(1+r*r*(1-p*r*r)-t*t)/2
        j4 = e*r*(1-2*p*r*r)*t
        z += dt*(k1+2*k2+2*k3+k4)/6
        lam += dt*(j1+2*j2+2*j3+j4)/6
        if i == end:
            if verify:
                assert (z/points(after)[0])**2 > lam*lam and abs(z-1/after[0]) < 2e-12
            return z-1/after[0]
        if verify:
            assert 1/after[3]-2e-14 < z < 1/after[0]
        _, (dt, *_), stages, _, after = steps[i]
        i += 1


def root(fn, x0, x1, upper):
    y0 = fn(x0)
    for _ in range(14):
        y1 = fn(x1)
        if abs(y1) < 1e-13:
            return x1
        x0, y0, x1 = x1, y1, min(upper, x1-y1*(x1-x0)/(y1-y0))
        assert x1 > 0
    raise ValueError('No convergence')


def interpolate(table, r):
    x = r*(len(table)-1)
    i = min(max(0, int(x)-2), len(table)-6)
    a = x-i
    weights = []
    for j in range(6):
        w = 1.
        for k in range(6):
            if k != j:
                w *= (a-k)/(j-k)
        weights.append(w)
    return [fsum(w*y for w, y in zip(weights, col))
            for col in zip(*table[i:i+6])]


def solve(refine, panels, n):
    steps, closure = control['background'](rows, refine)
    assert closure < 1e-9
    scale = 8000*refine
    normal = {}
    with (HERE/'decay.csv').open() as fp:
        for row in csv.DictReader(fp):
            h = float(row['h'])
            if h in H:
                normal[h] = Z = cuts(0., h, n)[0]
                assert isclose(Z, float(row['Z_scaled_at_inf']), rel_tol=5e-7)
                A, B, W = edge(h, Z, n)
                C = float(row['normal_integral_scaled_at_inf'])
                assert isclose(W, 2*C/(3*Z), rel_tol=5e-7)
                ratios = [t/(Z*x*1e-12) for t, x in
                          zip(cuts(sqrt(1-1.e-8), h, n), (A, B, W))]
                assert max(abs(t-1) for t in ratios) < .0001
                print('h, Z, edge A B W, A/B, small aperture ratios',
                      h, Z, A, B, W, A/B, ratios, flush=True)

    # Piecewise-linear demand times inverse clock. Integrate on each input cell.
    def quadrature(stop):
        for (u, L, _), (end, final, _) in zip(rows, rows[1:]):
            if stop <= u:
                return
            width = min(end, stop)-u
            for t, w in gauss(3):
                v = u+t*width
                C = start(v, steps, scale)[-1]
                yield v, w*width*(L+(final-L)*t*width/(end-u))/C

    total = fsum(w for v, w in quadrature(.516))
    for T in (.300, .516):
        end = round(scale*T)

        def miss(v, mu):
            return endpoint(start(v, steps, scale), mu, steps, end)

        last = root(lambda v: miss(v, 1.), 0., .05, T-.001)
        endpoint(start(last, steps, scale), 1., steps, end, True)
        tab = {h: [(0.,)*4] for h in H}
        earlier, previous = 1., 1.
        for j in range(1, panels+1):
            v = last*(1-(j/panels)**2)
            x1 = previous-.001 if j == 1 else 2*previous-earlier
            mu = root(lambda m: miss(v, m), previous, x1, 1.)
            assert .6 < mu < previous
            earlier, previous = previous, mu
            endpoint(start(v, steps, scale), mu, steps, end, True)
            for h in H:
                A, B, W = (x/normal[h] for x in cuts(mu, h, n))
                assert 0 < A < (A+B)/2 < W < B < 1
                tab[h].append((A, B, W, ((A+B)/2)**2))
        if T == .516:
            assert abs(mu-.63986962) < 1e-8
        times = list(quadrature(last))
        for h in H:
            results = [(w, interpolate(tab[h], sqrt(1-v/last))) for v, w in times]
            answers = [fsum(w*y[i] for w, y in results)/total for i in range(4)]
            A, B, W, independent = answers
            assert 0 < independent < A < W < B < fsum(w for v, w in times)/total
            yield dict(h=h, deadline=T, last_departure=last, initial_cut=mu,
                       initial_both=tab[h][-1][0], initial_any=tab[h][-1][1],
                       initial_energy=tab[h][-1][2], total=total,
                       eligible=fsum(w for v, w in times)/total, both=A, any=B,
                       launch_energy=W, independent_both=independent,
                       both_given_any=A/B)


def main():
    coarse = list(solve(1, 20, 32))
    fine = list(solve(2, 40, 56))
    for a, b in zip(coarse, fine, strict=True):
        print(b)
        print('relative changes', {k:abs(a[k]/x-1) for k, x in b.items()})
        assert max(abs(a[k]/x-1) for k, x in b.items()) < 1e-6
    if len(sys.argv) == 2:
        with Path(sys.argv[1]).open('x', newline='') as f:
            out = csv.DictWriter(f, fieldnames=list(fine[0]), lineterminator='\n')
            out.writeheader()
            out.writerows(fine)
    else:
        with (HERE/'arrival.csv').open(newline='') as f:
            old = list(csv.DictReader(f))
        for a, b in zip(fine, old, strict=True):
            assert a.keys() == b.keys()
            assert all(isclose(x, float(b[k]), rel_tol=1e-8) for k, x in a.items())


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    main()
