"""Cumulative energy from direct, infinitesimal probes of the absorbing control."""
import csv
import math
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
control = runpy.run_path(str(HERE.parent/'HDBLAST_BACKSCATTER_20261230'/'front.py'))
points, advance = control['points'], control['background_step']
rows = control['launch'](HERE/'launch.csv')
L1 = rows[1][1]/rows[1][0]


def gauss(n):
    """Gauss-Legendre quadrature on [0,1]."""
    nodes = []
    for j in range(1, n+1):
        x = math.cos(math.pi*(j-.25)/(n+.5))
        for _ in range(10):
            u, v = 1., x
            for k in range(2, n+1):
                u, v = v, ((2*k-1)*x*v-(k-1)*u)/k
            dx = n*(u-x*v)/(1-x*x)
            if abs(v) < 1e-15:
                break
            x -= v/dx
        nodes.append(((1+x)/2, 1/((1-x*x)*dx*dx)))
    assert abs(sum(w for _, w in nodes)-1) < 1e-13
    return nodes


def probe(v, mu, steps):
    """Trace to the first hit. Only the first time cell contains launches."""
    _, (dt, L, w, dL, dw), _, start, _ = steps[0]
    assert 0 <= v < dt
    portion = v/dt
    state, _ = advance(start, v, L, w, portion*dL, portion*dw)
    _, stages = advance(state, dt-v, L+portion*dL, w+portion*dw,
                        (1-portion)*dL, (1-portion)*dw)
    k, C = points(state)[5:7]
    H = 9/8+state[4]+k
    P0 = state[3]*(1+mu)/H
    l2 = H**2*(1-mu)/(1+mu)
    z, g = 1/state[3], 1.

    def step(t, stages):
        (a, m), (b, n), (c, o), (e, p) = stages
        i = a*(1+z*z*(1-m*z*z)-l2*g*g)/2
        j = a*z*(1-2*m*z*z)*g
        r, h = z+t*i/2, g+t*j/2
        i2 = b*(1+r*r*(1-n*r*r)-l2*h*h)/2
        j2 = b*r*(1-2*n*r*r)*h
        r, h = z+t*i2/2, g+t*j2/2
        i3 = c*(1+r*r*(1-o*r*r)-l2*h*h)/2
        j3 = c*r*(1-2*o*r*r)*h
        r, h = z+t*i3, g+t*j3
        i4 = e*(1+r*r*(1-p*r*r)-l2*h*h)/2
        j4 = e*r*(1-2*p*r*r)*h
        return z+t*(i+2*i2+2*i3+i4)/6, g+t*(j+2*j2+2*j3+j4)/6

    z, g = step(dt-v, stages)
    for u, inp, phases, before, after in steps[1:]:
        z1, g1 = step(inp[0], phases)
        assert z1 > 1/after[3] and g1 > 0
        if z1 >= 1/after[0]:
            dt, L, w, dL, dw = inp
            lo, hi = 0., 1.
            for _ in range(38):
                h = (lo+hi)/2
                st, parts = advance(before, dt*h, L, w, h*dL, h*dw)
                z1, g1 = step(dt*h, parts)
                if z1 >= 1/st[0]:
                    hi = h
                else:
                    lo = h
            a = points(st)[0]
            assert (z1/a)**2 > l2*g1*g1
            return u+h*dt, (P0/g1)*a*((z1/a)**2+l2*g1*g1)/(2*C)
        z, g = z1, g1
    raise ValueError('missing direct hit')


def delay_slope(mu, steps, ref):
    """Angular delay from the linearized ray, using t=lambda^2."""
    H = 9/8+control['K0']
    ray = (1/control['R0'], H*H*(1-mu)/(1+mu), 0., 2*H*H/(1+mu)**2)
    def rhs(r, a, m):
        z, t, Z, W = r
        F = z*(1-2*m*z*z)
        return (a*(1+z*z*(1-m*z*z)-t)/2, 2*a*F*t, a*(F*Z-W/2),
                2*a*(F*W+(1-6*m*z*z)*Z*t))
    add, combine = control['add'], control['combine']
    for u, inp, stages, start, after in steps:
        dt, L, w, dL, dw = inp
        done = u+dt >= ref['u']
        if done:
            h = (ref['u']-u)/dt
            dt *= h
            after, stages = advance(start, dt, L, w, h*dL, h*dw)
        i = rhs(ray, *stages[0])
        j = rhs(add(ray, dt/2, i), *stages[1])
        k = rhs(add(ray, dt/2, j), *stages[2])
        l = rhs(add(ray, dt, k), *stages[3])
        ray = combine(ray, dt, i, j, k, l)
        if done:
            z, t, Z, W = ray
            a = points(after)[0]
            assert abs(z-1/after[0]) < 1e-11 and Z < 0 and W > 0
            return -2*Z/(a*((z/a)**2-t))
    raise ValueError('missing control hit')


def zero(fun, x0, f0, x1):
    for _ in range(9):
        f1 = fun(x1)
        if abs(f1) < 1e-14:
            return x1
        x0, f0, x1 = x1, f1, x1-f1*(x1-x0)/(f1-f0)
    raise ArithmeticError('unresolved timing root')


def solve(refine, n):
    steps, _ = control['background'](rows, refine)
    nodes = gauss(n)
    for mu in (.85, 1.):
        ref = control['trace'](mu, steps)
        t0, slope = ref['u'], ref['slope']
        beta = delay_slope(mu, steps, ref)
        if mu == 1:
            assert abs(beta-ref['angular_delay']) < 1e-10
        K = L1*ref['return1']/2
        laws = [('atom', 0., .5), ('cusp', .5, 1/math.sqrt(.15)),
                ('uniform', 1., 10.)] if mu < 1 else [('diffuse', 1.5, 2**1.5)]
        for delta in (2e-4, 1e-4, 5e-5, 2.5e-5):
            deadline = t0+delta
            def hit(d, v):
                return probe(v, mu-d, steps)
            edge = zero(lambda d: hit(d, 0.)[0]-deadline, 0., -delta, delta/beta)
            assert 0 < edge < .001

            def received(d):
                # Only deadline crossings delimit the integration domain.
                f0 = hit(d, 0.)[0]-deadline
                end = zero(lambda v: hit(d, v)[0]-deadline, 0., f0, -f0/slope)
                assert 0 < end < 0.0000625
                return L1*end**2*sum(w*t*hit(d, end*t)[1] for t, w in nodes)

            actual = {'atom': .5*received(0.)} if mu < 1 else {}
            for t, w in nodes:
                d = edge*t*t
                e = w*received(d)
                if mu < 1:
                    actual['cusp'] = actual.get('cusp', 0.) + e*math.sqrt(edge/.15)
                    actual['uniform'] = actual.get('uniform', 0.) + e*20*edge*t
                else:
                    val = e*6*edge*t*(1-d)*math.sqrt(d*(2-d))
                    actual['diffuse'] = actual.get('diffuse', 0.) + val
            for law, alpha, mass in laws:
                pred = K*delta**2*mass*(delta/beta)**alpha*2/((1+alpha)*(2+alpha))
                yield dict(law=law, mu_max=mu, T=t0, S=slope, beta=beta, K=K,
                           delta=delta, d_max=edge, alpha=alpha, received=actual[law],
                           leading=pred, ratio=actual[law]/pred)


def main():
    coarse, fine = list(solve(1, 5)), list(solve(2, 6))
    change = max(abs(a['ratio']-b['ratio']) for a, b in zip(coarse, fine))
    assert change < 1e-7 and len(fine) == 16
    print('maximum ratio change', change)
    for law in ('atom', 'uniform', 'cusp', 'diffuse'):
        cases = [r for r in fine if r['law'] == law]
        a, b = cases[-2:]
        power = math.log2(a['received']/b['received'])
        print(law, 'exponent', power, 'ratios', *(x['ratio'] for x in cases))
        assert abs(power-2-b['alpha']) < .002 and abs(b['ratio']-1) < .002
    if sys.argv[1:]:
        with Path(sys.argv[1]).open('x', newline='') as f:
            out = csv.DictWriter(f, fieldnames=list(fine[0]), lineterminator='\n')
            out.writeheader()
            out.writerows(fine)
    else:
        with (HERE/'opening.csv').open(newline='') as f:
            saved = list(csv.DictReader(f))
        for row, old in zip(fine, saved, strict=True):
            assert row['law'] == old['law']
            for key in row.keys()-{'law'}:
                assert math.isclose(row[key], float(old[key]), rel_tol=1e-7)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Keep assertions enabled')
    main()
