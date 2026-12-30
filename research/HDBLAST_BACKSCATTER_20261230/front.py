"""First returned test rays on the absorbing outgoing Vaidya control.

The background is integrated on the luminosity knots. The independent
geodesic variables are inverse radius and angular rate in Vaidya time.
The script requires only Python 3.12 and launch.csv.
"""
import csv
from math import sqrt, tanh, isfinite
from pathlib import Path

ROOT = Path(__file__).resolve().parent
S0, R0, M0, TENSION = 1.8, 2., 8., 9/8
K0 = sqrt(TENSION**2-1-1/R0**2+M0/R0**4)
B0 = sqrt(1+S0**2-M0/S0**2)
C0 = R0*(TENSION+K0)/B0
SPEEDS = (1., .95, .9, .85, .8, .75, .7, .65, .64, .63,
          .6, .55, .5, .4, .3, .1, .05, .02, .01, .005, .001)


def launch(path):
    with Path(path).open(newline='') as f:
        rows = [tuple(float(d[k]) for k in ('u', 'L', 'w')) for d in csv.DictReader(f)]
    assert len(rows) == 4129
    for i, (u, L, w) in enumerate(rows):
        assert abs(u-i/8000) < 1e-12 and 0 <= L < float('inf') and isfinite(w)
    return rows


def points(state):
    s, y, m, R, rho = state[:5]
    A = sqrt(1+s*s+y*y)
    b = sqrt(A*A-m/s**2)
    Sigma = m/(2*s**3*(A+b))
    k = sqrt((TENSION+rho)**2-1-1/R**2+m/R**4)
    a = 1/(b+y)
    C = a*R*(TENSION+rho+k)
    assert b > abs(y) and Sigma > 0 and R > s and 6*m > R*R
    return a, m, A, b, Sigma, k, C


def background_rhs(state, L, w):
    s, y, m, R, rho = state[:5]
    a, _, A, b, Sigma, k, C = points(state)
    J = L/s**3
    jr = L/(R**3*C*C)
    dy = A*(3*b*w/s-J/Sigma-2*Sigma)-s
    dm = -4*L/a
    dR = C*R*k
    drho = 2*C*jr-4*C*k*rho
    # Integrate the junction observables separately for diagnostics.
    dSigma = -J-3*y*(1+w)*Sigma/s
    dk = C*(1/R**2-2*m/R**4-4*(TENSION+rho)*rho-2*jr)
    return (y, dy, dm, dR, drho, C, dSigma, dk, 4*C*rho), (a, m)


def add(state, dt, slope):
    return tuple(x+dt*y for x, y in zip(state, slope))


def combine(state, dt, a, b, c, d):
    return tuple(x+dt*(i+2*j+2*k+l)/6 for x, i, j, k, l in zip(state, a, b, c, d))


def background_step(state, dt, L, w, dL, dw):
    mid = L+dL/2, w+dw/2
    a, a1 = background_rhs(state, L, w)
    b, b1 = background_rhs(add(state, dt/2, a), *mid)
    c, c1 = background_rhs(add(state, dt/2, b), *mid)
    d, d1 = background_rhs(add(state, dt, c), L+dL, w+dw)
    return combine(state, dt, a, b, c, d), (a1, b1, c1, d1)


def background(rows, refine):
    assert isinstance(refine, int) and refine > 0
    initial = (S0, 0., M0, R0, 0., 0.)
    state = initial+(points(initial)[4], K0, 0.)
    steps = []
    closure = 0.
    for (u, L, w), (end, last_L, last_w) in zip(rows, rows[1:]):
        dt, dL, dw = (end-u)/refine, (last_L-L)/refine, (last_w-w)/refine
        for i in range(refine):
            inp = (dt, L+i*dL, w+i*dw, dL, dw)
            after, stages = background_step(state, *inp)
            steps.append((u+i*dt, inp, stages, state, after))
            state = after
            Sigma, k = points(state)[4:6]
            closure = max(closure, abs(state[6]-Sigma), abs(state[7]-k))
    return steps, closure


def ray_rhs(ray, lam0, a, m):
    # g = P(0)/P with P the momentum conjugate to inverse radius.
    # dz, dl and dtheta are launch-label derivatives at fixed emitter age.
    z, g, _, dz, dl, _, _ = ray
    lam = lam0*g
    D = 1+z*z*(1-m*z*z)
    F = z*(1-2*m*z*z)
    return (a*(D-lam*lam)/2, a*F*g, a*lam,
            a*(F*dz-lam*dl), a*(F*dl+(1-6*m*z*z)*lam*dz), a*dl, a*g)


def ray_step(ray, lam0, dt, stages):
    a = ray_rhs(ray, lam0, *stages[0])
    b = ray_rhs(add(ray, dt/2, a), lam0, *stages[1])
    c = ray_rhs(add(ray, dt/2, b), lam0, *stages[2])
    d = ray_rhs(add(ray, dt, c), lam0, *stages[3])
    return combine(ray, dt, a, b, c, d)


def launch_rate(mu):
    return (TENSION+K0)*sqrt((1-mu)/(1+mu))


def locate(ray, lam0, before, inp, event):
    dt, L, w, dL, dw = inp
    low, high = 0., 1.
    for _ in range(48):
        f = (low+high)/2
        state, stages = background_step(before, f*dt, L, w, f*dL, f*dw)
        test = ray_step(ray, lam0, f*dt, stages)
        if event(test, state):
            high = f
        else:
            low = f
    return f*dt, test, state


def trace(mu, steps):
    assert 0 < mu <= 1
    arm = R0*sqrt(1-mu*mu)
    lam0 = launch_rate(mu)
    P0 = R0*(1+mu)/(TENSION+K0)
    dz0 = -(TENSION+K0)**2*mu/(B0*(1+mu))
    ray = (1/R0, 1., 0., dz0, 0., -lam0/B0, 0.)
    turn = None
    kind = 'gap'
    error = 0.

    def moving_in(ray, state):
        z, g = ray[:2]
        return 1+z*z*(1-state[2]*z*z) > (lam0*g)**2

    for u, inp, stages, before, state in steps:
        dt = inp[0]
        nxt = ray_step(ray, lam0, dt, stages)
        if turn is None and mu < K0/TENSION and moving_in(nxt, state):
            turn = u+locate(ray, lam0, before, inp, moving_in)[0]
        if nxt[0] >= 1/state[0]:
            kind = 'source'
            dt, nxt, state = locate(ray, lam0, before, inp, lambda r, s: r[0] >= 1/s[0])
        elif nxt[0] <= 1/state[3]:
            kind = 'receiver'
            dt, nxt, state = locate(ray, lam0, before, inp, lambda r, s: r[0] <= 1/s[3])
        ray = nxt
        z, g, theta, dz, dl, dtheta, gint = ray
        assert dz < 0 and dl >= -1e-14 and g > 0
        error = max(error, abs(-(P0/g)*dz-arm*dtheta-C0))
        if kind != 'gap':
            break
    s, y, m, R, rho, tau = state[:6]
    out = dict(kind=kind, u=u+dt, r=1/z, s=s, R=R, tau=tau,
               turn=turn, theta=theta, error=error, speed=None, energy=None, slope=None)
    if kind == 'source':
        a, _, A, _, Sigma, _, _ = points(state)
        lam = lam0*g
        limit = z/a
        rel = a*(limit**2-lam**2)/2
        slope = -dz/rel
        energy = (P0/g)*a*(limit**2+lam**2)/2
        speed = (limit**2-lam**2)/(limit**2+lam**2)
        assert abs(energy*slope-C0-arm*(dtheta+slope*a*lam)) < 1e-9
        assert abs(s-1/z) < 1e-12 and 0 < speed <= 1 and slope > 0
        out.update(speed=speed, energy=energy, slope=slope)
        if mu == 1:
            # First derivative of the hit age in the cosine deficit 1-mu.
            out['angular_delay'] = (TENSION+K0)**2*g*gint/(4*rel)
        for n in (1, 2):
            # Normalize the post-front terms by f*L_n, see front.md.
            response = energy/(C0*slope**(n+1))
            recoil = -A*(1+speed)*response/((n+1)*Sigma*s**3)
            if mu == 1:
                assert abs(response*slope**(n+2)-1) < 1e-9
                beta = (4/15 if n == 1 else 16/105)
                out['diffuse'+str(n)] = 3*sqrt(2)*response*beta/out['angular_delay']**1.5
            out['return'+str(n)] = response
            out['recoil'+str(n)] = recoil
    return out


def endpoint(mu, steps):
    # Continue the explicit control metric through a wall only for locating
    # the endpoint roots. First exits are checked again with trace().
    z, lam = 1/R0, launch_rate(mu)
    def rhs(z, lam, a, m):
        return a*(1+z*z*(1-m*z*z)-lam*lam)/2, a*z*(1-2*m*z*z)*lam
    for _, inp, stages, _, _ in steps:
        dt = inp[0]
        i, p = rhs(z, lam, *stages[0])
        j, q = rhs(z+i*dt/2, lam+p*dt/2, *stages[1])
        k, r = rhs(z+j*dt/2, lam+q*dt/2, *stages[2])
        l, s = rhs(z+k*dt, lam+r*dt, *stages[3])
        z += dt*(i+2*j+2*k+l)/6
        lam += dt*(p+2*q+2*r+s)/6
    return z


def root(steps, lo, hi, radius):
    goal = 1/radius
    assert endpoint(lo, steps) < goal < endpoint(hi, steps)
    for _ in range(38):
        mid = (lo+hi)/2
        if endpoint(mid, steps) < goal:
            lo = mid
        else:
            hi = mid
    return (lo+hi)/2


def solve(refine=1, path=ROOT/'launch.csv'):
    rows = launch(path)
    steps, closure = background(rows, refine)
    s, y, m, R, rho, tau, _, _, budget = steps[-1][-1]
    rays = {mu: trace(mu, steps) for mu in SPEEDS}
    radial = rays[1.]
    eps = 1e-4
    t1 = trace(1-eps, steps)['u']
    t2 = trace(1-2*eps, steps)['u']
    derivative = (4*t1-t2-3*radial['u'])/(2*eps)
    assert abs(derivative-radial['angular_delay']) < 1e-7
    threshold = root(steps, .63, .65, s)
    recapture = root(steps, .00001, .02, R)
    assert 0 < recapture < tanh(budget) < threshold
    for target, side, sign in ((threshold, 'source', 1), (recapture, 'receiver', -1)):
        adjacent = trace(target+sign*1e-8, steps)
        assert adjacent['kind'] == side and .51599 < adjacent['u'] <= .516
        assert trace(target-sign*1e-8, steps)['kind'] == 'gap'
    return dict(rays=rays, threshold=threshold, recapture=recapture,
                cap=tanh(budget), R=R, s=s, y=y, m=m, tau=tau, rho=rho, closure=closure)


def main():
    last = None
    for refine in (1, 2):
        row = solve(refine)
        print('substeps', refine)
        print('mu kind u r turn energy speed slope theta')
        for mu, ray in row['rays'].items():
            print(mu, ray['kind'], *('-' if ray[k] is None else format(ray[k], '.12g')
                                    for k in ('u','r','turn','energy','speed','slope','theta')))
            assert ray['error'] < 1e-9
        print('mu return1 recoil1 return2 recoil2')
        for mu, ray in row['rays'].items():
            if ray['kind'] == 'source':
                print(mu, *(format(ray[k], '.12g') for k in
                            ('return1','recoil1','return2','recoil2')))
        for key in ('angular_delay','diffuse1','diffuse2'):
            print(key, row['rays'][1][key])
        print('initial diffuse probe to source', (1-row['threshold']**2)**1.5)
        print('initial diffuse probe recaptured', 1-(1-row['recapture']**2)**1.5)
        assert .63986 < row['threshold'] < .63988
        assert .00725 < row['recapture'] < .00726
        for key in ('threshold', 'recapture', 'cap', 'R', 's', 'y', 'm', 'tau', 'rho', 'closure'):
            print(key, format(row[key], '.15g'))
        assert row['closure'] < 1e-9 and abs(row['rays'][1.]['u']-.2224506223) < 1e-9
        if last is not None:
            diffs = [abs(row[k]-last[k]) for k in row if k != 'rays']
            for mu in SPEEDS:
                ray, old = row['rays'][mu], last['rays'][mu]
                for key in ray:
                    if key == 'kind' or None in (ray[key], old[key]):
                        assert ray[key] == old[key]
                    else:
                        diffs.append(abs(ray[key]-old[key]))
            print('largest change', max(diffs))
            assert max(diffs) < 1e-8
        last = row


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Keep assertions enabled')
    main()
