"""First return to the emitting layer. Affine metric calculation with NumPy."""
import argparse
from functools import lru_cache
from pathlib import Path
from types import SimpleNamespace
import runpy
import numpy as np

BASE = Path(__file__).resolve().parent.parent
wall = SimpleNamespace(**runpy.run_path(str(BASE / 'HDBLAST_RECEIVER_TIDES_20261219' / 'wall.py')))
e, A, a, g = wall.e, wall.A, wall.a, wall.g
c, d = A/e, A/e-a
RET = wall.RETURN
END = .789100030149147
nodes, evaluate = wall.nodes, wall.evaluator
bg, iterate = wall.source_background, wall.fixed_point


def diag(z):
    return np.diag(z)[:, None]


def triangle(n, start, end):
    t, q, deriv = nodes(n, end-start)
    t = t[:, None]+start
    sigma, j, b, bt, mu = bg(t)

    def integral(z):
        # Radial primitive from the emitter (the diagonal).
        y = z@q.T
        return y-diag(y)

    def up(z):
        return integral(z.T).T

    R = iterate(lambda r: e-up((1+r*r-mu/r**2)/(2*b)), np.full((n, n), e))
    jac = b.T/(2*b)*np.exp(-up((R+mu/R**3)/b))
    outer = gap(R, jac, t)
    z = np.arctan(e)+(t-t.T)/(2*A)
    r = np.tan(z)
    h = (1+r**2)/A**2
    inner = (r, h, -2*r/A, h/2, -A/r, 0.)
    return t, q, deriv, integral, outer, inner


def gap(R, jac, t):
    sig, j, b, bt, mu = bg(t)
    x = (R-e)/b
    H = (1+R**2-mu/R**2)/b**2+2*bt*x/b
    Hx = 2*(R+mu/R**3+bt)/b
    return R, H, Hx, jac, b/R, bt*x/R


def transport(geometry, integral, L, G, ax0=0., psi0=0., i0=0., v0=0.):
    """Right side along an incoming characteristic. The radial derivative is eliminated."""
    R, H, Hx, jac, p, s = geometry

    def rad(f):
        return integral(f*jac)

    psix = ax0*(e/R)**2+(L/3)*G
    psi = psi0+rad(psix)
    I = (i0*e**3+rad(2*R**3*(psix-G)))/R**3
    w = -2*R**2*rad(I/R**2)
    src = (3*p*w-2*I+psi)/(2*R**2)-1.5*(s-.5*H*p)*G
    V = (v0*e**1.5+rad(src*R**1.5))/R**1.5
    return src-1.5*p*V+.5*Hx*G


def surface(geom, ell, rate, incoming=None, target=None, extra=None):
    """Retarded triangles. No echo uses the launch data. Echo uses difference data."""
    t, Q, Dt, radial, outer, inner = geom
    n = len(t)
    L = ell*(ell+2)
    lam, D = L/e**2, (L-3)/e**2
    sig, j, b, bt, mu = bg(t)
    initial = np.zeros(7)
    if incoming is None:
        initial[5] = 1.
        incoming = np.zeros(n)

    def step(z, trace=False):
        q, theta, kap, bk, nu, F, psi = z[:, :7].T[:, :, None]
        if target is not None:
            # Power matched by an external local modulation.
            F = target[:, None]/sig-(j-8*sig)*(q-j*(Q@q)/2)
        if extra is not None:
            F = F + extra[:, None]
        G, C = z[:, 7:7+n], z[:, 7+n:]
        K = e**2*diag(G-C)/2
        Z = e**2*diag(G+C)/2
        if trace:
            def tide(H, face):
                return -e**2*diag(H@Dt.T/face[3]+2*face[4]*H)
            wg = tide(G, outer)
            zc = tide(C, inner)
            E = 2*(c*kap-D*psi)
            M = -2*(D*K+kap)/3
            P = 2*(D*Z+theta+3*c*bk)/3
            wc = 1.5/D*(E+(3*c-2*a)*M-2*d*P+2*Dt@(M-P))
            other = 1.5/D*(E+(3*c-2*a)*M+2*d*P-2*Dt@(M+P))
            clock = -.5*(Q@q)
            qa = q+j*clock
            power = sig*((j-8*sig)*qa+F)
            patch = power-nu*sig*j
            electric = (-q/2-Dt@Z-psi)/2
            ycore = (E+3*c*M)/(2*D)
            gauss = (wc+zc+6*ycore)/8+d*K/2
            data = dict(electric=electric, electric_error=electric-gauss, u=t, q=q, theta=theta, kappa=kap, X=kap/D, bk=bk, nu=nu,
                        F=F, psi=psi, K=K, Z=Z, E=E, M=M, P=P, Wgap=wg, Wcore=wc,
                        inward_core=zc, opposite=zc+sig*(18*K-24*Z),
                        clock=clock, qage=qa, power=power, patch=patch,
                        gap_error=wg-wc-sig*(18*K+24*Z), core_error=other-zc)
            return {k:v.ravel() for k, v in data.items()}, G

        derivatives = np.hstack((
            -2*theta+(8*sig+j/2)*q-F, lam*q/2+(5*c+a)*kap-3*c*F-2*D*psi,
            -lam*bk-d*theta, F-5*kap/3-2*D*K/3-d*q/2,
            -theta, rate*(nu/4-z[:, 5:6]), (theta+lam*Z)/3))
        gp = transport(outer, radial, L, G, (theta+kap)/3+(b/(2*e)-2*sig)*q,
                       psi, q/2-bk, Z/e**2-diag(G)/2)
        cp = transport(inner, radial, L, C, (theta-kap)/3-c*q/2,
                       psi, q/2+bk, Z/e**2-diag(C)/2)
        return np.hstack((initial+Q@derivatives, incoming+Q@gp, Q@cp))

    tol = 6e-14 if initial[5] else 2e-18
    state = iterate(step, np.zeros((n, 2*n+7)), tol)
    return step(state, True)


@lru_cache(maxsize=4)
def meshes(n, end):
    """Reference, pre-encounter strip, and post-encounter triangles."""
    ref = triangle(n, 0., end)
    post = triangle(n, RET, end)
    t, Q, _ = nodes(n, RET)
    t = t[:, None]
    v = post[0].ravel()
    at = evaluate(n)
    radius, jac = ref[4][0], ref[4][3]
    rv = at(v/end)
    R = at(t.ravel()/end)@radius@rv.T
    jac = at(t.ravel()/end)@jac@rv.T
    strip = gap(R, jac, t)

    # Intersect the incoming rays with the expanding wall using a
    # monotone crossing, on a short independently parametrized interval.
    span = .105
    times, _, _, rw, *_ = wall.geometry(n, span)
    lo, hi = np.zeros(n), np.full(n, span)
    def mismatch(s):
        return np.sum((at(s/end)@radius)*rv, axis=1)-(at(s/span)@rw).ravel()
    if max(mismatch(hi)) >= 0 or min(mismatch(lo)) < -1e-10:
        raise ArithmeticError("Wall crossing out of range")
    for _ in range(55):
        mid = (lo+hi)/2
        mask = mismatch(mid) > 0
        lo, hi = np.where(mask, mid, lo), np.where(mask, hi, mid)
    s = (lo+hi)/2
    s[0] = 0.
    if np.max(abs(mismatch(s))) > 1e-10:
        raise ArithmeticError("Wall intersection residual")
    qfoot = at(s/RET)@Q

    def integrate(f):
        return Q@f-np.sum(qfoot*f.T, axis=1)

    def wall_data(z):
        return at(s/span)@z

    def sample(z):
        return np.sum((at(s/end)@z)*rv, axis=1)

    return ref, post, strip, s, span, integrate, sample, wall_data, rv


def solve(n=29, ell=2, rate=1., gamma=None, end=END):
    """Return three tables on the same late times: difference, reference, physical."""
    if (not RET < end <= END or not 19 <= n <= 55 or int(ell) != ell or
            ell < 2 or not 0 < rate <= 5):
        raise ValueError("Use RET < end <= END, 19..55 nodes, ell>=2 and 0<rate<=5")
    ref, post, strip, s, span, integ, sample, wall_data, rv = meshes(n, end)
    early = wall.solve(n, ell, rate, span, gamma)
    isolated, G = surface(ref, ell, rate)
    # The incoming characteristic intersects the boundary before any
    # feedback affects that boundary. Subtract the smooth continuation.
    launch = wall_data(early['G'])-sample(G)
    if abs(launch[0]) > 2e-11:
        raise ArithmeticError("Incompatible corner")
    launch[0] = 0.
    radial = lambda f: f@post[1].T
    def step(z):
        return launch+integ(transport(strip, radial, ell*(ell+2), z))
    through = iterate(step, np.zeros((n, n)), 2e-18)
    change, _ = surface(post, ell, rate, through[-1])
    baseline = {k:rv@z for k, z in isolated.items()}
    physical = {k:baseline[k]+change[k] for k in baseline}
    physical['u'] = change['u']
    change['foot'] = s
    change['wall_age'] = wall_data(early['tau'])
    change['wall_radius'] = wall_data(early['r'])
    change['incoming'] = through[-1]
    change['boundary'] = launch
    return change, baseline, physical


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--ell', type=int, default=2)
    p.add_argument('--rate', type=float, default=1.)
    p.add_argument('--gamma', type=float)
    p.add_argument('--end', type=float, default=END)
    p.add_argument('--n', type=int, default=29)
    args = p.parse_args()
    delta, base, actual = solve(**vars(args))
    print('field      no reply       with reply      difference')
    for key in base:
        if key != 'u':
            print('%-13s % .12g % .12g % .12g' % (key, base[key][-1], actual[key][-1], delta[key][-1]))
    for key in ['u','foot','wall_age','wall_radius']:
        print(key, delta[key][-1])
