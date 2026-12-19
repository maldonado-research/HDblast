"""Retarded linear characteristic response of a stiff HDblast emitter.

NumPy only. Chebyshev integration in the launch and return labels. No change
of the unperturbed clocks or receiver. See evolution.md for the derivation.
"""
import argparse
from pathlib import Path
import numpy as np
from numpy.polynomial import chebyshev as ch

T6 = 0.436969434986941768
e = 1.8
A = np.hypot(1., e)
c, a = A/e, e/A
d, g = c-a, 3*c-a
sigma0 = (A-np.sqrt(A*A-8/e**2))/(2*e)


def nodes(n, T):
    y = -np.cos(np.pi*np.arange(n)/(n-1))
    poly = ch.chebvander(y, n-1)
    inv = np.linalg.inv(poly)
    Q = ch.chebvander(y, n) @ ch.chebint(inv, lbnd=-1, axis=0) * (T/2)
    diff = poly[:, :-1] @ ch.chebder(inv, axis=0) * (2/T)
    return (1+y)*T/2, Q, diff


def solve(n=25, ell=2, rate=1., T=T6, frozen=False):
    if ell < 2 or int(ell) != ell or not 0 < T <= T6 or not 0 < rate or n < 7:
        raise ValueError("Use ell >= 2, 0 < end <= T6, positive rate and n >= 7")
    L = ell*(ell+2)
    lam, D = L/e**2, (L-3)/e**2
    t, Q, Dt = nodes(n, T)
    diag = np.diag

    def row(z):
        """Integrate a function of (t,v) from v=t to v, at fixed t."""
        y = z @ Q.T
        return y-diag(y)[:, None]

    def col(z):
        """Integrate from t=v to t, at fixed v."""
        return row(z.T).T

    sigma = sigma0*g/(8*sigma0+(g-8*sigma0)*np.exp(g*t[:, None]))
    j = g-8*sigma
    b, bt = A-2*e*sigma, 2*e*j*sigma
    mu = e**2*(A*A-b*b)
    R = np.full((n, n), e)
    for _ in range(80):
        nxt = e-col((1+R*R-mu/R**2)/(2*b))
        err = np.max(abs(nxt-R))
        R = nxt
        if err < 2e-15:
            break
    assert err < 1e-13 and np.min(R) > 1
    x = (R-e)/b
    J = b.T/(2*b)*np.exp(-col((R+mu/R**3)/b))
    p, s = b/R, bt*x/R
    H = (1+R*R-mu/R**2)/b**2 + 2*bt*x/b
    Hx = 2*(R+mu/R**3+bt)/b
    zeta = np.arctan(e)-(t[None, :]-t[:, None])/(2*A)
    radius_plus = R
    radius_minus = np.tan(zeta)

    def geometry(sign):
        if sign == 1:
            return (radius_plus, H, Hx, J, p, s, sigma)
        Rm = radius_minus
        Hm = (1+Rm**2)/A**2
        return Rm, Hm, -2*Rm/A, Hm/2, -A/Rm, 0., 0.

    def face(sign, G, reconstruct=False):
        # x points away from the emitter on EACH side.
        R, lapse, slope, jac, expansion, strain, density = geometry(sign)
        def rad(z):
            return row(z*jac)

        # Solve the null constraints, then the angular evolution equation.
        Ax = ((theta+sign*kappa)/3-2*density*q
              +diag(expansion)[:, None]*q/2)*(e/R)**2
        psix = Ax+(L/3)*G
        psi = psi0+rad(psix)
        I = ((q/2-sign*bk)*e**3+rad(2*R**3*(psix-G)))/R**3
        w = -2*R**2*rad(I/R**2)
        wx = 2*expansion*w-2*I
        S = ((wx+expansion*w+psi)/(2*R**2)
             -(1.5*strain-.75*lapse*expansion)*G)
        V = ((Z/e**2-diag(G)[:, None]/2)*e**1.5+rad(S*R**1.5))/R**1.5
        if not reconstruct:
            return Q@(S-1.5*expansion*V+slope*G/2)

        def dx(z):
            return (z@Dt.T)/jac

        def du(z):
            return Dt@z+lapse*dx(z)/2

        h = h0+rad(G)
        volume = psi-L*h/3
        mx0 = (-2*(sign*(F-kappa)-10*density*q)
               -(sign*a+10*density)*q+qt)
        mx = (mx0*e**3+rad(R**3*(L*wx/R**2+6*du(Ax)
                       +(-3*slope+6*strain)*Ax+6*expansion*du(volume))))/R**3
        m = -q+rad(mx)
        rho = density*j*(e/R)**3
        delta_rho = density*(e/R)**3*(F-8*density*q-3*j*(volume+nu/3))
        grid = dict(ell=ell, D=Dt, J=jac, H=lapse, m=m, w=w, psi=psi,
                    h=h, R=R, rho=rho, delta_rho=delta_rho, t=t)
        W = -e**2*diag(dx(G)+2*expansion*G)[:, None]
        return W, grid

    # The seventh surface variable is the angular conformal coefficient.
    state = np.zeros((n, 7))
    initial = np.array([0., 0., 0., 0., 0., 1., 0.])
    state[:] = initial
    G = np.zeros_like(x)
    core = np.zeros_like(x)
    for it in range(100):
        q, theta, kappa, bk, nu, F, psi0 = state.T[:, :, None]
        h0 = (nu+3*psi0)/L
        out = e**2*diag(G)[:, None]
        inward = e**2*diag(core)[:, None]
        K, Z = (out-inward)/2, (out+inward)/2
        if frozen:
            K, Z = -kappa/D, -(theta+3*c*bk)/D
            psi0 = c*kappa/D
        qt = -2*theta+(8*sigma+j/2)*q-F
        rhs = np.hstack([qt, lam*q/2+(5*c+a)*kappa-3*c*F-2*D*psi0,
                         -lam*bk-d*theta, F-5*kappa/3-2*D*K/3-d*q/2,
                         -theta, rate*(nu/4-F), (theta+lam*Z)/3])
        trial = initial+Q@rhs
        gn = G if frozen else face(1, G)
        cn = core if frozen else face(-1, core)
        residual = max(np.max(abs(l-r)) for l, r in
                       ((trial, state), (gn, G), (cn, core)))
        if residual < 4e-15:
            break
        state, G, core = trial, gn, cn
    if not residual < 1e-13:
        raise ArithmeticError("Iteration did not converge for these parameters")
    # Frozen is a surface-only counterfactual, never a matched spacetime.
    if frozen:
        return dict(t=t, X=kappa.ravel()/D, K=K.ravel(), Z=Z.ravel()), None
    # Reconstruct the metrics and check two independent null projections.
    E = 2*(c*kappa-D*psi0)
    M = -2*(D*K+kappa)/3
    P = 2*(D*Z+theta+3*c*bk)/3
    Wgap, grid = face(1, G, True)
    Wleft, inner = face(-1, core, True)
    Wcore = (1.5/D)*(E+(3*c-2*a)*M-2*d*P+2*Dt@(M-P))
    Wother = (1.5/D)*(E+(3*c-2*a)*M+2*d*P-2*Dt@(M+P))
    mismatch = Wgap-Wcore-sigma*(18*K+24*Z)
    traces = dict(t=t, F=F, X=kappa/D, q=q, theta=theta, bk=bk, nu=nu,
                  E=E, M=M, P=P, K=K, Z=Z, G=diag(G), Wgap=Wgap,
                  Wcore=Wcore, mismatch=mismatch, drive=(d*E+lam*M)/D,
                  core_error=Wleft-Wother)
    return {k:v.ravel() for k, v in traces.items()}, (grid, inner)


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--save', help='Write metric arrays to NPZ for check.py')
    cli.add_argument('--n', type=int, default=25)
    cli.add_argument('--ell', type=int, default=2)
    cli.add_argument('--rate', type=float, default=1.)
    cli.add_argument('--end', type=float, default=T6)
    args = cli.parse_args()
    r, grid = solve(args.n, args.ell, args.rate, args.end)
    for k, v in r.items():
        print(k, '%.14g' % v[-1])
    print('max junction residual', max(abs(r['mismatch'])))
    if args.save:
        np.savez(args.save, **grid[0])
        path = Path(args.save)
        np.savez(path.with_name('core-'+path.name), **grid[1])
