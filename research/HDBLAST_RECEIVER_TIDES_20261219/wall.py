"""A linear, moving, perfectly absorbing receiver. NumPy with two null patches."""
from pathlib import Path
from functools import lru_cache
from types import SimpleNamespace
import argparse
import runpy
import numpy as np
from numpy.polynomial import chebyshev as ch

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT.parent / 'HDBLAST_UNEVEN_LAUNCH_20261219' / 'evolve.py'
launch = SimpleNamespace(**runpy.run_path(str(SOURCE)))
nodes, e, A, a, g, T6 = (launch.nodes, launch.e, launch.A, launch.a,
                          launch.g, launch.T6)
B = 9/8
CATCH = 2.4667481301482868
RETURN = 0.50490940702548449


def fixed_point(mapping, initial, tol=1e-14):
    z = initial
    for _ in range(120):
        z1 = mapping(z)
        if np.max(abs(z1-z)) < tol:
            return z1
        z = z1
    raise ArithmeticError("Picard iteration did not converge")


def source_background(t):
    s0 = launch.sigma0
    sig = s0*g/(8*s0+(g-8*s0)*np.exp(g*t))
    j = g-8*sig
    b, bt = A-2*e*sig, 2*e*j*sig
    mu = e**2*(A*A-b*b)
    return sig, j, b, bt, mu


def evaluator(n):
    s = -np.cos(np.pi*np.arange(n)/(n-1))
    inv = np.linalg.inv(ch.chebvander(s, n-1))

    def at(fraction):
        return ch.chebvander(2*fraction-1, n-1) @ inv
    return at


def integrator(u, y, at):
    """Integral along an incoming ray with fixed launch time d = u*y.

    At intermediate time t = u*q the second grid coordinate is y/q.
    Gauss-Legendre on q in [y,1] and tensor interpolation gives a fixed
    matrix with rows (u,y) and columns (t,d/t).
    """
    n = len(u)
    z, wt = np.polynomial.legendre.leggauss(n)
    q = y[:, None]+(1-y[:, None])*((1+z)/2)
    right = at(y[:, None]/q)*((1-y[:, None])*wt/2)[:, :, None]
    kernel = np.empty((n, n, n, n))
    for j in range(n):
        left = at(u[:, None]*q[j]/u[-1])
        kernel[:, j] = (left.transpose(0, 2, 1) @ right[j])*u[:, None, None]
    return kernel.reshape(n*n, n*n)


@lru_cache(maxsize=3)
def geometry(n, end):
    t, Q, Dt = nodes(n, end)
    u = t[:, None]
    sig, j, b, bt, mu = source_background(u)
    at = evaluator(n)

    def receiver_bg(state, rates=False):
        z, stored = state
        rad = stored*z**4
        J = np.sqrt((B+rad)**2-1-z*z+mu*z**4)
        y = B+rad+J
        if rates:
            return 1/z, rad, J, y/(z*b)
        return np.array([1/CATCH-Q@(y*J/b), Q@(2*e**3*b*sig*j/y)])

    bg = fixed_point(receiver_bg, np.array([0*u+1/CATCH, 0*u]))
    r, R, J, N = receiver_bg(bg, True)
    X = (r-e)/b

    # Inner patch runs up to the first ray sent back by the receiver.
    v, Qv, Dv = nodes(n, RETURN)
    r_diag = at(t/RETURN)
    # Integrate backwards to the solution of r(u=v,v)=e using the
    # background only. The end for v can exceed the active u range.
    bv = source_background(v[:, None])[2]
    muv = e**2*(A*A-bv*bv)

    def backwards(f):
        val = Qv@f
        return val-np.diag(val)[None, :]

    RI = fixed_point(lambda rr: e-backwards((1+rr**2-muv/rr**2)/(2*bv)),
                     np.full((n, n), e))
    JI = bv.T/(2*bv)*np.exp(-backwards((RI+muv/RI**3)/bv))
    ri, ji = r_diag@RI, r_diag@JI
    if abs(ri[0, -1]-CATCH) > 2e-9:
        raise ArithmeticError("Return ray missed the catch")

    # Outer reflected wedge. Time t on the receiver labels a ray, with
    # y=t/u. Grid collapses to the corner on the zero row.
    y, Qy, Dy = nodes(n, 1.)
    kernel = integrator(t, y, at)
    def inward(f):
        return (kernel@f.ravel()).reshape(n, n)
    foot = at(u*y/end)
    def start(z):
        return (foot@z)[:, :, 0]
    ro = fixed_point(lambda rr: start(r)-inward((1+rr**2-mu/rr**2)/(2*b)),
                     start(r), 4e-14)
    jo = start(N*N*b/2)/b*np.exp(-inward((ro+mu/ro**3)/b))
    if np.max(abs(ro[:, 0]-ri[:, -1])) > 2e-7:
        raise ArithmeticError("Nonmatching patches")

    def radial(pair):
        inside, outside = pair
        tmp = (inside*ji)@Qv.T
        tmp -= np.sum(tmp*r_diag, axis=1)[:, None]
        return np.hstack([tmp, tmp[:, -1:]+((outside*jo)*u)@Qy.T])

    return (u, Q, Dt, r, R, J, N, X, np.hstack([ri, ro]), radial,
            inward, start, jo, Dy)


def solve(n=31, ell=2, rate=1., end=T6, gamma=None):
    """gamma=None is a perfect fluid. gamma >= 0 uses the gas for ell=2."""
    if gamma is not None and (ell != 2 or not 0 <= gamma < np.inf):
        raise ValueError("Gas closure requires ell=2 and finite nonnegative gamma")
    if n < 15:
        raise ValueError("Use at least 15 nodes per coordinate")
    src, _ = launch.solve(n, ell, rate, end)
    (u, Q, Dt, r, R, J, N, X, radius, radial,
     inward, start, jo, Dy) = geometry(n, end)

    def rad(f):
        return radial((f[:, :n], f[:, n:]))

    def edge(f):
        return f[:, -1:]

    def get(k):
        return src[k][:, None]

    L = ell*(ell+2)
    sig, j, b, bt, mu = source_background(u)
    x = (radius-e)/b
    p, s = b/radius, bt*x/radius
    H = (1+radius**2-mu/radius**2)/b**2+2*bt*x/b
    Hx = 2*(radius+mu/radius**3+bt)/b
    Xp = (N**2-edge(H))/2
    theta, q, nu, F, Z = map(get, ('theta', 'q', 'nu', 'F', 'Z'))
    kappa = (L-3)*get('X')/e**2
    psi0 = (launch.c*kappa-get('E')/2)*e**2/(L-3)
    qt = -2*theta+(8*sig+j/2)*q-F
    ax0 = (theta+kappa)/3+(b/(2*e)-2*sig)*q
    ax0t = Dt@ax0
    vol = -nu/3+e*x/radius*ax0
    Ax = ax0*(e/radius)**2
    Au = theta/3+(ax0t-s*ax0)*e*x/radius
    Axu = (ax0t-2*s*ax0)*(e/radius)**2
    Avp = edge(Au)+Xp*edge(Ax)
    mx0 = -2*(F-kappa-10*sig*q)-(a+10*sig)*q+qt
    I0 = q/2-get('bk')
    V0 = Z/e**2-get('G')/2
    pw = b/r

    if gamma is not None:
        # Integrate the linear damping term implicitly.
        propagator = np.linalg.solve(np.eye(n)+Q*(N*(2*J+gamma)).T, Q)

    def step(vec, output=False):
        G = vec[:, :-3]
        d, M, Pi = np.split(vec[:, -3:], 3, axis=1)
        psix = Ax+(L/3)*G
        psi = psi0+rad(psix)
        I = (I0*e**3+rad(2*radius**3*(psix-G)))/radius**3
        w = -2*radius**2*rad(I/radius**2)
        wx = 2*p*w-2*I
        S = (wx+p*w+psi)/(2*radius**2)-(1.5*s-.75*H*p)*G
        V = (V0*e**1.5+rad(S*radius**1.5))/radius**1.5
        rhs = S-1.5*p*V+Hx*G/2
        mx = (mx0*e**3+rad(radius**3*(L*wx/radius**2+6*Axu
                  +(-3*Hx+6*s)*Ax+6*p*Au)))/radius**3
        m = -q+rad(mx)
        Gwall = 2*(edge(V)+(d-edge(w)+N*Pi)/r**2)/N**2
        shear = N*r*r*edge(G)-Pi
        drive = M+4*R*shear
        if gamma is None:
            newPi = 0*Pi
        else:
            newPi = propagator@(-.4*N*drive)
        alpha = M-edge(I)+pw*d
        delta = J*(M-edge(I))+(N**2*edge(Ax)-Avp-L*edge(w)/(3*r**2)
                    +pw*edge(m)/2+((L-3)/(3*r**2)+2*mu/r**4)*d)/N
        dp = N**2*alpha-(edge(m)+edge(Hx)*d)/2
        Mp = -3*N*J*M-N*(delta+4*R*alpha-2*(L-3)*Pi/(3*r**2))
        if not output:
            return np.hstack([Q@rhs[:, :n], start(Gwall)+inward(rhs[:, n:]),
                              Q@dp, Q@Mp, newPi])

        T = Q@(N*alpha)
        tau = Q@N
        rho = sig*j*(e/r)**3
        drho = sig*(e/r)**3*(F-8*sig*q-3*j*(edge(vol)+nu/3))
        h = (nu+3*psi0)/L+rad(G)
        P = edge(psi)+pw*d
        E4 = (alpha-(Dt@shear)/N-P+J*shear)/2
        gx = np.zeros_like(u)
        gx[1:] = (G[:, n:]@Dy.T)[1:, -1:]/(u[1:]*edge(jo)[1:])
        Wplus = -r*r*N*N*(gx+2*pw*edge(G))
        Wminus = Wplus+4*(drive+(Dt@Pi)/N-J*Pi)
        Pgeo = P-J*T
        hgeo = edge(h)-Q@((N*T+edge(w)-d)/r**2)
        dgeo = delta-(2*rho/N**2-4*J*R)*T
        vgeo = np.divide(M, 4*R, out=np.zeros_like(M), where=R>0)+T
        R3geo = 4*(L-3)*Pgeo/r**2
        R4bg = 12*(B*B-1-R*R-rho/N**2)
        R4geo = (-24*R*delta-12*(drho-rho*(3*pw*d+2*alpha))/N**2
                 -(Dt@R4bg)*T/N)
        # Radial derivatives at the first returning ray, one-sided.
        # The outer patch is collapsed at u=0. Avoid differentiating it
        # there and compare jumps only away from the tip.
        def seam_data(sl, index):
            rr = radius[1:, sl]
            jac = x[1:, sl]@Dy.T

            def derivative(z):
                return (z@Dy.T)/jac

            beam = G[1:, sl]
            tide = -rr**2*derivative(beam)-2*b[1:]*rr*beam
            return tide[:, index], derivative(tide)[:, index]

        wi, ki = seam_data(slice(n), -1)
        wo, ko = seam_data(slice(n, 2*n), 0)
        # Front slope in source-normalized affine coordinates.
        chi = 1/N[0, 0]
        A1 = (-24*launch.sigma0*chi**3*e/(5*b[0, 0])*np.sqrt(CATCH/e)
              *(1-(e/CATCH)**2.5))
        jump0 = 2*chi**3*A1
        jump_exact = jump0*(jo[0, 0]/jo[:, 0:1])**3*np.sqrt(radius[:, n:n+1]/CATCH)
        jump_grid = np.r_[jump0, ko-ki][:, None]
        w_seam = np.r_[0., wo-wi][:, None]
        geodesic = -(Dt@(shear-T))/N
        out = dict(u=u, tau=tau, N=N, r=r, X=X, d=d, alpha=alpha, J=J,
                   H=H, Hx=Hx, m=m, mx=mx, psi=psi, psix=psix, w=w, wx=wx,
                   h=h, G=G, rho=rho, drho=drho, b=b, mu=mu, R=R,
                   delta=delta, M=M, T=T, E4=E4, geodesic=geodesic, Wplus=Wplus, Wminus=Wminus,
                   Wgap=get('Wgap'), F=F, shear=shear, Pi=Pi, Pgeo=Pgeo, hgeo=hgeo,
                   dgeo=dgeo, vgeo=vgeo, R3geo=R3geo, R4geo=R4geo,
                   jump_grid=jump_grid, jump_exact=jump_exact, w_seam=w_seam,
                   gwall_error=edge(G)-Gwall, seam=G[:, n:n+1]-G[:, n-1:n],
                   emitter=np.sum(G[:, :n]*evaluator(n)(u.ravel()/RETURN),
                                  axis=1)[:, None]-get('G'))
        return {k:edge(f).ravel() for k, f in out.items()}

    vec = fixed_point(step, np.zeros((n, 2*n+3)), 5e-14)
    return step(vec, True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--n', type=int, default=31)
    cli.add_argument('--ell', type=int, default=2)
    cli.add_argument('--rate', type=float, default=1.)
    cli.add_argument('--gamma', type=float, help='gas quadrupole relaxation rate')
    cli.add_argument('--save')
    args = cli.parse_args()
    out = solve(args.n, args.ell, args.rate, gamma=args.gamma)
    for k, y in out.items():
        print(k, '%.14g' % (max(abs(y)) if k in ['gwall_error', 'seam', 'emitter'] else y[-1]))
    if args.save:
        np.savez(args.save, **out)
