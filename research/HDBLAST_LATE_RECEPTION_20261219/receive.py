"""Metric propagation through the first reception of the changed emission.

The two time intervals share the Israel and affine radial equations of
HDBLAST_RECEIVER_TIDES_20261219/wall.py. NumPy, no differential solver.
"""
from functools import lru_cache
from pathlib import Path
from types import SimpleNamespace
import runpy
import numpy as np

BASE = Path(__file__).resolve().parent.parent
echo = SimpleNamespace(**runpy.run_path(str(BASE/'HDBLAST_FIRST_ECHO_20261219'/'echo.py')))
wall, e, a, c = echo.wall, echo.e, echo.a, echo.c
B, RET = wall.B, echo.RET
nodes, bg, at_nodes = echo.nodes, echo.bg, echo.evaluate
iterate = echo.iterate


def moving_kernel(u, y, foot):
    """Primitive at fixed departure label d on the old part of the gap."""
    n = len(y)
    at = at_nodes(n)
    z, wt = np.polynomial.legendre.leggauss(n)
    t = (u-RET)/(u[-1, 0]-RET)*(1+z)/2
    a_time = at(t)
    s = a_time@foot
    kernel = np.empty((n, n, n, n))
    for i in range(n):
        d = foot[i]+(RET-foot[i])*y
        w = (d[:, None]-s[i])/(RET-s[i])
        if w.min() < -1e-10 or w.max() > 1+1e-10:
            raise ArithmeticError('Point outside patch')
        kernel[i] = (a_time[i].T@((wt/2)[:, None]*at(w)))*(u[i]-RET)
    return kernel.reshape(n*n, n*n)


@lru_cache(maxsize=2)
def meshes(n, end):
    """Keep the returning characteristic from the turnover as a patch edge."""
    early = wall.geometry(n, RET)
    prev, r0, rad0, grid0, jac0 = (early[i] for i in (0,3,4,8,12))
    dt, Q, Dt = nodes(n, end-RET)
    u = RET+dt[:, None]
    sig, j, b, bt, mu = bg(u)
    at = at_nodes(n)
    y, Qy, Dy = nodes(n, 1.)
    z0, Y0 = 1/r0[-1,0], rad0[-1,0]*r0[-1,0]**4

    def background(values, output=False):
        z, Y = values.T[:, :, None]
        R = Y*z**4
        J = np.sqrt((B+R)**2-1-z**2+mu*z**4)
        k = B+R+J
        if output:
            return 1/z, R, J, k/(z*b)
        return np.hstack([z0-Q@(k*J/b), Y0+Q@(2*e**3*b*sig*j/k)])

    data = iterate(background, np.tile([z0, Y0], (n,1)), 1e-13)
    r, R, J, N = background(data, True)
    X = (r-e)/b
    foot = echo.meshes(n, end)[3]
    old_ray = foot[:, None]+(RET-foot[:, None])*y
    old_map = at(old_ray/RET)
    new_map = at(dt[:, None]*y/(end-RET))

    def old_start(v):
        return old_map@v

    def new_start(v):
        return (new_map@v)[:, :, 0]

    k_old = moving_kernel(u, y, foot)
    k_new = wall.integrator(dt, y, at)

    def old(f):
        return (k_old@f.ravel()).reshape(n,n)

    def new(f):
        return (k_new@f.ravel()).reshape(n,n)

    # Inverse radius is smoother on the new wedge.
    def radii(op, inv):
        z = iterate(lambda q: inv+op((1+q*q-mu*q**4)/(2*b)), inv, 2e-15)
        return 1/z

    ri = radii(old, old_start(1/grid0[-1,n:]))
    ro = radii(new, new_start(1/r))
    ji = old_start(jac0[-1]*bg(RET)[2])/b*np.exp(-old((ri+mu/ri**3)/b))
    jo = new_start(N*N*b/2)/b*np.exp(-new((ro+mu/ro**3)/b))
    weight = np.hstack([ji*(RET-foot[:,None]), jo*dt[:,None]])

    def radial(f):
        inner = (weight[:,:n]*f[:,:n])@Qy.T
        outer = (weight[:,n:]*f[:,n:])@Qy.T
        return np.hstack([inner, inner[:, -1:]+outer])

    radii_all = np.hstack([ri, ro])
    err = max(np.max(abs(ri[:,0]-e)), np.max(abs(ri[:,-1]-ro[:,0])),
              np.max(abs(ji[:,-1]-jo[:,0])),
              np.max(abs(e+b*radial(np.ones_like(radii_all))-radii_all)))
    if err > 1e-5:
        raise ArithmeticError(('Radial grid mismatch',err))

    def evolve(Gwall, rhs, first):
        return np.hstack([old_start(first)+old(rhs[:, :n]),
                          new_start(Gwall)+new(rhs[:, n:])])

    return (u, Q, Dt, r, R, J, N, X, radii_all, radial, evolve, jo, Dy, err)


def earlier(n):
    u, Q, Dt, r, R, J, N, X, radii, rad, inward, start, jo, Dy = wall.geometry(n, RET)

    def radial(f):
        return rad((f[:, :n], f[:, n:]))

    def evolve(Gwall, rhs, first):
        return np.hstack([Q@rhs[:, :n], start(Gwall)+inward(rhs[:, n:])])

    return u, Q, Dt, r, R, J, N, X, radii, radial, evolve, jo, Dy, 0.


def response(mesh, src, ell, gamma, prior=None, small=False):
    u, Q, Dt, r, R, J, N, X, radius, rad, evolve, jo, Dy, err = mesh
    n = u.size
    g0 = np.zeros(n) if prior is None else prior['last']
    def initial(key):
        return 0. if prior is None else prior[key][-1]
    def edge(f):
        return f[:, -1:]
    def get(k):
        return src[k][:, None]
    L = ell*(ell+2)
    sig, j, b, bt, mu = bg(u)
    x = (radius-e)/b
    p, s = b/radius, bt*x/radius
    H = (1+radius**2-mu/radius**2)/b**2+2*bt*x/b
    Hx = 2*(radius+mu/radius**3+bt)/b
    Xp = (N**2-edge(H))/2
    theta, q, nu, F, Z = map(get, ('theta', 'q', 'nu', 'F', 'Z'))
    kappa = get("kappa")
    psi0 = (c*kappa-get('E')/2)*e**2/(L-3)
    qt = -2*theta+(8*sig+j/2)*q-F
    ax0 = (theta+kappa)/3+(b/(2*e)-2*sig)*q
    # Use the layer equations instead of differentiating the small signal.
    ax0t = ((L/e**2*(q/2-get('bk'))+(5*c+a)*kappa-3*c*F
             -2*(L-3)*psi0/e**2-(c-a)*theta)/3
             +(b/(2*e)-2*sig)*qt+3*j*sig*q)
    vol = -nu/3+e*x/radius*ax0
    Ax = ax0*(e/radius)**2
    Au = theta/3+(ax0t-s*ax0)*e*x/radius
    Axu = (ax0t-2*s*ax0)*(e/radius)**2
    Avp = edge(Au)+Xp*edge(Ax)
    mx0 = -2*(F-kappa-10*sig*q)-(a+10*sig)*q+qt
    I0 = q/2-get('bk')
    V0 = Z/e**2-(get('K')+Z)/(2*e**2)
    pw = b/r

    if gamma is not None:
        # Integrate the linear damping term implicitly.
        pi_system = np.eye(n)+Q*(N*(2*J+gamma)).T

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
            newPi = np.linalg.solve(pi_system, initial("Pi")+Q@(-.4*N*drive))
        alpha = M-edge(I)+pw*d
        delta = J*(M-edge(I))+(N**2*edge(Ax)-Avp-L*edge(w)/(3*r**2)
                    +pw*edge(m)/2+((L-3)/(3*r**2)+2*mu/r**4)*d)/N
        dp = N**2*alpha-(edge(m)+edge(Hx)*d)/2
        Mp = -3*N*J*M-N*(delta+4*R*alpha-2*(L-3)*Pi/(3*r**2))
        if not output:
            return np.hstack([evolve(Gwall, rhs, g0),
                              initial("d")+Q@dp, initial("M")+Q@Mp, newPi])

        T = initial("T")+Q@(N*alpha)
        tau = initial("tau")+Q@N
        rho = sig*j*(e/r)**3
        drho = sig*(e/r)**3*(F-8*sig*q-3*j*(edge(vol)+nu/3))
        h = (nu+3*psi0)/L+rad(G)
        P = edge(psi)+pw*d
        E4 = (alpha-(Dt@shear)/N-P+J*shear)/2
        gx = np.zeros_like(u)
        gx[1:] = (G[:, n:]@Dy.T)[1:, -1:]/((u[1:]-u[0])*edge(jo)[1:])
        Wplus = -r*r*N*N*(gx+2*pw*edge(G))
        Wplus[0] = initial("Wplus")
        Wminus = Wplus+4*(drive+(Dt@Pi)/N-J*Pi)
        Pgeo = P-J*T
        hgeo = edge(h)+initial("shift")-Q@((N*T+edge(w)-d)/r**2)
        dgeo = delta-(2*rho/N**2-4*J*R)*T
        vgeo = np.divide(M, 4*R, out=np.zeros_like(M), where=R>0)+T
        R3geo = 4*(L-3)*Pgeo/r**2
        R4bg = 12*(B*B-1-R*R-rho/N**2)
        R4geo = (-24*R*delta-12*(drho-rho*(3*pw*d+2*alpha))/N**2
                 -(Dt@R4bg)*T/N)
        # Two incident streams. Measured per physical area and proper time.
        Q0 = 2*rho/N**2
        lag = T/N
        hd = N*J
        logN = N*(B-3*R)-edge(Hx)/2
        rate0 = 8*sig-j
        fraction = drho/rho-3*pw*d-2*alpha-(rate0-3*hd-2*logN)*lag
        flux = Q0*fraction
        source = get('power')/(sig*j)
        sample = rate0*(get('clock')-lag)
        beam = -3*Pgeo+L*edge(h)-nu
        redshift = -q-2*alpha+2*logN*lag
        Vgeo = 3*Pgeo-L*hgeo
        Mgeo = M+4*R*T
        energy = ((Dt@dgeo)/N+4*J*dgeo+4*R*(Dt@Vgeo)/(3*N)
                  -L*Mgeo/(3*r**2)-flux)
        Hxx = 2-6*mu/r**4
        temporal = (Dt@alpha)/N-(B-3*R)*alpha+3*delta+(edge(mx)+Hxx*d)/(2*N)
        out = dict(u=u, tau=tau, N=N, r=r, X=X, d=d, alpha=alpha, J=J,
                   H=H, Hx=Hx, m=m, mx=mx, psi=psi, psix=psix, w=w, wx=wx, I=I,
                   h=h, G=G, rho=rho, drho=drho, b=b, mu=mu, R=R,
                   delta=delta, M=M, T=T, E4=E4, Wplus=Wplus, Wminus=Wminus,
                   Wgap=get('Wgap'), F=F, shear=shear, Pi=Pi, Pgeo=Pgeo, hgeo=hgeo,
                   shift=hgeo-edge(h), dgeo=dgeo, Mgeo=Mgeo, R3geo=R3geo, R4geo=R4geo,
                   flux=flux,Q0=Q0,fraction=fraction,source=source,sample=sample,
                   beam=beam,redshift=redshift,lag=lag,Vgeo=Vgeo,clock=get('clock'),q=q,theta=theta,kappa=kappa,nu=nu,
                   energy=energy,temporal=temporal,gauss=R4geo+24*R*dgeo+6*flux,
                   split=fraction-source-sample-beam-redshift,
                   seam=G[:, n:n+1]-G[:, n-1:n], boundary=edge(G)-Gwall)
        if prior is not None:
            out['emitter'] = G[:,:1]-(Z+get('K'))/e**2
        else:
            out['emitter'] = np.sum(G[:,:n]*at_nodes(n)(u.ravel()/RET), axis=1)[:,None]-(Z+get('K'))/e**2
        profiles = {k:edge(f).ravel() for k,f in out.items()}
        profiles['last'] = G[-1,n:]
        return profiles

    tol = 2e-13
    if small:
        tol = min(3e-22, max(1e-150, 1e-12*np.max(abs(src['power']))))
    state = iterate(step, np.zeros((n,2*n+3)), tol)
    return step(state, True)


def solve(n=29, ell=2, rate=1., gamma=None, end=.65, history=False):
    """Return physical signal and its difference from the power-compensated model."""
    if ell < 2 or (gamma is not None and (ell != 2 or gamma < 0 or not np.isfinite(gamma))):
        raise ValueError("Use ell >= 2 and a finite nonnegative gas rate for ell = 2 only")
    if rate < 0 or not np.isfinite(rate):
        raise ValueError("Use a finite nonnegative drive rate")
    if not RET < end < echo.END:
        raise ValueError("End at a finite late receiver radius")
    reference = echo.surface(echo.triangle(n,0.,RET), ell, rate)[0]
    early = response(earlier(n), reference, ell, gamma)
    change, _, src = echo.solve(n, ell, rate, gamma, end)
    post = echo.meshes(n, end)[1]
    # Normalize very short panels before the absolute stopping test
    # in the earlier source code. The equations are linear.
    scale = min(1.,max(1e-150,1e8*np.max(abs(change['power']))))
    response_unit = echo.surface(post, ell, rate, np.zeros(n), target=change['power']/scale)[0]
    mimic = {k:scale*v for k,v in response_unit.items()}
    geom = meshes(n, end)
    real = response(geom, src, ell, gamma, early)
    quiet = {k:0*v for k,v in early.items()}
    quiet['tau'] = early['tau']
    diff = response(geom, mimic, ell, gamma, quiet, True)
    return (early, real, diff) if history else (real, diff)


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--n',type=int,default=29)
    parser.add_argument('--ell',type=int,default=2)
    parser.add_argument('--rate',type=float,default=1.)
    parser.add_argument('--gamma',type=float)
    parser.add_argument('--end',type=float,default=.65)
    args = parser.parse_args()
    print('grid mismatch', meshes(args.n, args.end)[-1])
    x, y = solve(**vars(args))
    for key in ('u','tau','r','R','Q0','Wgap','Wplus','E4','R3geo','R4geo','dgeo',
                'source','sample','beam','redshift','fraction','flux','Pgeo','Mgeo','Pi'):
        print('%-12s %.13g %.13g' % (key,x[key][-1],y[key][-1]))
    for k in ('emitter','boundary','seam','energy','temporal','gauss','split'):
        print(k,max(abs(x[k])),max(abs(y[k])))
