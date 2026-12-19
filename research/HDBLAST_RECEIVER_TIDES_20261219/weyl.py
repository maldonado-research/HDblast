"""Receiver in a Vaidya gap. Independent curvature evolution.

NumPy only. No metric variables, core wave potential or emitter trajectory
files are imported. Based on the companion uneven-launch curvature program. See weyl.md.
"""
import numpy as np
from numpy.polynomial import legendre as lg

T6 = 0.436969434986941768
RET = 0.50490940702548449
A0 = 2.4667481301482868
B0 = 9/8
e = 9/5
A = (1+e*e)**0.5
c, a = A/e, e/A
g, d = 3*c-a, c-a
sigma0 = (A-(A*A-8/e**2)**0.5)/(2*e)


def lobatto(n, T):
    """Left primitive through Legendre–Gauss–Lobatto nodes."""
    nodes = np.r_[-1., lg.Legendre.basis(n-1).deriv().roots(), 1.]
    basis = lg.legvander(nodes, n-1)
    anti = np.column_stack([
        lg.Legendre.basis(i).integ(lbnd=-1)(nodes) for i in range(n)])
    return (1+nodes)*T/2, np.linalg.solve(basis.T, anti.T).T*T/2


def diag(z):
    return np.diag(z)[:, None]


def deriv(t, f):
    return lg.Legendre.fit(t.ravel(), f.ravel(), t.size-1).deriv()(t)


def inner(n, ell, rate):
    """Core and gap up to the initial return ray."""
    T = RET
    if n < 13 or ell < 2 or rate <= 0:
        raise ValueError("Use n>=13, ell>=2 and rate>0.")
    # Both triangles are integrated on a square by smooth continuation.
    # Only t<=s represents physical points behind each launch front.
    times, Q = lobatto(n, T)
    L = ell*(ell+2)
    lam, D = L/e**2, (L-3)/e**2
    t, s = times[:, None], times[None, :]

    def from_wall(z):
        # Integrate along a ray from the emitter, at fixed launch time.
        F = z @ Q.T
        return F-diag(F)

    def backward(z):
        # Integrate at fixed return s from the wall t=s BACKWARD to t.
        # In t<s this reverses the sign of the usual forward integral.
        F = Q @ z
        return F-diag(F).T

    # Exterior geometry. R_t = -f/(2B), R(s,s)=e.
    Sigma = g/(8+(g/sigma0-8)*np.exp(g*t))
    j = g-8*Sigma
    B, Bt = A-2*e*Sigma, 2*e*j*Sigma
    mu = e**2*(A*A-B*B)
    R = 0*t+0*s+e
    J = B.T/2+0*t
    for _ in range(80):
        rr = e-backward((1+R**2-mu/R**2)/(2*B))
        jj = B.T/2-backward((R+mu/R**3)*J/B)
        err = max(np.max(abs(R-rr)), np.max(abs(J-jj)))
        R, J = rr, jj
        if err < 1e-14:
            break
    assert err < 1e-13 and R.min() > 0 and J.min() > 0
    b, bl = B/R, -(1+R**2-mu/R**2)/(B*R)
    eta = 2*(Bt+R+mu/R**3)/B
    mass, Dg = mu/R**4, (L-3)/R**2

    # Static AdS core. Here the ray from the wall travels INWARD.
    # x=A(arctan r-arctan e)=(t-s)/2. k=2A/sqrt(1+r²) d/dt
    # points outward, l=2A/sqrt(1+r²) d/ds points into the core.
    r = np.tan(np.arctan(e)+(t-s)/(2*A))
    Ac = np.hypot(1., r)
    cc, aa, Dc = Ac/r, r/Ac, (L-3)/r**2
    ds = Ac/(2*A)

    # Each integral is evaluated using the preceding iterate.
    ini = np.array([0., 0., 0., 0., 0., 1., 0.])
    layer = np.tile(ini, (n, 1))
    shear, vg, yg, wg, vc, yc, wc = np.zeros((7, n, n))
    for _ in range(150):
        q, theta, kap, bk, nu, F, E = layer.T[:, :, None]
        M = (2*D*diag(yc)-E)/(3*c)
        P = M-diag(vc)/2
        K = -(kap+1.5*M)/D
        Z = -(theta+3*c*bk-1.5*P)/D
        rhs = np.hstack([
            -2*theta+(8*Sigma+j/2)*q-F,
            lam*q/2+(3*c+a)*kap-3*c*F+E,
            -lam*bk-d*theta, F-kap-d*q/2+M,
            -theta, rate*(nu/4-F), -lam*P])
        wall = ini+Q@rhs
        # Exterior k rays carry shear, v and y from the wall. l carries
        # w from the front. For the exterior k=(B/J) d/ds, l=2 d/dt.
        x = K+Z-from_wall(J/B*wg)
        v = diag(vc)+8*Sigma*(bk+q)+from_wall(J/B*(4*Dg*wg/3-4*b*vg))
        y = diag(yc)+2*Sigma*K+from_wall(
            J/B*(vg/4-(b*yg+bl*wg)/2-2*mass*shear))
        w = Q@((2*eta+bl/2)*wg-1.5*b*yg-.75*vg+6*mass*shear)/2
        # In the core the static k is non-affine with acceleration aa*k, adding
        # aa*vc to its vector equation. k carries data from t=0, l from
        # the emitter. See gap.md and core.md for the normalization.
        u = Q@(ds*((aa-4*cc)*vc+4*Dc*wc/3))
        h = Q@(ds*(vc/4-cc*(yc-wc)/2))
        z = diag(wg)-Sigma*(18*K+24*Z)+from_wall(
            ds*((2*aa-cc/2)*wc-1.5*cc*yc-.75*vc))
        old = layer, shear, vg, yg, wg, vc, yc, wc
        new = wall, x, v, y, w, u, h, z
        err = max(np.max(abs(i-j)) for i, j in zip(old, new))
        if err < 3e-14:
            break
        layer, shear, vg, yg, wg, vc, yc, wc = new
    assert err < 1e-12, err

    # Initial data for the second null contraction. These are available
    # from the emitter junction and the core curvature, independently of
    # any fields on the receiver.
    z0 = diag(wc)-6*(deriv(t, M)-d*P)/D+Sigma*(18*K-24*Z)
    psi0 = (c*kap-E/2)/D
    db0 = (theta+kap)/3-2*Sigma*q+B/e*q/2
    dbl0 = (theta-kap)/3+2*Sigma*q+B/e*q/2
    initial = (q/2-bk, psi0, db0, dbl0, z0)
    rho = Sigma*j*(e/R)**3

    def radial(field):
        return from_wall(J/B*field)

    optical = opposite(L, R, b, bl, mass, rho, shear, vg, yg,
                       radial, e, initial)
    assert abs(R[0, -1]-A0) < 1e-10
    return times, (R, shear, vg, yg, *optical[:5]), (q, F, db0)


def opposite(L, R, b, bl, mass, rho, shear, vg, yg, radial, r0, initial):
    """Integrate towards increasing r on the affine angular cuts."""
    zeta0, psi0, db0, dbl0, z0 = initial
    lam = L/R**2
    D = (L-3)/R**2
    zeta = (r0*zeta0-radial(R*vg)/2)/R
    db = (r0/R)**2*db0
    psi = psi0+radial(db+lam*shear/3)
    beta = (2*(yg+psi)-bl*shear)/b
    dbl = ((r0/R)**3*dbl0
           -radial(R**3*(4*D*psi/3+3*bl*db+2*lam*zeta/3))/R**3)
    vbar = -4*(dbl+D*beta/3+bl*zeta)
    source = -1.5*bl*yg-.75*vbar+6*mass*beta-12*rho*shear
    z = np.sqrt(R)*(z0/np.sqrt(r0)+radial(source/np.sqrt(R)))
    return zeta, psi, db, dbl, z, beta


def solve(n=57, ell=2, rate=1.):
    """Outer triangle and receiver, up to the emission label T6."""
    L = ell*(ell+2)
    nodes, ray, emitter = inner(n, ell, rate)
    times, Q = lobatto(n, T6)
    t = times[:, None]

    def remap(arr):
        return lg.Legendre.fit(nodes, arr[:, -1], n-1)(t)

    # The interface is the first reflected characteristic. The previous
    # computation continued it to t=RET. Use only its segment 0<=t<=T6.
    match, sig0, vg0, yg0, *initial = map(remap, ray)
    qe, Fe, dbe = map(remap, emitter)
    Sigma = g/(8+(g/sigma0-8)*np.exp(g*t))
    j = g-8*Sigma
    B, Bt = A-2*e*Sigma, 2*e*j*Sigma
    mu = e**2*(A*A-B*B)

    # Wall background with inverse radius ia and comoving energy U.
    ia = np.full_like(t, 1/A0)
    U = np.zeros_like(t)
    for _ in range(80):
        Rr = U*ia**4
        Ha = np.sqrt((B0+Rr)**2-1-ia**2+mu*ia**4)
        X = Ha+B0+Rr
        ia, U = 1/A0-Q@(X*Ha/B), Q@(e**2*B*Bt/X)
    aw = 1/ia
    om = B/(aw*X)
    Jw = Sigma*j*(e/aw)**3*om**2
    assert abs(aw[-1, 0]-6) < 1e-11

    def back(z):
        # The s label is now the emission time at reflection. Integrate
        # forward from the receiver at t=s to t>=s at fixed s.
        col = Q@z
        return col-diag(col).T

    ir = ia.T+0*t
    for _ in range(60):
        ir = ia.T+back((1+ir**2-mu*ir**4)/(2*B))
    R = 1/ir
    b = B*ir
    bl = -(1+R**2-mu*ir**2)/(B*R)
    mass = mu*ir**4
    rho = Sigma*j*(e/R)**3
    # J = partial derivative of R with respect to the second ray label.
    Ji = -(ia*Ha/om+(1+ia**2-mu*ia**4)/(2*B)).T*np.exp(back((ir-2*mu*ir**3)/B))
    J = -Ji*R**2
    assert R.min() > e and J.min() > 0
    assert np.max(abs(R[:, :1]-match)) < 1e-10

    def radial(field):
        return (field*J/B)@Q.T

    wg = np.zeros_like(R)
    Pa = np.zeros_like(t)
    dr = np.zeros_like(t)
    fac = (B/B.T)**2*(R/aw.T)**.5*(diag(J).T/J)**2
    for _ in range(200):
        shear = sig0-radial(wg)
        vg = (R[:, :1]/R)**4*vg0+radial(R**2*4*(L-3)*wg/3)/R**4
        yg = (np.sqrt(R[:, :1])*yg0
              +radial(np.sqrt(R)*(vg/4-bl*wg/2-2*mass*shear)))/np.sqrt(R)
        zeta, psi, db, dbl, z, beta = opposite(
            L, R, b, bl, mass, rho, shear, vg, yg, radial, R[:, :1], initial)
        sw = diag(shear)/om
        displacement = (sw/om-diag(beta))/2
        alpha = Pa-diag(zeta)+diag(b)*displacement
        dH = X*Pa-diag(vg)/(4*om)-(L-3)*ia**2*sw/3-dr
        darea = 3*(e/B*dbe*(1-e/aw)+diag(b)*displacement)
        dJ = Jw*((Fe-8*Sigma*qe)/j-darea-2*alpha)
        newpa = Q@((-3*Ha*Pa-4*Rr*alpha-dr)/om)
        newdr = Q@((alpha*(2*Jw-4*Ha*Rr)+2*dJ-4*Ha*dr-4*Rr*dH+L*ia**2*Pa/3)/om)
        wwall = om**4*diag(z)-4*om**2*(Pa+4*Rr*sw)
        newwg = fac*(wwall.T+back((-.75*b*yg-.375*vg+3*mass*shear)/fac))
        err = max(np.max(abs(wg-newwg)), np.max(abs(Pa-newpa)), np.max(abs(dr-newdr)))
        if err < 1e-13:
            break
        Pa, dr, wg = newpa, newdr, newwg
    assert err < 1e-12
    ywall = diag(yg)
    plus, minus = wwall/om**2, om**2*diag(z)
    E4 = (plus+minus+6*ywall)/8
    psiwall = Ha*sw-ywall
    tau = Q@(1/om)
    clock = Q@(alpha/om)
    Pgeo = psiwall-Ha*clock
    Sgeo = sw-clock
    hgeo = Q@(Sgeo*ia**2/om)
    dgeo = dr-clock*(2*Jw-4*Ha*Rr)
    R3geo = 4*(L-3)*ia**2*Pgeo
    Xdot = ia**2-2*mu*ia**4-4*Rr*X
    Jdot = Jw*(om*(8*Sigma-j+2*Bt/B)-5*Ha-2*Xdot/X)
    R4geo = -24*Rr*dgeo-12*(dJ-clock*Jdot)

    # These differential identities are not used to advance the solution.
    tests = (
        om*deriv(t, sw)-(alpha-(plus+ywall)/2-Pa-4*Rr*sw),
        om*deriv(t, psiwall)-(dH+Ha*alpha+L*ia**2*sw/3),
        E4-(-om*deriv(t, Sgeo)-Pgeo+Ha*Sgeo)/2,
        vg+4*(db+(L-3)/R**2*shear/3-b*zeta),
        psiwall-diag(psi)-diag(b)*displacement,
        diag(wg)-wwall)
    residual = max(np.max(abs(r)) for r in tests)
    traces = dict(t=t, tau=tau, r=aw, R=Rr, om=om, T=clock, alpha=alpha,
                  D=displacement, P=psiwall, M=Pa, delta=dr, S=sw,
                  Wgap=wwall, w=plus, z=minus, y=ywall, Weyl=E4,
                  Pgeo=Pgeo, hgeo=hgeo, dgeo=dgeo, R3geo=R3geo, R4geo=R4geo)
    return {k: x.ravel() for k, x in traces.items()}, residual


def check():
    # Fixed numerical targets and refinement tests. No metric outputs
    # enter either characteristic integration.
    for ell, rate, target in [
            (2, 1, [.001297778179, -.000591347683, .001196481185, .000043030727]),
            (4, 1, [.000662225294, .000305935363, .000513946477, .000130365723]),
            (4, 3, [.000661810507, .000264582138, .000511949931, .000069638121])]:
        lo, errlo = solve(n=47, ell=ell, rate=rate)
        hi, errhi = solve(n=57, ell=ell, rate=rate)
        diff = max(np.max(abs(lg.Legendre.fit(lo['t'], lo[k], 46)(hi['t'])-hi[k]))
                   for k in hi)
        assert max(errlo, errhi, diff) < 3e-8
        print('ell', ell, 'rate', rate, 'grid difference %.3g' % diff,
              'residuals %.3g %.3g' % (errlo, errhi))
        for k in ('tau', 'T', 'M', 'Wgap', 'w', 'z', 'y', 'Weyl',
                  'Pgeo', 'hgeo', 'dgeo', 'R3geo', 'R4geo'):
            print(k, '%.13g' % hi[k][-1])
        values = np.array([hi[k][-1] for k in ('Weyl', 'R3geo', 'R4geo', 'dgeo')])
        assert max(abs(values-target)) < 3e-8


if __name__ == '__main__':
    check()
