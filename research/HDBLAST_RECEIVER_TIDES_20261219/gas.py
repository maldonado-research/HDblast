"""Independent null curvature check for an ell=2 massless receiver gas.

The geometric and emitter functions are from weyl.py. This script changes
the wall anisotropic stress and its junction while retaining both bulk
transport equations. NumPy only. Gamma is a constant proper time rate.
"""
import runpy
from pathlib import Path
import numpy as np
from numpy.polynomial import legendre as lg

model = runpy.run_path(str(Path(__file__).with_name('weyl.py')))
inner, diag, deriv, lobatto, opposite = (
    model[key] for key in ('inner', 'diag', 'deriv', 'lobatto', 'opposite'))
T6, A0, B0, A, e, sigma0, g = (
    model[key] for key in ('T6', 'A0', 'B0', 'A', 'e', 'sigma0', 'g'))


def solve(n=57, rate=1., gamma=0.):
    """Outer triangle and receiver, up to the emission label T6."""
    ell, L = 2, 8
    if gamma < 0 or not np.isfinite(gamma):
        raise ValueError("Relaxation requires gamma >= 0")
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
    Pi = np.zeros_like(t)
    fac = (B/B.T)**2*(R/aw.T)**.5*(diag(J).T/J)**2
    # Solve the integrated relaxation equation as a linear system, so
    # the fixed-point iterations do not explicitly iterate gamma*Pi.
    factor = (2*Ha+gamma-8*Rr/5)/om
    relax = np.linalg.solve(np.eye(n)+Q*factor.T, Q)
    for _ in range(200):
        shear = sig0-radial(wg)
        vg = (R[:, :1]/R)**4*vg0+radial(R**2*4*(L-3)*wg/3)/R**4
        yg = (np.sqrt(R[:, :1])*yg0
              +radial(np.sqrt(R)*(vg/4-bl*wg/2-2*mass*shear)))/np.sqrt(R)
        zeta, psi, db, dbl, z, beta = opposite(
            L, R, b, bl, mass, rho, shear, vg, yg, radial, R[:, :1], initial)
        sw = diag(shear)/om-Pi
        displacement = ((sw-Pi)/om-diag(beta))/2
        alpha = Pa-diag(zeta)+diag(b)*displacement
        dH = X*Pa-diag(vg)/(4*om)-(L-3)*ia**2*(sw+Pi)/3-dr
        darea = 3*(e/B*dbe*(1-e/aw)+diag(b)*displacement)
        dJ = Jw*((Fe-8*Sigma*qe)/j-darea-2*alpha)
        newpa = Q@((-3*Ha*Pa-4*Rr*alpha-dr+2*(L-3)*ia**2*Pi/3)/om)
        Pidot = -2*(Pa+4*Rr*sw)/5-(2*Ha+gamma)*Pi
        newpi = relax@(-2*(Pa+4*Rr*diag(shear)/om)/(5*om))
        newdr = Q@((alpha*(2*Jw-4*Ha*Rr)+2*dJ-4*Ha*dr-4*Rr*dH+L*ia**2*Pa/3)/om)
        wwall = om**4*diag(z)-4*om**2*(Pa+4*Rr*sw+Pidot-Ha*Pi)
        newwg = fac*(wwall.T+back((-.75*b*yg-.375*vg+3*mass*shear)/fac))
        err = max(np.max(abs(wg-newwg)), np.max(abs(Pa-newpa)),
                  np.max(abs(dr-newdr)), np.max(abs(Pi-newpi)))
        if err < 1e-15:
            break
        Pa, dr, wg, Pi = newpa, newdr, newwg, newpi
    assert err < 1e-12
    ywall = diag(yg)
    plus, minus = wwall/om**2, om**2*diag(z)
    E4 = (plus+minus+6*ywall)/8+2*Rr*Pi
    psiwall = Ha*sw-ywall-(B0+Rr)*Pi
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
        om*deriv(t, sw)-(alpha-(plus+ywall)/2-Pa-4*Rr*sw-Pidot
                         +Ha*Pi+(B0-3*Rr)*Pi),
        om*deriv(t, psiwall)-(dH+Ha*alpha+L*ia**2*sw/3),
        E4-(-om*deriv(t, Sgeo)-Pgeo+Ha*Sgeo)/2,
        vg+4*(db+(L-3)/R**2*shear/3-b*zeta),
        psiwall-diag(psi)-diag(b)*displacement,
        diag(wg)-wwall, om*deriv(t, Pi)-Pidot)
    residual = max(np.max(abs(r)) for r in tests)
    traces = dict(t=t, tau=tau, r=aw, R=Rr, om=om, T=clock, alpha=alpha,
                  D=displacement, P=psiwall, M=Pa, delta=dr, S=sw, Pi=Pi,
                  Wgap=wwall, w=plus, z=minus, y=ywall, Weyl=E4,
                  Pgeo=Pgeo, hgeo=hgeo, dgeo=dgeo, R3geo=R3geo, R4geo=R4geo)
    return {k: x.ravel() for k, x in traces.items()}, residual


def check():
    for gamma in (0., 1., 3., 10., 100.):
        lo, errlo = solve(n=47, gamma=gamma)
        hi, errhi = solve(n=57, gamma=gamma)
        diff = max(np.max(abs(lg.Legendre.fit(lo['t'], lo[k], 46)(hi['t'])-hi[k]))
                   for k in hi)
        print('gamma', gamma, 'grid difference %.3g' % diff,
              'residuals %.3g %.3g' % (errlo, errhi))
        print(' '.join('%s=%.12g' % (k, hi[k][-1]) for k in (
            'w', 'z', 'Weyl', 'Pi', 'dgeo', 'R3geo', 'R4geo')))
        assert max(errlo, errhi, diff) < 3e-8
        if gamma == 0:
            assert abs(hi['Weyl'][-1]-.001368431835) < 3e-8
            assert abs(hi['Pi'][-1]-.000006741563) < 3e-9

    # A vanishing final stress coefficient can hide a nonzero earlier one.
    # This tests signs at fixed rates. It does not certify a unique root.
    for n in (47, 57):
        for gamma, sign in ((.19973, 1), (.19974, -1)):
            r, err = solve(n=n, gamma=gamma)
            print('n', n, 'gamma', gamma, 'Pi at radius 6 %.9g' % r['Pi'][-1],
                  'largest sample %.9g' % max(r['Pi']), 'Weyl %.10g' % r['Weyl'][-1])
            assert err < 3e-8 and sign*r['Pi'][-1] > 1e-10
            assert max(r['Pi']) > 7e-5 and r['Weyl'][-1] > 1.36e-3


if __name__ == '__main__':
    check()
