"""Independent characteristic calculation using curvature in both regions.

NumPy only. No metric variables, core wave potential or emitter trajectory
files are imported. Retarded launch t and return s range from 0 to T.
"""
import numpy as np
from numpy.polynomial import legendre as lg

T6 = 0.436969434986941768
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


def solve(n=21, ell=2, rate=1., T=T6):
    if n < 5 or ell < 2 or rate <= 0 or not 0 < T <= T6:
        raise ValueError("Use n>=5, ell>=2, rate>0 and 0<T<=T6.")
    # Both triangles are integrated on a square by smooth continuation.
    # Only t<=s represents physical points behind each launch front.
    times, Q = lobatto(n, T)
    L = ell*(ell+2)
    lam, D = L/e**2, (L-3)/e**2
    t, s = times[:, None], times[None, :]
    def diag(z):
        return np.diag(z)[:, None]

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
    traces = dict(t=t, F=F, X=kap/D, q=q, theta=theta, bk=bk, nu=nu,
                  E=E, M=M, P=P, K=K, Z=Z, Wgap=diag(wg),
                  Wcore=diag(wc), drive=(d*E+lam*M)/D)
    return {k:v.ravel() for k, v in traces.items()}


def check():
    # Rounded endpoint targets from the separate metric calculation.
    # They enter only the comparisons after integration.
    keys = ('X', 'E', 'M', 'P', 'K', 'Z', 'Wgap', 'Wcore')
    reference = {
        (2, 1): (-.084652640055, -.003731527186, -.012897784217, .011851019561,
                 .097189286314, .027304058376, -.001550714414, -.278708576204),
        (4, 1): (-.091380171155, -.046254554367, -.054254611276, .048426139477,
                 .103936238336, .023025451107, .000042504984, -.279277403246),
        (4, 3): (-.071854716163, -.039754375114, -.045078313085, .040020692021,
                 .082287125762, .016805906243, -.000044174108, -.217246227001)}
    for (ell, rate), target in reference.items():
        lo = solve(n=13, ell=ell, rate=rate)
        hi = solve(n=21, ell=ell, rate=rate)
        gap = max(np.max(abs(
            lg.Legendre.fit(lo['t'], lo[k], 12)(hi['t'])-hi[k])) for k in lo)
        values = np.array([hi[key][-1] for key in keys])
        err = max(abs(values-target))
        print('ell', ell, 'rate', rate, 'grid difference %.3g' % gap,
              'metric endpoint difference %.3g' % err)
        print(' '.join('%s=%.12g' % (k, v) for k, v in zip(keys, values)))
        assert gap < 3e-8 and err < 3e-8
        for key, order, prediction in [
                ('Wgap', 3, 1.5*sigma0*(c-2*sigma0)),
                ('Wcore', 2, -30*sigma0)]:
            measured = lg.Legendre.fit(hi['t'], hi[key], 20).deriv(order)(0)
            print(key, 'derivative at launch', order, '%.10g' % measured,
                  'prediction %.10g' % prediction)
            assert abs(measured-prediction) < 3e-7

    for ell, rate, left, right in [
            (2, 1, .33273930, .33273932), (4, 3, .43334879, .43334881)]:
        # Fresh integrations to each side of the sign change.
        def value(T):
            return solve(n=17, ell=ell, rate=rate, T=T)['Wgap'][-1]
        vl, vr = value(left), value(right)
        print('ell', ell, 'rate', rate, 'Wgap sign bracket',
              left, right, '%.6g %.6g' % (vl, vr))
        assert vl > 0 > vr


if __name__ == '__main__':
    check()
