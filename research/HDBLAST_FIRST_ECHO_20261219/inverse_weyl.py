"""Reconstruct returned Weyl curvature and an additive local drive at fixed ell."""
from pathlib import Path
import runpy
from types import SimpleNamespace
import numpy as np

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

curv = SimpleNamespace(**runpy.run_path(str(Path(__file__).with_name('curvature.py'))))
e, A, c, a, d = curv.e, curv.A, curv.c, curv.a, curv.d
RET, END = curv.RET, curv.END
source, lobatto, diag, project = curv.source, curv.lobatto, curv.diag, curv.project


def fixed(rhs, *initial):
    fields = initial
    for _ in range(120):
        new = rhs(*fields)
        err = max(np.max(abs(x-y)) for x,y in zip(new,fields))
        if err < 2e-18:
            break
        fields = new
    assert err < 2e-13
    return fields


def crossings(u, R):
    """Background radius, proper age from first light and boost at the wall.

    Affine k is tied to the source. Its wall-frame frequency is omega.
    Solve on a short interval containing every required wall event.
    """
    n = len(u)
    s0, Q = lobatto(n, .105)
    a0, b0 = curv.weyl["A0"], curv.weyl["B0"]
    _, _, B, Bt, mu = source(s0)

    def rates(i, U):
        b = b0+U*i**4
        H = np.sqrt(b**2-1-i**2+mu*i**4)
        X = H+b
        return H*X/B, e**2*B*Bt/X, i*B/X

    def step(i, U):
        f, g, _ = rates(i, U)
        return 1/a0-Q@f, Q@g

    i, U = fixed(step, np.full(n,1/a0), np.zeros(n))
    omega = rates(i, U)[2]
    age = Q@(1/omega)
    lo, hi = np.zeros(n), np.full(n, s0[-1])

    def mismatch(s):
        return np.diag(project(u,s)@R)-project(s0,s)@(1/i)

    assert max(mismatch(hi)) < 0 and min(mismatch(lo)) > -1e-10
    for _ in range(55):
        mid = (lo+hi)/2
        mask = mismatch(mid) > 0
        lo, hi = np.where(mask,mid,lo), np.where(mask,hi,mid)
    s = (lo+hi)/2
    s[0] = 0.
    assert max(abs(mismatch(s))) < 5e-11 and min(np.diff(s)) > 0
    interp = project(s0,s)
    return s, interp@age, interp@omega


def recover(power, electric, ell=2, rate=1., end=END):
    """Inputs are *differences* from a common reference on Legendre nodes.

    Use equal-proper-age power per area and intrinsic electric Weyl at the
    emitting layer. No time derivative of either input is needed.
    """
    power, electric = np.asarray(power), np.asarray(electric)
    n = power.size
    if (not RET < end <= END or not 19 <= n <= 55 or rate <= 0 or
            int(ell) != ell or ell < 2 or power.shape != (n,) or
            electric.shape != (n,)):
        raise ValueError("Use two vectors of length 19..55, RET < end <= END, "
                         "positive rate and integer ell>=2.")
    L = ell*(ell+2)
    lam, D = L/e**2, (L-3)/e**2
    u, Q = lobatto(n, end-RET)
    u += RET
    t, v = u[:, None], u[None, :]
    Sig, j, B, Bt, mu = source(t)
    zeros = np.zeros((n,n))

    def radial(z):
        F = z@Q.T
        return F-diag(F)

    def reverse(z):
        F = Q@z
        return F-diag(F).T

    r = np.tan(np.arctan(e)+(t-v)/(2*A))
    f = np.hypot(1., r)
    h, ar, cr, Dr = f/(2*A), r/f, f/r, (L-3)/r**2

    def emitter(layer, vc, yc, wc, zc, bar, trace=False):
        q, theta, kap, bk, nu, y, E = layer.T[:, :, None]
        M = (2*D*diag(yc)-E)/(3*c)
        P = M-diag(vc)/2
        K = -(kap+1.5*M)/D
        Z = -(theta+3*c*bk-1.5*P)/D
        F = power[:,None]/Sig-(j-8*Sig)*(q-j*(Q@q)/2)
        if trace:
            return F-y, K+Z, diag(vc)+8*Sig*(bk+q), diag(yc)+2*Sig*K, diag(wc)+Sig*(18*K+24*Z)
        rhs = np.hstack([
            -2*theta+(8*Sig+j/2)*q-F,
            lam*q/2+(3*c+a)*kap-3*c*F+E,
            -lam*bk-d*theta, F-kap-d*q/2+M,
            -theta, rate*(nu/4-y), -lam*P])
        # Electric Weyl fixes core w on the layer by two Gauss equations.
        # In static AdS, k transports vc,yc,zc from the quiet front.
        # l transports wc and bar from the layer towards the center.
        face = 8*electric[:,None]-diag(zc)-6*diag(yc)-4*d*K
        return (
            Q@rhs,
            Q@(h*((ar-4*cr)*vc+4*Dr*wc/3)),
            Q@(h*(vc/4-cr*(yc-wc)/2)),
            face + radial(h*((2*ar-cr/2)*wc-1.5*cr*yc-.75*vc)),
            Q@(h*((cr/2-2*ar)*zc+1.5*cr*yc-.75*bar)),
            -2*(M+P)+radial(h*((4*cr-ar)*bar+4*Dr*zc/3)))

    em = fixed(emitter, np.zeros((n,7)), *([zeros]*5))
    extra, shear0, vg0, yg0, wg0 = emitter(*em, trace=True)

    def geom(t, integ, r0, j0):
        _, _, B, Bt, mu = source(t)
        def update(r, jac):
            return (r0-integ((1+r*r-mu/r**2)/(2*B)),
                    j0-integ((r+mu/r**3)*jac/B))
        R, J = fixed(update, r0+zeros, j0+zeros)
        assert R.min() > 0 and J.min() > 0
        b, bl = B/R, -(1+R**2-mu/R**2)/(B*R)
        eta = 2*(Bt+R+mu/R**3)/B
        mass = mu/R**4
        return R, J, J/B, b, bl, eta, mass

    def recover_gap(geometry, lateral, backward, start, origin):
        R, J, jx, b, bl, eta, mass = geometry
        x0, v0, y0 = origin

        def advance(w, trace=False):
            def integral(z):
                return lateral(jx*z)
            shear = x0-integral(w)
            vg = (e**4*v0+integral(R**2*(4*(L-3)/3)*w))/R**4
            yg = (np.sqrt(e)*y0+integral(np.sqrt(R)*(vg/4-bl*w/2-2*mass*shear)))/np.sqrt(R)
            if trace:
                return shear
            rhs = (eta+bl/4)*w-.75*b*yg-.375*vg+3*mass*shear
            return (start+backward(rhs),)
        w, = fixed(advance, zeros)
        return w, advance(w, trace=True)

    # Integrate w backwards from the emitter, all other gap fields
    # outwards. The handoff at RET is a whole incoming profile.
    late = geom(t, reverse, e, B.T/2)
    wg, _ = recover_gap(late, radial, reverse, wg0.T, (shear0,vg0,yg0))
    pre, Q0 = lobatto(n, RET)
    def rewind(z):
        F = Q0@z
        return F-F[-1]
    early = geom(pre[:,None], rewind, late[0][0], late[1][0])
    w, shear = recover_gap(early, lambda z: z@Q.T, rewind, wg[0], (0.,0.,0.))
    s, age, omega = crossings(pre, early[0])

    def at(z):
        return np.diag(project(pre, s)@z)

    return dict(u=u, s=s, age=age, omega=omega, extra=extra.ravel(),
                emitter_w=wg0.ravel(), wall_w=at(w), rest_w=at(w)/omega**2,
                wall_G=at(shear)/at(early[0])**2)


def electric_from_core(t, dx, ell):
    """Generate a test history by Gauss using only forward core traces."""
    D = (ell*(ell+2)-3)/e**2
    K, M, P, E, wc = (dx[k] for k in ('K', 'M', 'P', 'E', 'Wcore'))
    y = (E+3*c*M)/(2*D)
    # A derivative of the *forward* trace is used to generate test data.
    dt = np.polynomial.legendre.Legendre.fit(t, M+P, t.size-1).deriv()(t)
    zc = 1.5/D*(E+(3*c-2*a)*M+2*d*P-2*dt)
    return (wc+zc+6*y)/8+d*K/2


def check(ell=2, rate=1., gamma=None, n=31):
    """Test on curvature histories, then on independent metric histories."""
    t, _, dx, s, boundary, _ = curv.solve(n, ell, rate, gamma)
    tide = electric_from_core(t, dx, ell)
    inv = recover(dx['proper'], tide, ell, rate)
    werr = max(max(abs(inv['wall_w']-boundary)),
               max(abs(inv['emitter_w']-dx['Wgap'])))
    assert werr < 2e-11 and max(abs(inv['extra'])) < 2e-13
    assert max(abs(inv['s']-s)) < 1e-11

    # Metric solver uses different Lobatto nodes. Interpolate the input
    # histories and known answers onto the inversion grid.
    m = SimpleNamespace(**runpy.run_path(str(Path(__file__).with_name('echo.py'))))
    ref = m.solve(n, ell, rate, gamma)[0]
    proj = project(ref['u'], t)
    mismatch = max(abs(tide-proj@ref['electric']))
    assert mismatch < 2e-10 and max(abs(dx['proper']-proj@ref['power'])) < 1e-13
    assert max(abs(inv['age']-proj@ref['wall_age'])) < 1e-11
    post = m.meshes(n,m.END)[1]
    offset = ref['u']-m.RET
    probe = .06*offset**2*np.cos(7*offset)
    mixed = m.surface(post, ell, rate, ref['incoming'], extra=probe)[0]
    mimic = m.surface(post, ell, rate, np.zeros(n), target=ref['power'])[0]
    _, Q, *_ = post
    passive = np.linalg.solve(np.eye(n)+rate*Q, rate*(Q@mimic['nu'])/4)
    err = 0.
    for profile, added, wall_factor in (
            (mixed, probe, 1.), (mimic, mimic['F']-passive, 0.)):
        out = recover(proj@profile['power'], proj@profile['electric'], ell, rate)
        err = max(err, max(abs(out['extra']-proj@added)),
                  max(abs(out['emitter_w']-proj@profile['Wgap'])),
                  max(abs(out['wall_w']-wall_factor*boundary)),
                  max(abs(out['wall_G']-wall_factor*(proj@ref['boundary']))))
    assert err < 2e-10
    print('ell', ell, 'rate', rate, 'Gamma', gamma,
          'curvature error %.3g, electric mismatch %.3g, mixed/mimic error %.3g'
          % (werr, mismatch, err))
    if (ell,rate,gamma) == (2,1.,None):
        for k,v in inv.items():
            print('  %s %.14g' % (k,v[-1]))


if __name__ == '__main__':
    for degree in (2,4):
        for speed in (.25,1.,4.):
            check(degree, speed)
    for gas in (0.,3.,100.):
        check(gamma=gas)
