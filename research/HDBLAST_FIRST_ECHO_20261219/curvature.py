"""First feedback at the emitter by null transport of curvature.

NumPy only. Reuse the receiver Bianchi solutions in the sibling study.
The source and receiver computations use the same units and angular
normalization as the earlier curvature calculations. See curvature.md.
"""
from pathlib import Path
import runpy
import numpy as np
from numpy.polynomial import legendre as lg

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

RECEIVER = Path(__file__).resolve().parent.parent / "HDBLAST_RECEIVER_TIDES_20261219"
weyl = runpy.run_path(str(RECEIVER / "weyl.py"))
gas = runpy.run_path(str(RECEIVER / "gas.py"))
e, A, c, a, g, d, sigma0, RET, lobatto, diag = (
    weyl[name] for name in ("e", "A", "c", "a", "g", "d", "sigma0",
                             "RET", "lobatto", "diag"))
END = 0.789100030149146451


def project(nodes, targets):
    """Matrix evaluating the Legendre interpolant at new abscissae."""
    def basis(t):
        x = (t-nodes[0])*2/(nodes[-1]-nodes[0])-1
        return lg.legvander(x, nodes.size-1)
    return np.linalg.solve(basis(nodes).T, basis(targets).T).T


def source(t):
    Sigma = g/(8+(g/sigma0-8)*np.exp(g*t))
    j = g-8*Sigma
    B, Bt = A-2*e*Sigma, 2*e*j*Sigma
    mu = e**2*(A*A-B*B)
    return Sigma, j, B, Bt, mu


def triangle(n, ell, rate, t0, t1, incoming=None):
    """Base continuation, or the response starting at first return.

    Adapted from HDBLAST_RECEIVER_TIDES_20261219/weyl.py. The response
    has zero initial marker offset, quiet core data at t0 and prescribed
    incoming gap curvature at t0. The base has the unit offset and no
    incoming curvature on its undisturbed outgoing front.
    """
    times, Q = lobatto(n, t1-t0)
    times += t0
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
    Sigma, j, B, Bt, mu = source(t)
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
    if incoming is not None:
        ini[5] = 0.
    else:
        incoming = np.zeros(n)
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
        w = incoming[None, :]+Q@((2*eta+bl/2)*wg-1.5*b*yg-.75*vg+6*mass*shear)/2
        # In the core the static k is non-affine with acceleration aa*k, adding
        # aa*vc to its vector equation. k carries data from t=t0, l from
        # the emitter. See the earlier study on the emitting layer.
        u = Q@(ds*((aa-4*cc)*vc+4*Dc*wc/3))
        h = Q@(ds*(vc/4-cc*(yc-wc)/2))
        z = diag(wg)-Sigma*(18*K+24*Z)+from_wall(
            ds*((2*aa-cc/2)*wc-1.5*cc*yc-.75*vc))
        old = layer, shear, vg, yg, wg, vc, yc, wc
        new = wall, x, v, y, w, u, h, z
        err = max(np.max(abs(i-j)) for i, j in zip(old, new))
        if err < 3e-16:
            break
        layer, shear, vg, yg, wg, vc, yc, wc = new
    assert err < 1e-12, err

    # Compare the local rate on emission cuts and on equal proper-time
    # cuts. The marker density perturbation nu is minus the fractional
    # change of area in comoving labels.
    clock = -Q@q/2
    power = Sigma*((j-8*Sigma)*q+F)
    proper = power-clock*(8*Sigma-j)*Sigma*j
    angular = e**3*(proper-nu*Sigma*j)
    traces = dict(q=q, theta=theta, kappa=kap, bk=bk, nu=nu, F=F, E=E,
                  M=M, P=P, K=K, Z=Z, Wgap=diag(wg), Wcore=diag(wc),
                  clock=clock, power=power, proper=proper, angular=angular)
    fields = {k:v.ravel() for k,v in traces.items()}
    return times, fields, R, J, wg


def incoming_data(base, target, wall, ell):
    """The pre-return rectangle with a moving lower time limit per ray."""
    nodes, _, rb, jb, wb = base
    n = target.size
    t, Q = lobatto(n, RET)
    _, V = lobatto(n, target[-1]-RET)
    Umap = project(nodes, t)
    Vmap = project(nodes, target)
    R = Umap@rb@Vmap.T
    J = Umap@jb@Vmap.T
    w0 = Umap@wb@Vmap.T
    # Intersect each incoming ray with the receiver. R decreases and
    # the receiver radius increases with emission label s.
    radius = lg.Legendre.fit(wall['t'], wall['r'], wall['t'].size-1)
    s = np.zeros(n)
    for _ in range(8):
        hit = np.diag(project(t, s)@R)
        _, _, B, _, mu = source(s)
        slope = radius.deriv()(s)+(1+hit**2-mu/hit**2)/(2*B)
        s += (hit-radius(s))/slope
    s[0] = 0.
    I = project(t, s)
    assert np.max(abs(np.diag(I@R)-radius(s))) < 5e-12
    assert np.min(np.diff(s)) > 0 and s[-1] < wall['t'][-1]
    actual = project(wall['t'], s)@wall['Wgap']
    isolated = np.diag(I@w0)
    boundary = actual-isolated
    # There is no jump of the spin-two field at first light.
    assert abs(boundary[0]) < 1e-10
    boundary[0] = 0.
    _, _, B, Bt, mu = source(t[:, None])
    b, bl = B/R, -(1+R**2-mu/R**2)/(B*R)
    eta = 2*(Bt+R+mu/R**3)/B
    mass = mu/R**4
    L = ell*(ell+2)

    def radial(f):
        return (J/B*f)@V.T

    w = np.zeros_like(R)
    for _ in range(100):
        # Radial integration factors remove the homogeneous expansion.
        shear = -radial(w)
        vg = radial(R**2*(4*(L-3)/3)*w)/R**4
        yg = radial(np.sqrt(R)*(vg/4-bl*w/2-2*mass*shear))/np.sqrt(R)
        rhs = (eta+bl/4)*w-.75*b*yg-.375*vg+3*mass*shear
        prim = Q@rhs
        update = boundary+prim-np.diag(I@prim)
        err = np.max(abs(update-w))
        if err < 1e-16:
            break
        w = update
    assert err < 1e-13
    return w[-1], s, boundary


def solve(n=31, ell=2, rate=1., gamma=None, end=END, receiver_n=63):
    """Return (u, isolated, change, s, boundary, incoming).

    isolated and change are dictionaries of arrays on the same u nodes.
    Sum their entries for the physical solution. The final three arrays
    refer to the incoming ray reaching the emitter at each u.
    """
    if not RET < end <= END or ell < 2 or n < 17:
        raise ValueError('Require RET < end <= END, ell >= 2, n >= 17.')
    if gamma is None:
        wall, err = weyl["solve"](n=receiver_n, ell=ell, rate=rate)
    elif ell == 2:
        wall, err = gas["solve"](n=receiver_n, rate=rate, gamma=gamma)
    else:
        raise ValueError('The gas calculation requires ell=2.')
    assert err < 1e-7
    base = triangle(n, ell, rate, 0., end)
    target = RET+lobatto(n, end-RET)[0]
    incoming, s, boundary = incoming_data(base, target, wall, ell)
    _, change, _, _, _ = triangle(n, ell, rate, RET, end, incoming)
    interp = project(base[0], target)
    isolated = {k:interp@v for k,v in base[1].items()}
    return target, isolated, change, s, boundary, incoming


def launch_slope():
    """Predict the change of null-tide slope from the first ray alone."""
    # Propagate the initial separation using the spherical background.
    t, Q = lobatto(31, RET)
    a1, B0 = weyl["A0"], weyl["B0"]
    _, _, B, Bt, mu = source(t)
    r = np.full_like(t, a1)
    for _ in range(60):
        r = a1-Q@((1+r*r-mu/r**2)/(2*B))
    assert abs(r[-1]-e) < 2e-12
    # log separation of affine ray labels from wall to source
    log_sep = -Q[-1]@((Bt+r+mu/r**3)/B)
    H = np.sqrt(B0**2-1-a1**-2+8/a1**4)
    chi = B[0]/(a1*(B0+H))
    amplitude = (-24*sigma0*chi**3*e/(5*B[0])*np.sqrt(a1/e)
                 *(1-(e/a1)**2.5))
    return chi**3*amplitude*np.exp(-3*log_sep)*np.sqrt(e/a1)


def check():
    slope = launch_slope()
    print('First-ray slope prediction %.14g' % slope)
    for ell, gamma in [(2, None), (4, None), (2, 0.), (2, 3.), (2, 100.)]:
        coarse = solve(n=23, receiver_n=57, ell=ell, gamma=gamma)
        t, base, x, s, boundary, incoming = solve(ell=ell, gamma=gamma)
        interp = project(coarse[0], t)
        errors = [np.max(abs(interp@lo[k]-hi[k]))
                  for lo, hi in [(coarse[1], base), (coarse[2], x)] for k in x]
        errors.extend(np.max(abs(interp@i-j))
                      for i, j in zip(coarse[3:], (s, boundary, incoming)))
        power_err = max(abs(interp@coarse[2]['proper']-x['proper']))
        assert max(errors) < 3e-9 and power_err < 1e-13
        assert abs(s[-1]-.0985776948060475) < 1e-11
        print('ell', ell, 'Gamma', gamma, 'grid difference %.4g' % max(errors),
              'proper rate difference %.4g' % power_err)

        def derivative(key, order=1):
            return lg.Legendre.fit(t, x[key], t.size-1).deriv(order)(t)

        # Unused second-order bending equation and core tidal identity.
        lam = ell*(ell+2)/e**2
        D = lam-3/e**2
        W = d*(3*c+a)
        bending = (derivative('kappa', 2)+(W-lam)*x['kappa']
                   +D*x['F']+d*x['E']+lam*x['M'])
        tidal = (derivative('M')-derivative('P')-D*x['Wcore']/3
                 +x['E']/2+(3*c-2*a)*x['M']/2-d*x['P'])
        residual = max(max(abs(bending)), max(abs(tidal)))
        assert residual < 3e-9

        # Endpoint differentiation is sensitive to roundoff, especially
        # for the fifth derivative. These are relative checks of scale.
        sr, jr, *_ = source(RET)
        fifth = -sr*(jr-8*sr)*lam*D*slope/3
        measured = derivative('proper', 5)[0]
        assert abs(derivative('Wgap')[0]-slope) < 2e-7
        assert abs(derivative('K', 2)[0]+slope/4) < 2e-7
        assert abs(measured/fifth-1) < .003
        print('residual %.4g, Wgap slope %.11g, fifth derivative %.9g vs %.9g'
              % (residual, derivative('Wgap')[0], measured, fifth))
        for stamp in [.65, END]:
            at = project(t, np.array([stamp]))[0]
            print('u %.15g, wall label %.13g' % (stamp, at@s))
            for k in ['Wgap', 'K', 'Z', 'q', 'theta', 'bk', 'nu', 'F',
                      'clock', 'proper', 'angular']:
                print('  %s full %.13g change %.13g' % (k, at@(base[k]+x[k]), at@x[k]))


if __name__ == "__main__":
    check()
