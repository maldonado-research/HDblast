"""Direct moving-wall checks on NPZ files from wall.py. NumPy only.

Use an axisymmetric scalar representative Y=sin((ell+1)chi)/sin(chi).
Keep the exact tensor formulas on this chart, use complex differentiation
to extract the linear perturbation, and integrate the two conservation laws.
All derivatives and primitives here are independent of the solver traces.
"""
import argparse
from pathlib import Path
import numpy as np
from numpy.polynomial import chebyshev as cheb

TENSION = 9/8
EPS = 1e-20
KEYS = ("u tau N r X d alpha H Hx m mx psi psix w wx h G rho drho b mu "
        "R delta M T E4 R3geo R4geo dgeo vgeo").split()


def operators(u, ell):
    n = len(u)
    z = -np.cos(np.pi*np.arange(n)/(n-1))
    if not np.allclose(u, u[-1]*(z+1)/2, rtol=0, atol=1e-13):
        raise ValueError("Expected ascending Chebyshev-Lobatto nodes from 0")
    weights = (-1.)**np.arange(n)
    weights[[0, -1]] *= .5
    D = (weights/weights[:, None])/(u[:, None]-u+np.eye(n))
    D -= np.diag(D.sum(axis=1))
    # Integrate the Lagrange basis from zero to each time node.
    coefficients = np.linalg.solve(cheb.chebvander(z, n-1), np.eye(n))
    Q = cheb.chebvander(z, n) @ cheb.chebint(coefficients, lbnd=-1, axis=0)
    Q *= u[-1]/2

    # The zonal harmonic and the fields below extend as finite trigonometric
    # polynomials at first order. Choose an odd grid offset from the poles.
    j = np.arange(2*ell+11)
    chi = 2*np.pi*(j+.25)/len(j)
    delta = j[:, None] - j
    A = .5*(-1.)**delta/(np.sin(np.pi*delta/len(j)) + np.eye(len(j)))
    np.fill_diagonal(A, 0)
    return chi, D, Q, A


def inverse(g):
    return np.linalg.inv(g.transpose(2, 3, 0, 1)).transpose(2, 3, 0, 1)


def connection(inv, dg):
    # dg[a,b,c] is the derivative of g_bc in coordinate a.
    first = (dg.swapaxes(0, 1) + dg.transpose(1, 2, 0, 3, 4) - dg)/2
    return np.einsum('ab...,bij...->aij...', inv, first)


def direct(data, ell):
    """Return residuals and scalar and tidal projections on the wall."""
    chi, D, Q, A = operators(data["u"], ell)
    sn, cs = np.sin(chi), np.cos(chi)
    Y = np.sin((ell+1)*chi)/sn
    Yc, Ycc = A @ Y, A @ (A @ Y)
    Ytf = Ycc - cs*Yc/sn
    du = lambda a: D @ a
    dc = lambda a: a @ A.T
    v = lambda k: data[k][:, None]
    perturb = lambda k: 1j*EPS*v(k)

    # Ambient metric in (u,x,chi), with a separate two-sphere factor S^2.
    # Sample it on the displaced graph. Keep x derivatives before pullback.
    xi = perturb("d")*Y
    X = v("X")+xi
    r, b, mu = v("r"), v("b"), v("mu")
    R = r+b*xi
    angle = 1+2*perturb("psi")*Y+2*perturb("h")*Ycc
    angular_x = 2*perturb("psix")*Y+2*perturb("G")*Ycc
    g = np.zeros((3, 3, *X.shape), dtype=complex)
    gx = np.zeros_like(g)
    g[0, 0] = -v("H")-v("Hx")*xi-perturb("m")*Y
    gx[0, 0] = -v("Hx")-(2-6*mu/r**4)*xi-perturb("mx")*Y
    g[0, 1] = g[1, 0] = -1
    g[0, 2] = g[2, 0] = perturb("w")*Yc
    gx[0, 2] = gx[2, 0] = perturb("wx")*Yc
    g[2, 2] = R**2*angle
    gx[2, 2] = 2*R*b*angle+R**2*angular_x
    S = R*(sn*(1+perturb("psi")*Y)+cs*perturb("h")*Yc)
    Sx = (b*S/R + R*(sn*perturb("psix")*Y+cs*perturb("G")*Yc))
    xu, xc = du(X), dc(X)
    dg = np.array([du(g)-gx*xu, gx, dc(g)-gx*xc])
    dS = np.array([du(S)-Sx*xu, Sx, dc(S)-Sx*xc])
    gi = inverse(g)
    gamma = connection(gi, dg)

    # Normalized d(x-X) points from gap to receiver. Compute K from
    # minus the normal projection of the embedding's second derivatives.
    normal = np.array([-xu, np.ones_like(xu), -xc])
    normal /= np.sqrt(np.einsum('a...,ab...,b...->...', normal, gi, normal))
    raised = np.einsum('ab...,b...->a...', gi, normal)
    frame = np.zeros((3, 2, *X.shape), dtype=complex)
    frame[0, 0] = frame[2, 1] = 1
    frame[1, 0], frame[1, 1] = xu, xc
    h = np.einsum('ab...,ai...,bj...->ij...', g, frame, frame)
    inv = inverse(h)
    K = -np.einsum('a...,abc...,bi...,cj...->ij...', normal, gamma, frame, frame)
    K -= normal[1]*np.array([[du(xu), du(xc)], [dc(xu), dc(xc)]])
    Ks = np.einsum('a...,a...->...', raised, dS)/S
    tr = np.einsum('ij...,ij...->...', inv, K)+2*Ks
    lapse = np.sqrt(-1/inv[0, 0])
    tau = Q @ lapse

    # Physical surface stress without constant tension. M is three times
    # the covariant momentum potential. The mixed component is regular at
    # zero density and never requires division by the radiation density.
    cut = np.array([-lapse, np.zeros_like(X)])
    mom = np.array([np.zeros_like(X), perturb("M")*Yc/3])
    radiation = v("R")+perturb("delta")*Y
    stress = radiation*(h+4*cut[:, None]*cut[None, :])/3
    stress += cut[:, None]*mom[None, :]+mom[:, None]*cut[None, :]
    # Pi multiplies the trace-free unit-sphere Hessian in K_ab. Its
    # radiation stress is one third of that. A purely spatial perturbation
    # contributes to the trace-free part only at the order retained here.
    L = ell*(ell+2)
    Pi = perturb("Pi") if "Pi" in data else 0.
    stress[1, 1] += Pi*(Ycc+L*Y/3)/3
    pi_s = Pi*(cs*Yc/sn+L*Y/3)/r**2
    israel = K-TENSION*h-3*stress
    lengths = np.array([v("N"), r])
    israel /= lengths[:, None]*lengths[None, :]
    pressure = (radiation+pi_s)/3
    dust = v("rho")*(1-3*b*xi/r)+perturb("drho")*Y
    Tnn = dust*raised[0]**2

    # For h_AB + S^2 dOmega_2^2 calculate the Riemann component on the
    # (u,chi) base. The intrinsic Ricci scalar then needs only S and h.
    dh = np.array([du(h), dc(h)])
    conn = connection(inv, dh)
    det = h[0, 0]*h[1, 1]-h[0, 1]**2
    R0101 = du(dc(h[0, 1]))-(dc(dc(h[0, 0]))+du(du(h[1, 1])))/2
    R0101 += np.einsum('ab...,a...,b...->...', h, conn[:, 0, 1], conn[:, 0, 1])
    R0101 -= np.einsum('ab...,a...,b...->...', h, conn[:, 0, 0], conn[:, 1, 1])
    R2 = 2*R0101/det
    grad = np.array([du(S), dc(S)])
    hess = np.array([du(grad), dc(grad)])-np.einsum('kij...,k...->ij...', conn, grad)
    trace = np.einsum('ij...,ij...->...', inv, hess)/S
    sphere = (1-np.einsum('ij...,i...,j...->...', inv, grad, grad))/S**2
    R4 = R2-4*trace+2*sphere
    # Difference between polar and azimuthal electric Weyl eigenvalues.
    tide = -R2/4-trace/2-sphere/2
    gauss = 12*(TENSION**2-1-radiation**2-Tnn)

    # Integrate the mixed-index divergence on the wall, directly in
    # coordinates. At fixed u the incident dust has no angular momentum.
    mixed = np.einsum('ab...,bc...->ac...', inv, stress)
    upper = np.einsum('ab...,bc...->ac...', mixed, inv)
    vol = np.sqrt(-det)*S**2
    force = np.array([2*dust*raised[0], np.zeros_like(X)])
    force += np.einsum('aij...,ij...->a...', dh, upper)/2+2*pressure*grad/S
    density = vol*mixed[0]
    balance = density-density[:, :1]-Q @ (vol*force-dc(vol*mixed[1]))
    balance /= vol*lengths
    # On a level set of geodesic age the coordinate shift in u is
    # -delta_tau/N. Its angular gradient enters the spatial metric only at
    # quadratic order. Keep chi fixed as a label for these spatial cuts.
    age = 1j*tau.imag
    shift = -age/lapse.real
    Sg = S + du(S.real)*shift
    Cg = h[1, 1] + du(h[1, 1].real)*shift
    hessg = dc(dc(Sg))-dc(Cg)*dc(Sg)/(2*Cg)
    R3geo = -4*hessg/(Sg*Cg)+2*(1-dc(Sg)**2/Cg)/Sg**2
    # Use the background Gauss expression solely for the clock correction,
    # avoiding a third derivative of the numerically sampled metric.
    R4geo = R4 + du(gauss.real)*shift
    deposit = Ks-TENSION-pi_s + du(Ks.real)*shift
    U = np.einsum('ab...,b...->a...', inv, cut)
    momentum = -np.einsum('a...,a...->...', U, K[:, 1])+4*radiation*dc(age)

    tests = {
        'trace': tr-4*TENSION,
        'Israel': israel,
        'sphere': Ks-TENSION-radiation-pi_s,
        'Gauss': R4-gauss,
        'Weyl': tide-perturb("E4")*Ytf/r**2,
        'clock': tau-v("tau")-perturb("T")*Y,
        'lapse': lapse/v("N")-1-perturb("alpha")*Y,
        'energy': balance[0],
        'momentum': balance[1],
        'R3geo': R3geo-6/r**2-perturb('R3geo')*Y,
        'R4geo': R4geo-gauss.real-perturb('R4geo')*Y,
        'dgeo': deposit-v('R')-perturb('dgeo')*Y,
        '4R*vgeo': momentum-4*v('R')*perturb('vgeo')*Yc,
    }

    def project(field, basis):
        return ((field.imag/EPS) @ basis)/(basis @ basis)

    readings = dict(R4=project(R4,Y), E4=project(r**2*tide,Ytf),
                    R3geo=project(R3geo,Y), R4geo=project(R4geo,Y),
                    dgeo=project(deposit,Y), time_shift=project(tau,Y))
    return tests, readings


def norms(tests):
    return {k: (np.max(abs(value.real)), np.max(abs(value.imag/EPS)))
            for k, value in tests.items()}


def controls():
    """Exact pure-tension wall in AdS, with two harmless relabelings."""
    n = 21
    u = .06*(1-np.cos(np.pi*np.arange(n)/(n-1)))
    B = TENSION
    k = np.sqrt(B**2-1)
    # r = 2 at u=0. On the expanding branch put 1/r = k sin(theta).
    phi = np.arctan((B-k)*np.tan(np.arcsin(.5/k)/2))
    theta = 2*np.arctan((B+k)*np.tan(phi-u/2))
    r = 1/(k*np.sin(theta))
    tau = (np.arccosh(k*r)-np.arccosh(2*k))/k
    # Pull back by x_old=x+eps*u^2*Y, chi_old=chi+eps*u^3*Y'.
    data = {name: np.zeros(n) for name in KEYS}
    data.update(u=u, tau=tau, N=r*(B+k*np.cos(theta)), r=r, X=r-1.8,
                d=-u**2, b=np.ones(n), H=1+r**2, Hx=2*r, m=2*r*u**2+4*u,
                mx=2*u**2, w=(3*r**2-1)*u**2, wx=6*r*u**2,
                psi=u**2/r, psix=-u**2/r**2, h=u**3)
    for ell in (2, 4):
        good, _ = direct(data, ell)
        assert np.max(list(norms(good).values())) < 5e-7
    # An inconsistent flux changes both Gauss and energy conservation.
    data['drho'] += .1
    bad, _ = direct(data, 2)
    errors = norms(bad)
    assert errors['Gauss'][1] > .1 and errors['energy'][1] > .001
    print("Pure tension and AdS relabelings passed. Inconsistent flux detected.")


def evaluate(data, ell, title, tolerance=1e-7):
    n = len(data["u"])
    for key in KEYS + (["Pi"] if "Pi" in data else []):
        field = data[key]
        if field.shape != (n,) or not np.isrealobj(field) or not np.isfinite(field).all():
            raise ValueError(f"Invalid array {key}")
    if n < 15 or ell < 2 or np.any(data["r"] <= 0) or np.any(data["N"] <= 0):
        raise ValueError("Invalid wall geometry, grid size or angular degree")
    tests, readings = direct(data, ell)
    peak = norms(tests)
    values = np.array(list(peak.values()))
    if not np.isfinite(values).all() or values.max() > tolerance:
        raise ArithmeticError(f"Excessive residuals in {title}: {peak}")
    print(title, "max residuals over both orders and all nodes")
    print("  ", " ".join(f"{key} {max(z):.3g}" for key, z in peak.items()))
    print("  Endpoint", " ".join(f"{key} {v[-1]:.11g}" for key, v in readings.items()))
    return values.max()


def suite():
    """Generate traces only. No evolution routines enter direct()."""
    import runpy
    solve = runpy.run_path(str(Path(__file__).with_name("wall.py")))["solve"]
    values = []
    for n in (15, 19, 23, 29, 35):
        values.append(evaluate(solve(n, 2, 1.), 2, f"ell=2 rate=1 n={n}", .002))
    assert values[2] < values[1]/10 < values[0]/100
    assert max(values[3:]) < 1e-8
    for gamma in (0., 3.):
        evaluate(solve(35, 2, 1., gamma=gamma), 2, f"ell=2 rate=1 gas gamma={gamma:g} n=35")
    for ell in (2, 4):
        for rate in (.25, 1., 4.):
            if (ell, rate) != (2, 1.):
                evaluate(solve(35, ell, rate), ell, f"ell={ell} rate={rate:g} n=35")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("files", nargs="*", type=Path,
                        help="Saved wall grids. Omit to generate the refinement suite.")
    parser.add_argument("--ell", type=int, default=2, help="Degree of all saved grids")
    args = parser.parse_args()
    controls()
    if not args.files:
        suite()
    for path in args.files:
        with np.load(path, allow_pickle=False) as raw:
            fields = {k: raw[k] for k in KEYS}
            if "Pi" in raw:
                fields["Pi"] = raw["Pi"]
            evaluate(fields, args.ell, path.name)
