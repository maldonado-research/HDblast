"""Check the gas brightness along great circles on the moving wall.

Requires NumPy. Run without arguments for both sample collision rates,
or give a saved wall grid together with --gamma. Requires ell=2.
"""
import argparse
from pathlib import Path
import numpy as np
from numpy.polynomial import chebyshev as ch
from numpy.polynomial.legendre import leggauss

KEYS = "u r R N J b d alpha psi h w G rho drho delta M Pi".split()


def sky(x4, n4):
    """Y, directional derivative and trace-free Hessian on the unit S^3."""
    Y = 4*x4*x4 - 1
    return Y, 8*x4*n4, 8*(n4*n4 - x4*x4) + 8*Y/3


def flight(data, gamma, order=48):
    """Compare intensity and its first three moments at four receptions."""
    u = data["u"]
    tmax = u[-1]
    nodes = 2*u/tmax - 1
    cols = np.column_stack([data[k] for k in KEYS])
    coef = np.linalg.solve(ch.chebvander(nodes, len(u)-1), cols)
    delta = ch.chebder(coef, axis=0)*(2/tmax)

    def sample(t, poly=coef):
        return dict(zip(KEYS, ch.chebval(2*t/tmax-1, poly)))

    # The ray advances by an angle integral N du / r and travels for a
    # proper time integral N du. Integrate the two interpolants separately.
    N, r = data["N"], data["r"]
    integrands = np.column_stack([N/r, N])
    speed = np.linalg.solve(ch.chebvander(nodes, len(u)-1), integrands)
    primitives = ch.chebint(speed, axis=0, lbnd=-1)*(tmax/2)

    def clocks(t):
        return ch.chebval(2*t/tmax-1, primitives)

    time_nodes, time_weights = leggauss(order)
    # A zonal quadrupole has no azimuthal dependence about the polar
    # axis at each observer. Add three zero-weight directions as probes.
    mu, weights = leggauss(12)
    mu = np.r_[mu, -1., 0., 1.]
    weights = np.r_[weights/2, 0., 0., 0.]
    errors = []
    for radius in (3., 4., 5., 6.):
        lo, hi = 0., tmax
        for _ in range(55):
            mid = (lo+hi)/2
            if sample(mid)["r"] < radius:
                lo = mid
            else:
                hi = mid
        t = tmax if radius == 6 else (lo+hi)/2
        obs = sample(t)
        rf = obs["r"]
        assert abs(rf-radius) < 1e-6
        times = t*(1+time_nodes)/2
        fields, rates = sample(times), sample(times, delta)
        angle, duration = clocks(t)[:, None] - clocks(times)
        assert np.min(angle) > 0 and np.min(duration) > 0
        sn, cs = np.sin(angle)[:, None], np.cos(angle)[:, None]

        r, R, N, J, b, d, alpha, w, G, rho, drho, density, M, Pi = (
            fields[k] for k in "r R N J b d alpha w G rho drho delta M Pi".split()
        )
        p = b/r
        dp = (rates["b"]-p*rates["r"])/r
        Pprime = rates["psi"] + dp*d + p*rates["d"]
        strain = rates["h"] - (w-d)/r**2
        expansion = (Pprime - 8*strain/3)/N - J*alpha
        monopole = (alpha*rates["R"]/N
                    + 2*(drho-rho*(3*p*d+2*alpha))/N**2 - 4*R*expansion)
        dipole = -4*R*alpha/r
        weight = time_weights*t*N*(r/rf)**4/2
        peak = np.zeros((2, 4))
        for chi in (.42, .84, 1.31):
            # x lies in R^4 with |x|=1. n is a unit tangent at reception.
            # Only their fourth coordinates enter the chosen harmonic.
            x4, n4 = np.cos(chi), -np.sin(chi)*mu
            Y, A, B = sky(x4, n4)
            target = obs["delta"]*Y + obs["M"]/rf*A + 2.5*obs["Pi"]/rf**2*B
            # Rotate backwards along the great circle, also parallel
            # transporting the arrival direction to the earlier location.
            y, a, btf = sky(x4*cs-n4*sn, x4*sn+n4*cs)
            for channel in (0, 1):
                if channel == 0:
                    # Treat the entire collision loss in the integrating
                    # factor. Use only the density and momentum gain.
                    # Reconstruct shear directly, without Pi in this source.
                    coeff = (monopole + gamma*density,
                             dipole + gamma*M/r, -4*R*strain/N)
                    integral = weight*np.exp(-gamma*duration)
                else:
                    # Insert the supplied quadrupole in the collision
                    # source instead. Obtain shear from the optical form.
                    shear = N*r**2*G-Pi
                    coeff = (monopole, dipole, -(4*R*shear+2.5*gamma*Pi)/r**2)
                    integral = weight
                signal = sum((integral*term) @ basis
                             for term, basis in zip(coeff, (y, a, btf)))
                moments = [
                    np.max(abs(signal-target)),
                    abs(weights @ signal / Y - obs["delta"]),
                    abs(3*rf*(weights @ (mu*signal))/(-8*x4*np.sin(chi)) - obs["M"]),
                    abs(3*rf**2*(weights @ ((mu**2-1/3)*signal))
                        / (16*np.sin(chi)**2/3) - obs["Pi"]),
                ]
                peak[channel] = np.maximum(peak[channel], moments)
        errors.append(peak)
    return np.array(errors)


def check(data, gamma):
    for key in KEYS:
        values = data[key]
        if values.shape != data['u'].shape or not np.isfinite(values).all():
            raise ValueError(f"Bad field {key}")
    errors = flight(data, gamma)
    print("nodes", len(data["u"]), "collision rate", gamma)
    print("radius   brightness   density      momentum     quadrupole")
    for radius, both in enumerate(errors, 3):
        print(f"{radius:>4}", *[f"{x:12.4g}" for x in both.max(axis=0)])
    return np.max(errors)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", nargs="?", type=Path)
    parser.add_argument("--gamma", type=float)
    args = parser.parse_args()
    if args.file is None:
        import runpy
        solve = runpy.run_path(str(Path(__file__).with_name("wall.py")))["solve"]
        for gamma in ((0., 3.) if args.gamma is None else (args.gamma,)):
            for n in (19, 25, 35):
                grid = solve(n, 2, 1., gamma=gamma)
                value = check(grid, gamma)
                assert value < (1e-9 if n == 19 else 1e-10)
            if gamma == 0:
                wrong = flight(grid, 3.).max()
                assert wrong > 1e-5
                print("Deliberately mismatched collision rate detected", wrong)
    else:
        if args.gamma is None:
            parser.error("For a saved grid, specify --gamma.")
        with np.load(args.file, allow_pickle=False) as file:
            assert check({k: file[k] for k in KEYS}, args.gamma) < 1e-7
