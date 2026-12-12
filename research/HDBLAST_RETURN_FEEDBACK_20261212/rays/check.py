"""Independent double-null transport of two streams between moving shells."""

import argparse
from math import cos, sin, sqrt, pi
import json
import runpy
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import make_interp_spline

PREV = "HDBLAST_PULSE_STORAGE_20261212/independent/check.py"


def cumulative(x, h):
    """Integrated quartic through each block of five consecutive samples."""
    weights = (
        (251, 646, -264, 106, -19),
        (232, 992, 192, 32, -8),
        (243, 918, 648, 378, -27),
        (224, 1024, 384, 1024, 224),
    )
    t = np.zeros_like(x)
    nodes = [x[..., k : k + len(h) : 4] for k in range(5)]

    def add(w):
        return sum(a * b for a, b in zip(nodes, w)) * (h[::4] / 720)

    t[..., 4::4] = np.cumsum(add(weights[-1]), axis=-1)
    for i in range(3):
        t[..., i + 1 :: 4] = t[..., :-1:4] + add(weights[i])
    return t


def on_rows(x, values, at):
    """Local quintic interpolation of one point on each horizontal grid line."""
    n = len(x)
    k = np.clip(np.searchsorted(x, at) - 3, 0, n - 6)
    ids = np.arange(n)
    out = np.zeros(n)
    for i in range(6):
        c = values[ids, k + i]
        for j in range(6):
            if i != j:
                c *= (at - x[k + j]) / (x[k + i] - x[k + j])
        out += c
    return out


def prepare(research, name):
    mod = runpy.run_path(str(research / PREV))

    def read(filename):
        return json.loads((research / mod[filename]).read_bytes())

    rows = read("HOLDOUT")["rows"]
    (row,) = [
        r
        for r in rows
        if r["grid"] == "oct_mesh" and r["case"] == name and r["status"] == "upper_radius_limit"
    ]
    omega = read("CORE")["omega_high1"]
    g1, g2 = read("HANDOFF")["high_native_couplings"]
    itheta = row["angle_radians"]
    e0 = row["U0"]
    a0 = 4.7
    r0 = 0.999 * a0
    beta0 = a0 * a0 / (4 * e0) + e0 / r0**2
    v0 = sqrt(beta0**2 - 1 - r0 * r0)
    _, a1, h1 = mod["first_ray"](a0, r0)
    return mod, omega, g1, g2, itheta, e0, a1, h1, r0, v0


def calculate(inputs, n, runs=7):
    mod, omega, g1, g2, itheta, e0, a1, h1, r0, v0 = inputs
    S = 4 * pi / omega
    if n % 32:
        raise ValueError("Use a multiple of 32 intervals")
    opts = dict(method="DOP853", rtol=4e-13, atol=1e-16, dense_output=True, max_step=S / 100)
    y0 = [r0, v0, 0.0, cos(itheta), sin(itheta), 0.0, 0.0, a1]

    def donor(s, z, inc):
        R, v, ret, p0, p1, w0, w1, ray = z
        beta = sqrt(1 + R * R + v * v)
        E = ret + 0.5 * e0 * (1 + p0 * p0 + p1 * p1 + w0 * w0 + w1 * w1)
        signal = g1 * w0 + g2 * w1
        power = 0.5 * e0 * signal**2
        mu = 4 * E * (beta - E / R**2)
        C = beta + v - 2 * E / R**2
        return [
            v,
            -R - beta * (2 * E / R**3 + (power + inc) / E),
            inc,
            omega * w0,
            4 * omega * w1,
            -omega * p0 - 0.5 * g1 * signal,
            -4 * omega * p1 - 0.5 * g2 * signal,
            -(1 + ray**2 - mu / ray**2) / (2 * C),
        ]

    def meet(s, z):
        return z[7] - z[0]

    meet.terminal = True
    before = solve_ivp(lambda s, z: donor(s, z, 0.0), (0.0, S), y0, events=meet, **opts)
    sf = before.t[-1]
    if not before.success or not before.status or not (0.0007 < sf < 0.0024):
        raise ArithmeticError("First return outside the grid design")
    cuts = [0.0, 0.0002, 0.0007, sf, sf + 0.0002, sf + 0.0006, 0.003, S]
    # Refine near both arrivals, with twice as many cells on the sixth span.
    ratios = [2, 2, 2, 2, 2, 4, 2]
    grid = np.r_[
        tuple(np.linspace(a, b, n * l // 16 + 1)[:-1] for a, b, l in zip(cuts, cuts[1:], ratios))
        + (np.array([S]),)
    ]
    ds = np.diff(grid)

    retfit = lambda x: 0.0
    attenuation = np.zeros_like(grid)
    yd = np.maximum(grid - sf, 0)
    logc = 0.0
    r = a1
    zeta = 0.0
    last = None
    for it in range(runs):
        sol = solve_ivp(
            lambda s, z: donor(s, z, float(retfit(s)) ** 2), (sf, S), before.y[:, -1], **opts
        )
        if not sol.success:
            raise ArithmeticError(sol.message)

        def motion(s):
            return sol.sol(s) if s >= sf else before.sol(s)

        R, v, ret, p0, p1, w0, w1, ray = np.stack([motion(s) for s in grid], axis=1)
        E = ret + 0.5 * e0 * (1 + p0 * p0 + p1 * p1 + w0 * w0 + w1 * w1)
        beta = np.sqrt(1 + R * R + v * v)
        mu0 = 4 * E * (beta - E / R**2)
        Cs = beta + v - 2 * E / R**2
        # Independently evolve the shell along its proper time with prescribed g from previous iterate.
        attenuation_fit = make_interp_spline(grid, attenuation, k=5)

        def state(s, z):
            y, a, H, phi, u, rad, M, W, U, I, damp = z
            R1, v1, ret1, p01, p11, w01, w11, _ = motion(s)
            E1 = ret1 + 0.5 * e0 * (1 + p01 * p01 + p11 * p11 + w01 * w01 + w11 * w11)
            c = (sqrt(1 + R1 * R1 + v1 * v1) + v1 - 2 * E1 / R1**2) * np.exp(-attenuation_fit(s))
            V, slope = mod["potential"](phi)[:2]
            rho = V + 0.5 * u * u + rad
            plus = a * (1 + rho + H)
            ydot = plus / c
            j = -(g1 * w01 + g2 * w11) * sqrt(e0 / a**3) / ydot
            x = phi * 1e6
            b = 95 * (x * x + 0.01) ** (-0.1) / (1 + (x / 69) ** 2)
            F, L = j * j, (j - b * u) ** 2
            return ydot, plus, j, F, L, b, rho, slope

        def wall(s, z):
            y, a, H, phi, u, rad, M, W, U, I, damp = z
            g, _, j, F, L, b, rho, slope = state(s, z)
            return g * np.array(
                [
                    1,
                    a * H,
                    1 / a**2 - 2 * M / a**4 - (1 + rho) * (3 * u * u + 4 * rad) - F - L,
                    u,
                    2 * b * j - (1 + 3 * H + b * b) * u - slope,
                    u**2 - 4 * H * rad,
                    -2 * a**4 * ((1 + rho + H) * F - (1 + rho - H) * L),
                    a**3 * F,
                    a**3 * L,
                    -3 * H * a**3 * (u * u + 4 * rad / 3 - rho),
                    a**3 * u * u,
                ]
            )

        solw = solve_ivp(
            wall, (0.0, S), [0.0, a1, h1, 0.0, 0.0, 0.0, 4.7**2, 0.0, 0.0, 0.0, 0.0], **opts
        )
        if not solw.success:
            raise ArithmeticError(solw.message)
        vals = solw.sol(grid)
        Y, a, H, phi, u, rad, M, W, U, I, damp = vals
        dY, plus, j, F, L, b, rho, slopes = np.array([state(s, z) for s, z in zip(grid, vals.T)]).T
        Q = 0.5 * a**3 * L
        C = Cs[:, None] * np.exp(-logc)
        mu = mu0[:, None] + zeta
        f = 1 + r * r - mu / (r * r)
        # Each column is one incoming cut. Subtract its primitive at the wall.
        if np.any(f <= 0) or np.any(C <= 0) or np.any(plus <= 0):
            raise ArithmeticError("Lost untrapped chart")

        def cut(x):
            t = cumulative(x.T, ds).T
            return t - np.diag(t)[None, :]

        D = plus[None, :] * np.exp(-cut((r + mu / r**3) / C))
        rnew = a[None, :] - cut(0.5 * f / C)

        # Integrate along y for each outgoing cut.
        def along(x):
            t = cumulative(x * dY[None, :], ds)
            return t - on_rows(Y, t, yd)[:, None]

        gain = 4 * Q[None, :] / D
        knew = along(gain / (r * r))
        znew = along(gain * f)
        # Clock rate at donor from most recent geometry.
        alpha = Cs / on_rows(Y, D, yd)
        primitive = make_interp_spline(grid[grid >= sf], alpha[grid >= sf], k=5).antiderivative()
        ydnew = primitive(np.maximum(grid, sf)) - primitive(sf)
        qi = make_interp_spline(Y, np.sqrt(0.5 * a**3) * (j - b * u), k=5)
        if np.any(ydnew[1:] >= Y[1:]) or np.any(alpha <= 0):
            raise ArithmeticError("Rays out of order")
        ret_grid = qi(ydnew) * alpha
        retfit = make_interp_spline(np.r_[sf, grid[grid > sf]], np.r_[0.0, ret_grid[grid > sf]], k=5)
        attenuation = np.diag(knew).copy()
        vtest = np.array(
            [Y[-1], M[-1], U[-1], W[-1], phi[-1], u[-1], rho[-1], ret[-1], ydnew[-1], v[-1], H[-1]]
        )
        cerror = max(abs(M - mu0 - np.diag(znew)))
        rerror = max(abs(on_rows(Y, rnew, ydnew) - np.where(grid > sf, R, ray)))
        residual = max(
            np.max(abs(yd - ydnew)),
            np.max(abs(logc - knew)),
            np.max(abs(r - rnew)),
            np.max(abs(zeta - znew)),
        )
        diff = 1 if last is None else max(abs(last - vtest))
        r, logc, zeta, yd = rnew, knew, znew, ydnew
        last = vtest

    # Both null directions can reconstruct each radius and mass on the physical strip.
    physical = (Y[None, :] >= yd[:, None]) & (Y[None, :] <= Y[:, None])
    P = 0.5 * e0 * (g1 * w0 + g2 * w1) ** 2
    predicted_mass = M[None, :] - cut(4 * P[:, None] * C)
    predicted_radius = np.where(grid > sf, R, ray)[:, None] + along(0.5 * D)
    mass_error = np.max(abs(predicted_mass - mu)[physical])
    radius_error = np.max(abs(predicted_radius - r)[physical])
    energy = np.max(abs(a**3 * rho - W + U - I))
    junction = np.max(abs(a**4 * (H * H + a**-2 - rho * (2 + rho)) - M))
    errors = dict(
        wall_mass=cerror,
        radius_boundary=rerror,
        mass_strip=mass_error,
        radius_strip=radius_error,
        energy=energy,
        junction=junction,
        fixed_point=residual,
        last_step=diff,
    )
    if (
        max(errors.values()) > 1e-6
        or max(residual, diff) > 1e-8
        or np.min(a - R) <= 0
        or H.max() >= 0
        or phi.max() >= mod["D"]
        or np.min(u) < -1e-10
        or np.min(rad) < -1e-12
    ):
        raise ArithmeticError(f"Review null-grid calculation: {errors}")
    # The labels s and y are the clocks of emission, not simultaneous events.
    reply = solw.sol(sf)
    depart_label = make_interp_spline(Y, grid, k=5)

    def incoming(index):
        label = depart_label(yd[index]).item()
        departure = solw.sol(label)
        _, aw, hw, phiw, uw, rw, mw = departure[:7]
        density = mod["potential"](phiw)[0] + 0.5 * uw * uw + rw
        p_w = aw * (1 + density - hw)
        p_d = (beta[index] - v[index] - 2 * E[index] / R[index] ** 2) * alpha[index]
        return dict(
            s=grid[index], y=yd[index], R=R[index], a=aw, mu_s=mu0[index], mu=mw, p_d=p_d, p_w=p_w
        )

    end_ray = incoming(-1)
    label = depart_label(yd[-1]).item()
    return dict(
        steps=n,
        iterations=runs,
        a=a[-1],
        H=H[-1],
        phi=phi[-1],
        u=u[-1],
        r=rad[-1],
        mu=M[-1],
        R=R[-1],
        v=v[-1],
        E=E[-1],
        mu_s=mu0[-1],
        g=1 / dY[-1],
        t=Y[-1],
        W=W[-1],
        returned=U[-1],
        damping=damp[-1],
        work=I[-1],
        absorbed=ret[-1],
        first_hit=sf,
        first_reply=reply[0],
        earlier_fraction=reply[7] / W[-1],
        y_d_end=yd[-1],
        last_label=label,
        p_d=end_ray["p_d"],
        p_w=end_ray["p_w"],
        a_at_emission=end_ray["a"],
        mu_at_emission=end_ray["mu"],
        front_ray=incoming(np.searchsorted(grid, sf)),
        interior_ray=incoming(np.searchsorted(grid, sf + 0.0002)),
        min_gap=min(a - R),
        min_f=np.min(f[physical]),
        peak_depth=max(attenuation),
        max_error=errors,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--research", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    out = {}
    for name in ("center", "half_positive"):
        controls = prepare(args.research, name)
        out[name] = {"coarse": calculate(controls, 512), "fine": calculate(controls, 1024)}
    args.output.write_text(json.dumps(out, indent=2, sort_keys=True, allow_nan=False) + "\n")
