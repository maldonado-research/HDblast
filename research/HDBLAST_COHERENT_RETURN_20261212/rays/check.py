"""Double-null cross-check of a coherent reply with moving echo fronts."""

from bisect import bisect_right

import argparse
from math import cos, sin, sqrt, pi
import json
import runpy
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import make_interp_spline

PREV = "HDBLAST_RETURN_FEEDBACK_20261212/rays/check.py"
NEG, POS = -1.134765625, 1.8154296875
WINDOWS = 7


def on_rows(x, values, at):
    """Interpolate one point on each row without straddling an echo front."""
    n = len(x)
    cells = (n - 1) // WINDOWS
    left = np.clip(np.searchsorted(x[::cells], at) - 1, 0, WINDOWS - 1) * cells
    k = np.clip(np.searchsorted(x, at) - 3, left, left + cells - 5)
    ids = np.arange(n)
    out = np.zeros(n)
    for i in range(6):
        c = values[ids, k + i]
        for j in range(6):
            if i != j:
                c *= (at - x[k + j]) / (x[k + i] - x[k + j])
        out += c
    return out


def calculate(inputs, n, sign, taper, cumulative, runs=15):
    """Iterate the bulk metric and delayed signed amplitude through the emission cut."""
    mod, omega, g1, g2, itheta, e0, a1, h1, r0, v0 = inputs
    S = 4 * pi / omega
    if abs(sign) != 1 or not 0 <= taper <= 1:
        raise ValueError("Use real unit sign and gate duration between zero and one")
    if n % 16 or n < 32:
        raise ValueError("Use at least 32 intervals per front, in multiples of 16")
    opts = dict(method="DOP853", rtol=2e-12, atol=5e-16, dense_output=True, max_step=S / 100)
    y0 = [r0, v0, 0.0, cos(itheta), sin(itheta), 0.0, 0.0, a1, e0, 0.0, 0.0]

    def gate(s):
        if not taper:
            return 1.0
        x = min(1.0, max(0.0, (S - s) / (taper * S)))
        return x**3 * (10 + x * (-15 + 6 * x))

    def donor(s, z, inc):
        R, v, ret, p0, p1, w0, w1, ray, E, admitted, emitted = z
        beta = sqrt(1 + R * R + v * v)
        gate_s = gate(s)
        signal = g1 * w0 + g2 * w1
        power = (gate_s * (inc - sqrt(0.5 * e0) * signal)) ** 2
        mu = 4 * E * (beta - E / R**2)
        C = beta + v - 2 * E / R**2
        return [
            v,
            -R - beta * (2 * E / R**3 + (power + inc**2) / E),
            inc**2,
            omega * w0,
            4 * omega * w1,
            -omega * p0 + gate_s**2 * g1 * (sqrt(2 / e0) * inc - 0.5 * signal),
            -4 * omega * p1 + gate_s**2 * g2 * (sqrt(2 / e0) * inc - 0.5 * signal),
            -(1 + ray**2 - mu / ray**2) / (2 * C),
            inc**2 - power,
            (gate_s * inc) ** 2,
            power,
        ]

    def meet(s, z):
        return z[7] - z[0]

    meet.terminal = True
    before = solve_ivp(lambda s, z: donor(s, z, 0.0), (0.0, S), y0, events=meet, **opts)
    sf = before.t[-1]
    if not before.success or not before.status or not (0.0007 < sf < 0.0024):
        raise ArithmeticError("First return outside the grid design")
    cells = n
    windows = WINDOWS

    def make_grid(edges):
        # One smooth interval between successive fronts.
        xi = np.interp(np.arange(cells) / cells, [0, 0.25, 0.5, 1], [0, 0.09, 0.35, 1])
        return np.r_[np.concatenate([a + xi * (b - a) for a, b in zip(edges, edges[1:])]), S]

    grid = make_grid([0, sf, 0.002, 0.00293, 0.004, 0.0054, 0.0073, S])
    n = len(grid) - 1
    ds = np.diff(grid)

    def bundle(knots, values):
        splines = [
            make_interp_spline(knots[i : i + cells + 1], values[i : i + cells + 1], k=5)
            for i in range(0, len(knots) - 1, cells)
        ]
        edges = knots[::cells][1:-1].tolist()

        def evaluate(x):
            if np.isscalar(x):
                return splines[bisect_right(edges, x)](x)
            return np.select(
                [x < e for e in edges], [q(x) for q in splines[:-1]], default=splines[-1](x)
            )

        return evaluate

    def retfit(x):
        return 0.0

    attenuation = np.zeros_like(grid)
    yd = np.maximum(grid - sf, 0)
    logc = 0.0
    r = a1
    zeta = 0.0
    last = None
    for it in range(runs):
        sol = solve_ivp(lambda s, z: donor(s, z, float(retfit(s))), (sf, S), before.y[:, -1], **opts)
        if not sol.success:
            raise ArithmeticError(sol.message)

        def motion(s):
            return sol.sol(s) if s >= sf else before.sol(s)

        R, v, ret, p0, p1, w0, w1, ray, E, admitted, emitted = np.stack(
            [motion(s) for s in grid], axis=1
        )
        Echeck = 0.5 * e0 * (1 + p0 * p0 + p1 * p1 + w0 * w0 + w1 * w1) + ret - admitted
        beta = np.sqrt(1 + R * R + v * v)
        mu0 = 4 * E * (beta - E / R**2)
        Cs = beta + v - 2 * E / R**2
        # Evolve the receiver in the emission label, using the latest attenuation.
        attenuation_fit = bundle(grid, attenuation)

        def state(s, z):
            y, a, H, phi, u, rad, M, W, U, I, damp = z
            R1, v1, ret1, p01, p11, w01, w11, _, E1, _, _ = motion(s)
            c = (sqrt(1 + R1 * R1 + v1 * v1) + v1 - 2 * E1 / R1**2) * np.exp(-attenuation_fit(s))
            V, slope = mod["potential"](phi)[:2]
            rho = V + 0.5 * u * u + rad
            plus = a * (1 + rho + H)
            ydot = plus / c
            amp = float(retfit(s)) if s >= sf else 0.0
            j = gate(s) * (amp - sqrt(0.5 * e0) * (g1 * w01 + g2 * w11)) * sqrt(2 / a**3) / ydot
            x = phi * 1e6
            b = 95 * (x * x + 0.01) ** (-0.1) / (1 + (x / 69) ** 2)
            F, L = j * j, (j - b * u) ** 2
            return ydot, plus, j, F, L, b, rho, slope

        def wall(s, z):
            y, a, H, phi, u, rad, M, W, U, I, damp = z
            ydot, _, j, F, L, b, rho, slope = state(s, z)
            return ydot * np.array(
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
        qi = bundle(Y, np.sqrt(0.5 * a**3) * (j - b * u))
        if np.any(ydnew[1:] >= Y[1:]) or np.any(alpha <= 0):
            raise ArithmeticError("Rays out of order")
        ret_grid = sign * qi(ydnew) * alpha
        ret_clock = np.array([retfit(s) if s >= sf else 0 for s in grid])
        amp_err = max(abs(ret_clock - ret_grid))
        back = make_interp_spline(ydnew[cells:], grid[cells:], k=5)
        new_edges = np.r_[0.0, sf, back(Y[cells : cells * (windows - 1) : cells]), S]
        if np.any(np.diff(new_edges) <= 0):
            raise RuntimeError(new_edges)
        gridnew = make_grid(new_edges)
        clocknew = primitive(np.maximum(gridnew, sf)) - primitive(sf)
        alpha_interp = make_interp_spline(grid[cells:], alpha[cells:], k=5)
        ret_grid = sign * qi(clocknew[cells:]) * alpha_interp(gridnew[cells:])
        ret_grid[0] = 0
        retfit = bundle(gridnew[cells:], ret_grid)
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
        # At convergence, back(Y[i]) is the donor time at which the echo
        # from front i is received. Keep the final grid and fields synchronized.
        if max(residual, diff, amp_err) < 1e-7 and max(residual, diff) < 1e-8:
            if Y[-cells - 1] <= yd[-1] or np.max(abs(gridnew - grid)) > 1e-9:
                raise ArithmeticError("Unresolved echo front")
            break
        grid = gridnew
        ds = np.diff(grid)
        yd = clocknew
    else:
        raise ArithmeticError("Echo iteration did not settle")

    # Both null directions can reconstruct each radius and mass on the physical strip.
    physical = (Y[None, :] >= yd[:, None]) & (Y[None, :] <= Y[:, None])
    P = np.array([gate(s) for s in grid]) ** 2 * (ret_clock - sqrt(0.5 * e0) * (g1 * w0 + g2 * w1)) ** 2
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
        amp_err=amp_err,
        donor_energy=np.max(abs(Echeck - E)),
        proper_energy=np.max(abs(E - e0 - ret + emitted)),
    )
    if (
        max(errors.values()) > 8e-5
        or max(energy, junction, errors["donor_energy"], errors["proper_energy"]) > 5e-10
        or (taper and P[-1] != 0)
        or np.min(a - R) <= 0
        or H.max() >= 0
        or phi.max() >= mod["D"]
        or np.min(u) < -1e-10
        or np.min(rad) < -1e-12
    ):
        raise ArithmeticError(f"Review null-grid calculation: {errors}")
    # The labels s and y are the clocks of emission, not simultaneous events.
    label = make_interp_spline(Y, grid, k=5)(yd[-1]).item()
    return dict(
        steps=n,
        iterations=it + 1,
        fronts=grid[:-1:cells].tolist(),
        emitted=emitted[-1],
        admitted=admitted[-1],
        taper=taper,
        eta=sign,
        excess=mod["potential"](phi[-1])[0] + 0.5 * u[-1] ** 2 - mod["A"],
        final_power=P[-1],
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
        y_d_end=yd[-1],
        last_label=label,
        min_gap=min(a - R),
        min_f=np.min(f[physical]),
        peak_depth=max(attenuation),
        max_error=errors,
    )


def verify_tail(row):
    """Test the numerical premises of the short-interval bounds in README.md."""
    z = row["tail"]
    if row["f"] not in (NEG, POS) or abs(row["eta"]) != 1:
        raise ValueError("Only the two edge mixtures and real unit signs were tested")
    height = 0.01272
    scale = z["phi"] / 0.0012
    X = height * scale**2 * (3 - 2 * scale) + 0.5 * z["u"] ** 2
    excess = X - height
    positive = row["f"] == NEG and row["eta"] == -1
    valid = 2.4e-5 < excess < 3e-5 if positive else excess < -9e-7
    if not (
        valid
        and 4.699 < z["a"] < 4.70
        and -0.0146 < z["H"] < -0.0135
        and 0.000930 < z["phi"] < 0.0012
        and z["u"] > 0
        and z["r"] >= 0
        and X + z["r"] < 0.0132
    ):
        raise ArithmeticError("Last-ray state outside the first-climb comparison")


def study(research, cells):
    old = runpy.run_path(str(research / PREV))
    base = old["prepare"](research, "center")
    spread = old["prepare"](research, "half_positive")[4] - base[4]
    rows = []
    for mixture, taper in ((NEG, 0.0), (POS, 0.0), (NEG, 0.2)):
        data = list(base)
        data[4] += mixture * spread
        for eta in (-1, 1):
            tail = calculate(data, cells, eta, taper, old["cumulative"])
            rows.append(dict(f=mixture, eta=eta, tail=tail))
            verify_tail(rows[-1])
            print(
                cells, mixture, eta, taper, tail["excess"], tail["max_error"]["mass_strip"], flush=True
            )
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--research", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--cells", type=int, nargs="+", default=[64, 96])
    args = parser.parse_args()
    results = [row for n in args.cells for row in study(args.research, n)]
    with args.output.open("x") as out:
        out.write(json.dumps(results, sort_keys=True, allow_nan=False, indent=2) + "\n")
