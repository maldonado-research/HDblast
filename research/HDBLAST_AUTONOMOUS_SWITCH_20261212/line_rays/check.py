"""Double-null cross-check for an switch coupled to a second lossless line."""

from bisect import bisect_right

import argparse
from math import cos, sin, sqrt, pi
import json
import runpy
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.interpolate import make_interp_spline

PREV = "HDBLAST_RETURN_FEEDBACK_20261212/rays/check.py"
NEG = -1.134765625


def on_rows(x, values, at, cells):
    """Interpolate one point on each row without straddling an echo front."""
    n = len(x)
    windows = (n - 1) // cells
    left = np.clip(np.searchsorted(x[::cells], at) - 1, 0, windows - 1) * cells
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


class EchoConvergenceError(ArithmeticError):
    """The null-grid fixed point did not meet its convergence criteria."""


def calculate(inputs, n, sign, taper, cumulative, runs=20, K=0.01, horizon=1.25):
    """Keep the same convergence checks when finer ODE integration is needed."""
    # The open exit can have a square-root cusp. Resolve it on the first pass.
    start_tight = K == 0.001 and sign == 1
    try:
        return solve(inputs, n, sign, taper, cumulative, runs, K, horizon, start_tight)
    except EchoConvergenceError:
        if start_tight:
            raise
    # On some SciPy builds, adaptive step choices give a small oscillation
    # in the terminal state even after the moving fronts have settled.
    print("Repeating with tighter ODE integration", n, horizon, K, sign, flush=True)
    return solve(inputs, n, sign, taper, cumulative, runs, K, horizon, True)


def solve(inputs, n, sign, taper, cumulative, runs, K, horizon, tight):
    """Iterate the bulk metric and delayed signed amplitude through the emission cut."""
    mod, omega, g1, g2, itheta, e0, a1, h1, r0, v0 = inputs
    Zf = 4 * pi / omega
    S = horizon * Zf
    if abs(sign) != 1 or not 0 < taper < 0.7 or not 0 < K < 0.5 * e0:
        raise ValueError("Review controller reserve, taper range and real unit sign")
    if n % 32 or n < 64:
        raise ValueError("Use at least 64 intervals per front, in multiples of 32")
    opts = dict(method="DOP853", rtol=2e-12, atol=5e-16, dense_output=True, max_step=S / 100)

    if tight:
        opts.update(rtol=3e-13, atol=2e-16)

    se = sqrt(0.5 * e0)
    # Energy-scaled coordinates have initial squared norm e0/2.
    y0 = [
        r0,
        v0,
        0.0,
        se * cos(itheta),
        se * sin(itheta),
        0.0,
        0.0,
        a1,
        e0,
        0.0,
        0.0,
        0.0,
        0.0,
        0.0,
        0.0,
        0.0,
        0.0,
        0.0,
        1.0,
    ]

    def port(inc, p0, p1, w0, w1, Yline, Z, V):
        """Signed output, mode drive, acceleration, heat rate and ledger integrands."""
        d = (Zf - Z) / (taper * Zf)
        if d >= 1:
            h, h_z = 1.0, 0.0
        elif d <= 0:
            h, h_z = 0.0, 0.0
        else:
            h = (
                d**3 * (10 + d * (-15 + 6 * d))
                if d < 0.5
                else 1 - (1 - d) ** 3 * (1 + 3 * d + 6 * d * d)
            )
            h_z = -30 * d * d * (1 - d) ** 2 / (taper * Zf)
        D = g1 * p0 / omega + g2 * p1 / (4 * omega)
        G = g1 * w0 + g2 * w1

        gamma = (1 - h) / (1 + h)
        kz = 0.0
        if 0 < d < 1:
            g = 1 + 3 * d + 6 * d * d
            gamma = (1 - d) ** 3 * g / (1 + h)
            kz = 30 * d * d * sqrt((1 - d) / g) / ((1 + h) ** 1.5 * taper * Zf)
        kappa = sqrt(gamma)
        reaction = h_z * D + kz * Yline
        w = (2 * inc - h * G - reaction * V) / (1 + gamma)
        force = reaction * w
        return (
            w - inc,
            h * w / 2,
            force / (2 * K),
            gamma * w * w,
            abs(force),
            force * V,
            h * G * w,
            kappa * w,
            kz * Yline * w * V,
            2 * inc - w,
            h * D + kappa * Yline,
        )

    def donor(s, z, inc):
        R, v, ret, p0, p1, w0, w1, ray, E, heat, emitted, _, _, _, Yline, _, _, Z, V = z
        beta = sqrt(1 + R * R + v * v)
        signal, drive, kick, loss, impulse, controller_work, mode_work, Ydot, line_work, area, _ = port(
            inc, p0, p1, w0, w1, Yline, Z, V
        )
        power = signal**2
        mu = 4 * E * (beta - E / R**2)
        C = beta + v - 2 * E / R**2
        return [
            v,
            -R - beta * (2 * E / R**3 + (power + inc**2) / E),
            inc**2,
            omega * w0,
            4 * omega * w1,
            -omega * p0 + g1 * drive,
            -4 * omega * p1 + g2 * drive,
            -(1 + ray**2 - mu / ray**2) / (2 * C),
            inc**2 - power,
            loss,
            power,
            impulse,
            controller_work,
            mode_work,
            Ydot,
            line_work,
            area,
            V,
            kick,
        ]

    def onset(s, z):
        return z[-2] - (1 - taper) * Zf

    def closure(s, z):
        return z[-2] - Zf

    def reversal(s, z):
        return z[-1]

    def meet(s, z):
        return z[7] - z[0]

    meet.terminal = True
    before = solve_ivp(lambda s, z: donor(s, z, 0.0), (0.0, S), y0, events=meet, **opts)
    sf = before.t[-1]
    if not before.success or not before.status or not (0.0007 < sf < 0.0024):
        raise ArithmeticError("First return outside the grid design")
    cells = n

    def make_grid(edges, contact=None):
        # One smooth interval between successive fronts.
        xi = np.interp(np.arange(cells) / cells, [0, 0.25, 0.5, 1], [0, 0.09, 0.35, 1])
        nodes = [a + xi * (b - a) for a, b in zip(edges, edges[1:])]
        # When Y has acquired an offset, kappa_Z Y has a square-root
        # edge on open exit. Place a node at the exit and cluster toward it.
        if contact is not None:
            i = bisect_right(edges, contact) - 1
            a, b = edges[i], edges[i + 1]
            if 0.15 < (contact - a) / (b - a) < 0.85:
                d = contact - a
                e = b - contact
                cuts = [
                    a,
                    a + 0.14 * d,
                    a + 0.50 * d,
                    a + 0.82 * d,
                    contact - 0.04 * d,
                    contact,
                    contact + 0.06 * e,
                    contact + 0.40 * e,
                    b,
                ]
                nodes[i] = np.interp(np.arange(cells) / cells, np.arange(9) / 8, cuts)
        return np.r_[np.concatenate(nodes), S]

    # Seven echo arrivals precede the usual comparison cut, eight the extended cut.
    edges = [0, sf, 0.002, 0.00293, 0.004, 0.0054, 0.0073, 0.00965]
    if horizon == 1.75:
        edges.append(0.0132)
    elif horizon != 1.25:
        raise ValueError("Review the number of echo fronts for this comparison time")
    windows = len(edges)
    grid = make_grid(edges + [S])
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
        sol = solve_ivp(
            lambda s, z: donor(s, z, float(retfit(s))),
            (sf, S),
            before.y[:, -1],
            events=(onset, closure, reversal),
            **opts,
        )
        if not sol.success:
            raise ArithmeticError(sol.message)

        def motion(s):
            return sol.sol(s) if s >= sf else before.sol(s)

        (
            R,
            v,
            ret,
            p0,
            p1,
            w0,
            w1,
            ray,
            E,
            heat,
            emitted,
            impulse,
            control_work,
            mode_work,
            Yline,
            line_work,
            area,
            Z,
            speed,
        ) = np.stack([motion(s) for s in grid], axis=1)
        stored = p0 * p0 + p1 * p1 + w0 * w0 + w1 * w1
        Echeck = 0.5 * e0 - K + stored + K * speed**2 + heat
        beta = np.sqrt(1 + R * R + v * v)
        mu0 = 4 * E * (beta - E / R**2)
        Cs = beta + v - 2 * E / R**2
        # Evolve the receiver in the emission label, using the latest attenuation.
        attenuation_fit = bundle(grid, attenuation)

        def state(s, z):
            y, a, H, phi, u, rad, M, W, U, I, damp = z
            R1, v1, ret1, p01, p11, w01, w11, _, E1, _, _, _, _, _, Y1, _, _, Z1, speed1 = motion(s)
            c = (sqrt(1 + R1 * R1 + v1 * v1) + v1 - 2 * E1 / R1**2) * np.exp(-attenuation_fit(s))
            V, slope = mod["potential"](phi)[:2]
            rho = V + 0.5 * u * u + rad
            plus = a * (1 + rho + H)
            ydot = plus / c
            amp = float(retfit(s)) if s >= sf else 0.0
            j = port(amp, p01, p11, w01, w11, Y1, Z1, speed1)[0] * sqrt(2 / a**3) / ydot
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
            return t - on_rows(Y, t, yd, cells)[:, None]

        gain = 4 * Q[None, :] / D
        knew = along(gain / (r * r))
        znew = along(gain * f)
        # Clock rate at donor from most recent geometry.
        alpha = Cs / on_rows(Y, D, yd, cells)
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
        contact = sol.t_events[0][1] if len(sol.t_events[0]) == 2 else None
        gridnew = make_grid(new_edges, contact)
        clocknew = primitive(np.maximum(gridnew, sf)) - primitive(sf)
        alpha_interp = make_interp_spline(grid[cells:], alpha[cells:], k=5)
        ret_grid = sign * qi(clocknew[cells:]) * alpha_interp(gridnew[cells:])
        ret_grid[0] = 0
        old_retfit = retfit
        retfit = bundle(gridnew[cells:], ret_grid)
        attenuation = np.diag(knew).copy()
        vtest = np.array(
            [Y[-1], M[-1], U[-1], W[-1], phi[-1], u[-1], rho[-1], ret[-1], ydnew[-1], v[-1], H[-1]]
        )
        cerror = max(abs(M - mu0 - np.diag(znew)))
        rerror = max(abs(on_rows(Y, rnew, ydnew, cells) - np.where(grid > sf, R, ray)))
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
        raise EchoConvergenceError("Echo iteration did not settle")

    # Both null directions can reconstruct each radius and mass on the physical strip.
    physical = (Y[None, :] >= yd[:, None]) & (Y[None, :] <= Y[:, None])
    ports = np.stack([port(*z) for z in zip(ret_clock, p0, p1, w0, w1, Yline, Z, speed)]).T
    P = ports[0] ** 2
    endpoint = ports[-1]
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
        area=np.max(abs(area - endpoint + endpoint[0])),
        controller=np.max(abs(K * speed**2 - K - control_work)),
        modes=np.max(abs(stored - 0.5 * e0 - mode_work)),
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
        or max(errors["controller"], errors["modes"]) > 5e-10
        or np.min(a - R) <= 0
        or H.max() >= 0
        or phi.max() >= mod["D"]
        or np.min(u) < -1e-10
        or np.min(rad) < -1e-12
    ):
        raise ArithmeticError(f"Review null-grid calculation: {errors}")

    entries, closures, turns = sol.t_events
    if len(entries) == 0 or len(entries) > 2 or len(closures) > 1:
        raise ArithmeticError("Review gate history")
    open_exit = entries[1] if len(entries) == 2 else None
    closed = closures[0] if len(closures) else None
    # Once the coordinate exits on either side, coupling forces vanish.
    # The computed speed then coasts until the computational cut.
    if closed is not None:
        status = "closed"
        if speed[-1] <= 0 or Z[-1] <= Zf or P[-1] != 0 or open_exit is not None:
            raise ArithmeticError("Unexpected closed-edge state")
    elif open_exit is not None:
        status = "open_exit"
        if speed[-1] >= 0 or Z[-1] >= (1 - taper) * Zf:
            raise ArithmeticError("Unexpected open-edge state")
    else:
        status = "in_transition"
    event = closed if closed is not None else open_exit
    event_excess = None
    coast = None
    heat_closed = None
    if event is not None:
        position = Zf if status == "closed" else (1 - taper) * Zf
        errors["coast"] = abs(Z[-1] - position - (S - event) * speed[-1])
        if errors["coast"] > 5e-10:
            raise ArithmeticError("Unexpected controller drift")
    if closed is not None:
        heat_closed = motion(closed)[9]
        arrival = solw.sol(closed)
        coast = Y[-1] - arrival[0]
        event_excess = mod["potential"](arrival[3])[0] + 0.5 * arrival[4] ** 2 - mod["A"]
        errors["passive"] = abs(heat[-1] - heat_closed - ret[-1] + motion(closed)[2])
        if errors["passive"] > 5e-10:
            raise ArithmeticError("Unexpected late heat")
    # The absolute impulse also follows from the variation of speed between
    # force zeros. Bracket these independently of the adaptive ODE steps.
    lo = entries[0]
    hi = event if event is not None else S

    def sampled_force(s):
        z = motion(s)
        return 2 * K * port(float(old_retfit(s)), *z[3:7], z[14], z[17], z[18])[2]

    def variation(count):
        nodes = lo + (hi - lo) * np.sin(0.5 * pi * np.arange(count + 1) / count) ** 2
        force = np.array([sampled_force(s) for s in nodes])
        roots = [
            brentq(sampled_force, nodes[i], nodes[i + 1], xtol=1e-15)
            for i in np.flatnonzero(force[:-1] * force[1:] < 0)
        ]
        values = sol.sol([lo, *roots, hi])[-1]
        return 2 * K * np.sum(abs(np.diff(values)))

    coarse = variation(512)
    fine = variation(2048)
    errors["impulse"] = abs(fine - impulse[-1])
    errors["refinement"] = abs(fine - coarse)
    if max(errors["impulse"], errors["refinement"], errors["area"]) > 5e-9:
        raise ArithmeticError(f"Review line impulse: {errors}")

    # The labels s and y are the clocks of emission, not simultaneous events.
    label = make_interp_spline(Y, grid, k=5)(yd[-1]).item()
    return dict(
        steps=n,
        iterations=it + 1,
        fronts=grid[:-1:cells].tolist(),
        emitted=emitted[-1],
        heat=heat[-1],
        position=Z[-1],
        speed=speed[-1],
        energy=K,
        stored=stored[-1],
        min_speed=min(speed),
        start=entries[0],
        closure=closed,
        control_work=control_work[-1],
        mode_work=mode_work[-1],
        impulse=impulse[-1],
        impulse_from_speed=fine,
        signed_area=area[-1],
        load_displacement=Yline[-1],
        line_work=line_work[-1],
        heat_to_closure=heat_closed,
        control_energy=K * speed[-1] ** 2,
        open_exit=open_exit,
        reversal_times=turns.tolist(),
        reversal_positions=sol.y_events[2][:, -2].tolist() if len(turns) else [],
        target=Zf,
        horizon=S / Zf,
        coast=coast,
        status=status,
        closure_excess=event_excess,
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


CASES = [
    (1.75, 0.002, 1, "closed", 2),
    (1.25, 0.001, 1, "open_exit", 1),
    (1.25, 0.001, -1, "closed", 0),
    (1.25, 0.003, 1, "in_transition", 0),
    (1.25, 0.003, -1, "closed", 0),
]


def study(research, cells):
    old = runpy.run_path(str(research / PREV))
    data = list(old["prepare"](research, "center"))
    data[4] += NEG * (old["prepare"](research, "half_positive")[4] - data[4])
    rows = []
    for horizon, K, eta, status, turns in CASES:
        row = calculate(data, cells, eta, 1.0 / 3, old["cumulative"], K=K, horizon=horizon)
        print(
            cells,
            horizon,
            K,
            eta,
            row["status"],
            row["reversal_times"],
            row["closure"],
            row["open_exit"],
            row["speed"],
            row["excess"],
            row["max_error"]["mass_strip"],
            flush=True,
        )
        if row["status"] != status or len(row["reversal_times"]) != turns:
            raise ArithmeticError("Review gate state and number of reversals")
        rows.append(dict(f=NEG, eta=eta, tail=row))
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--research", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--cells", type=int, nargs="+", default=[64, 128])
    args = parser.parse_args()
    results = [row for n in args.cells for row in study(args.research, n)]
    with args.output.open("x") as out:
        out.write(json.dumps(results, sort_keys=True, allow_nan=False, indent=2) + "\n")
