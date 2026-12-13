"""Independent Volterra integration of the n=12 charged pulse."""

from pathlib import Path
import json
import sys
from math import asinh, ceil, exp, pi, sqrt

import numpy as np
from scipy.integrate import simpson
from scipy.interpolate import CubicHermiteSpline, CubicSpline
from scipy.optimize import brentq
from scipy.special import erfcx, expn

ROOT = Path(__file__).resolve().parent
Q = 0.303
C = Q * Q / (2 * pi**3)
N = 12


def need(condition, where):
    if not condition:
        raise ArithmeticError(where)


def history(info, rate, step, x0):
    # Integrate the smooth shell equations on each individual incident piece.
    # Extra columns A and y solve the wave without charged current for startup.
    start = info["crossings"]["contact"]
    a0 = start["a"]
    b = info["B"]
    c = N / (a0 * rate)

    def rhs(z, incident):
        a, H, phi, u, m, A, y = z
        v = phi / 0.0012
        w = 1e6 * phi
        k = 95 * (w * w + 0.01) ** (-0.1) / (1 + (w / 69) ** 2)
        energy = 0.5 * u * u + 0.01272 * v * v * (3 - 2 * v)
        F = incident * incident
        P = (incident - k * u) ** 2
        return (
            a * H / rate,
            (1 / a**2 - 2 * m / a**4 - 3 * (1 + energy) * u * u - F - P) / rate,
            u / rate,
            (2 * k * incident - (k * k + 3 * H) * u - 63.6 * v * (1 - v)) / rate,
            -2 * a**4 * ((1 + energy + H) * F - (1 + energy - H) * P) / rate,
            y * a0 / a,
            (b * u - N / a) * (x0 + c * A) / rate,
        )

    def add(z, k, h):
        return tuple(v + h * g for v, g in zip(z, k))

    z = tuple(start[k] for k in ("a", "H", "phi", "u", "mass")) + (0.0, 0.0)
    times, states, derivs = [0.0], [z], [rhs(z, 0.0)]
    knots = info["incident"]
    for (ti, ji), (tf, jf) in zip(knots, knots[1:]):
        if ti * rate > 620000:
            break
        n = ceil((tf - ti) * rate / step)
        h = (tf - ti) * rate / n
        for j in range(n):
            jm = ji + (jf - ji) * (j + 0.5) / n
            j1 = jf if j + 1 == n else ji + (jf - ji) * (j + 1) / n
            k1 = derivs[-1]
            k2 = rhs(add(z, k1, h * 0.5), jm)
            k3 = rhs(add(z, k2, h * 0.5), jm)
            k4 = rhs(add(z, k3, h), j1)
            z = tuple(
                v + h * (o + 2 * p + 2 * q + r) / 6 for v, o, p, q, r in zip(z, k1, k2, k3, k4)
            )
            times.append(tf * rate if j + 1 == n else ti * rate + h * (j + 1))
            states.append(z)
            derivs.append(rhs(z, j1))
    return a0, c, CubicHermiteSpline(times, states, derivs)


def solver(info, rate, mu, step, fraction):
    maximum = 6 * step
    x0 = sqrt(fraction * 1.0e-35)
    h = step
    a0, c, interp = history(info, rate, maximum, x0)
    start = brentq(lambda t: interp(t)[-1] - 0.001, 330000, 440000)
    t = np.arange(start, 560000, h)
    a, H, phi, u, m, _, _ = interp(t).T
    alpha = a / a0
    alprime = alpha * H / rate
    g = (info["B"] * u - N / a) / rate
    A, y, A1, y1, rho, root, wr, J, Jb, D, Tr, Nc = np.zeros((12, len(t)))
    A[:4], y[:4] = interp(t[:4]).T[-2:]
    peak = None
    for j in range(len(t)):
        # AB4 predictor for the wave and the observation potential.
        t0 = alpha[j]
        mass = mu * t0
        coef = h * h / 12
        if j >= 4:
            uA = A[j - 1] + h * (19 * A1[j - 1] - 5 * A1[j - 2] + A1[j - 3]) / 24
            uy = y[j - 1] + h * (19 * y1[j - 1] - 5 * y1[j - 2] + y1[j - 3]) / 24
            A[j] = (
                A[j - 1]
                + h * (55 * A1[j - 1] - 59 * A1[j - 2] + 37 * A1[j - 3] - 9 * A1[j - 4]) / 24
            )
            y[j] = (
                y[j - 1]
                + h * (55 * y1[j - 1] - 59 * y1[j - 2] + 37 * y1[j - 3] - 9 * y1[j - 4]) / 24
            )
        # Complete birth history, transverse momentum already integrated out.
        lag = A[j] - A[:j]
        r = np.sqrt(lag * lag + mass * mass)
        z = erfcx(r * root[:j])
        inverse = wr[:j] * z
        if j > 0:
            inverse[0] *= 0.5
        Jpast = h * (inverse @ lag)
        # Two AM4 corrections. The predicted potential in Jpast stays fixed.
        for k in range(3):
            field = y[j]
            if field > 0:
                rho[j] = C * field * field / t0 * exp(-pi * mass**2 / field)
                root[j] = sqrt(pi / field)
                wr[j] = rho[j] * sqrt(pi) * root[j]
                zz = erfcx(root[j] * mass)
                L0 = mass + sqrt(field) * zz / 2
                M0 = sqrt(pi) * root[j] * zz
            else:
                L0, M0 = mass, 1 / mass
                rho[j] = wr[j] = root[j] = 0.0
            A1[j] = field / t0
            # Upper-end trapezoid correction plus the pure-lag fourth term.
            J[j] = Jpast + coef * rho[j] * M0 * A1[j]
            if field > 0:
                M3 = (2 * pi / field) * (1 / mass - M0)
                J[j] += h**4 / 240 * rho[j] * (A1[j] ** 3) * M3
            Jb[j] = rho[j] * L0 / A1[j] if field > 0 else 0.0
            y1[j] = g[j] * (x0 + c * A[j]) - (J[j] + Jb[j]) / t0
            if j >= 4 and k != 2:
                A[j] = uA + 0.375 * h * A1[j]
                y[j] = uy + 0.375 * h * y1[j]
        drho = (
            rho[j]
            * (
                (2 + pi * mass * mass / field) * y1[j] / field
                - (1 + 2 * pi * mass * mass / field) * alprime[j] / t0
            )
            if field > 0
            else 0.0
        )
        slope = drho * L0 + (
            rho[j] * (L0 - mass * mass * M0) * y1[j] / (2 * field) if field > 0 else 0.0
        )
        Nc[j] = h * (rho[:j].sum() - 0.5 * rho[0] + rho[j] / 2) - coef * drho
        D[j] = (
            h
            * (
                rho[:j] @ r
                - (0.5 * rho[0] * r[0] if j else 0.0)
                + inverse @ (y[:j] / (2 * pi))
                + 0.5 * rho[j] * L0
            )
            - coef * slope
        )
        Tr[j] = h * mass * mass * (inverse.sum() + 0.5 * rho[j] * M0)
        if j == 0:
            Nc[j] = D[j] = Tr[j] = J[j] = 0.0
        if j < 4:
            continue

        def state():
            e = y[j - 1 : j + 1] / alpha[j - 1 : j + 1] ** 2
            slope = (y1[j - 1 : j + 1] - 2 * H[j - 1 : j + 1] * y[j - 1 : j + 1] / rate) / alpha[
                j - 1 : j + 1
            ] ** 2
            eg = CubicHermiteSpline(t[j - 1 : j + 1], e, slope)
            event = brentq(eg.derivative(), t[j - 1], t[j])
            ti = t[j - 3 : j + 1]
            k = A[j - 3 : j + 1]
            pa = CubicHermiteSpline(ti, k, A1[j - 3 : j + 1])(event)
            items = [Tr, Nc, D, J, Jb, u, a]
            reading = CubicSpline(ti, np.array([item[j - 3 : j + 1] for item in items]).T)(event)
            return dict(
                s=event,
                t=event / rate,
                potential=float(pa),
                electric=float(eg(event)),
                **dict(zip("trace both D J Jbirth u a".split(), reading))
            )

        deriv = y1[j] - 2 * H[j] * y[j] / rate
        if peak is None and deriv < 0:
            peak = state()
        elif peak is not None and (deriv >= 0 or field <= 0):
            need(field > 0, "unexpected zero before minimum")
            end = state()
            break
    else:
        raise ArithmeticError("no endpoint reached")
    r = slice(j + 1)
    w = info["B"] * u[r] * (x0 + c * A[r]) * y[r] / rate
    work = simpson(w, dx=h)
    mcor = simpson(H[r] * Tr[r] / rate, dx=h)
    balance = (
        (y[j] ** 2 - y[0] ** 2 + (x0 + c * A[j]) ** 2 - (x0 + c * A[0]) ** 2) / 2
        + D[j]
        - work
        - mcor
    )

    # Evaluate a turning-point identity up to the first physical minimum.
    def to_end(v):
        tail = CubicSpline(t[j - 3 : j + 1], v[j - 3 : j + 1])(end["s"])
        return np.append(v[:j], tail)

    yy = to_end(y)
    al = to_end(alpha)
    x = x0 + c * to_end(A)
    gg = to_end(alpha * g)
    q = to_end(alpha * y1)
    z = pi * mu * mu * al * al / yy
    V = C * yy**3 * expn(4, z)
    Va = -2 * pi * mu * mu * C * al * yy**2 * expn(3, z)
    K = to_end(J + Jb - Nc)

    def line(f, v):
        return np.dot(0.5 * (f[1:] + f[:-1]), np.diff(v))

    level = 0.5 * c * gg * yy**2
    margin = -0.5 * q[0] ** 2 + level[0] - V[0]
    endpoint = 0.5 * q[-1] ** 2 + V[-1]
    drive = line(0.5 * c * yy**2 - x * q, gg)
    mass_term = -line(Va, al)
    lag_term = line(q, K)
    error = level[-1] - (margin + endpoint + drive + mass_term + lag_term)
    identity = dict(
        level=level[-1],
        opening=margin,
        endpoint=endpoint,
        drive=drive,
        mass=mass_term,
        lag=lag_term,
        residual=error,
    )
    # Extract values at a prescribed descending field for a barrier test.
    j0 = np.where((y[:j] <= 0.01) & (t[:j] > peak["s"]))[0][0]
    sl = slice(j0 - 2, j0 + 2)
    instant = brentq(lambda s: CubicSpline(t[sl], y[sl])(s) - 0.01, t[j0 - 1], t[j0])
    probe = dict(
        zip(
            ["x", "N", "y", "u", "a", "alpha", "J", "slope", "D", "H", "phi", "shell_mass"],
            CubicSpline(
                t[sl], np.array([x0 + c * A, Nc, y, u, a, alpha, J, y1, D, H, phi, m])[:, sl].T
            )(instant),
        )
    )
    probe["s"] = instant
    return dict(
        probe=probe,
        peak=peak,
        end=end,
        kind="minimum",
        balance=balance,
        step=step,
        hmax=maximum,
        fraction=fraction,
        identity=identity,
    )


# Chosen after pilot integrations. Each entry is the endpoint S of a 20-unit
# time window, lower x and upper N in millionths, and a lower shell velocity.
BOX = {
    ("0", "full"): (422100, 4.301, 8.406, 0.1521),
    ("0", "reduced"): (456540, 4.258, 8.489, 0.1541),
    ("1", "full"): (415025, 4.347, 8.321, 0.1500),
    ("1", "reduced"): (449510, 4.281, 8.445, 0.1530),
}


def barrier(key, info, rate, mu, run):
    S, X, U, u = BOX[key]
    p = run["probe"]
    need(S - 20 <= p["s"] <= S and p["slope"] < 0 and abs(p["y"] - 0.010) < 1.0e-13, "crossing")
    need(
        X * 1.0e-6 <= p["x"] <= 4.4e-6 and 0 <= p["N"] <= U * 1.0e-6 and 0 <= p["D"] <= 1,
        "wave box",
    )
    need(
        u <= p["u"] <= 0.155 and 0.99999 <= p["alpha"] <= 1 and -0.013 <= p["H"] <= -0.011,
        "shell box",
    )
    need(80e-6 <= p["phi"] <= 100e-6 and 9 <= p["shell_mass"] <= 12, "mass and scalar box")
    times, incident = np.array(info["incident"]).T
    left = np.searchsorted(rate * times, S - 20) - 1
    right = np.searchsorted(rate * times, S + 20000)
    need(0 <= left < right < len(times), "incident span")
    signal = incident[left : right + 1]
    need(signal.min() >= 1.7 and signal.max() <= 3.1, "incident range")
    a0 = info["crossings"]["contact"]["a"]
    need(
        4.69999 <= a0 <= 4.7
        and 452540940 <= rate <= 452540942
        and 5201356180 <= info["B"] <= 5201356184,
        "inputs",
    )
    need(0.2861 <= mu <= 0.2862 and 5.6419e-9 <= N / (a0 * rate) <= 5.642e-9, "scales")
    alpha = 0.9999
    pstar = 1.1e-16
    need(
        C * 0.01 * exp(-pi * (mu * alpha) ** 2 / 0.01) < pstar
        and sqrt(mu * mu + 0.01 / pi) < 0.30,
        "creation",
    )
    g = alpha * (5201356180 * u - N / 4.699) / 452540942
    d = U * 1.0e-6 + 0.30 * pstar - g * X * 1.0e-6
    G = 5.6419e-9 * g - pstar
    floor = sqrt(0.010**2 - d * d / G)
    duration = asinh(d / (floor * sqrt(G))) / sqrt(G)
    need(0 < duration < 19000 and 0 < d / G < 100, "comparison range")
    need(
        run["end"]["electric"] >= floor and run["end"]["s"] - p["s"] <= duration,
        "comparison vs integration",
    )
    return dict(
        S=S,
        X=X,
        U=U,
        u=u,
        g=g,
        d=d,
        G=G,
        floor=floor,
        potential_limit=d / G,
        duration=duration,
        incident_min=signal.min(),
        incident_max=signal.max(),
    )


def calculate():
    d = json.loads((ROOT / "base/base/input.json").read_text())
    results = {"0": {}, "1": {}}
    for key in BOX:
        pulse, name = key
        case = results[pulse][name] = {}
        info = d["inputs"][pulse + "-16384"]
        for resolution, h in [("coarse", 4), ("fine", 2)]:
            result = solver(info, d["rate"], d["mu"], h, 1.0 if name == "full" else 0.001)
            case[resolution] = result
            case["comparison"] = barrier(key, info, d["rate"], d["mu"], result)
            identity = result["identity"]
            need(abs(result["balance"]) < 1.0e-10, "work")
            need(abs(identity["residual"]) < 1.0e-7 * identity["level"], "turning identity")
            need(0.995 < identity["drive"] / identity["level"] < 1.005, "drive fraction")
        for item in ("peak", "end"):
            for var, atol in [("electric", 6e-8), ("s", 0.2)]:
                need(
                    abs(case["coarse"][item][var] - case["fine"][item][var]) < atol,
                    "mesh convergence",
                )
    return results


def check(old, new):
    if isinstance(old, dict):
        need(old.keys() == new.keys(), "keys")
        for field in old:
            check(old[field], new[field])
    elif isinstance(old, float):
        need(np.isclose(old, new, rtol=2e-6, atol=5e-17), "record comparison")
    else:
        need(old == new, "record")


if __name__ == "__main__":
    if sys.argv[1:] not in ([], ["--write"]):
        raise SystemExit("usage: python memory.py [--write]")
    output = ROOT / "memory.json"
    results = calculate()
    if sys.argv[1:]:
        output.write_text(json.dumps(results, indent=2, allow_nan=False) + "\n")
    else:
        check(json.loads(output.read_text()), results)
    print("Pure n=12 checks passed for two pulses, two seed sizes and two meshes.")
