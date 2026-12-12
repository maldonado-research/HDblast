"""Independent radial-coordinate test of tensor waves across moving interfaces."""

import argparse
from pathlib import Path
import json
from scipy.interpolate import CubicSpline
import runpy
import numpy as np

ELLS = (2, 256, 1024, 1000, 1048)


def gather(n, sign, p, m, background):
    # Retain a small unforced buffer before the source switches on.
    x = np.arange(m + 1) / m
    data = []

    def observe(d):
        k = d["k"]
        s = d["labels"][k]
        if s < (1 - d["taper"]) * d["target"] - 0.00015:
            return
        a, R = d["a"], d["R"]
        radius = d["radius"]
        if not radius[0] < R < a or radius[-1] != a or np.any(np.diff(radius) <= 0):
            raise ArithmeticError("Incomplete gap interpolation")
        rr = R + x * (a - R)
        C = np.interp(rr, radius, d["C"])
        mu = np.interp(rr, radius, d["mass"])
        C[0] = d["bp"]
        mu[0] = d["ms"]
        data.append(
            np.r_[
                s,
                R,
                d["v"],
                a,
                a * d["H"] / d["g"],
                d["beta"] + d["v"],
                3 * d["heat"] / R**3,
                d["g"],
                d["t"],
                mu,
                C,
            ]
        )

    trial = background(n, sign, observe, p=p)
    data = np.array(data)
    if data[0, 6] != 0.0 or data[0, 0] >= trial["target"] * (1 - trial["taper"]):
        raise ArithmeticError("Missing quiet interval before forcing")
    return data


def cumulative(f, dr):
    """Composite Simpson on pairs. The first interval uses the same quadratic."""
    g = np.empty_like(f)
    g[:, 0] = 0
    g[:, 2::2] = np.cumsum((dr / 3) * (f[:, :-2:2] + 4 * f[:, 1::2] + f[:, 2::2]), axis=1)
    g[:, 1::2] = g[:, :-2:2] + (dr / 12) * (5 * f[:, :-2:2] + 8 * f[:, 1::2] - f[:, 2::2])
    return g


def derivative(f, dr):
    """Fourth-order derivative biased toward the larger-radius inflow."""
    g = np.empty_like(f)
    g[:, 1:-3] = -3 * f[:, :-4] - 10 * f[:, 1:-3] + 18 * f[:, 2:-2] - 6 * f[:, 3:-1] + f[:, 4:]
    g[:, 0] = -25 * f[:, 0] + 48 * f[:, 1] - 36 * f[:, 2] + 16 * f[:, 3] - 3 * f[:, 4]
    g[:, -3] = f[:, -5] - 8 * f[:, -4] + 8 * f[:, -2] - f[:, -1]
    g[:, -2] = -f[:, -5] + 6 * f[:, -4] - 18 * f[:, -3] + 10 * f[:, -2] + 3 * f[:, -1]
    g[:, -1] = 25 * f[:, -1] - 48 * f[:, -2] + 36 * f[:, -3] - 16 * f[:, -4] + 3 * f[:, -5]
    return g / (12 * dr)


def evolve(data, m, ni, ells=ELLS, exact=None):
    """March H at fixed grid index. The common donor node evolves from the gap."""
    if m % 2 or ni % 2 or data.shape[1] != 9 + 2 * (m + 1):
        raise ValueError("Check radial grid")
    L = np.array([ell * (ell + 2) for ell in ells])[:, None]
    interior = 0.08
    xi = np.linspace(-interior, 0, ni + 1)
    xe = np.linspace(0, 1, m + 1)

    def block(H, r, u, b, mu, C, dr, base):
        # u = b + grid velocity
        q = derivative(H, dr)
        root = np.sqrt(r)
        # Integrate (r^(3/2) J)_r by parts to move the derivative off H.
        b_r = (r + mu / r**3) / C
        x = 1.5 * root * b * H
        q1 = (1.5 * (root * b_r + 0.5 * b / root) + L / (2 * C * root)) * H
        J = (base[:, None] * root[0] ** 3 + x - x[:, 0, None] - cumulative(q1, dr)) / (r * root)
        return J + u * q, J

    zeros = np.zeros(len(ells))
    cfl = 0.0
    low_speed = 1e10
    largest_interior_speed = 0.0

    def rhs(H, row, step, check=False):
        nonlocal cfl, low_speed, largest_interior_speed
        s, R, v, a, ap, A, pressure, g, t = row[:9]
        mu = row[9 : 10 + m]
        C = row[10 + m :]
        ri = R + xi
        re = R + (a - R) * xe
        bi = (1 + ri**2) / (2 * A)
        be = (1 + re**2 - mu / re**2) / (2 * C)
        veli = bi + v
        vele = be + v + (ap - v) * xe
        di = interior / ni
        de = (a - R) / m
        cfl = max(cfl, step * float(np.max(veli)) / di, step * float(np.max(vele)) / de)
        low_speed = min(low_speed, float(np.min(veli)), float(np.min(vele)))
        largest_interior_speed = max(largest_interior_speed, float(np.max(veli)))
        base = zeros if exact is None else np.atleast_1d(exact(s, ri[0])[2])
        fi, Ji = block(H[:, : ni + 1], ri, veli, bi, 0.0, A, di, base)
        fe, Je = block(H[:, ni:], re, vele, be, mu, C, de, Ji[:, -1] + pressure)
        if check:
            return (
                g * 2 * Je[:, -1],
                fe[:, 0] - fi[:, -1],
                fe[:, -1] - 2 * Je[:, -1],
                np.max(abs(H[:, : ni // 2]), axis=1),
            )
        fi[:, 0] = 0 if exact is None else exact(s, ri[0])[1]
        fe[:, -1] = 2 * Je[:, -1]
        return np.concatenate([fi[:, :-1], fe], axis=1)

    mids = CubicSpline(data[:, 0], data)(0.5 * (data[1:, 0] + data[:-1, 0]))
    H = np.zeros((len(ells), ni + m + 1))

    if exact is not None:
        _, R, _, a = data[0, :4]
        H[0] = exact(data[0, 0], np.r_[R + xi, R + (a - R) * xe[1:]])[0]
    history = np.empty((len(data), len(ells)))
    history[0] = H[:, -1]
    for i, (u, j, w) in enumerate(zip(data[:-1], mids, data[1:]), start=1):
        h = w[0] - u[0]
        k1 = rhs(H, u, h)
        k2 = rhs(H + 0.5 * h * k1, j, h)
        k3 = rhs(H + 0.5 * h * k2, j, h)
        k4 = rhs(H + h * k3, w, h)
        H += h * (k1 + 2 * k2 + 2 * k3 + k4) / 6
        history[i] = H[:, -1]
    shear, jump, wall, buffer = rhs(H, data[-1], 0.0, True)
    # One-sided fit in receiver proper time. No flux equation enters this estimate.
    times = data[-5:, 8] - data[-1, 8]
    direct = np.linalg.solve(np.vander(times / times[0], increasing=True), history[-5:])[1] / times[0]
    reach = (data[-1, 0] - data[0, 0]) * largest_interior_speed
    if low_speed <= 0 or cfl > 0.58 or (exact is None and reach >= interior / 2):
        raise ArithmeticError(("Review characteristic speeds and support", cfl, low_speed, reach))
    out = dict(
        H=H[:, -1],
        shear=shear,
        jump=jump,
        wall=wall,
        buffer=buffer,
        rate_error=shear - direct,
        cfl=cfl,
        min_speed=low_speed,
        reach=reach,
    )

    if exact is None:
        out.update(measure(data[:, 8], history))
    return out


def measure(clock, history):
    """Derivative of the receiver's computed field and earliest maximum on the closed window."""
    lo, hi = 0.012, 0.016
    if not clock[0] < lo < hi < clock[-1]:
        raise ArithmeticError("Requested time outside trajectory")
    epoch = []
    peak = []
    times = []
    for column in history.T:
        h = CubicSpline(clock, column, extrapolate=False)
        roots = h.derivative().roots()
        inside = roots[(roots > lo) & (roots < hi)]
        points = np.sort(np.r_[lo, inside, hi])
        k = np.argmax(h(points))
        times.append(points[k])
        peak.append(float(h(points[k])))
        epoch.append(float(h(0.01375, 1)))
    return dict(epoch=epoch, peak_time=times, peak_H=peak, t=clock[-1])


def manufactured(m):
    """Static AdS normal mode with zero normal derivative at a=sqrt(2/4)."""
    a = np.sqrt(0.5)
    R = a - 0.04
    C = np.sqrt(1 + R**2)
    g = C / np.sqrt(1 + a * a)

    def exact(s, r):
        phase = 6 * (s / C + np.arctan(r))
        f = 1 + r * r
        H = r**2 / f**3 * np.sin(phase)
        Hs = 6 * r**2 / f**3 * np.cos(phase) / C
        J = 0.5 * Hs - f / (2 * C) * (2 / r - 6 * r / f) * H
        return H, Hs, J

    t = np.linspace(0, 0.05, 4 * m + 1)
    data = np.zeros((len(t), 9 + 2 * (m + 1)))
    data[:, 0] = t
    data[:, 1] = R
    data[:, 3] = a
    data[:, 5] = C
    data[:, 7] = g
    data[:, 8] = t / g
    data[:, 10 + m :] = C
    result = evolve(data, m, 2 * m, ells=(2,), exact=exact)
    ref, hs, _ = exact(t[-1], a)
    return dict(
        cells=m,
        error_H=abs(ref - result["H"][0]),
        error_shear=abs(g * hs - result["shear"][0]),
        error_jump=abs(result["jump"][0]),
    )


def check(research, levels):
    tests = [manufactured(m) for m in (16, 32, 64, 128)]
    for coarse, fine in zip(tests, tests[1:]):
        for key in ("error_H", "error_shear", "error_jump"):
            if fine[key] > max(5e-15, coarse[key] / 10):
                raise ArithmeticError("Review analytic AdS wave convergence")
    # The geometry callback is the only function used from the primary solver.
    background = runpy.run_path(str(research / "HDBLAST_TENSOR_ECHO_20261212/tensor.py"))["background"]
    rows = []
    for n in levels:
        for p in (0, 1):
            for sign in (-1, 1):
                m = n // 32
                data = gather(n, sign, p, m, background)
                row = evolve(data, m, 6 * m)
                if (
                    np.max(abs(row["jump"])) > 2e-7
                    or np.max(abs(row["wall"])) > 1e-7
                    or np.max(abs(row["rate_error"])) > 3e-10
                    or np.max(row["buffer"]) > 1e-17
                ):
                    raise ArithmeticError(("Review boundary diagnostics", row))
                print(n, p, sign, row["epoch"], row["peak_time"], flush=True)
                row.update(sign=sign, p=p, steps=n, ell=ELLS)
                rows.append({k: v.tolist() if isinstance(v, np.ndarray) else v for k, v in row.items()})
    return dict(manufactured=tests, rows=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--research", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--steps", type=int, nargs="+", choices=(2048, 4096), default=[2048, 4096])
    args = parser.parse_args()
    out = check(args.research, args.steps)
    with args.output.open("x") as dest:
        dest.write(json.dumps(out, sort_keys=True, indent=2, allow_nan=False) + "\n")
