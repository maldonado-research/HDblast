"""Physical momentum finite-volume check for species feedback.

Run OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -I -B physical.py.
The comparisons test convergence of moments. They are not enclosures.
"""

from math import exp, pi, sqrt
import numpy as np
from scipy.linalg import solve_banded

BETA = 1.4773856488888
C = 0.000663201231
L = (1 - sqrt(0.9996)) / 4
R = 0.5 - L
K0 = 160 * BETA / (20 * pi * 5.1e-7)
TIMES = (0.00048, 0.0008, 0.001, 0.002)
STEPS = [(2, (4, -1), 3), (6, (18, -9, 2), 11), (12, (48, -36, 16, -3), 25)]


def mesh(n):
    # Fixed y=k/a, mirrored exactly to pair y with 1/2-y. Extend the
    # low side for redshift out of the injection band. The high side is empty.
    m = max(24, n // 8)
    gap = 0.0004 * L
    half = np.geomspace(gap, 0.25 - L + gap, n + 1) - gap + L
    half = np.r_[np.geomspace(0.96 * L, L, m + 1)[:-1], half]
    edge = np.r_[half, 0.5 - half[-2::-1]]
    dy = np.diff(half)
    dy = np.r_[dy, dy[::-1]]
    y = edge[:-1] + dy / 2
    source = 4 * C * 2 * (R - y) / (R - L) ** 2
    source[:m] = source[-m:] = 0
    assert abs(dy @ source / (4 * C) - 1) < 2e-14

    # For density u=dnu/dy the transport term is +d(yu)/dy.
    # Linearly extrapolate from two upstream centres to the left face.
    # Use constant reconstruction below L and in the travelling hard
    # front to prevent ringing. Impose zero inflow at R.
    ratio = np.r_[dy[:-1] / (dy[:-1] + dy[1:]), 0.0]
    ratio[:m] = ratio[-m:] = 0
    ratio[-m - 1] = 1
    ratio[(y > 0.48) & (y < R - 5e-6)] = 0

    def transport(u):
        flux = u.copy()
        flux[:-1] += (u[:-1] - u[1:]) * ratio[:-1]
        flux *= edge[:-1]
        flux[:-1] = flux[1:] - flux[:-1]
        flux[-1] *= -1
        return flux / dy

    # Banded transport Jacobian in order H_0, L_last, H_1, L_last-1, ...
    a, b = edge[:-1] * (1 + ratio), edge[:-1] * ratio
    diag = -a / dy
    up = (a[1:] + b[:-1]) / dy[:-1]
    up2 = -b[1:-1] / dy[:-2]
    jac = np.zeros((9, 2 * len(y)))
    jac[4, ::2], jac[4, 1::2] = diag, diag[::-1]
    jac[2, 2::2], jac[6, 1:-2:2] = up, up[::-1]
    jac[0, 4::2], jac[8, 1:-4:2] = up2, up2[::-1]
    return y, dy, source, transport, jac


def solve(n, parent, dt, fixed=False):
    y, dy, source, transport, jac = mesh(n)
    inv = np.stack((1 / y, 1 / y[::-1]), axis=1).ravel()
    mass = np.repeat(dy, 2)
    moment = mass * inv
    u = np.zeros_like(inv)
    v = np.zeros(5)
    rhs = np.empty((len(u), 3 if fixed else 2))
    if fixed:
        rows = np.empty((2, len(u)))
        rows[0] = moment
    vals, us, vs = [], [], []
    stride = [round(t / dt) for t in TIMES]
    assert max(abs(i * dt - t) for i, t in zip(stride, TIMES)) < 1e-16
    for step in range(1, stride[-1] + 1):
        t = dt * step
        a = exp(t)
        s = source * (t / a)
        co = K0 / a**1.5
        h = 10 * BETA / (a**3 * y**2)
        ell = h[::-1] / 3

        # Trapezoidal start with zero initial derivatives, then BDF 2, 3, 4.
        us, vs = [u] + us[:3], [v] + vs[:3]
        if step == 1:
            d, uh, vh = dt / 2, np.zeros_like(u), np.zeros_like(v)
            u = u.copy()
        else:
            num, weights, den = STEPS[len(us) - 2]
            d = dt * num / den
            uh = sum(f * j for f, j in zip(weights, us)) / den
            vh = sum(f * j for f, j in zip(weights, vs)) / den
            u = 2 * us[0] - us[1]
        for _ in range(9):
            higgs, lepton = u[::2], u[1::2]
            f_h, f_l = h * higgs, ell * lepton
            emit = s * (1 + f_h - f_l - f_h * f_l / parent)
            scale = (4 * C * t / a) / (dy @ emit) if fixed else 1.0
            emit *= scale
            # J=Z'/a. Both species receive the same number of pairs.
            j = co * (moment @ u)
            rhs[:, 0] = uh - u - d * j * inv * u
            rhs[::2, 0] += d * (emit + transport(higgs))
            rhs[1::2, 0] += d * (emit + transport(lepton[::-1])[::-1])
            # Newton matrix = banded terms + one outer product for the
            # common sink and optionally another for source normalization.
            dh = scale * s * h * (1 - f_l / parent)
            dl = -scale * s * ell * (1 + f_h / parent)
            mat = -d * jac
            mat[4] += 1 + d * j * inv
            mat[4, ::2] -= d * dh
            mat[5, ::2] = -d * dh
            mat[3, 1::2] = -d * dl
            mat[4, 1::2] -= d * dl
            rhs[:, 1] = d * co * inv * u
            if fixed:
                rhs[::2, 2] = rhs[1::2, 2] = d * emit / (4 * C * t / a)
                rows[1, ::2], rows[1, 1::2] = dy * dh, dy * dl
            sol = solve_banded((4, 4), mat, rhs, check_finite=False)
            x, b = sol[:, 0], sol[:, 1:]
            if fixed:
                corr = x - b @ np.linalg.solve(np.eye(2) + rows @ b, rows @ x)
            else:
                corr = x - b[:, 0] * ((moment @ x) / (1 + moment @ b[:, 0]))
            u += corr
            if abs(corr).max() < 1e-12 * abs(u).max():
                break
        else:
            raise RuntimeError("Newton iteration failed at t=" + str(t))
        assert u.min() > -1e-21 and f_l.max() < parent and emit.min() >= 0
        number, rate = mass @ u, co * a * (moment @ u)
        pairs = dy @ emit
        v = vh + d * np.array(
            [rate, rate * number, pairs * a / 2, 2 * pairs, rate * (moment @ u) / a]
        )
        if step in stride:
            z, processed, energy, issued, removed = v
            assert abs(issued - removed - number) < 1e-10 * number
            assert abs(energy - processed - a * ((mass / inv) @ u)) < 1.5e-5 * energy
            if fixed:
                assert abs(energy - C * t * t) < 1e-10 * energy
            vals.append([z, processed, number, energy, removed])
    return np.array(vals)


def main():
    results = {}
    for parent, fixed in [(1.0, False), (0.01, False), (0.01, True)]:
        print("P", parent, "fixed injection", fixed)
        coarse = solve(192, parent, 4e-6, fixed)
        mid = solve(384, parent, 2e-6, fixed)
        fine = solve(768, parent, 1e-6, fixed)
        results[parent, fixed] = fine
        print("time, optical depth Z, processed B, waiting N, visible V, removed D")
        for t, row in zip(TIMES, fine, strict=True):
            print(t, *[f"{x:.10g}" for x in row])
        change = abs(mid / coarse - 1).max(axis=1)
        refined = abs(fine / mid - 1).max(axis=1)
        print("Relative changes", change, refined)
        assert max(refined) < 0.00025 and max(refined) < max(change)
    return results


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
