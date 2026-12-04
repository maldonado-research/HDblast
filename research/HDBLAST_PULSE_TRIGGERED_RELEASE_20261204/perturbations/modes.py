"""Restricted scalar probes and the full homogeneous tangent on a wall trajectory."""

import math

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar


def maximize(solution, t_end, row, samples=2101):
    """Refine all sampled maxima in the displacement response on this interval."""
    t = np.linspace(0, t_end, samples)

    def magnitude(clock):
        values = solution.sol(clock)
        return np.hypot(values[row], values[row + 1])

    values = magnitude(t)
    last = len(t) - 1
    where = (
        np.flatnonzero(
            (values[1:last] >= values[: last - 1]) & (values[1:last] > values[2:])
        )
        + 1
    )
    peaks = [(float(values[i]), float(t[i])) for i in (0, last)]
    for i in where:
        opt = minimize_scalar(
            lambda u: -magnitude(u),
            bounds=(t[i - 1], t[i + 1]),
            method="bounded",
            options={"xatol": 2e-13},
        )
        peaks.append((-opt.fun, float(opt.x)))
    return max(peaks)


def probes(w, trajectory, ell, stop, method="DOP853", tol=1e-9):
    # Two columns per mode, unit initial displacement or initial velocity omega_0.
    angular = ell * (ell + 2)
    ini = w.start()
    omega = np.sqrt(w.p.frequency**2 + angular / w.initial["a"] ** 2)
    z = np.zeros((len(ell), 2, 2))
    z[:, 0, 0] = 1
    z[:, 1, 1] = omega

    def equations(t, data):
        y = trajectory.sol(t)
        a, _, _, _, X, _, _, _, _, _, h, *_ = w.background(t, y)
        # Fixed physical electric, magnetic and metric histories; no feedback of
        # the probe on them. The axion slope in the actual model is constant.
        mass = w.potential(y[1])[2] - 0.5 * w.coupling(y[1])[2] * (X * X - y[4] ** 2)
        u = data.reshape(-1, 2, 2)
        derivative = np.empty_like(u)
        derivative[:, 0] = u[:, 1]
        derivative[:, 1] = (
            -(angular / a**2 + mass)[:, None] * u[:, 0]
            - (3 * h + w.p.damping) * u[:, 1]
        )
        return derivative.ravel()

    result = solve_ivp(
        equations,
        (0, stop),
        z.ravel(),
        method=method,
        atol=tol * 1e-2,
        rtol=tol,
        dense_output=True,
        max_step=0.02,
    )
    if not result.success:
        raise ArithmeticError("Scalar probe did not converge")
    return result


def responsive(w, trajectory, stop):
    """All seven dynamical wall variables differentiated about the homogeneous orbit."""
    if w.p.excursion != 0:
        raise ValueError(
            "Full tangent in this test uses the constant Maxwell coefficient"
        )

    def equations(t, data):
        y = trajectory.sol(t)
        a, _, slope, k, X, _, kin, dust, e, _, h, _, O, J, Pn, _ = w.background(t, y)
        n, q, v, r, B, D, u = y[:7]
        dn, dq, dv, dr, dB, dD, du = data.reshape(7, 2)
        dX = dD / k
        de = (
            slope * dq + v * dv + dr + k * (X * dX + B * dB) - (6 * kin + 3 * dust) * dn
        )
        dh = ((2 + 2 * e) * de + du + 2 * dn / a**2) / (2 * h)
        dJ = -2 * O * dX
        dPn = 2 * O * dX - B * dB
        dpump = 2 * w.axion * (B * dX + X * dB)
        return np.array(
            [
                dh,
                dv,
                dpump
                - w.potential(q)[2] * dq
                - (3 * h + w.p.damping) * dv
                - 3 * v * dh,
                2 * w.p.damping * v * dv - 4 * (dh * r + h * dr),
                2 * (dX - X * dn) / a - 2 * (dh * B + h * dB),
                -2 * (h * dD + D * dh)
                - 2 * k * (dB - B * dn) / a
                - 2 * dX
                - 2 * w.axion * (B * dv + v * dB),
                -4 * (dh * u + h * du)
                - 4 * (dh * Pn + h * dPn + de * J + (1 + e) * dJ),
            ]
        ).ravel()

    z = np.zeros((7, 2))
    z[1, 0] = 1
    z[2, 1] = w.p.frequency
    result = solve_ivp(
        equations,
        (0.0, stop),
        z.ravel(),
        method="DOP853",
        rtol=2e-9,
        atol=1e-12,
        dense_output=True,
        max_step=0.01,
    )
    if not result.success:
        raise ArithmeticError("Full homogeneous tangent failed")
    # Two fresh finite-offset initial-value pairs include perturbations to
    # the passive pulse response and expansion in the finite-difference comparison.
    grid = np.linspace(0.05, stop, 87)
    for column in (0, 1):
        curves = []
        eps = w.qb * 1.0e-4
        for sign in (1, -1):
            init = np.array(w.start(), dtype=float)
            init[1 + column] += sign * eps * (1 if column == 0 else w.p.frequency)
            sol = solve_ivp(
                w.rhs,
                (0.0, stop),
                init,
                method="DOP853",
                rtol=1e-10,
                atol=np.array(
                    [
                        1e-14,
                        6e-16,
                        6e-15,
                        6e-17,
                        6e-18,
                        3e-19,
                        2e-20,
                        2e-22,
                        2e-22,
                        2e-21,
                        2e-17,
                        2e-17,
                    ]
                ),
                dense_output=True,
                max_step=0.0075,
            )
            if not sol.success:
                raise ArithmeticError("Shifted initial value solve failed")
            curves.append(sol.sol(grid)[1])
        fd = (curves[0] - curves[1]) / (2 * eps)
        direct = result.sol(grid)[2 + column]
        if np.max(abs(fd - direct)) / max(abs(direct)) > 9e-4:
            raise ArithmeticError("Full tangent disagrees with shifted wall launches")
    return result


def analyze(w, trajectory):
    if (
        not len(trajectory.t_events[1])
        or not len(trajectory.t_events[2])
        or not len(trajectory.t_events[3])
    ):
        raise ValueError(
            "A saddle, first minimum and radiation-majority crossing are required"
        )
    ti = float(trajectory.t_events[1][0])
    tm = float(trajectory.t_events[3][0])
    tr = float(trajectory.t_events[2][0])
    stop = tr
    ell = np.array([0, 1, 120, 1000, 10000, 30000, 50000], dtype=int)
    sol = probes(w, trajectory, ell, stop)
    check = probes(w, trajectory, ell, stop, method="RK45", tol=3e-9)
    grid = np.linspace(0, stop, 1101)
    omega = np.sqrt(w.p.frequency**2 + ell * (ell + 2) / w.initial["a"] ** 2)
    sample = sol.sol(grid).reshape(len(ell), 2, 2, -1)
    alternative = check.sol(grid).reshape(len(ell), 2, 2, -1)
    err = np.max(abs(sample - alternative), axis=(1, 2, 3)) / np.max(
        abs(sample), axis=(1, 2, 3)
    )
    if max(err) > 4e-6:
        raise ArithmeticError("Scalar-mode transfer differs across integrators")
    out = []
    for i, l in enumerate(ell):
        q = 4 * i
        gain, time = maximize(sol, stop, q)
        fine, fine_time = maximize(sol, stop, q, 4003)
        if abs(gain - fine) > 1e-6 * max(gain, 1):
            raise ArithmeticError("Unresolved maximum gain")
        row = dict(
            ell=int(l),
            initial_frequency=float(omega[i]),
            maximum_field_gain=fine,
            time_at_maximum=fine_time,
            final_gain_at_radiation_majority=float(np.hypot(*sol.sol(stop)[q : q + 2])),
        )
        disc = sorted(set(map(float, np.r_[grid[(grid <= ti)], ti])))
        first = sol.sol(disc)[q : q + 2]
        row["peak_gain_before_background_saddle"] = float(max(np.hypot(*first)))
        out.append(row)
    tangent = responsive(w, trajectory, stop)
    peak, when = maximize(tangent, stop, 2, 4003)
    # For a homogeneous perturbation calculate the displacement of the
    # first majority event along the perturbed orbit at fixed time coordinate.
    y = trajectory.sol(tr)
    a, _, slope, k, X, _, kin, dust, e, p, h, _, _, J, _, _ = w.background(tr, y)
    dn, dq, dv, dr, dB, dD, du = tangent.sol(tr).reshape(7, 2)
    de = (
        slope * dq + y[2] * dv + dr + X * dD + k * y[4] * dB - (6 * kin + 3 * dust) * dn
    )
    majority_slope = w.p.damping * y[2] ** 2 - 4 * h * y[3] + 1.5 * h * (e + p) - J
    majority_shift = float(np.linalg.norm(dr - 0.5 * de) / abs(majority_slope))
    min_shift = float(np.hypot(*tangent.sol(tm)[2:4]) / abs(trajectory.sol(tm)[2]))
    return dict(
        saddle_time=ti,
        first_minimum_time=tm,
        majority_time=tr,
        fixed_field_harmonics=out,
        full_homogeneous_response=dict(
            maximum_field_gain=peak,
            time_at_maximum=when,
            maximum_linear_first_minimum_time_shift_for_1e_minus4_saddle_seed=min_shift
            * w.qb
            * 1e-4,
            maximum_linear_majority_time_shift_for_1e_minus4_saddle_seed=majority_shift
            * w.qb
            * 1e-4,
            final_gain_at_radiation_majority=float(np.hypot(*tangent.sol(stop)[2:4])),
        ),
    )
