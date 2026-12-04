"""Independent integration of a native Maxwell trigger in shell log radius."""

from math import exp, sqrt
from typing import NamedTuple

from scipy.integrate import solve_ivp


class WallState(NamedTuple):
    radius: float
    velocity: float
    radiation: float
    magnetic: float
    coupling: float
    coupling_derivative: float
    electric: float
    potential_derivative: float
    energy: float
    enthalpy: float
    mass_density: float
    hubble: float
    radial: float


def solve(
    initial,
    plateau,
    barrier,
    field_scale,
    friction,
    axion,
    incident,
    coefficient,
    deadline,
    emitter_energy=None,
):
    """Use rescaled canonical fields and the signed-square gravity evolution."""
    a0 = initial["a"]
    r_dust = initial["chi_energy"]
    r_stiff = initial["pi"] ** 2 / 2
    k0, _ = coefficient(0.0)
    mag0, x0 = initial["B"], initial["X"]
    field0 = k0 * (x0 * x0 + mag0 * mag0) / 2
    other0 = r_dust + r_stiff + field0
    grav0 = initial["mu"] / a0**4 + other0 * (2 + 2 * plateau + other0) + mag0**2
    start = [0, 0, 0, 0, mag0, k0 * x0, grav0, initial["mu"] / a0**4]
    if emitter_energy is not None:
        # Oscillator positions and momenta carry opposite square-root radius factors.
        start += [1.0, 0.0, 0.0, 0.0, 0.0]
    gravity_baseline = plateau * (2 + plateau)
    strength = 12 * plateau / (1 - 2 * barrier)

    def fields(n, y):
        t, x, momentum, heat, bmag, disp, offset, _ = y[:8]
        ratio = exp(-n)
        a = a0 / ratio
        v, bat, mag = momentum * ratio**3, heat * ratio**4, bmag * ratio**2
        kinetic = v * v / 2
        k, kp = coefficient(x)
        electric = disp * ratio**2 / k
        gauge = k * (electric**2 + mag**2) / 2
        dust = r_dust * ratio**3
        spectator = r_stiff * ratio**6
        up = (strength / field_scale) * x * (x - barrier) * (x - 1)
        du = strength * x * x * (x * x / 4 - (1 + barrier) * x / 3 + barrier / 2)
        u = (
            plateau
            * (1 - x) ** 2
            * (3 * x * x + (2 - 4 * barrier) * x + 1 - 2 * barrier)
            / (1 - 2 * barrier)
        )
        other = gauge + kinetic + dust + spectator + bat
        e = other + u
        enthalpy = v * v + dust + 2 * spectator + (4 / 3) * (bat + gauge)
        mass_density = offset - (du + other) * (2 + e + plateau) - mag**2
        h2 = gravity_baseline + offset - mag**2 - a**-2
        h = sqrt(h2)
        if emitter_energy is None:
            inc = incident(t)
        else:
            inc = -2 * sqrt(emitter_energy / (2 * a0**3)) * ratio * y[9]
        radial = 2 * inc - electric
        return WallState(
            a,
            v,
            bat,
            mag,
            k,
            kp,
            electric,
            up,
            e,
            enthalpy,
            mass_density,
            h,
            radial,
        )

    def rhs(n, y):
        a, v, bat, B, k, kp, X, up, e, enthalpy, mass, h, Z = fields(n, y)
        expansion = a * h
        force = kp * (X * X - B * B) / 2 + 2 * axion * B * X - up
        displacement_source = -2 * k * B / a + 2 * Z - 2 * axion * B * v
        gprime = (
            -4 * mass
            - 6 * (1 + e) * enthalpy
            - 2 * (1 - expansion**-2) * B**2
            - 2 * (X - B / expansion) ** 2
            - 2 * Z * Z
        )
        derivative = [
            1 / h,
            v / (field_scale * h),
            exp(3 * n) * (force - friction * v) / h,
            exp(4 * n) * friction * v * v / h,
            2 * exp(2 * n) * X / expansion,
            exp(2 * n) * displacement_source / h,
            gprime,
            -4 * exp(4 * n) * ((X * X + Z * Z - B * B) / 2 + (1 + e) * X * Z / h),
        ]

        if emitter_energy is not None:
            # Receiver-induced drive X is solved from its displacement and field.
            om, gs = 4.0, 2.0
            Q, P = y[8:10]
            drive = gs * exp(n) * sqrt(a0**3 / (2 * emitter_energy)) * X / h
            osc_x, osc_u = exp(-n / 2) * Q, exp(n / 2) * P
            I = -gs * sqrt(emitter_energy / (2 * a**3)) * osc_u
            derivative.extend(
                [
                    om * exp(n) * P / h,
                    -om * exp(-n) * Q / h + drive,
                    2 * a**3 * X**2 / h,
                    2 * a**3 * X * (2 * I - X) / h,
                    2 * emitter_energy * (osc_u * osc_u - osc_x * osc_x),
                ]
            )
        return derivative

    def saddle(n, y):
        return y[1] - barrier

    saddle.direction = 1

    def majority(n, y):
        fields_at = fields(n, y)
        return fields_at.radiation - 0.5 * fields_at.energy

    majority.direction = 1

    def stop(n, y):
        return y[0] - deadline

    stop.terminal = True
    stop.direction = 1
    sol = solve_ivp(
        rhs,
        (0, 15),
        start,
        events=(saddle, majority, stop),
        dense_output=True,
        rtol=2e-10,
        atol=[2e-13, 1e-14, 1e-15, 1e-15, 1e-17, 1e-17, 4e-18, 3e-19]
        + ([1e-13, 1e-13, 1e-15, 1e-15, 1e-15] if emitter_energy is not None else []),
        method="LSODA",
        max_step=0.008,
    )
    if not sol.success or len(sol.y_events[2]) != 1:
        raise RuntimeError("Independent log-radius evolution missed its time horizon")
    return sol, fields
