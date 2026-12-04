"""Exact sudden-release control in the closed, constant-bulk-mass shell model."""

import argparse
from dataclasses import dataclass
from pathlib import Path
import json
import math

from scipy.integrate import solve_ivp
from scipy.optimize import brentq


INPUT = (
    Path(__file__).resolve().parents[2]
    / "HDBLAST_EMITTER_INTERFERENCE_20261203/runs/holdout.json"
)
PLATEAU = 0.111


def root(fun, low, high):
    return brentq(fun, low, high, xtol=1e-20, rtol=2e-15)


@dataclass
class Shell:
    radius: float
    mass: float
    dust: float
    stiff: float
    sheet: float
    phi: float
    velocity: float

    @property
    def curvature(self):
        return 1 / self.radius**2

    @property
    def bulk(self):
        return self.mass / self.radius**4

    @property
    def initial_e(self):
        return PLATEAU + self.dust + self.stiff + self.sheet


def expansion_terms(s, vacuum):
    # G=H^2/x^2, x=a0/a. Apart from the negative constant curvature
    # coefficient, every term is nonnegative. Construct its coefficients
    # directly from the density components.
    components = {0: vacuum, 3: s.dust, 4: PLATEAU - vacuum + s.sheet, 6: s.stiff}
    coef = {0: -s.curvature, 2: s.bulk}
    for i, density in components.items():
        coef[i - 2] = coef.get(i - 2, 0) + 2 * density
        for j, other in components.items():
            coef[i + j - 2] = coef.get(i + j - 2, 0) + density * other
    return {power: amp for power, amp in coef.items() if amp}


def value(coef, x):
    return math.fsum(a * x**n for n, a in coef.items())


def x3_derivative(coef, x):
    # The derivative multiplied by x^3 stays finite at x=0.
    return math.fsum(n * a * x ** (n + 2) for n, a in coef.items() if n)


def minimum(s, vacuum):
    coef = expansion_terms(s, vacuum)
    if vacuum == 0:
        return 0.0, -s.curvature
    if x3_derivative(coef, 1.0) <= 0:
        return 1.0, value(coef, 1.0)
    x = root(lambda t: x3_derivative(coef, t), 0.0, 1.0)
    return x, value(coef, x)


def radiation_equality(s, vacuum):
    radiation = PLATEAU - vacuum + s.sheet
    # Divide by x^4. After initial majority this difference can change sign
    # only once at smaller x: its negative equals a strictly convex
    # function of log(a/a0) that eventually exceeds zero (dust > 0).
    if radiation <= vacuum + s.dust + s.stiff:
        return None
    balance = (
        lambda n: vacuum * math.exp(4 * n)
        + s.dust * math.exp(n)
        + s.stiff * math.exp(-2 * n)
        - radiation
    )
    upper = 1.0
    while balance(upper) < 0:
        upper *= 2
    return root(balance, 0.0, upper)


def case(s, vacuum):
    x_min, g_min = minimum(s, vacuum)
    coef = expansion_terms(s, vacuum)
    turn = None
    if g_min < 0:
        turn = root(lambda x: value(coef, x), x_min, 1.0)
        if x3_derivative(coef, turn) <= 0:
            raise ValueError("First expanding-branch root must be a maximum radius")
    # While the inherited potential is flat, |phi_dot| = |pi0| x^3.
    # Bound its total future travel to the first turn, or through all
    # expansion when G has a strictly positive minimum.
    if turn is None:
        drift = abs(s.velocity) / (2 * math.sqrt(g_min))
    else:
        slope = x3_derivative(coef, turn) / turn**3
        drift = (
            abs(s.velocity)
            * (2 / 3 * (1 - turn) ** 1.5 + 2 * turn * math.sqrt(1 - turn))
            / math.sqrt(slope)
        )
    room = 0.36 - s.phi if s.velocity >= 0 else s.phi - (0.03 + 6e-14)
    if drift >= room:
        raise ValueError("Spectator may reach the edge of the inherited plateau")
    equality_n = radiation_equality(s, vacuum)
    turning_n = None if turn is None else -math.log(turn)
    if equality_n is None:
        duration, ends = 0.0, "no initial majority"
    elif turning_n is not None and turning_n < equality_n:
        duration, ends = turning_n, "maximum radius"
    else:
        duration, ends = equality_n, "shell radiation equals other shell energy"
    initial_acc = -0.5 * x3_derivative(coef, 1.0)
    # Direct acceleration and density checks independent of the polynomial.
    e = s.initial_e
    r = PLATEAU - vacuum + s.sheet
    direct = e * (2 + e) - (1 + e) * (3 * s.dust + 4 * r + 6 * s.stiff) - s.bulk
    if not math.isclose(direct, initial_acc, rel_tol=3e-14, abs_tol=3e-16):
        raise ValueError("Initial acceleration disagrees with the conservation law")
    for x in (1.0, 0.5, 0.02, 0.01):
        rho = vacuum + s.dust * x**3 + r * x**4 + s.stiff * x**6
        H2 = rho * (2 + rho) + s.bulk * x**4 - s.curvature * x**2
        if not math.isclose(H2, x * x * value(coef, x), rel_tol=2e-13, abs_tol=2e-20):
            raise ValueError("Direct density reconstruction and polynomial disagree")
    return dict(
        retained_vacuum=vacuum,
        initial_deceleration=bool(initial_acc < 0),
        initial_acceleration=initial_acc,
        expanding_radiation_efolds=duration,
        spectator_excursion_upper_bound=drift,
        spectator_distance_to_coupling=room,
        end_of_initial_majority=ends,
        turnaround_efolds=turning_n,
        turnaround_radius=None if turn is None else s.radius / turn,
        expanding_forever_in_closure=turn is None,
    )


def independent_full_release(s, exact):
    # y=(a/a0)^2. Its first integral is ydot^2=4 y^2 H^2. Differentiate
    # the density expression directly to get a regular yddot at the turn.
    def rhs(time, state):
        y, speed = state
        dust, rad, stiff = s.dust * y**-1.5, (PLATEAU + s.sheet) / y**2, s.stiff / y**3
        e = dust + rad + stiff
        de = -(1.5 * dust + 2 * rad + 3 * stiff) / y
        return [
            speed,
            2 * (2 * y * e * (2 + e) + 2 * y**2 * (1 + e) * de - s.curvature),
        ]

    def turns(time, state):
        return state[1]

    turns.direction = -1
    turns.terminal = True
    v0 = 2 * math.sqrt(s.initial_e * (2 + s.initial_e) + s.bulk - s.curvature)
    sol = solve_ivp(
        rhs,
        (0, 2 * v0 / s.curvature),
        (1.0, v0),
        events=turns,
        rtol=2e-12,
        atol=(2e-13, 2e-14),
        method="DOP853",
    )
    if not sol.success or len(sol.t_events[0]) != 1:
        raise ValueError("Independent turnaround event missing")
    radius = s.radius * math.sqrt(sol.y_events[0][0, 0])
    error = abs(radius / exact - 1)
    if error > 1e-9:
        raise ValueError("Independent time evolution disagrees with the turnaround")
    return dict(
        turnaround_radius=radius,
        elapsed_proper_time=float(sol.t_events[0][0]),
        relative_radius_error=error,
    )


def analyze(row):
    z = row["final"]
    s = Shell(
        z["a"],
        z["mu"],
        z["chi_energy"],
        0.5 * z["pi"] ** 2,
        z["sheet"],
        z["phi"],
        z["pi"],
    )
    if min(s.mass, s.dust, s.sheet, s.stiff) < 0 or z["D"] != 0 or z["H"] <= 0:
        raise ValueError(
            "Endpoint outside the selected expanding positive-energy sector"
        )
    if not math.isclose(s.initial_e, z["rho"], abs_tol=2e-15, rel_tol=0):
        raise ValueError("Initial surface energy does not close")
    if not math.isclose(
        value(expansion_terms(s, 0.0), 1.0), z["H"] ** 2, abs_tol=5e-10, rel_tol=0
    ):
        raise ValueError("Initial Friedmann constraint does not close")

    crit = root(lambda v: minimum(s, v)[1], 0.0, PLATEAU)
    x, residual = minimum(s, crit)
    if not 0 < x < 1 or abs(residual) > s.curvature * 1e-10:
        raise ValueError("Marginal root not resolved")
    e = s.initial_e
    f_decel = (
        (e * (2 + e) - s.bulk) / (1 + e) - 3 * s.dust - 6 * s.stiff - 4 * s.sheet
    ) / (4 * PLATEAU)
    f_majority = (PLATEAU + s.dust + s.stiff - s.sheet) / (2 * PLATEAU)
    rmax = PLATEAU + s.sheet
    x_bound = root(
        lambda u: u**2 * (4 * rmax * (1 + rmax * u**4) + s.bulk) - s.curvature, 0.0, 1.0
    )
    upper = -math.log(x_bound)
    examples = {
        str(f): case(s, PLATEAU * (1 - f))
        for f in (0.0, 0.49, 0.51, 0.9, 0.99, 0.9999, 1.0)
    }
    below, above = case(s, 0.999 * crit), case(s, 1.001 * crit)
    if (
        not above["expanding_forever_in_closure"]
        or below["expanding_forever_in_closure"]
        or examples["1.0"]["end_of_initial_majority"] != "maximum radius"
        or not 0 <= upper - above["expanding_radiation_efolds"] < 0.001
        or max(ex["expanding_radiation_efolds"] for ex in examples.values()) >= upper
    ):
        raise ValueError("Separatrix or duration bound failed")
    checks = independent_full_release(s, examples["1.0"]["turnaround_radius"])
    return dict(
        initial_radius=s.radius,
        initial_bulk_mass=s.mass,
        release_fraction_for_initial_deceleration=f_decel,
        release_fraction_for_initial_radiation_majority=f_majority,
        critical_retained_fraction=crit / PLATEAU,
        critical_retained_density=crit,
        limiting_static_radius=s.radius / x,
        limiting_static_efolds=-math.log(x),
        all_prompt_fractions_radiation_efolds_upper_bound=upper,
        just_below_critical_retention=below,
        just_above_critical_retention=above,
        fractions=examples,
        full_release_independent_time_integration=checks,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    rows = json.loads(INPUT.read_text())["rows"]
    results = {
        r["label"]: analyze(r) for r in rows if r["status"] == "upper_radius_limit"
    }
    if len(results) != 4:
        raise ValueError("Expected both expanding cases on both fine grids")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
        json.dumps(
            dict(plateau=PLATEAU, rows=results),
            allow_nan=False,
            sort_keys=True,
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    main()
