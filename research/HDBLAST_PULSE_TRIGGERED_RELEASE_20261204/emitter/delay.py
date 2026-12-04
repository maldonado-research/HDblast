"""Reciprocal finite-light-time source/receiver with energy stored in transit."""

from math import cosh, exp, floor, sinh, sqrt
from pathlib import Path
import runpy

import numpy as np
from scipy.integrate import quad, solve_ivp

CIRCUIT = runpy.run_path(str(Path(__file__).resolve().parent / "circuit.py"))
MODEL = CIRCUIT["MODEL"]
Wall = MODEL["Wall"]
ENERGY = 0.0006
FREQUENCY = 4.0
COUPLING = 2.0
END = 2.2


def travel(depth, potential):
    """The specified pre-transition reference lapse and proper radial flight time."""

    def warp(y):
        return cosh(y) - (1 + potential) * sinh(y)

    return warp(depth), quad(lambda y: 1 / warp(y), 0.0, depth)[0]


class RetardedWall(Wall):
    def __init__(self, initial, potential, params, lapse, delay):
        super().__init__(initial, potential, params)
        self.lapse = lapse
        self.delay = delay
        self.solutions = []
        self.amp = -lapse * COUPLING * sqrt(ENERGY / 2)
        self.active_segment = 0

    def earlier(self, t, lag):
        """Use the preceding interval's solution, with zero traveling field before release."""
        i = self.active_segment - lag
        if i < 0:
            return None
        s = min((i + 1) * self.delay, max(i * self.delay, t - lag * self.delay))
        return self.solutions[i](s)

    def inward(self, t):
        previous = self.earlier(t, 1)
        return 0.0 if previous is None else self.amp * previous[13]

    def incident(self, t, y=None):
        a = self.initial["a"] * exp(y[0])
        return self.inward(t) / a**1.5

    def rhs(self, t, y):
        # Wave amplitudes i,o are redshifted into one common clock and scaled
        # by the local areal radius to the 3/2 power. They carry power 2i²,2o².
        rwall = self.initial["a"] * exp(y[0])
        rhs = super().rhs(t, y)
        h = rhs[0]
        i_now = self.amp * y[13]
        i_arrived = self.inward(t)
        o_now = rwall**1.5 * y[5] / self.coupling(y[1])[0] - i_arrived
        previous = self.earlier(t, 1)
        if previous is None:
            o_arrived = 0.0
        else:
            a_prev = self.initial["a"] * exp(previous[0])
            twice = self.earlier(t, 2)
            prev_inward = 0.0 if twice is None else self.amp * twice[13]
            o_arrived = (
                a_prev**1.5 * previous[5] / self.coupling(previous[1])[0] - prev_inward
            )
        u, x = y[13], y[12]
        return rhs + [
            self.lapse * FREQUENCY * u - h * x / 2,
            -self.lapse * FREQUENCY * x
            + h * u / 2
            + COUPLING * (i_now + o_arrived) / sqrt(2 * ENERGY),
            2 * (i_now + o_arrived) ** 2,  # radiation to far side
            2 * (i_arrived**2 - o_now**2),  # net energy into receiver
            2 * self.lapse * ENERGY * h * (u**2 - x**2),  # geometric source work
            2 * (i_now**2 + o_now**2),  # gross waveguide emission
        ]


def one_run(initial, v, params, depth, rtol):
    lapse, delay = travel(depth, v)
    w = RetardedWall(initial, v, params, lapse, delay)
    y = np.array(w.start() + [1.0, 0.0, 0.0, 0.0, 0.0, 0.0])
    first_saddle = None
    first_majority = None
    max_ledger_error = 0.0
    max_pretrigger_error = 0.0
    max_gross_error = 0.0
    peak_transit = 0.0
    min_mu = initial["mu"]
    min_transit = 0.0

    def saddle(t, y):
        return y[1] - w.qb

    def majority(t, y):
        return y[3] - w.background(t, y)[8] / 2

    saddle.direction = majority.direction = 1
    for index in range(int(np.ceil(END / delay))):
        lo, hi = index * delay, min(END, (index + 1) * delay)
        w.active_segment = index
        atol = np.array(
            [
                2e-12,
                2e-14,
                2e-13,
                2e-15,
                2e-16,
                1e-17,
                2e-18,
                2e-20,
                2e-20,
                2e-19,
                2e-15,
                2e-15,
                1e-11,
                1e-11,
                2e-14,
                2e-14,
                2e-15,
                2e-14,
            ]
        ) * (rtol / 4e-10)
        sol = solve_ivp(
            w.rhs,
            (lo, hi),
            y,
            dense_output=True,
            events=(saddle, majority),
            method="DOP853",
            atol=atol,
            rtol=rtol,
            max_step=min(delay, 0.0009),
        )
        if not sol.success:
            raise ArithmeticError(sol.message)
        w.solutions.append(sol.sol)
        if first_saddle is None and len(sol.t_events[0]):
            first_saddle = float(sol.t_events[0][0])
        if first_majority is None and len(sol.t_events[1]):
            first_majority = float(sol.t_events[1][0])
        y = sol.y[:, -1]
        delayed = w.earlier(hi, 1)
        transit = y[17] - (delayed[17] if delayed is not None else 0.0)
        peak_transit = max(peak_transit, transit)
        min_transit = min(min_transit, transit)
        source = 2 * lapse * ENERGY * (y[12] ** 2 + y[13] ** 2)
        total = source + y[14] + y[15] + transit - y[16]
        max_ledger_error = max(max_ledger_error, abs(total / (2 * lapse * ENERGY) - 1))
        error = abs(total - 2 * lapse * ENERGY)
        if first_saddle is None:
            max_pretrigger_error = max(
                max_pretrigger_error, error / (2 * lapse * ENERGY)
            )
        throughput = (
            2 * lapse * ENERGY
            + abs(source)
            + abs(y[14])
            + abs(y[15])
            + abs(transit)
            + abs(y[16])
        )
        max_gross_error = max(max_gross_error, error / throughput)
        min_mu = min(min_mu, y[6] * (initial["a"] * exp(y[0])) ** 4)
    if (
        min_transit < -1e-12
        or max_gross_error > 5e-9
        or max_pretrigger_error > 5e-8
        or max_ledger_error > 0.02
        or min_mu <= 0
    ):
        raise ArithmeticError(
            f"Causal current-sheet check failed: transit {min_transit}, initial-ledger {max_ledger_error}, gross-ledger {max_gross_error}, pretrigger {max_pretrigger_error}, mass {min_mu}"
        )
    return dict(
        depth=depth,
        one_way_flight=delay,
        source_lapse=lapse,
        first_saddle=first_saddle,
        first_radiation_majority=first_majority,
        receiver_time_end=END,
        minimum_bulk_mass=min_mu,
        maximum_energy_in_transit=peak_transit,
        final_transit_energy=transit,
        final_source_energy_common_clock=source,
        final_far_radiation=y[14],
        final_receiver_net_energy=y[15],
        final_source_mechanical_work=y[16],
        energy_ledger_checks_passed=True,
    )


def check():
    v, rows = MODEL["inputs"]()
    center = rows["oct_mesh_center"]
    p = MODEL["Parameters"](barrier=0.0003, excursion=0.0, axion_strength=200000.0)
    direct = CIRCUIT["EmitterWall"](center, v, p, ENERGY, FREQUENCY, COUPLING)
    reference = direct.solve(END)

    def first(array):
        return float(array[0]) if len(array) else None

    zero = dict(
        first_saddle=first(reference.t_events[1]),
        first_radiation_majority=first(reference.t_events[2]),
    )
    rows = [one_run(center, v, p, d, 4e-10) for d in (0.001, 0.002, 0.004)]
    refined = one_run(center, v, p, 0.002, 4e-11)
    for key in (
        "first_saddle",
        "first_radiation_majority",
        "final_receiver_net_energy",
    ):
        if rows[1][key] is None or abs(rows[1][key] - refined[key]) > 3e-8 * max(
            1.0, abs(refined[key])
        ):
            raise ArithmeticError("Positive-delay benchmark missing or unresolved")
    return dict(zero_flight=zero, finite_flight=rows)
