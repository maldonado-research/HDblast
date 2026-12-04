"""Effective round-shell wall model in shell proper time and parent units."""

from dataclasses import dataclass
from math import cosh, exp, pi, sin, sqrt, tanh
from pathlib import Path
import json

import numpy as np
from scipy.integrate import solve_ivp

PARENT = (
    Path(__file__).resolve().parents[2]
    / "HDBLAST_EMITTER_INTERFERENCE_20261203"
    / "runs"
)


def inputs():
    potential = json.loads((PARENT / "plateau.json").read_text())["plateau_potential"]
    rows = json.loads((PARENT / "holdout.json").read_text())["rows"]
    return potential, {
        r["label"]: r["final"] for r in rows if r["status"] == "upper_radius_limit"
    }


@dataclass(frozen=True)
class Parameters:
    barrier: float = 0.0003
    frequency: float = 4.0
    damping: float = 4.0
    excursion: float = 1.0
    axion_strength: float = 0.0  # lambda in the dimensionless wall equations
    amplitude: float = 2e-5
    duration: float = 0.5


class Wall:
    def __init__(self, initial, potential, params):
        self.initial, self.V, self.p = initial, potential, params
        self.b = params.barrier
        self.A = 12 * potential / (1 - 2 * self.b)
        self.F = sqrt(self.A * self.b) / params.frequency
        self.qb = self.F * self.b
        self.k0 = 2 * initial["sheet"] / (initial["X"] ** 2 + initial["B"] ** 2)
        self.axion = params.axion_strength

    def potential(self, q):
        x, b = q / self.F, self.b
        V = (
            self.V
            / (1 - 2 * b)
            * (1 - x) ** 2
            * (3 * x * x + (2 - 4 * b) * x + 1 - 2 * b)
        )
        slope = self.A / self.F * x * (x - b) * (x - 1)
        second = self.A / self.F**2 * (3 * x * x - 2 * (1 + b) * x + b)
        return V, slope, second

    def coupling(self, q):
        y = q / self.qb
        th = tanh(y)
        sech2 = 1 / cosh(y) ** 2 if abs(y) < 40 else 0.0
        k = self.k0 * exp(self.p.excursion * th)
        log_slope = self.p.excursion * sech2 / self.qb
        return k, k * log_slope, k * (log_slope**2 - 2 * th * log_slope / self.qb)

    def incident(self, t, y=None):
        if 0 < t < self.p.duration:
            return self.p.amplitude * sin(pi * t / self.p.duration) ** 2
        return 0.0

    def background(self, t, y):
        n, q, v, R, B, D, u = y[:7]
        a = self.initial["a"] * exp(n)
        V, slope, _ = self.potential(q)
        k, dk, _ = self.coupling(q)
        X = D / k
        S = k * (X * X + B * B) / 2
        K = 0.5 * self.initial["pi"] ** 2 * exp(-6 * n)
        dust = self.initial["chi_energy"] * exp(-3 * n)
        e = V + v * v / 2 + R + S + dust + K
        p = -V + v * v / 2 + (R + S) / 3 + K
        h2 = e * (2 + e) + u - 1 / a**2
        if h2 <= 0:
            raise ValueError("Outside expanding chart")
        H = sqrt(h2)
        I = self.incident(t, y)
        O = X - I
        J = I * I - O * O
        Pn = I * I + O * O - B * B / 2
        pump = 0.5 * dk * (X * X - B * B) + 2 * self.axion * B * X
        return a, V, slope, k, X, S, K, dust, e, p, H, I, O, J, Pn, pump

    def rhs(self, t, y):
        n, q, v, R, B, D, u = y[:7]
        a, V, slope, k, X, S, K, dust, e, p, H, I, O, J, Pn, pump = self.background(
            t, y
        )
        return [
            H,
            v,
            pump - slope - (3 * H + self.p.damping) * v,
            self.p.damping * v * v - 4 * H * R,
            2 * X / a - 2 * H * B,
            -2 * H * D - 2 * k * B / a - 2 * (X - 2 * I) - 2 * self.axion * B * v,
            -4 * H * u - 4 * (H * Pn + (1 + e) * J),
            2 * I * I,
            2 * O * O,
            pump * v,
            self.p.damping * v * v,
            3 * H * (v * v + 2 * K + dust + 4 * (S + R) / 3),
        ]

    def extra_atol(self):
        return np.empty(0)

    def start(self):
        s = self.initial
        return [
            0.0,
            0.0,
            0.0,
            0.0,
            s["B"],
            self.k0 * s["X"],
            s["mu"] / s["a"] ** 4,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
        ]

    def solve(self, end=12.0, rtol=4e-10, max_step=0.04):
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
            ]
        ) * (rtol / 4e-10)
        atol = np.r_[atol, self.extra_atol() * (rtol / 4e-10)]

        def reject(t, y):
            return y[6]

        reject.direction = -1
        reject.terminal = True

        def saddle(t, y):
            return y[1] - self.qb

        def majority(t, y):
            return y[3] - 0.5 * self.background(t, y)[8]

        def minimum(t, y):
            return y[1] - self.F

        saddle.direction = 1
        majority.direction = 0
        minimum.direction = 1
        sol = solve_ivp(
            self.rhs,
            (0.0, end),
            self.start(),
            method="DOP853",
            atol=atol,
            rtol=rtol,
            dense_output=True,
            max_step=max_step,
            events=[reject, saddle, majority, minimum],
        )
        if not sol.success:
            raise ArithmeticError(sol.message)
        return sol
