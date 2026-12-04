"""A passive finite current-sheet emitter adjacent to the receiver, in receiver time."""

from pathlib import Path
import runpy
from math import cos, exp, sin, sqrt

import numpy as np

MODEL = runpy.run_path(str(Path(__file__).resolve().parents[1] / "transition/model.py"))
Wall = MODEL["Wall"]


class EmitterWall(Wall):
    """Close the incident wave with a dynamical source in the thin-collar limit."""

    def __init__(
        self, initial, potential, params, energy, frequency, coupling, phase=0.0
    ):
        super().__init__(initial, potential, params)
        self.energy = energy  # per mirror copy per unit solid angle
        self.frequency = frequency
        self.coupling_constant = coupling
        self.phase = phase

    def incident(self, t, y=None):
        if y is None:
            raise ValueError("Dynamical emission needs the oscillator state")
        a = self.initial["a"] * exp(y[0])
        return -self.coupling_constant * sqrt(self.energy / (2 * a**3)) * y[13]

    def extra_atol(self):
        return np.array([1e-11, 1e-11, 2e-14, 2e-14, 2e-15])

    def start(self):
        return super().start() + [cos(self.phase), sin(self.phase), 0.0, 0.0, 0.0]

    def rhs(self, t, y):
        a, *_ = self.background(t, y)
        rhs = super().rhs(t, y)
        H = rhs[0]
        x, u = y[12:14]
        X = y[5] / self.coupling(y[1])[0]
        I = self.incident(t, y)
        O = X - I
        gs = self.coupling_constant
        # x,u are oscillator displacement/velocity quadratures normalized to
        # sqrt(initial U); their squared norm is current U / initial U.
        port = gs * sqrt(a**3 / (2 * self.energy)) * X
        return rhs + [
            self.frequency * u - H * x / 2,
            -self.frequency * x + H * u / 2 + port,
            2 * a**3 * X**2,
            2 * a**3 * (I * I - O * O),
            2 * self.energy * H * (u * u - x * x),
        ]
