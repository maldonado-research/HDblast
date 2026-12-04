"""Homogeneous late receiver with a dilution-dependent axial field and reciprocal emitter."""
from math import exp, log, sqrt
from pathlib import Path
import runpy

import numpy as np

PARENT = Path(__file__).resolve().parents[2] / "HDBLAST_PULSE_TRIGGERED_RELEASE_20261204"
MODEL = runpy.run_path(str(PARENT/"transition/model.py"))
Wall, Parameters, inputs = (MODEL[k] for k in ("Wall", "Parameters", "inputs"))

ONSET_DENSITY = 1.45e-9
LOG_WIDTH = log(1.25)


def gate(log_radius, dust0):
    """Value and derivative with respect to log radius at fixed comoving number."""
    z = (log(ONSET_DENSITY/dust0) + 3*log_radius) / LOG_WIDTH
    if z <= 0:
        return 0.0, 0.0
    if z >= 1:
        return 1.0, 0.0
    return z**3 * (10 + z*(-15 + 6*z)), 90/LOG_WIDTH * z**2*(1-z)**2


class DensityWall(Wall):
    def __init__(self, initial, potential, energy, quadratures, strength=2e5, port=2.0):
        super().__init__(initial, potential, Parameters(excursion=0.0))
        self.energy, self.quadratures = energy, quadratures
        self.strength, self.port = strength, port
        self.dust0 = initial["chi_energy"]

    def start(self):
        return super().start() + list(self.quadratures) + [0.0]*6

    def extra_atol(self):
        return np.array([1e-11, 1e-11, 2e-14, 2e-14, 2e-14, 1e-23, 2e-23, 1e-15])

    def incident(self, t, y):
        g, _ = gate(y[0], self.dust0)
        a = self.initial["a"] * exp(y[0])
        return -self.port*g * sqrt(self.energy/(2*a**3)) * y[13]

    def background(self, t, y):
        fields = list(super().background(t, y))
        g, gn = gate(y[0], self.dust0)
        axial_invariant = 2*self.strength*y[4]*fields[4]
        fields[9] += axial_invariant*y[1]*gn/3  # density-dependent interaction pressure
        fields[15] += axial_invariant*g
        return fields

    def rhs(self, t, y):
        deriv = super().rhs(t,y)
        H = deriv[0]
        n,q,v,_,B,D = y[:6]
        g, gn = gate(n, self.dust0)
        a, X = self.initial["a"]*exp(n), D/self.k0
        I = self.incident(t,y)
        O = X-I
        # The magnetic sheet responds to the entire time derivative of 2 lambda q g(n).
        deriv[5] -= 2*self.strength*B*(g*v + q*H*gn)
        pressure_work = 2*self.strength*B*X*q*H*gn
        deriv[11] += pressure_work
        x,u = y[12:14]
        gs = self.port*g
        # The last integral measures the original scalar's residual drift along its flat branch.
        return deriv + [4*u-H*x/2, -4*x+H*u/2+gs*sqrt(a**3/(2*self.energy))*X,
                        2*a**3*X*X, 2*a**3*(I*I-O*O), 2*self.energy*H*(u*u-x*x),
                        pressure_work, abs(pressure_work), self.initial["pi"]*exp(-3*n)]
