"""Outward rational bounds for the dimensionless turnaround inequalities in donor.md."""
import argparse
from fractions import Fraction as F
import json
from math import isqrt
from pathlib import Path

SCALE = 10**30


def lo(x):
    return F(isqrt(x*SCALE**2//1), SCALE)


def hi(x):
    return lo(x) + F(1, SCALE)


def require(test, label):
    if not test:
        raise ArithmeticError(label)


def calculate(research):
    source = research/"HDBLAST_EMPTY_MODE_PREPARATION_20261204/handoff-results.json"
    energy = json.loads(source.read_bytes(), parse_float=F)["retained_energy_unit"]
    require(energy > 0, "Energy")
    a0 = F("4.7")
    radius = a0 * F(".999")
    mu0 = a0**2
    beta = mu0/(4*energy)+energy/radius**2
    bp_max = beta-2*energy/radius**2+hi(beta**2-1-radius**2)
    m = F("9.38861968")
    require(mu0-F(3, 2)*energy*bp_max > m, "Launch mass floor")

    height = F(".01272")
    k = height*(2+height)
    upper = 1/(4*k)
    require(upper < F("9.76494"), "Maximum mass at a post-pulse crest")
    require((upper-m)/2 < F(".18816"), "Weighted loss budget")

    # Bound both sides of the unique maximum of (x - m/x - k*x^3)/2.
    left = lo((1+lo(1+12*k*m))/(6*k))
    right = hi((1+hi(1+12*k*m))/(6*k))
    loss = (right-m/right-k*left**3)/2
    require(0 < loss < F(".042681"), "Comoving loss budget")

    incident = a0**2*(lo(1+a0**2-upper/a0**2)-a0)
    require(incident > F("1.303"), "Incident energy when crest follows illumination")
    require(loss/incident < F(".03276"), "Fractional budget")
    print("Mass floor, loss limits and post-pulse incident energy bounds verified.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--research", type=Path, required=True)
    calculate(parser.parse_args().research)
