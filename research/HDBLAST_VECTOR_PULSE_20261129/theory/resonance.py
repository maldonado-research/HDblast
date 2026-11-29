"""A finite-mass coherent J=1 probability witness for one dedicated Dirac vector.

Run with Python 3, NumPy and SciPy. Output contains the narrow-resonance
band, two massless phase models and independent helicity-numerator checks.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, minimize_scalar

MASS_RATIO = 8300.0
MASS_SQUARED = MASS_RATIO ** -2
WIDTH = 0.035


def background(x, width=WIDTH, d=MASS_SQUARED):
    """Crossed diagram projected on the antisymmetric transverse helicity state."""
    r = x - 4 * d
    if r < 0:
        raise ValueError("Below the two-particle threshold")
    if r < 0.1:
        # The two integrals are moments of (1-u)^2 and u^2 over 1+r*u.
        low = sum((-r)**j * 2 / ((j + 1) * (j + 2) * (j + 3)) for j in range(20))
        high = sum((-r)**j / (j + 3) for j in range(20))
    else:
        base = np.log1p(r) / r
        first = (1 - base) / r
        high = (0.5 - first) / r
        low = base - 2 * first + high
    beta = np.sqrt(1 - 4 * d / x)
    return 1.5 * width * beta * ((x - 2 * d) * low + 2 * d * high)


def pole(x, width=WIDTH, d=MASS_SQUARED):
    beta = np.sqrt(1 - 4 * d / x)
    return -width * beta * x / (x - 1 + 1j * width * beta * (x + 2 * d))


def disk_distance(a):
    return max(0.0, abs(a - 0.5j) - 0.5)


def complex_record(a):
    return dict(real=float(a.real), imaginary=float(a.imag))


def witness(x):
    resonance = pole(x)
    shift = background(x)
    total = resonance + shift
    distance = disk_distance(total)
    return dict(
        s_over_mass_squared=float(x), energy_over_mass=float(np.sqrt(x)),
        pole=complex_record(resonance), background=float(shift), total=complex_record(total),
        required_complex_change=float(distance), required_relative_change=float(distance / abs(total)),
        coherent_elastic_S_modulus_squared=float(abs(1 + 2j * total)**2),
    )


def phase_models(x):
    """Exactly elastic illustrations for the massless vector eigenchannel alone."""
    delta = x - 1
    numerator = WIDTH * x
    b = background(x, d=0)
    resonance_S = (delta - 1j * numerator) / (delta + 1j * numerator)
    background_S = (1 + 1j * b) / (1 - 1j * b)
    factorized = (resonance_S * background_S - 1) / (2j)
    k_num = -numerator + b * delta
    k_sum = k_num / (delta - 1j * k_num)
    born_plus_pole = pole(x, d=0) + b
    for amplitude in (factorized, k_sum):
        if abs(abs(1 + 2j * amplitude) - 1) > 2e-14:
            raise ArithmeticError("Illustrative elastic phase failed unit-modulus check")
    return dict(energy_over_mass=float(np.sqrt(x)), prescribed=complex_record(born_plus_pole),
                product_of_phases=complex_record(factorized), summed_K=complex_record(k_sum))


def spinor_check():
    """Independently contract rotating positive- and negative-energy Dirac states."""
    eye = np.eye(2)
    zero = np.zeros((2, 2))
    sigma = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
    gamma = np.array([np.diag([1, 1, -1, -1])] +
                     [np.block([[zero, p], [-p, zero]]) for p in sigma])
    metric = np.array([1, -1, -1, -1])
    def spinor(momentum, energy, chi, antiparticle):
        large = np.sqrt(energy + 1) * chi
        small = (np.einsum('i,ijk->jk', momentum, sigma) @ chi) / np.sqrt(energy + 1)
        return np.concatenate((small, large) if antiparticle else (large, small))
    def current(left, right):
        return (left.conj() @ gamma[0]) @ gamma @ right
    errors = []
    for s in (4.001, 20.0, MASS_RATIO**2, 1.037 * MASS_RATIO**2):
        e = np.sqrt(s) / 2
        p = np.sqrt(s/4 - 1)
        for z in (-1.0, -0.7, 0.0, 0.5, 0.99999, 1.0):
            c, v = np.sqrt((1 + z) / 2), np.sqrt((1 - z) / 2)
            rotate = np.array([[c, -v], [v, c]])
            k = np.array([0, 0, p])
            q = p * np.array([2*c*v, 0, z])
            for initial in (0, 1):
                u1 = spinor(k, e, eye[initial], False)
                v2 = spinor(-k, e, eye[1-initial], True)
                for final in (0, 1):
                    u3 = spinor(q, e, rotate @ eye[final], False)
                    v4 = spinor(-q, e, rotate @ eye[1-final], True)
                    ns = np.dot(metric * current(v2, u1), current(u3, v4))
                    nt = np.dot(metric * current(u3, u1), current(v2, v4))
                    if initial == final:
                        expected_s, expected_t = -s * (1 + z), (s - 2) * (1 + z)
                    else:
                        expected_s, expected_t = s * (1 - z), -2 * (1 - z)
                    errors.extend([abs(ns - expected_s) / s, abs(nt - expected_t) / s])
    return float(max(errors))


def main():
    quadrature_errors = []
    for x in (5*MASS_SQUARED, 0.0001, 0.07, 0.1, 0.11, 0.95, 1.0, 3.0, 100.0):
        d = MASS_SQUARED
        integral = quad(lambda u: ((x-2*d)*(1-u)**2 + 2*d*u*u)/(1+(x-4*d)*u),
                        0, 1, epsabs=1e-18, epsrel=1e-12)[0]
        reference = 1.5 * WIDTH * np.sqrt(1-4*d/x) * integral
        quadrature_errors.append(abs(background(x) / reference - 1))
    controls = dict(max_numerator_error_in_units_s=spinor_check(),
                    max_background_relative_quadrature_error=float(max(quadrature_errors)))
    if max(controls.values()) > 3e-12:
        raise ArithmeticError(controls)
    def real_half_excess(x):
        return (pole(x) + background(x)).real - 0.5
    shoulder = brentq(lambda x: x-1 + WIDTH * np.sqrt(1-4*MASS_SQUARED/x)
                      * (x+2*MASS_SQUARED), 0.87, 1.0, xtol=1e-15)
    edges = [brentq(real_half_excess, 0.9, shoulder, xtol=1e-15),
             brentq(real_half_excess, shoulder, 1, xtol=1e-15)]
    maximum = minimize_scalar(lambda x: -real_half_excess(x), bounds=edges,
                              method="bounded", options=dict(xatol=1e-15))
    if not maximum.success or real_half_excess(maximum.x) <= 0:
        raise ArithmeticError("Witness maximization failed")
    return dict(width=WIDTH, mediator_to_daughter_mass=MASS_RATIO, controls=controls,
                lower_crossing=witness(edges[0]), upper_crossing=witness(edges[1]),
                maximum_real=witness(maximum.x), lower_shoulder=witness(shoulder),
                at_resonance=witness(1.0), massless_phase_examples=[
                    phase_models(x) for x in (1/(1+WIDTH), 1, 1/(1-WIDTH))])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    payload = json.dumps(main(), indent=2, sort_keys=True, allow_nan=False) + "\n"
    if args.output is None:
        print(payload, end="")
    else:
        args.output.write_text(payload)
