"""Stationary, dimensionless consistency tests. Run python3 -IB bath.py."""

from math import exp, pi, tanh

import numpy as np
from scipy.integrate import quad, quad_vec, solve_ivp

HBAR = 2.0
OMEGA = 2.0
GAMMA = np.array([4.0, 0.1])
TAU = np.array([0.25, 0.125])
TEMP = 3.0
J = np.array([[0.0, 1.0], [-1.0, 0.0]])


def check(label, err, tol):
    print(f"{label:45s} {err:.3e}")
    if not 0 <= err < tol:
        raise ArithmeticError(label)


def string(w):
    """Solve the junction, both massless ends and the field at once."""
    G = np.array([[0, -1, -1], [1, 0, -1], [1, 1, 0]])
    s = np.sqrt(GAMMA)
    k = GAMMA / TAU

    def equations(values, inputs):
        Q, end1, end2, aM, bB, bM, bD, bE = values
        aB, aE, aD = inputs
        a = np.array([aB, aM, aD])
        b = np.array([bB, bM, bD])
        u1, u2 = -1j * w * np.array([end1, end2])
        f1, f2 = k * (np.array([end1, end2]) - Q)
        return np.r_[(a - b) - G @ (a + b),
                     aM - bM - s[0] * u1, f1 + s[0] * (aM + bM),
                     f2 - 2 * s[1] * aE + GAMMA[1] * u2,
                     bE - aE + s[1] * u2, (OMEGA**2 - w*w)*Q - f1 - f2]

    left = np.column_stack([equations(row, np.zeros(3)) for row in np.eye(8)])
    right = np.column_stack([equations(np.zeros(8), row) for row in np.eye(3)])
    result = np.linalg.solve(left, -right)
    return result[0], result[[6, 7, 4]]


def response(w):
    denom = 1 - 1j * w * TAU
    z = GAMMA / denom
    h = np.sqrt(GAMMA) / denom
    chi = 1 / (OMEGA**2 - w**2 - 1j * w * z.sum())
    scatter = np.diag(denom.conj() / denom) + 2j * w * chi * np.outer(h, h)
    return z, h, chi, scatter


def routing():
    residuals = []
    for w in np.r_[0.0, np.geomspace(1e-4, 1e4, 101), OMEGA]:
        q, matrix = string(w)
        z, h, chi, scatter = response(w)
        predicted = np.eye(3, dtype=complex)
        predicted[:2, :2] = scatter
        residuals.append([max(abs(q - np.r_[2 * chi * h, 0])),
                          np.max(abs(matrix - predicted)),
                          np.max(abs(matrix @ matrix.conj().T - np.eye(3))),
                          abs(abs(matrix[0, 1])**2 -
                              4 * w**2 * abs(chi)**2 * z.real.prod())])
    check("largest response or scattering residual", np.max(residuals), 2e-10)


def line_variances():
    """Integrate line amplitudes directly on the compactified frequency axis."""
    nodes, weights = np.polynomial.legendre.leggauss(128)
    result = np.zeros((2, 2))
    for node, weight in zip(nodes, weights):
        w = (1 + node) / (1 - node)
        measure = 2 * weight / (1 - node)**2 / pi
        amplitudes, _ = string(w)
        incoming = HBAR * w / 4 * np.array([1., 1 / tanh(w / (2 * TEMP))])
        result += measure * np.outer([1, w*w], incoming * abs(amplitudes[:2])**2)
    return result.ravel()


def spectra():
    errors = []
    for g, d in zip(GAMMA, TAU):
        for t in (0.17, 0.5, 1.0):
            k = quad(lambda w: 2 * g / (pi * (1 + (w*d)**2)), 0, np.inf,
                     weight="cos", wvar=t, epsabs=1e-11)[0]
            errors.append(abs(k - g / d * exp(-t/d)))
    check("oscillator cosine transform residual", max(errors), 2e-10)

    def integrands(w):
        z, _, chi, _ = response(w)
        spec = HBAR * w * z.real * abs(chi)**2 / pi
        cold = spec[0]
        warm = spec[1] / tanh(w / (2 * TEMP))
        return np.array([2 * w * chi.imag / pi, cold, warm,
                         w*w * cold, w*w * warm,
                         2 * w * spec.sum() / HBAR])

    result, error = quad_vec(integrands, 0, np.inf, epsrel=1e-11, epsabs=1e-11)
    check("quadrature error estimate", error, 2e-9)
    check("two commutator sum rule residuals", max(abs(result[[0, 5]] - 1)), 2e-10)
    check("direct input field variance residual", max(abs(line_variances() - result[1:5])), 2e-10)
    _, qc, qw, pc, pw, _ = result
    det_full = (qc + qw) * (pc + pw)
    det_warm = qw * pw
    print(f"V_QQ = {qc:.9f} + {qw:.9f}, V_PP = {pc:.9f} + {pw:.9f}")
    print(f"det V full = {det_full:.9f}, warm alone = {det_warm:.9f}")
    if not det_warm < (HBAR / 2)**2 < det_full:
        raise ArithmeticError("unexpected uncertainty comparison")


def finite_bath():
    """Check factorized preparation at finite bandwidth and finite mode count."""
    n = 24
    g, d = GAMMA[0], TAU[0]
    nu = (np.arange(n) + 0.5) * 0.5
    c = nu * np.sqrt(2 * 0.5 * g / (pi * (1 + (nu*d)**2)))
    weight = (c / nu)**2
    A = np.diag(np.r_[OMEGA**2 + weight.sum(), nu**2])
    A[0, 1:] = A[1:, 0] = -c
    eig, basis = np.linalg.eigh(A)
    if eig.min() <= 0:
        raise ArithmeticError("stiffness is indefinite")
    freq = np.sqrt(eig)

    # Integrate the reduced equation for two mean histories. Each cosine
    # convolution uses real and imaginary parts of one auxiliary variable.
    def drift(t, y):
        cols = y.reshape(-1, 2)
        q, p = cols[:2]
        C, S = cols[2:2+n], cols[2+n:]
        slip = (weight @ np.cos(nu*t)) * np.array([1., 0.])
        return np.vstack((p, -OMEGA**2 * q - weight @ C - slip,
                          p - nu[:, None] * S, nu[:, None] * C)).ravel()

    y0 = np.vstack((np.eye(2), np.zeros((2*n, 2)))).ravel()
    times = np.array([0.02, 0.3, 0.7, 1.1, 2.1])
    sol = solve_ivp(drift, (0, times[-1]), y0, t_eval=times,
                    method="DOP853", rtol=1e-12, atol=1e-14)
    if not sol.success:
        raise RuntimeError(sol.message)
    covariance = HBAR / 2 * np.r_[1 / nu, nu]  # independent vacuum
    symplectic = np.kron(J, np.eye(n))
    errors, lower = [], []
    for t, column in zip(times, sol.y.T):
        cos = basis[0] * np.cos(freq*t)
        sin = basis[0] * np.sin(freq*t)
        C, S, D = np.array([cos, sin / freq, -freq * sin]) @ basis.T
        M = np.array([[C[0], S[0]], [D[0], C[0]]])
        B = np.block([[C[1:], S[1:]], [D[1:], C[1:]]])
        errors.extend([np.max(abs(M - column[:4].reshape(2, 2))),
                       np.max(abs(M @ J @ M.T + B @ symplectic @ B.T - J))])
        N = (B * covariance) @ B.T
        cp = N + 0.5j * HBAR * (J - M @ J @ M.T)
        lower.append(np.linalg.eigvalsh(cp)[0])
    check("finite bath drift or commutator residual", max(errors), 2e-10)
    print(f"smallest sampled CP eigenvalue                {min(lower):.9g}")
    if min(lower) < -1e-11:
        raise ArithmeticError("finite channel failed")


if __name__ == "__main__":
    routing()
    spectra()
    finite_bath()
