"""Forward covariance in Newtonian gauge, independent of the flat adjoint.

See newton.md. Initialization and the final comoving curvature are shared
physical conventions. The evolution and constraint checks use Newtonian
variables throughout.
"""
from math import exp, expm1, pi, sqrt

import numpy as np
from scipy.integrate import solve_ivp

from history import HC, MPL, PIVOT, hubble, theta


def _initial(z, u, w, H, m, g, k):
    """Map flat gauge (F, normal velocity, D, Q) to Newtonian data."""
    F, P, D, Q = np.eye(4)
    comoving = u*P - m*z*F + D - 3*H*(Q-u*F)
    psi = -3*comoving/k**2
    shift = psi/H
    du = m*z - (3*H+g)*u
    dw = g*u**2 - 4*H*w
    transform = np.stack([F-u*shift, P-du*shift+u*psi,
                          D-dw*shift, Q+4*w*shift/3, psi])
    # Remove the constant spectral factors for numerical conditioning.
    field = np.outer(F-H*P, F-H*P) + k*k*np.outer(P, P)
    bath = k**3*np.outer(D, D) + (k/3)*np.outer(Q, Q)
    return np.stack([transform @ field @ transform.T,
                     transform @ bath @ transform.T, np.zeros((5, 5))])


def check(B, length, start=5., stop=.001, k_mpc=PIVOT):
    """Power per log k at k_mpc from three forward covariance matrices."""
    m, g = B.m, B.g
    ell = length*MPL/HC
    mode = B.logk(length, k_mpc)
    t0 = B.clock(mode, start)
    tf = B.clock(mode, stop) if stop else B.cut
    assert tf > t0 and g > 0 and ell > 0
    z, u, w0, a = B.state(t0)
    H = hubble(z, u, w0)
    k0 = exp(mode-a)
    initial = _initial(z, u, w0, H, m, g, k0)
    F, v, D, Q, psi = np.eye(5)

    def rhs(t, data):
        z, u, w, a = B.state(t)
        H = hubble(z, u, w)
        k = exp(mode-a)
        potential_rate = -H*psi - 3*(Q-u*F)
        evolution = np.stack([
            v,
            -(3*H+g)*v - (k*k+m*m)*F + 4*u*potential_rate + (2*m*z-g*u)*psi,
            -4*H*D + k*k*Q + 4*w*potential_rate + 2*g*u*v - g*u*u*psi,
            -3*H*Q - D/3 - (4*w/3)*psi - g*u*F,
            potential_rate,
        ])
        product = evolution @ data.reshape(3, 5, 5)
        rates = product + product.transpose(0, 2, 1)
        impulse = v-u*D
        rates[2] += k**3*theta(w)*np.outer(impulse, impulse)
        return rates.ravel()

    sol = solve_ivp(rhs, (t0, tf), initial.ravel(), method='DOP853',
                    rtol=3e-11, atol=2e-16)
    assert sol.success
    cov = sol.y[:, -1].reshape(3, 5, 5)
    z, u, w, a = B.state(tf)
    H = hubble(z, u, w)
    k = exp(mode-a)
    momentum = Q-u*F
    # Poisson constraint in a form that stays regular outside the horizon.
    residual = u*v - m*z*F + D - 3*H*momentum + (k*k/3-u*u)*psi
    for C in cov:
        assert np.linalg.norm(C @ residual) < 1.e-7*np.linalg.norm(C)
    curvature = psi-H*momentum/(u*u+4*w/3)
    field, bath, kicks = curvature @ cov @ curvature
    assert min(field, bath, kicks) > 0
    vacuum = field*k0**2/(24*pi*pi*ell**2)
    return dict(kicks=kicks*g/(6*pi*pi*ell**1.5),
                vacuum=vacuum,
                bath=bath*w0*theta(w0)/(3*pi*pi*ell**1.5),
                field_extra=2*vacuum/expm1(k0/(theta(w0)*sqrt(ell))))
