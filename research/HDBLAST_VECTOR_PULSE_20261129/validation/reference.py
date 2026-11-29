"""Independent finite-mass Dirac traces and phase-space quadrature, in daughter mass units."""
import argparse
import json
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss

WIDTH = 0.035
MASS = 8300.0
SIGMA = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
ONE = np.eye(2)
ZERO = np.zeros((2, 2))
GAMMA = np.array([np.diag([1., 1., -1., -1.])] +
                 [np.block([[ZERO, pauli], [-pauli, ZERO]]) for pauli in SIGMA])
METRIC = (1., -1., -1., -1.)
IDENTITY = np.eye(4)


def spin_traces(s, z):
    """Use fermion completeness and independently trace the two interfering currents."""
    z = np.asarray(z)
    energy = np.sqrt(s) / 2.
    k = np.sqrt((s - 4.) / 4.)
    total = energy * GAMMA[0]
    incoming = k * GAMMA[3]
    outgoing = k * (np.sqrt((1. - z)*(1. + z))[:, None, None] * GAMMA[1] +
                    z[:, None, None] * GAMMA[3])
    a = total - incoming + IDENTITY  # particle 1
    c = total - outgoing + IDENTITY  # particle 3
    t = -2 * k*k * (1 - z)
    u = -2 * k*k * (1 + z)
    beta = np.sqrt(1 - 4/s)
    ds = 1/(s - MASS*MASS + 1j*WIDTH*(s + 2)*beta)
    dt = 1/(t - MASS*MASS)
    du = 1/(u - MASS*MASS)

    def tr(x):
        return x.trace(axis1=-1, axis2=-2)

    # Opposite charges: s against t. Equal charges: t against u.
    rows = []
    for same in (False, True):
        spin_mass = IDENTITY if same else -IDENTITY
        b = total + incoming + spin_mass
        d = total + outgoing + spin_mass
        if same:
            o, p, q, r = c, a, d, b
            dx, dy = dt, du
        else:
            o, p, q, r = b, a, c, d
            dx, dy = ds, dt
        diag_x = np.zeros(len(z))
        diag_y = np.zeros(len(z))
        overlap = np.zeros(len(z))
        for mu, gm in enumerate(GAMMA):
            for nu, gn in enumerate(GAMMA):
                metric = METRIC[mu] * METRIC[nu] / 4
                op = o @ gm @ p @ gn
                qr = q @ gm @ r @ gn
                diag_x += metric * (tr(op)*tr(qr)).real
                diag_y += metric * (tr(o @ gm @ r @ gn)*tr(q @ gm @ p @ gn)).real
                overlap += metric * tr(op @ qr).real
        norm_x = diag_x * abs(dx)**2
        total_norm = norm_x + diag_y * abs(dy)**2 - 2 * np.real(dx * np.conjugate(dy)) * overlap
        if not same:
            rows.append(norm_x)
        rows.append(total_norm/(2 if same else 1))
    return np.asarray(rows) * (12*np.pi*WIDTH)**2 / (32*np.pi*s)


def measurement(s, nodes):
    # Treat both angular end points independently, even for the unlike-charge amplitude.
    # The logarithmic map resolves the sharp spacelike exchange pole at high pair energy.
    x, weights = leggauss(nodes)
    k = (s - 4.)/(2*MASS*MASS)
    masses = np.zeros((3, 4))
    m1 = np.zeros(3)
    q2 = np.zeros(3)
    for i, (lo, hi) in enumerate(zip((-1., -.5, 0., .5), (-.5, 0., .5, 1.))):
        sign = np.sign((lo+hi)/2)
        vl, vh = sorted([1-abs(lo), 1-abs(hi)])
        l = np.log1p(k*vl)
        h = np.log1p(k*vh)
        tlog = l + (x+1)/2*(h-l)
        v = np.expm1(tlog)/k
        dz = (h-l)/2*np.exp(tlog)/k
        z = sign*(1-v)
        prob = spin_traces(s, z) * (dz * weights)
        masses[:, i] = prob.sum(axis=1)
        m1 += prob @ z
        q2 += prob @ (1.5*(1-z*z))
    rates = masses.sum(axis=1)
    out = {}
    for i, name in enumerate(("pole", "unlike", "like")):
        out[name] = dict(sigma=float(rates[i]), cm_flux_sigma=float(2*np.sqrt(1-4/s)*rates[i]),
                         mean_z=float(m1[i]/rates[i]), mean_1_minus_P2=float(q2[i]/rates[i]),
                         angular_bin_probabilities=(masses[i]/rates[i]).tolist())
    return out


def run():
    grid = [4*(1+1e-6), 100., (MASS*.1)**2, (MASS*.7)**2, MASS*MASS*(1-WIDTH),
            MASS*MASS, MASS*MASS*(1+WIDTH), (MASS*1.5)**2, (MASS*10.)**2,
            (MASS*71.8311)**2, (MASS*117.)**2]
    records = []
    errors = []
    for s in grid:
        lower = measurement(s, 12)
        higher = measurement(s, 24)
        for key in higher:
            error = abs(lower[key]["sigma"]/higher[key]["sigma"]-1)
            errors.append(error)
            if error > 2e-8:
                raise ArithmeticError((s, key, error))
        beta = np.sqrt(1-4/s)
        gw = WIDTH*(s+2)
        pole = 12*np.pi*gw*gw/(s*((s-MASS**2)**2+(beta*gw)**2))
        if abs(higher["pole"]["sigma"]/pole-1) > 1e-11:
            raise ArithmeticError("Isolated pole disagrees with closed form")
        if abs(higher["like"]["mean_z"]) > 2e-12:
            raise ArithmeticError("Final-state symmetry lost")
        records.append(dict(s=float(s), sqrt_s_over_M=float(np.sqrt(s)/MASS), values=higher))
    return dict(width=WIDTH, mediator_mass=MASS,
                angle_bin_edges=[-1., -.5, 0., .5, 1.],
                coarse_fine_max_relative_sigma_error=max(errors), records=records)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(), indent=2, allow_nan=False) + "\n")
