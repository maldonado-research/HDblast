"""Flavour transport on a prescribed expanding momentum shell. See shell.md."""
import argparse
import csv
from math import exp, expm1, log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.linalg import expm

G = 5.1e-7
MU = .01
P0 = sqrt(.25-MU**2)
TARGETS = (10., 30., 100.)
MODES = ('coherent', 'capped', '0.01', '0.1', 'diagonal')
CASES = ((1e-4, 1e-4, True), (1e-4, 1e-3, True), (1e-4, 1e-2, True),
         (1e-6, 1e-4, True), (1e-6, 1e-3, True), (1e-4, 1e-3, False))


def bath(a, warm):
    return .5*(1-a**-2) if warm else 0.


def statistics(a, temp):
    """The second argument is a T/m. Energies in this routine are comoving."""
    E = sqrt(P0**2+(a*MU)**2)
    if temp == 0:
        return 1., 0.
    lo, hi = (a*MU)**2/(E+P0), E+P0
    K = 1.+temp/P0*log(expm1(-hi/temp)/expm1(-lo/temp))
    boltz = exp(-E/temp)
    return K, boltz/(1+boltz)


def grid(b, delta):
    return 1+delta*np.linspace(-.5, .5, b)


def rates(a, r, eta):
    H = 20*G*a**(-1.5)
    p = P0/a
    e = sqrt(p*p+MU**2)
    h = np.sqrt(p*p+(MU*r)**2)
    # Subtract the common phase without loss of significance.
    phase = MU**2*(r-1)*(r+1)/((h+e)*H)
    return phase, (eta*MU**2/H)*r*r/h


def chi(mode, total):
    if mode == 'coherent':
        return 0.
    if mode == 'capped':
        return min(.01, .1/total)
    return float(mode)


def generator(a, r, eta, warm, mode):
    d, gamma = rates(a, r, eta)
    K, f = statistics(a, bath(a, warm))
    gamma *= K
    if mode == 'diagonal':
        return d, gamma, f
    width = chi(mode, gamma.sum())
    root = np.sqrt(gamma)
    L = np.outer(root, root)
    if width:
        L *= np.sinc((d[:, None]-d[None, :])*(width/(2*pi)))
    return d, L, f


def check_limits(F):
    assert np.max(abs(F-F.conj().T)) < 1e-10
    vals = np.linalg.eigvalsh(F)
    assert vals[0] >= -1e-10 and vals[-1] <= 1+1e-10


def propagate(b, delta, eta, warm, mode, steps):
    r = grid(b, delta)
    independent = mode == 'diagonal'
    eye = np.ones(b) if independent else np.eye(b)
    R, B = eye, 0.*eye
    start, depth, out = 0., 0., []
    for scale in TARGETS:
        stop = log(scale)
        nodes = start+(stop-start)*np.sin(np.linspace(0., pi/2, steps+1))**2
        for j, dn in enumerate(np.diff(nodes)):
            a = exp(nodes[j]+dn/2)
            d, L, f = generator(a, r, eta, warm, mode)
            assert 0. <= f < .5
            if independent:
                assert np.min(L) > 0.
                depth += dn*L.sum()/b
                decay = np.exp(-dn*L)
                R = decay*R
                B = decay*B-f*np.expm1(-dn*L)
                assert R.min() >= 0 and B.min() >= 0 and (R+B).max() <= 1+1e-10
            else:
                depth += dn*np.trace(L)/b
                U = expm(-dn*(1j*np.diag(d)+.5*L))
                W = U.conj().T
                R = U@R@W
                B = U@B@W+f*(eye-U@W)
                check_limits(R+B)
                if j in (0, steps//2, steps-1):
                    assert np.linalg.eigvalsh(L)[0] >= -1e-12*np.trace(L)
                    check_limits(R)
                    check_limits(B)
                    check_limits(eye-U@W)
        start = stop
        response, refill = ((z.sum() if independent else np.trace(z).real)
                            for z in (R, B))
        assert response/b >= exp(-depth)-1e-10
        out.append((response, refill))
    return np.asarray(out)


def run(eta, delta, warm, mode, steps):
    def one(b):
        return propagate(b, delta, eta, warm, mode, steps)
    a, b = one(54), one(53)
    return (a+2*b)/160


def peaks(eta, delta, warm, mode, panels=512):
    """Enclose the maximum of the collective damping parameter by monotonicity."""
    if mode == 'diagonal':
        return [(None, None)]*len(TARGETS)
    lo = hi = 0.
    bounds = []
    start = 1.
    blocks = [grid(b, delta) for b in (53, 54)]
    for scale in TARGETS:
        left = start
        for right in np.geomspace(start, scale, panels+1)[1:]:
            temp = bath(right, warm)
            low = statistics(right, temp)[0]
            high = statistics(left, temp)[0]
            for r in blocks:
                total = rates(right, r, eta)[1].sum()
                lower, upper = total*low, total*high
                lo = max(lo, lower*chi(mode, lower))
                hi = max(hi, upper*chi(mode, upper))
            left = right
        assert lo <= hi+1e-12
        bounds.append((lo, hi))
        start = scale
    return bounds


def uniform_bound(eta, delta, scale, eps=.1):
    """Uniform absolute trace difference per species under chi*tr(L) <= eps."""
    rp, rm = 1+delta/2, 1-delta/2
    def term(b):
        fourth = (b+1)*(2*b*b-3)/(30*(b-1)**3)
        factor = (rp/rm)**2*sqrt(fourth)
        return b*factor*(delta*rp/(eta*b*rm**2))**2
    return eps**2/12*(term(54)+2*term(53))/160*eta*MU/(30*G)*(scale**1.5-1)


def independent(eta, delta, warm):
    """Reference scalar ODEs with no inter-species coherence."""
    r = np.hstack([grid(i, delta) for i in (54, 53, 53)])
    def rhs(n, state):
        a = exp(n)
        temp = bath(a, warm)
        K, f = statistics(a, temp)
        lab = K*eta*(MU*r)**2/np.hypot(P0/a, MU*r)
        return lab/(G*20/a**1.5)*(f-state)
    times = np.log(TARGETS)
    ref = solve_ivp(rhs, (0., times[-1]), np.ones(len(r)), t_eval=times,
                    method='DOP853', rtol=2e-11, atol=1e-13)
    assert ref.success
    return ref.y.mean(axis=0)


def matrix_reference():
    """A smaller, noncommuting problem via a direct ODE and an integrated Gram matrix."""
    b, delta, eta, width = 4, .001, .0001, .01
    r = grid(b, delta)
    z, weights = np.polynomial.legendre.leggauss(24)

    def rhs(n, state):
        a = exp(n)
        K, f = statistics(a, bath(a, True))
        H = G*20/a**1.5
        h = np.hypot(P0/a, MU*r)
        diff = (h[:, None]-h)/H
        amp = np.sqrt(K*eta/H/h)*(MU*r)
        factors = amp[:, None]*np.exp(1j*(h-h[0])[:, None]*z*(width/(2*H)))
        L = (factors*(weights/2))@factors.conj().T
        F = state.reshape(b, b)
        return (-1j*diff*F-.5*(L@F+F@L)+f*L).ravel()

    times = np.log(TARGETS)
    ref = solve_ivp(rhs, (0., times[-1]), np.eye(b, dtype=complex).ravel(),
                    t_eval=times, method='DOP853', rtol=1e-10, atol=1e-12)
    assert ref.success
    values = ref.y.T.reshape(-1, b, b).trace(axis1=1, axis2=2).real/b
    model = propagate(b, delta, eta, True, '0.01', 128)
    print('matrix check', model.sum(axis=1)/b-values)
    np.testing.assert_allclose(model.sum(axis=1)/b, values, atol=5e-5, rtol=0.)


def controls():
    matrix_reference()
    for a in (1.01, 1.5, 10., 80., 100.):
        E = np.hypot(P0, MU*a)
        t = bath(a, True)
        def weighted(z):
            # Uniform daughter angle, with opposite momenta in the rest frame.
            x, y = (E+P0*z)/(2*t), (E-P0*z)/(2*t)
            lepton = 1/(1+exp(x))
            scalar = 1/expm1(y)
            return 1-lepton+scalar, lepton*scalar
        K, f = statistics(a, t)
        integ = [quad(lambda z: weighted(z)[j], -1., 1.,
                      epsabs=1e-12, epsrel=1e-11)[0]/2 for j in (0, 1)]
        np.testing.assert_allclose(integ, [K, K*f], rtol=1e-10, atol=1e-13)

    for b in (53, 54):
        # One coupled eigenvector. The other b-1 retain unit occupation.
        result = propagate(b, 0., 1e-4, False, '0.1', 32)
        depth = 0.
        start = 0.
        for i, a in enumerate(TARGETS):
            edges = start+(log(a)-start)*np.sin(np.linspace(0, pi/2, 33))**2
            for dn, left in zip(np.diff(edges), edges[:-1]):
                x = exp(left+dn/2)
                e = np.hypot(P0/x, MU)
                depth += dn*1e-4*MU**2*x**1.5/(20*G*e)
            ref = [b-1+exp(-b*depth), 0.]
            np.testing.assert_allclose(result[i], ref, atol=1e-9, rtol=0.)
            start = log(a)

        u = np.linspace(-.5, .5, b)
        fourth = np.mean((u[:, None]-u)**4)
        assert abs(fourth-(b+1)*(2*b*b-3)/(30*(b-1)**3)) < 1e-14


HEADER = ('bath eta spread overlap scale response inverse occupation peak_lower '
          'peak_upper mesh_change capped_bound').split()


def rows():
    for case in CASES:
        eta, delta, warm = case
        tag = 'warm' if warm else 'vacuum'
        ref = independent(eta, delta, warm)
        for mode in MODES:
            rough = run(*case, mode, 64)
            fine = run(*case, mode, 128)
            difference = fine-rough
            mesh = np.maximum(abs(difference).max(axis=1), abs(difference.sum(axis=1)))
            assert mesh.max() < 1.5e-4
            if mode == 'coherent':
                base = fine
                coarse_base = rough
            if mode == 'diagonal':
                assert np.max(abs(ref-fine.sum(axis=1))) < 4e-5
            intervals = peaks(*case, mode)
            print(tag, eta, delta, mode, 'max mesh change', mesh.max(), flush=True)
            for i, scale in enumerate(TARGETS):
                response, inverse = fine[i]
                ceiling = None
                if mode == 'capped':
                    ceiling = uniform_bound(eta, delta, scale)
                    d = fine[i]-base[i]
                    check = d-(rough[i]-coarse_base[i])
                    assert max(*abs(d), abs(d.sum())) < ceiling+1e-10
                    assert max(*abs(check), abs(check.sum())) < 2e-6
                yield (tag, eta, delta, mode, scale, response, inverse, response+inverse,
                       *intervals[i], mesh[i], ceiling)


def main(write):
    controls()
    out = Path(__file__).resolve().with_suffix('.csv')
    values = list(rows())
    if write:
        with out.open('w', newline='') as f:
            writer = csv.writer(f, lineterminator='\n')
            writer.writerow(HEADER)
            for tag, eta, delta, mode, *data in values:
                writer.writerow([tag, eta, delta, mode]+[
                    '' if x is None else format(x, '.12g') for x in data])
    with out.open() as f:
        reader = csv.reader(f)
        assert next(reader) == HEADER
        saved = list(reader)
    assert len(saved) == len(values) == 90
    for actual, recorded in zip(values, saved):
        for i, (x, y) in enumerate(zip(actual, recorded, strict=True)):
            if i in (0, 3):
                assert x == y
            elif x is None:
                assert y == ''
            else:
                assert np.isclose(x, float(y), atol=5e-10, rtol=1e-8)
    print('Checked 90 shell comparisons.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run the checks with assertions enabled.')
    parser = argparse.ArgumentParser()
    parser.add_argument('--write', action='store_true')
    main(parser.parse_args().write)
