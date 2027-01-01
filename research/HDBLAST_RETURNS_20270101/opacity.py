"""Thermal emission and first encounters for a reciprocal scalar boundary."""
import sys
from pathlib import Path

import numpy as np
from scipy.special import roots_legendre, zeta

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'HDBLAST_RESERVOIR_20270101'))
from feedback import DRAG, ELL, G, GAMMA, START, TAU, loss, run
from wall import D, F as WIDTH

M2 = 2 * D / WIDTH**2


def transmission(w, q, lag):
    """Frequency and normal wave number in inverse bulk lengths."""
    b = 1 - 1j * TAU * q
    h = 1 - 1j * lag * w
    denominator = (M2 - q*q)*b*h - 1j*(GAMMA*q*h + DRAG*w*b)
    return 4*GAMMA*q*DRAG*w / np.abs(denominator)**2


def check_scattering():
    # Solve the zero detuning and equal resistance conditions for direct drag.
    c = 1 - GAMMA*TAU - M2*TAU**2
    q = np.sqrt(2*M2/(c + np.hypot(c, 2*TAU*np.sqrt(M2))))
    w = GAMMA*q/(DRAG*(1+TAU**2*q*q))
    assert 0 < q < w
    np.testing.assert_allclose(transmission(w, q, 0.), 1., rtol=5.e-15)
    print('matched q, w, a, transmission with hot delay', q, w, q/w, transmission(w, q, TAU))

    # Solve the two end force balances and the wall equation for both inputs.
    # Unknowns are Q, F_B, F_E. Output waves use the sign of the bath study.
    for lag in (0., TAU):
        for w in (.05, 10., 100., 2.e3, 1.e4):
            for a in (1.e-6, .003, .02, .2, 1.):
                q = w*a
                g = np.array([GAMMA*a, DRAG])
                k_inv = np.array([TAU/GAMMA, lag/DRAG])
                matrix = np.array([[M2-q*q, -1, -1],
                                   [-1j*w*g[0], 1-1j*w*g[0]*k_inv[0], 0],
                                   [-1j*w*g[1], 0, 1-1j*w*g[1]*k_inv[1]]])
                inputs = np.vstack([np.zeros(2), 2*np.diag(np.sqrt(g))])
                forces = np.linalg.solve(matrix, inputs)[1:]
                S = forces/np.sqrt(g[:, None]) - np.eye(2)
                np.testing.assert_allclose(S.conj().T @ S, np.eye(2), atol=3.e-14, rtol=0)
                np.testing.assert_allclose(S, S.T, atol=3.e-14, rtol=0)
                np.testing.assert_allclose(abs(S[0, 1])**2, transmission(w, q, lag),
                                           rtol=5.e-13)


def rule(n):
    x, weights = roots_legendre(n)
    return (x+1)/2, weights/2


def thermal(t, n):
    # x = frequency / temperature. Integrate the Bose factor up to x=50.
    u, du = rule(n)
    x = 50*u*u
    return (t*x)[:, None], (du*100*u*x**4/np.expm1(x)/(24*zeta(5)))[:, None]


def moments(t, lag, n, limit=1.):
    # Concentrate points near small normal momentum. The quadratic map
    # removes the endpoint square root when integrating the full hemisphere.
    w, dw = thermal(t, n)
    u, du = rule(n)
    extent = np.arctan(w*limit/GAMMA)
    phase = extent*u*(2-u)
    q = GAMMA*np.tan(phase)
    dq = 2*GAMMA*extent*(1-u)*du/np.cos(phase)**2
    a = q/w
    weight = dw*3*a*np.sqrt(1-a*a)*dq/w
    if limit == 1.:
        np.testing.assert_allclose([weight.sum(), (a*weight).sum()], [1., 3*np.pi/16],
                                   rtol=1.e-8)
    flux = weight*transmission(w, q, lag)
    return np.array([flux.sum(), (a*flux).sum()])


def history(method, order, n):
    segments = []
    _, status, error, events = run(TAU, tight=True, method=method, track=segments)
    assert status == 'slow' and error < 1.e-9
    path, end = segments[-1], events['cut'][0]
    na, _, _, _, _, _, ra, _ = path(START)

    def wall(t):
        N, H, _, _, _, _, r, _ = path(t)
        z = np.exp(na-N)
        gamma = np.hypot(1., H)
        return z, H/gamma, gamma, r

    u, du = rule(order)
    v, dv = rule(20)

    def chords(e):
        ze, ve, ge, _ = wall(e)
        # Integrate the conformal-time wall speed on each chord. This avoids
        # taking differences of the radius for nearly coincident endpoints.
        def average(r):
            z, speed, ga, _ = wall((e+(r-e)[:, None]*v).ravel())
            weights = (z*ga).reshape(len(r), -1) * dv
            den = weights.sum(axis=1)
            return (weights*speed.reshape(len(r), -1)).sum(axis=1)/den, (r-e)*den

        r = e+(end-e)*u**2
        dr = 2*(end-e)*u*du
        zr, vr, gr, _ = wall(r)
        mean, delta = average(r)
        a = (ve-mean)/(1-ve*mean)
        b = (mean-vr)/(1-vr*mean)
        da = dr*(1-ve*ve)*(mean-vr)*zr*gr/(delta*(1-ve*mean)**2)
        ratio = gr*(1-vr*mean)/(ge*(1-ve*mean))
        np.testing.assert_allclose(ratio, np.sqrt((1-a*a)/(1-b*b)), rtol=1.e-12)
        assert np.all(a > 0) and np.all(b > 0)
        last = average(np.array([end]))[0][0]
        limit = (ve-last)/(1-ve*last)
        return a, b, da, ratio, zr/ze, limit

    def point(e, lag):
        ze, _, _, r = wall(e)
        t = np.sqrt(ELL)*(180*r/(np.pi**2*G))**.25
        w, dw = thermal(t, n)
        flux, stress = moments(t, lag, n)
        if e == end:
            return t, flux, stress/flux
        a, b, da, ratio, redshift, limit = chords(e)
        launched = dw*3*a*np.sqrt(1-a*a)*da*transmission(w, w*a, lag)
        incident = launched*ratio
        wr = w*ratio*redshift
        absorbed = incident*transmission(wr, wr*b, lag)
        cone = moments(t, lag, n, limit)[0]
        np.testing.assert_allclose(launched.sum(), cone, rtol=3.e-6, atol=1.e-15)
        if e == START:
            return t, flux, stress/flux, limit, cone/flux
        scale = loss(1., np.inf, r)/(ze**4 * ra)
        return scale*np.array([flux, stress, cone, incident.sum(), absorbed.sum(), 1.])

    results = []
    for lag in (0., TAU):
        opening = point(START, lag)
        cut = point(end, lag)
        values = [point(e, lag) for e in START+(end-START)*u]
        emitted, pressure, cone, incident, absorbed, black = (end-START)*(du @ values)
        np.testing.assert_allclose(black, 15.29283, rtol=1.e-6)
        assert 0 < absorbed < incident < cone < emitted < black
        integral = (emitted, pressure/emitted, cone/emitted, incident/emitted,
                    absorbed/incident, emitted-absorbed)
        print(method, order, n, 'hot lag', lag)
        for label, row in (('opening', opening), ('cut', cut), ('integral', integral)):
            print(label, ' '.join(f'{x:.10g}' for x in row))
            results.extend(row)
    return results


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    check_scattering()
    np.testing.assert_allclose(history('LSODA', 64, 96), history('Radau', 96, 144),
                               rtol=3.e-6)
