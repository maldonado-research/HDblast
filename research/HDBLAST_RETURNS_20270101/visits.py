"""Specular returns with the frequency-dependent reciprocal wall."""
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from optics import Wall, unit, derivative
from opacity import ELL, G, START, TAU, thermal, transmission, moments


def integrate(wall, nt, nu, nw, first, count):
    u, wu = unit(nu)
    du = derivative(np.append(u, 1.))[:-1]
    Z, flux = wall.emission(nt)
    flux = flux[0]
    span = (Z[:, None] - wall.Zc) * np.append(u, 1.)
    Ze = np.broadcast_to(Z[:, None], span.shape)
    times = START + (wall.end - START)*unit(nt)[0]
    temp = np.sqrt(ELL)*(180*wall.path(times)[6]/(np.pi**2*G))**.25
    w, dw = thermal(1., nw)
    w = w.ravel()*temp[:, None]
    weight = flux[:, None]*dw.ravel()
    lags = [0., TAU]
    emitted = np.array([flux @ np.array([moments(t, lag, nw) for t in temp]) for lag in lags])

    result = []
    for j in range(first, count + 1):
        # Integrate only rays whose j-th visit falls within the interval.
        a, b, chi, z = wall.bounce(Ze, span, j)
        cone = -np.expm1(1.5*np.log1p(-np.tanh(a)**2))
        df = (cone @ du.T)*wu
        assert np.all(df > 0)
        np.testing.assert_allclose(df.sum(axis=1), cone[:, -1], rtol=1.e-6)
        a = a[:, :-1]
        b = b[:, :-1]
        z = z[:, :-1]
        D = np.cosh(b)/np.cosh(a[..., None])
        shift = D*z/Z[:, None, None]
        aa = np.tanh(a)
        bb = np.tanh(b)
        assert np.all(np.diff(shift, axis=-1)<0) and np.all(shift<1)
        rem = (chi[:, :-1, -1] - wall.chic)*np.sinh(b[..., -1])/b[..., -1]/np.cosh(a)
        # Spectral arrays have axes (launch time, frequency, arrival coordinate).
        ws = w[:, :, None]
        power = weight[:, :, None]*df[:, None, :]
        out = []
        for lag in lags:
            survival = power * transmission(ws, ws*aa[:, None], lag)
            for k in range(j-1):
                wr = ws*shift[:, None, :, k]
                survival *= 1 - transmission(wr, wr*bb[:, None, :, k], lag)
            wr = ws*shift[:, None, :, -1]
            absorb = transmission(wr, wr*bb[:, None, :, -1], lag)
            assert np.all(survival >= 0) and np.all((0 <= absorb) & (absorb <= 1))
            incident = survival*D[:, None, :, -1]
            heat = (incident*absorb).sum()
            pressure = (incident*(2-absorb)*bb[:, None, :, -1]).sum()
            left = incident*(1-absorb)
            upper = (survival*(1-absorb)*rem[:, None]).sum()
            out.append([incident.sum(), heat, pressure, left.sum(), upper])
        result.append(np.array(out))
    return emitted, np.array(result)


def trial(method, steps, rules):
    wall = Wall(method, steps)
    print(method, steps, rules, flush=True)
    rows = []
    first = 1
    for last, nt, nu, nw in rules:
        E, results = integrate(wall, nt, nu, nw, first, last)
        if first == 1:
            emitted = E
            print('emitted P', E, flush=True)
        first = last + 1
        rows.extend(results)
    rows = np.array(rows)
    relative = rows/emitted[None, :, 0, None]
    assert np.all(rows[1:, :, 0] <= rows[:-1, :, 3])
    for j in (1, 2, 4, 8, 16, 32, 64, 128):
        if j > len(rows):
            break
        sums = np.sum(relative[:j], axis=0)[:, :3]
        print(j, 'incident heat pressure upper_heat upper_pressure',
              np.column_stack([sums, relative[j-1, :, 3:]]), flush=True)
    loss = 1 - sums[:, 1, None] - relative[-1, :, 3, None]*np.array([1., 0.])
    print('loss bracket', emitted[:, 0, None]*loss)
    return emitted, relative


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    np.set_printoptions(precision=11)
    E1, coarse = trial('LSODA', 2048, [(3, 36, 24, 96), (15, 24, 14, 72), (64, 18, 10, 48)])
    E2, fine = trial('Radau', 4096, [(3, 44, 32, 120), (15, 30, 18, 84), (128, 24, 14, 72)])
    np.testing.assert_allclose(E1, E2, rtol=1.e-6)
    np.testing.assert_allclose(coarse[:, :, :3].sum(axis=0),
                               fine[:64, :, :3].sum(axis=0), rtol=1.e-6)
    np.testing.assert_allclose(coarse, fine[:64], rtol=6.e-4)
    np.testing.assert_allclose(fine[0, :, 0], [.148188, .0677351], rtol=5.e-6)
    np.testing.assert_allclose(fine[0, :, 1]/fine[0, :, 0], [.590435, .125055], rtol=5.e-6)
