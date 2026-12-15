"""Reproduce a free Dirac probe across a single scalar zero."""
import argparse
import csv
from math import isclose, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import simpson, solve_ivp

ROOT = Path(__file__).resolve().parent
TABLE = ROOT / 'mode.csv'
MPL = 2.435e18
TIMES = (6, 12, 24, 48)
K = np.linspace(0, 4, 81)
REFERENCE = np.exp(-pi * K**2)


def check(condition, what):
    if not condition:
        raise ValueError(what)


def samples():
    with (ROOT / 'crossings.csv').open(newline='') as f:
        rows = [r for r in csv.DictReader(f) if float(r['drag']) == .30]
    check(len(rows) == 40, 'expected 40 strong-drag histories')
    rows.sort(key=lambda r: float(r['U_star']))
    cases = [dict(model='linear', case='flat', stretch=0, q0=0., N=0,
                  lam=0., U=0., y=0.)]
    for r in [rows[0], rows[-1]]:
        u, y = float(r['U_star']), float(r['y_star'])
        check(0 < u <= y, 'hidden radiation')
        for n in [1, 30, 160]:
            h = sqrt(8 * pi * .01 / n)
            lam = sqrt(float(r['mass_GeV']) / (h * sqrt(6) * MPL * u))
            check(lam * max(TIMES) < float(r['sigma_star']), 'before exit')
            for model in ['harmonic', 'expanding']:
                cases.append(dict(model=model, case=r['case'], stretch=int(r['stretch']),
                                  q0=float(r['q0']), N=n, lam=lam, U=u, y=y))
    return cases


def background(cases):
    # In the controls, setting both sources of expansion to zero keeps R=1.
    lam = np.array([c['lam'] for c in cases])
    energy = np.array([c['U']**2 if c['model'] == 'expanding' else 0. for c in cases])
    radiation = np.array([c['y']**2 if c['model'] == 'expanding' else 0. for c in cases]) - energy

    def rhs(_, state):
        m, v, a = state.reshape(3, -1)
        hub = np.sqrt(energy * (v**2 + (lam * m)**2) + radiation / a**4)
        return np.array([v, -lam**2 * m - 3 * lam * hub * v, lam * hub * a]).ravel()

    initial = np.ones((3, len(cases)))
    initial[0] = 0.
    out = []
    for sign in [-1, 1]:
        sol = solve_ivp(rhs, (0., sign * max(TIMES)), initial.ravel(), dense_output=True,
                        method='DOP853', rtol=2.e-13, atol=1.e-14, max_step=4.)
        check(sol.success, sol.message)
        out.append(sol.sol)
    return out, lam, energy, radiation


def rotate_y(angle):
    c, s = np.cos(angle / 2), np.sin(angle / 2)
    return np.stack([c, -s, s, c], axis=-1).reshape(angle.shape + (2, 2))


def bases(sol, t, lam, energy, radiation):
    m, v, a = sol(t).reshape(3, -1, 1)
    check(np.all(v > 0), 'turning point inside measurement interval')
    lam, energy, radiation = [x[:, None] for x in (lam, energy, radiation)]
    rad = radiation / a**4
    hub = np.sqrt(energy * (v**2 + (lam * m)**2) + rad)
    p = K / a
    pd = -lam * hub * p
    pdd = lam**2 * (hub**2 + 3 * energy * v**2 + 2 * rad) * p
    vd = -lam**2 * m - 3 * lam * hub * v
    w = np.hypot(m, p)
    wd = (m * v + p * pd) / w
    theta = np.arctan2(p, m)
    td = (m * pd - p * v) / w**2
    tdd = (m * pdd - p * vd) / w**2 - 2 * wd * td / w
    phi = np.arctan2(td, 2 * w)
    fd = 2 * (w * tdd - wd * td) / (4 * w**2 + td**2)
    xi = np.arctan2(-fd, np.hypot(2 * w, td))
    b0 = rotate_y(theta)
    c, s = np.cos(phi / 2), -1j * np.sin(phi / 2)
    b1 = b0 @ np.stack([c, s, s, c], axis=-1).reshape(b0.shape)
    return np.stack([b0, b1, b1 @ rotate_y(xi)])


def propagate(sol, sign, step, n):
    # Fourth-order commutator-free Magnus pair, with exact SU(2) substeps.
    # A special-unitary matrix is determined by its first column (u,v).
    dt = sign * step
    count = round(max(TIMES) / step)
    s = sqrt(3) / 6
    t = dt * (np.arange(count)[:, None] + np.array([.5 - s, .5 + s]))
    m, _, a = sol(t.ravel()).reshape(3, n, count, 2)
    weights = dt * np.array([[.25 + s, .25 - s], [.25 - s, .25 + s]])
    masses = (m @ weights).reshape(n, -1).T
    inverse = ((1 / a) @ weights).reshape(n, -1).T
    u = np.ones((n, K.size), dtype=complex)
    v = np.zeros_like(u)
    snapshots = {}
    cuts = {round(2 * time / step): time for time in TIMES}
    for i, (mass, inv) in enumerate(zip(masses, inverse), 1):
        z, p = mass[:, None], inv[:, None] * K
        w = np.hypot(z, p)
        f = -1j * np.sin(w) / w
        d, b = np.cos(w) + f * z, f * p
        u, v = d * u + b * v, b * u + d.conj() * v
        if i in cuts:
            norm = abs(u)**2 + abs(v)**2
            check(np.max(abs(norm - 1)) < 2.e-11, 'lost spinor norm')
            snapshots[cuts[i]] = np.stack([u, -v.conj(), v, u.conj()], axis=-1).reshape(n, K.size, 2, 2)
    return snapshots


def spectrum(bg, step):
    sols, lam, energy, radiation = bg
    left, right = [propagate(sol, s, step, len(lam)) for sol, s in zip(sols, [-1, 1])]
    results = []
    for time in TIMES:
        initial, final = [bases(sol, s * time, lam, energy, radiation)
                          for sol, s in zip(sols, [-1, 1])]
        evolution = right[time] @ left[time].conj().swapaxes(-1, -2)
        overlap = final.conj().swapaxes(-1, -2) @ evolution @ initial
        results.append(abs(overlap[..., 0, 1])**2)
    return np.array(results)


def independent(bg, spec):
    # Directly integrate from -12 to +12 at kappa=0.5, without substep
    # exponentials, the SU(2) reconstruction or concatenation at zero.
    sols, lam, energy, radiation = bg
    i, time = 10, 12
    initial, final = [bases(sol, s * time, lam, energy, radiation)[2, :, i]
                      for sol, s in zip(sols, [-1, 1])]

    def rhs(t, state):
        m, _, a = sols[int(t >= 0)](t).reshape(3, -1)
        u, v = state.reshape(2, -1)
        return -1j * np.array([m * u + K[i] / a * v, K[i] / a * u - m * v]).ravel()

    sol = solve_ivp(rhs, (-time, time), initial[:, :, 1].T.ravel(), method='DOP853',
                    rtol=3.e-13, atol=2.e-14)
    check(sol.success, sol.message)
    end = sol.y[:, -1].reshape(2, -1).T
    prob = abs(np.sum(final[:, :, 0].conj() * end, axis=1))**2
    return np.max(abs(prob - spec[TIMES.index(time), 2, :, i]))


def rows(cases, bg, coarse, spec):
    for i, t in enumerate(TIMES):
        m, v, a = bg[0][1](t).reshape(3, -1)
        for j, c in enumerate(cases):
            expanding = c['model'] == 'expanding'
            lam = c['lam']
            coef = lam**2 * (1 + (c['U']**2 if expanding else 0.))
            correction = REFERENCE * pi * coef * K**4 / 8
            obs = spec[i, :, j]
            n = obs[2]
            dev = np.max(abs(obs - REFERENCE), axis=1)
            shape = 4 * pi * K**2 * n
            m2, m3, m4 = [simpson(shape[:k+1], x=K[:k+1]) for k in [40, 60, 80]]
            half = simpson(shape[::2], x=K[::2])
            # Counterfactual free-particle budget, four states per Dirac field.
            ratio = 0.
            if c['N']:
                omega = np.hypot(m[j], K / a[j])
                ratio = (8 * .01 / pi**2 * simpson(shape * omega, x=K)
                         / (a[j]**3 * (v[j]**2 + (lam * m[j])**2)))
            yield dict(**c, T=t, kappa_050=n[10], kappa_080=n[16], kappa_100=n[20],
                       kappa_150=n[30], kappa_200=n[40], instant_error=dev[0],
                       first_error=dev[1], second_error=dev[2],
                       step_change=np.max(abs(obs - coarse[i, :, j])),
                       cubic_residual=np.max(abs(n - REFERENCE - correction)),
                       expansion_change=np.max(abs(n - spec[i, 2, j-1])) if expanding else 0.,
                       moment_2=m2, moment_3=m3, moment_4=m4,
                       grid_change=abs(m4 - half),
                       moment_residual=m4 - 1 - 15 * coef / (32 * pi),
                       probe_over_scalar=ratio)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true', help='update mode.csv')
    args = parser.parse_args()
    cases = samples()
    bg = background(cases)
    coarse = spectrum(bg, 1/256)
    spec = spectrum(bg, 1/512)
    check(spec.min() >= 0 and spec.max() < 1 + 2.e-11, 'occupation range')
    check(np.max(abs(spec[..., 0] - 1)) < 2.e-11, 'zero momentum')
    check(np.max(abs(spec - coarse)) < 5.e-11, 'time convergence')
    check(np.max(abs(spec[-1, 2, 0] - REFERENCE)) < 1.e-11, 'linear benchmark')
    diff = independent(bg, spec)
    print('Direct DOP853 difference', diff)
    check(diff < 1.e-10, 'independent solver')
    output = list(rows(cases, bg, coarse, spec))
    latest = [r for r in output if r['T'] == 48 and r['model'] == 'expanding']
    check(len(latest) == 6, 'sample selection')
    for r in latest:
        check(r['cubic_residual'] < 5.e-11 and abs(r['moment_residual']) < 2.e-10,
              'cubic comparison')
        check(abs(r['moment_3'] - r['moment_4']) < 1.e-10 and r['grid_change'] < 1.e-10,
              'number convergence')
    keys = list(output[0])
    if args.write:
        with TABLE.open('w', newline='') as f:
            w = csv.DictWriter(f, fieldnames=keys, lineterminator='\n')
            w.writeheader()
            for row in output:
                w.writerow({k: v if isinstance(v, str) else format(v, '.14g')
                            for k, v in row.items()})
    with TABLE.open(newline='') as f:
        saved = list(csv.DictReader(f))
    check(len(output) == len(saved) == 52 and list(saved[0]) == keys, 'table structure')
    for new, old in zip(output, saved):
        for k in keys:
            if isinstance(new[k], str):
                check(new[k] == old[k], k)
            else:
                check(isclose(new[k], float(old[k]), rel_tol=2.e-11, abs_tol=2.e-12), k)
    print('Verified', len(output), 'mode rows')
    for name in keys[9:]:
        vals = [r[name] for r in latest]
        print(name, min(vals), max(vals))


if __name__ == '__main__':
    main()
