"""Recalibrate a spectator variance on each of three ignition histories, Python 3.11+."""
import argparse
import csv
import sys
from math import exp, fsum, isclose, log, pi, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
STUDY = HERE.parent / 'research' / 'HDBLAST_IGNITION_20270101'
if not STUDY.is_dir():
    STUDY = HERE.parent.parent / 'HDBLAST_IGNITION_20270101'
if not STUDY.is_dir() and HERE.parent.name == 'follow':
    STUDY = HERE.parent.parent / 'study'
if not (STUDY / 'ruler.py').is_file():
    raise SystemExit('Keep the ignition study in its supplement or repository location.')
sys.path.insert(0, str(STUDY))
from climb import solve, COLS
from ruler import History, KSTAR, HUBBLE_RADIUS, DRAG, AS, M4, HC, G, radius, theta, zero

HIGH, K_LIMIT = .20, .001
IMPULSES = (.516328, .516336, .516348)


def transfer(X, nu, memory=0.):
    """Late field row (a,b) and force variance for white or exponential noise."""
    assert 0 <= X <= 5 and nu >= 1.5 and memory >= 0.
    terms = [1 / (2 * nu)]
    for j in range(1, 41):
        terms.append(-terms[-1] * X**2 / (4 * j * (nu + j)))
        if abs(terms[-1]) < 1e-21:
            break
    assert abs(terms[-1]) < 1e-21
    b = fsum(terms)
    a = fsum(2 * (nu + j) * u for j, u in enumerate(terms))
    integral = X**3 * fsum(u * v / ((3 + 2 * (j + h)) * (1 + memory * (1.5 + 2*j)))
                           for j, u in enumerate(terms) for h, v in enumerate(terms))
    return a, b, integral


def forward(X, nu, initial, source, steps, memory=0.):
    """Independent RK4 evolution of field, mixed and velocity covariances."""
    def rhs(n, y):
        x = X * exp(-n)
        ff, fw, ww = y[:3]
        if memory > 0:
            fe, we = y[3:]
            forcing = x**1.5
            return (2*fw, ww - x*x*ff - 2*nu*fw + forcing*fe,
                    -2*x*x*fw - 4*nu*ww + 2*forcing*we, we-fe/memory,
                    -x*x*fe - (2*nu + 1/memory)*we + forcing/(2*memory))
        return 2*fw, ww - x*x*ff - 2*nu*fw, -2*x*x*fw - 4*nu*ww + source*x**3

    step = 17 / steps
    y = initial
    for j in range(steps):
        n = j * step
        a = rhs(n, y)
        b = rhs(n + step/2, [u + step*v/2 for u, v in zip(y, a)])
        c = rhs(n + step/2, [u + step*v/2 for u, v in zip(y, b)])
        d = rhs(n + step, [u + step*v for u, v in zip(y, c)])
        y = [u + step*(p + 2*q + 2*r + s)/6 for u, p, q, r, s in zip(y, a, b, c, d)]
    return y[0]


def covariance_check():
    error = 0.
    for X in (2., 5.):
        for nu in (1.5, (3 + DRAG / .45824)/2):
            a, b, integral = transfer(X, nu)
            retained = (a - X**2 * b)**2 + (X * a)**2
            if nu == 1.5:
                assert abs(retained - 1) < 1e-13
            corr = transfer(X, nu, .1)[2]
            for y, D, memory, limit in (((1 + X**2, -X**2, X**4), 0., 0., retained),
                                        ((0.,)*3, 1., 0., integral),
                                        ((0.,)*5, 1., .1, corr)):
                for n in (4096, 8192):
                    diff = abs(forward(X, nu, y, D, n, memory)/limit - 1)
                    error = max(error, diff)
    print(f'Maximum relative covariance discrepancy {error:.3g}', flush=True)
    assert error < 5e-8


def power(history, N, ell, kind, X, strength, correlation='white'):
    p = history.sample(N)
    H, v = p['H'], p['v']
    cold = H**4 / (24 * pi**2 * v**2 * ell**2)
    T_ratio = theta(p['r']) * sqrt(ell) / H
    memory = {'white': 0., 'fixed': .1, 'inverse_T': 1/T_ratio}[correlation]
    a, b, integral = transfer(X, (3 + DRAG / H)/2, memory)
    seed = {'cold': 1., 'add': 1., 'damped': (a - X**2*b)**2 + (X*a)**2,
            'kicks': 0.}[kind]
    driven = 4 * DRAG / H * T_ratio * integral
    return cold * (seed + strength*driven), cold, seed, driven, H, T_ratio


def pivot_length(history, N):
    return (radius(N) * history.sample(N)['H'] / (KSTAR * history.C))**2


def geometry(history, ell):
    R0 = history.C * sqrt(ell)
    return (HUBBLE_RADIUS / R0)**2, HIGH * R0 / (2 * ell**(2/3))


def fit(history, A, kind, X, strength, ncold, correlation='white'):
    def target(N):
        ell = pivot_length(history, N)
        return power(history, N, ell, kind, X, strength, correlation)[0] / AS - 1
    N = zero(target, ncold - .8, ncold + .8)
    ell = pivot_length(history, N)
    P, cold, seed, driven, H, T_ratio = power(history, N, ell, kind, X, strength, correlation)
    memory = {'white': 0., 'fixed': .1, 'inverse_T': 1/T_ratio}[correlation]
    relative = driven / power(history, N, ell, kind, X, 1.)[3] if X else 1.
    assert abs(P/AS - 1) < 2e-11
    # Eliminate the length between the temperature and calibrated power.
    p = history.sample(N)
    factor = 7.5 * p['r'] / (pi**4 * G * AS * p['v']**2)
    assert isclose(T_ratio**4, factor * (seed + strength*driven), rel_tol=2e-11)
    K, chi = geometry(history, ell)
    q = KSTAR * history.C * sqrt(ell)
    assert abs(history.crossing(q) - N) < 2e-11

    def slope(h):
        P1, P2 = (power(history, history.crossing(q * exp(s*h)), ell,
                        kind, X, strength, correlation)[0] for s in (-1, 1))
        return log(P2/P1) / (2*h)
    n = 1 + (4*slope(.02) - slope(.04))/3
    return dict(A=A, model=kind, X=X, strength=strength, correlation=correlation,
                memory_efolds=memory, integral_over_white=relative,
                ell=ell, L_m=ell * HC/M4, Nstar=N, K=K, chi_high=chi,
                k_max_per_Mpc=HIGH/chi, passes=int(K < K_LIMIT and chi < 1),
                T_over_H=T_ratio, initial_pL=X*H, cold_power=cold, seed_factor=seed,
                kick_factor=strength*driven, test_power=P, n_test=n,
                tensor_ratio=2 * H**2 / (pi**2 * ell**2 * P))


def threshold(history, A, kind):
    floor_K = (HUBBLE_RADIUS / (sqrt(K_LIMIT)*history.C))**2
    floor_chi = (HIGH * history.C / 2)**6
    ell = max(floor_K, floor_chi)
    N = history.crossing(KSTAR * history.C * sqrt(ell))
    K, chi = geometry(history, ell)
    assert isclose(max(K/K_LIMIT, chi), 1., rel_tol=1e-12)

    def mismatch(X):
        return power(history, N, ell, kind, X, 1.)[0] / AS - 1
    xeq = zero(mismatch, 0., 5.) if mismatch(0.) < 0 else 0.
    if xeq:
        assert abs(mismatch(xeq)) < 1e-11
    factors, memories = [], []
    for X in (2., 5.):
        _, cold, seed, driven, H, _ = power(history, N, ell, kind, X, 1.)
        z = (AS/cold - seed)/driven
        # A negative z denotes excess seed power on the geometric boundary.
        assert isclose(power(history, N, ell, kind, X, z)[0], AS, rel_tol=1e-12)
        factors.append(z)
        if 0 < z < 1:
            nu = (3 + DRAG / H)/2
            total = transfer(X, nu)[2]
            mem = zero(lambda t: transfer(X, nu, t)[2]/total - z, 0., 1000.)
            assert abs(transfer(X, nu, mem)[2]/total - z) < 1e-12
            memories.append(mem)
        else:
            memories.append('NA')
    return dict(A=A, model=kind, limiting_test='K' if floor_K > floor_chi else 'momentum',
                ell_K=floor_K, ell_chi=floor_chi, ell_limit=ell,
                z_eq_X2=factors[0], z_eq_X5=factors[1],
                memory_eq_X2=memories[0], memory_eq_X5=memories[1], X_eq_or_zero=xeq,
                X_eq_pL=xeq*H, X_at_inverse_length=1/H)


def integrate(A, scale):
    events, samples, residual = solve((A, .03, .1, DRAG, .05), scale=scale, samples=True)
    assert residual < 4e-9 / scale**4 and events['cut'][-1] > .999998
    h = History([dict(zip(COLS, row)) for row in samples])
    ell_cold = h.cold_fit()
    ncold = h.crossing(KSTAR * h.C * sqrt(ell_cold))
    rows = [fit(h, A, 'cold', 0., 0., ncold)]
    limits = []
    ref = h.diagnose('cold', ell_cold, .025, 512)
    for kind in ('add', 'damped', 'kicks'):
        limit = threshold(h, A, kind)
        limits.append(limit)
        for X, z, tau in ((2., 1., 'white'), (5., 1., 'white'), (2., .9, 'white'),
                          (2., 1., 'fixed'), (5., 1., 'fixed'),
                          (2., 1., 'inverse_T'), (5., 1., 'inverse_T')):
            row = fit(h, A, kind, X, z, ncold, tau)
            assert row['passes'] == (row['ell'] > limit['ell_limit'])
            ell = limit['ell_limit']
            N = h.crossing(KSTAR * h.C * sqrt(ell))
            boundary = power(h, N, ell, kind, X, z, tau)[0]
            assert row['passes'] == (boundary > AS)
            rows.append(row)
    for X in (2, 5):
        estimate = power(h, ncold, ell_cold, 'add', X, 1.)[3]
        assert isclose(estimate, ref['kicks_x' + str(X)], rel_tol=1e-9)
    return rows, limits


def compare(rows, reference, tol):
    largest = (0., '')
    z_change = 0.
    assert len(rows) == len(reference)
    for r, ref in zip(rows, reference):
        assert r.keys() == ref.keys()
        for key, value in r.items():
            if isinstance(value, str):
                assert value == ref[key]
            elif key.startswith('z_eq'):
                z_change = max(z_change, abs(value - float(ref[key])))
            elif value == 0.:
                assert float(ref[key]) == 0.
            else:
                largest = max(largest, (abs(float(ref[key])/value - 1), key))
    print(f'Maximum relative change {largest[0]:.3g} in {largest[1]}')
    if z_change:
        print(f'Maximum absolute change in z {z_change:.3g}')
    assert largest[0] < tol and z_change < tol


def table(name, rows, write):
    path = HERE / name
    if write:
        with path.open('w', newline='') as stream:
            out = csv.DictWriter(stream, fieldnames=rows[0].keys(), lineterminator='\n')
            out.writeheader()
            out.writerows(rows)
    with path.open(newline='') as stream:
        compare(rows, list(csv.DictReader(stream)), 1e-6)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true', help='replace both local tables')
    args = parser.parse_args()
    covariance_check()
    with (STUDY / 'scan.csv').open(newline='') as stream:
        scan = {float(row['A']): row for row in csv.DictReader(stream)}
    fits, limits = [], []
    for A in IMPULSES:
        print(f'Checking A={A}', flush=True)
        rows, bounds = integrate(A, 4)
        coarse, low = integrate(A, 2)
        compare(rows, coarse, 5e-5)
        compare(bounds, low, 5e-4)
        for key, name in (('K','K'), ('ell','ell'), ('chi_high','high_ratio'), ('n_test','ns_cold')):
            assert isclose(coarse[0][key], float(scan[A][name]), rel_tol=2e-8)
        fits.extend(rows)
        limits.extend(bounds)
    table('fits.csv', fits, args.write)
    table('limits.csv', limits, args.write)
    print(f'Checked {len(fits)} fitted lengths and {len(limits)} boundary cases')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    main()
