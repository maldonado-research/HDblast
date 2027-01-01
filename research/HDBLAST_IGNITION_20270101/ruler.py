"""Recompute the closed-universe entropy ruler and conditional pivot diagnostics."""
import argparse
from bisect import bisect_left
from csv import DictReader, DictWriter
from math import cos, exp, fsum, isclose, log, pi, sin, sqrt, tanh
from pathlib import Path

HERE = Path(__file__).resolve().parent
HC = 1.973269804e-16                    # GeV m
MPC = 3.0856775814913673e22            # m
M4 = 2.435e18                          # reduced Planck mass in GeV
T0 = 2.72548 * 8.617333262e-14         # photon temperature in GeV
G, G0 = 106.75, 43 / 11                # g_rho = g_s at high temperature
HUBBLE_RADIUS = 299792.458 / 70        # Mpc
KSTAR, AS = .05, 2.1e-9                # per Mpc, dimensionless
DRAG = .05
WIDTH, DEPTH, DURATION = .05, .1, .05


def theta(r):
    return (180 * r / (pi**2 * G))**.25


def radius(N):
    return 2 * exp(N)


def slope(phi):
    z = tanh(phi / WIDTH)
    return 2 * DEPTH / WIDTH * z * (1 - z**2)


def zero(fn, lo, hi):
    """Bisect a signed crossing of a continuous scalar function."""
    left, right = fn(lo), fn(hi)
    if not left * right < 0:
        raise ValueError(f'No bracket on [{lo}, {hi}] with residuals {left}, {right}')
    for _ in range(60):
        mid = (lo + hi) / 2
        if fn(mid) * left > 0:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def kernel(x, nu):
    """2^(nu-1) Gamma(nu) x^(-nu) J_nu(x), regular series for x <= 5."""
    term = 1 / (2 * nu)
    terms = [term]
    for j in range(1, 40):
        term *= -.25 * x**2 / (j * (nu + j))
        terms.append(term)
        if abs(term) < 1e-20:
            return fsum(terms)
    raise ArithmeticError('Bessel series failed to converge')


def kicks(X, nu, panels):
    """Finite de Sitter spectator noise integral by composite Simpson quadrature."""
    assert panels % 2 == 0
    h = X / panels
    def value(i):
        x = i * h
        return (x * kernel(x, nu))**2
    return h / 3 * (value(panels) + fsum((2 if i % 2 == 0 else 4) * value(i)
                                         for i in range(1, panels)))


class History:
    def __init__(self, rows):
        self.rows = rows
        self.N = [row['N'] for row in rows]
        assert all(b > a for a, b in zip(self.N, self.N[1:]))
        self.cut = rows[-1]
        self.C = (radius(self.cut['N']) * theta(self.cut['r']) * HC
                  / (MPC * T0) * (G / G0)**(1/3))
        self.lo = max(self.N[0] + 5, self.cut['N'] - 65)
        self.hi = self.cut['N'] - 20
        plateau = [p for p in rows if self.lo - .2 <= p['N'] <= self.hi + .2]
        assert plateau and all(p['v'] < 0 and p['r'] > 0 for p in plateau)
        assert all(a['H'] * radius(a['N']) < b['H'] * radius(b['N'])
                   for a, b in zip(plateau, plateau[1:]))

    def sample(self, N):
        """Quintic interpolation on the two enclosing samples and four neighbors."""
        j = bisect_left(self.N, N)
        pts = self.rows[j-3:j+3]
        assert len(pts) == 6 and pts[2]['N'] <= N <= pts[3]['N']
        weights = []
        for a in pts:
            w = 1.
            for b in pts:
                if b is not a:
                    w *= (N - b['N']) / (a['N'] - b['N'])
            weights.append(w)
        return {k: fsum(w * p[k] for w, p in zip(weights, pts))
                for k in ('H', 'v', 'rho', 'r', 'phi')}

    def crossing(self, q):
        return zero(lambda N: radius(N) * self.sample(N)['H'] - q,
                    self.lo, self.hi)

    def cold_fit(self):
        target = (KSTAR * self.C)**2 / sqrt(24 * pi**2 * AS)
        N = zero(lambda n: radius(n)**2 * abs(self.sample(n)['v']) - target,
                 self.lo, self.hi)
        return (radius(N) * self.sample(N)['H'] / (KSTAR * self.C))**2

    def diagnose(self, case, ell, step, panels):
        R0 = self.C * sqrt(ell)
        q = KSTAR * R0
        N = self.crossing(q)
        p = self.sample(N)
        H, v, r, rho = (p[k] for k in ('H', 'v', 'r', 'rho'))
        temperature = theta(self.cut['r']) * M4 / sqrt(ell)
        K = (HUBBLE_RADIUS / R0)**2
        scalar = H**4 / (24 * pi**2 * v**2 * ell**2)
        tensor = 2 * H**2 / (pi**2 * ell**2)
        if case == 'cold':
            assert isclose(scalar, AS, rel_tol=1e-10)
        assert isclose(scalar, (KSTAR * self.C / radius(N))**4 / (24 * pi**2 * v**2),
                       rel_tol=1e-10)
        # Different k at fixed L, with a common late entropy and the same background.
        def slopes(h):
            a, b = (self.sample(self.crossing(q * exp(sign * h))) for sign in (-1, 1))
            tensor_slope = log(b['H'] / a['H']) / h
            scalar_slope = 2 * tensor_slope - log(b['v'] / a['v']) / h
            return scalar_slope, tensor_slope
        s, t = slopes(step)
        s2, t2 = slopes(2 * step)
        ns = 1 + (4 * s - s2) / 3
        nt = (4 * t - t2) / 3
        TH = theta(r) * sqrt(ell) / H
        nu = (3 + DRAG / H) / 2
        scale = 4 * DRAG / H * TH
        return dict(case=case, L_m=ell * HC / M4, ell=ell, Tcut_GeV=temperature,
                    R0_Mpc=R0, K=K, q=q, Nstar=N, Ncut_minus_Nstar=self.cut['N'] - N,
                    Hstar=H, vstar=v, rho_star=rho, radiation_fraction=r / rho,
                    radiation_to_scalar_enthalpy=4 * r / (3 * v**2),
                    scalar_cold=scalar, tensor_vac=tensor, tensor_ratio=tensor / scalar,
                    ns_cold=ns, nt_vac=nt, drag_over_3H=DRAG / (3 * H), T_over_H=TH,
                    kicks_x2=scale * kicks(2., nu, panels),
                    kicks_x5=scale * kicks(5., nu, panels),
                    M5L=ell**(2/3), launch_p_over_M5=q / (2 * ell**(2/3)),
                    force_tail_bound=min(1., 504 / (DURATION * ell**(2/3))**4))


def check_slopes(history, data):
    N = data['Nstar']
    p = history.sample(N)
    H, v = p['H'], p['v']
    inv = radius(N)**-2
    eps = ((1 + p['rho']) * (3 * v**2 + 4 * p['r']) + 2 * history.cut['m'] * inv**2
           - inv) / H**2
    eta = (-(3 * H + DRAG) * v - slope(p['phi'])) / (H * v)
    assert abs(data['ns_cold'] - 1 + (4 * eps + 2 * eta) / (1 - eps)) < 1e-8
    assert abs(data['nt_vac'] + 2 * eps / (1 - eps)) < 1e-11
    assert isclose(data['K'] * data['launch_p_over_M5']**2,
                   (KSTAR * HUBBLE_RADIUS / (2 * data['M5L']))**2, rel_tol=1e-12)


def check_cutoff(history):
    """Verify the numerical premises for the conditional inequality in ruler.md."""
    with (HERE / 'events.csv').open(newline='') as stream:
        end = next(row for row in DictReader(stream) if row['event'] == 'exit')
    assert float(end['phi']) > .04 and float(end['N']) > 13
    p = history.sample(13.)
    E = p['rho'] * (2 + p['rho']) + history.cut['m'] / radius(13.)**4
    assert E < .21 and .04 < p['phi'] < .270 and p['v'] < -.00022
    assert min(slope(.04), slope(.270)) > (3 * .46 + DRAG) * .00022
    ell_min = (KSTAR * history.C / 2)**6
    assert ell_min > 2.59e8
    assert KSTAR * history.C * sqrt(ell_min) > radius(13.) * sqrt(.5)
    assert .46**4 / (24 * pi**2 * .00022**2 * (2.59e8)**2) < 5.83e-14
    print(f"At N=13, E={E:.10g}, phi={p['phi']:.10g}, v={p['v']:.10g}")


def compute():
    with (HERE / 'path.csv').open(newline='') as stream:
        rows = [{k: float(row[k]) for k in ('N', 'H', 'phi', 'v', 'r', 'rho', 'm', 't')}
                for row in DictReader(stream)]
    fine, coarse = History(rows), History(rows[:-1:2] + rows[-1:])
    check_cutoff(fine)
    assert fine.cut['t'] == 500 and fine.cut['r'] / fine.cut['rho'] > .999999
    for x in (.5, 1., 2., 3., 4., 5.):
        assert abs(kernel(x, 1.5) - (sin(x) - x * cos(x)) / x**3) < 1e-14
    cases = [('size', lambda h: (HUBBLE_RADIUS / (.1 * h.C))**2),
             ('cold', History.cold_fit),
             ('launch', lambda h: (KSTAR * h.C / 2)**6),
             ('10nm', lambda h: 1e-8 * M4 / HC)]
    output = []
    for name, length in cases:
        a = fine.diagnose(name, length(fine), .02, 512)
        b = coarse.diagnose(name, length(coarse), .04, 256)
        check_slopes(fine, a)
        for key in a.keys() - {'case'}:
            assert isclose(a[key], b[key], rel_tol=2e-6), (key, a[key], b[key])
        output.append(a)
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true', help='replace ruler.csv')
    args = parser.parse_args()
    rows = compute()
    path = HERE / 'ruler.csv'
    if args.write:
        with path.open('w', newline='') as stream:
            writer = DictWriter(stream, fieldnames=rows[0].keys(), lineterminator='\n')
            writer.writeheader()
            writer.writerows(rows)
    with path.open(newline='') as stream:
        saved = list(DictReader(stream))
    assert len(rows) == len(saved)
    for a, b in zip(rows, saved):
        assert a.keys() == b.keys() and a['case'] == b['case']
        for key in a.keys() - {'case'}:
            assert isclose(a[key], float(b[key]), rel_tol=2e-7), key
    print(f'Entropy and pivot replay passed for {len(rows)} cases')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    main()
