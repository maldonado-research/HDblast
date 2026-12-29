"""Sharp instantaneous pump power and finite-time enclosures after release."""
import argparse
import csv
import math
from pathlib import Path
from fractions import Fraction as F

import numpy as np
from scipy.optimize import brentq


ROOT = Path(__file__).resolve().parent
if not __debug__:
    raise SystemExit("Run with assertions enabled")


def read_csv(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def instantaneous(z, V):
    """Convert from the frequency-n basis of feedback.md to frequency sqrt(n²+V)."""
    n = np.arange(1., len(z) + 1.)
    w = np.sqrt(n*n+V)
    assert np.all(abs(z) < 1.)
    norm = np.sqrt(4*w*n*(1-abs(z)**2))
    a = ((w+n) + (V/(w+n))*z)/norm
    b = ((V/(w+n)) + (w+n)*z)/norm
    N = abs(b)**2
    assert np.allclose(abs(a)**2-1, N, rtol=1e-10, atol=1e-12)
    D = np.sum(n*n/w*(N + (a*b.conj()).real))
    return N, D


def fixed_counts(m, w, N):
    """m=n² is the multiplicity. All modes in a multiplet have equal squeezing."""
    y = np.arcsinh(np.sqrt(N))
    return tuple(np.sum(m*np.expm1(sign*2*y)/(2*w)) for sign in (-1, 1))


def fixed_energy(m, V, E):
    """Solve both branches of the support equation in u=log(w1/nu1)."""
    w = np.sqrt(m+V)

    def candidate(u):
        shift = -(1+V)*math.expm1(-2*u)
        nu = np.sqrt((m-1)+(1+V)*math.exp(-2*u))
        diff = shift/(w+nu)
        energy = np.sum(m*diff**2/(4*nu))
        delta = np.sum(m*diff/(2*w*nu))
        return energy, delta, shift, nu, diff

    def solve(sign):
        if E == 0:
            return 0.
        limit = sign
        while candidate(limit)[0] < E:
            limit *= 2
        root = brentq(lambda u: candidate(u)[0]-E, *sorted((0., limit)), xtol=1.e-28)
        energy, delta, shift, nu, diff = candidate(root)
        assert math.isclose(energy, E, rel_tol=1.e-11)
        assert math.isclose(shift*delta/2 - energy, np.sum(m*diff**2/(4*w)), rel_tol=1.e-10)
        N = diff**2/(4*w*nu)
        assert math.isclose(fixed_counts(m, w, N)[int(sign > 0)], delta, rel_tol=1.e-11)
        return delta

    return solve(-1), solve(1)


def magnitude(pair):
    a, b = pair
    return max(0., a, -b), max(abs(a), abs(b))


def advance(pair, rates, h, radius):
    return max(-radius, pair[0] + h*rates[0]), min(radius, pair[1] + h*rates[1])


def span(pair, other):
    return min(pair[0], other[0]), max(pair[1], other[1])


def enclosure(x, p, g, N, duration, steps):
    """Enclose the whole flight for arbitrary initial squeeze phases at fixed N."""
    m = np.arange(1., len(N)+1.)**2
    E = np.sum(m*np.sqrt(m+(g*x)**2)*N)
    H = E + (x*x + p*p)/2
    radius = math.sqrt(2*H)
    h = duration / steps
    floor = ceiling = E
    X, P = (x, x), (p, p)
    low = high = y0 = np.arcsinh(np.sqrt(N))
    err = 0.
    # Centre of the comparison disk for a test vacuum on each possible pump.
    a = np.ones_like(m, dtype=complex)
    b = np.zeros_like(a)
    for _ in range(steps):
        # Begin with the unconditional radius bound on every time slab.
        U = advance(X, (-radius, radius), h, radius)
        W = (-radius, radius)
        r0 = np.arcsinh(abs(b))
        for _ in range(4):
            xmin, xmax = magnitude(U)
            pmin, pmax = magnitude(W)
            wmin = np.sqrt(m+(g*xmin)**2)
            wmax = np.sqrt(m+(g*xmax)**2)
            products = [u*v for u in U for v in W]
            q1 = g*g*max(-H, min(products))/2
            q2 = g*g*min(H, max(products))/2
            qmin = q1/(wmin**2 if q1 < 0. else wmax**2)
            qmax = q2/(wmax**2 if q2 < 0. else wmin**2)
            q, w = (qmin+qmax)/2, (wmin+wmax)/2
            # Metric speed of the centre relative to any admissible evolution.
            rmax = r0+h*abs(q)
            e = err + h/2*((wmax-wmin)*np.sinh(2*rmax)+(qmax-qmin)*np.cosh(2*rmax))
            rlo, rhi = np.maximum(0.,r0-h*abs(q)-e), rmax+e
            budget = h*np.maximum(abs(qmin), abs(qmax))
            ylo = np.maximum.reduce([np.zeros_like(m), y0-rhi, rlo-y0, low-budget])
            yhi = np.minimum.reduce([y0+rhi, high+budget, np.arcsinh(np.sqrt(H/(m*wmin)))])
            assert np.all(ylo <= yhi+1.e-12)
            lo = max(np.sum(m*wmin*np.sinh(ylo)**2), H-(xmax*xmax+pmax*pmax)/2)
            hi = min(np.sum(m*wmax*np.sinh(yhi)**2), H-(xmin*xmin+pmin*pmin)/2)
            assert lo <= hi + 1.e-12*max(1., H)
            dmin = np.sum(m*np.expm1(-2*yhi)/(2*wmin))
            dmax = np.sum(m*np.expm1(2*yhi)/(2*wmin))
            rates = [-u*(1+g*g*d) for u in U for d in (dmin, dmax)]
            Xend = advance(X, W, h, radius)
            Pend = advance(P, (min(rates), max(rates)), h, radius)
            U, W = span(X, Xend), span(P, Pend)
        floor = min(floor, lo)
        ceiling = max(ceiling, hi)
        X, P, low, high = Xend, Pend, ylo, yhi
        # Exponentiate the constant comparison generator exactly on this slab.
        freq = h*np.sqrt((w*w-q*q).astype(complex))
        c, s = np.cos(freq).real, (h*np.sinc(freq/np.pi)).real
        a,b=c*a + s*(-1j*w*a+q*b), c*b+s*(1j*w*b+q*a)
        err = e
    assert np.allclose(abs(a)**2-abs(b)**2, 1., rtol=1.e-11, atol=1.e-12)
    return np.array([floor, ceiling, lo, hi])

def certificate():
    """Exact rational bounds for all g=1 inputs in a common parameter box."""
    x, X, L, T = map(F, ('.3468', '.347', '.1615', '.1616'))
    Hlo, Hhi, Emax, top = map(F, ('3.164', '3.165', '.002651', '.754'))
    vmax, vmin = F('2.517'), F('2.34')
    assert 2*Hhi < vmax**2 and X+T*vmax < top
    dm = top**2-x**2
    assert (1+top**2)/(1+x*x) < F('1.19')**2
    assert sum(F(1, n) for n in range(1, 513)) < F('2.65')**2
    assert Emax < F('.0515')**2
    assert (dm*F('2.65')/4+F('1.19')*F('.0515'))**2 < F('.132')
    assert 2*(Hlo-F('.132'))-top**2 > vmin**2
    vacuum = 0
    pieces = 128
    for n in range(1, 10):
        w2 = n*n+top**2
        d = dm/(4*(n*n+x*x))
        assert d < F('.12') and w2*T**2 < F('1.57')**2
        # With d<.12 the sinh series beyond its linear term is <.17 d³.
        assert F(1, 6)/(1-d*d/20) < F('.17')
        b = -F('.17')*d**3
        for i in range(pieces):
            left, right = F(i, pieces), F(i+1, pieces)
            low = x+vmin*L*left
            high = X+vmax*T*right
            q = low*vmin/(2*(n*n+high**2))
            z = w2*T*T*max(abs(2*left-1), abs(2*right-1))**2
            cosine = 1-z/2+z*z/24-z**3/720
            assert cosine > 0
            b += q*cosine*L/pieces
        assert b > 0
        a = (x+vmin*L)**2
        wlo = n+a/(2*n+a/(2*n))
        assert wlo**2 < n*n+a
        vacuum += n*n*wlo*b*b
    assert vacuum > F('.146')**2
    assert (F('.146')-F('1.095')*F('.0515'))**2 > F('.008') > 3*Emax


def results():
    modes = {}
    for row in read_csv(ROOT/'modes.csv'):
        data = modes.setdefault(row['run'], [])
        assert int(row['n']) == len(data)+1
        data.append(complex(float(row['re']), float(row['im'])))
    runs = read_csv(ROOT/'start.csv')
    assert len(runs) == len(modes) == len(set(r['run'] for r in runs))
    for row in runs:
        run = row['run']
        z = np.array(modes[run])
        assert len(z) == int(row['M'])
        g, x, p, E, H, L, end = (float(row[k]) for k in ('g','x','p','E','H','eta','end_E'))
        m = np.arange(1., len(z)+1.)**2
        V = (g*x)**2
        w = np.sqrt(m+V)
        N, D = instantaneous(z, V)
        assert abs(np.sum(m*w*N)-E) < 1.e-11 and abs(H-E-(x*x+p*p)/2) < 1.e-11
        lower, upper = fixed_energy(m, V, E)
        left, right = fixed_counts(m, w, N)
        assert lower <= left <= D <= right <= upper
        J = g*g*x*p
        floor, ceiling, final_low, final_high = enclosure(x, p, g, N, L, 128)
        assert floor <= final_low <= end <= final_high <= ceiling
        if g == 1:
            assert 9 <= len(z) <= 512 and .3468 < x < .347 and p > 0
            assert 3.164 < H < 3.165 and 0 < E < .002651 and .1615 < L < .1616
            assert final_low > 4.26*E and ceiling < .0152*H
            f, c, lo, hi = enclosure(x, p, g, N, L, 256)
            assert f <= lo <= end <= hi <= c
            assert lo > 4.42*E and c < .0151*H
        yield dict(run=run, E0=E, H=H, J0=J*D,
                   J_spectrum_lo=min(J*left, J*right), J_spectrum_hi=max(J*left, J*right),
                   J_energy_lo=min(J*lower, J*upper), J_energy_hi=max(J*lower, J*upper),
                   E_floor=floor, E_ceiling=ceiling, E4_lo=final_low, E4_hi=final_high, E4=end)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    certificate()
    rows = list(results())
    path = ROOT/'transfer.csv'
    if args.write:
        with path.open('w', newline='') as stream:
            writer = csv.DictWriter(stream, list(rows[0]), lineterminator='\n')
            writer.writeheader()
            writer.writerows(rows)
    for saved, row in zip(read_csv(path), rows, strict=True):
        assert list(saved) == list(row) and saved['run'] == row['run']
        for key in list(row)[1:]:
            assert math.isclose(float(saved[key]), row[key], rel_tol=3.e-9, abs_tol=1.e-11), key
    print('Rational g=1 certificate and', len(rows), 'transfer rows verified')


if __name__ == '__main__':
    main()
