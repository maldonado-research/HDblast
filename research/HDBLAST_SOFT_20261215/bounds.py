"""Uniform infrared bounds for the finite-duration kernel in duration.md."""
import argparse
import csv
from math import comb, exp, expm1, isclose
from pathlib import Path

from mpmath import iv
from scipy.integrate import quad

HERE = Path(__file__).resolve().parent
iv.dps = 48
I = iv.mpf
mu, g, qi = I('.01'), I('5.1e-7'), I(20)
kappa = iv.sqrt(1 - 4*mu**2)
edge = mu**2/(1+kappa)
p = kappa/2
slope = 2/(3*mu**2)
strip = I('.983')*edge
FIELDS = ('eta horizon A strip_cap k_unit k_unit_edge k_unit_hubble phase '
          'soft_count soft_energy soft_pair_ratio unit_count unit_energy '
          'unit_pair_ratio unit_hubble_volume slope_cap').split()


def data(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def midpoint(interval):
    return float(interval.mid)


def envelopes(T, Q, eta):
    # Define the Minkowski coefficient and the Hilbert-Schmidt strip cap.
    U = iv.exp(T/2)
    pref = 80*eta*mu**2*kappa**2/(iv.pi*(g*Q)**2)
    J = I(4)/9*(U**6*(U**2-1) - I(4)/5*U**3*(U**5-1) + (U**8-1)/4)
    A = pref*J
    assert 0 < A and slope*edge**2 < 1 and 4*slope*A**2 < 1
    assert 2*edge*(U-1)/(g*Q) < 2
    assert iv.sqrt(1+(mu*iv.exp(T)/p)**2) < 2

    # Integrate in h = U - exp(z/2). The weight before h^d is
    # (8/5) (U-h) h [U^5-(U-h)^5], for 0 <= h <= U-1.
    def moment(d):
        val = I(0)
        for i in range(1, 6):
            n = i+d+2
            val += ((-1)**(i-1)*comb(5, i)*U**(5-i) *
                    (U-1)**n*(U/n-(U-1)/(n+1)))
        return I(8)/5*val
    h0 = 1+edge/p
    h1 = 2*(edge/mu)**2
    alpha = 2*strip/(g*qi)
    raw = ((h0+h1)*moment(0) - h0*alpha**2*moment(2)/36
           + h0*alpha**4*moment(4)/675)
    cap = pref*raw/strip
    assert 0 < cap < 1

    # Re-evaluate both in the birth-time variable with scalar quadrature.
    t, a, c0, c1 = map(midpoint, (T, alpha, h0, h1))
    def angular(z):
        h = exp(z/2)*expm1((t-z)/2)
        u = a*h
        weight = c0*(1-u**2/36+u**4/675)+c1
        return .8*exp(3.5*z)*expm1(2.5*(t-z))*h*weight
    def triangle(z):
        return exp(4*z)*(expm1(1.5*(t-z))/1.5)**2
    for fun, val in ((angular, raw), (triangle, J)):
        num = quad(fun, 0, t, epsabs=1e-25, epsrel=1e-12)[0]
        assert isclose(num, midpoint(val), rel_tol=1e-11)
    return A, cap


def bounds(eta,T,beta,W):
    initial = qi**2-W
    Q = iv.sqrt(initial - kappa**3*(iv.exp(3*T)-1)/(3*beta) + W*iv.exp(-T))
    assert 0 < Q < qi
    A, cap = envelopes(T,Q,eta)
    small = 2*A/(1+iv.sqrt(1-4*slope*A**2))
    assert (small < strip) or (small > strip)
    K = min(strip, small)
    kh = g*Q*iv.exp(-T/2)
    phase = 2*K*(iv.exp(T/2)-1)/(g*Q)
    C = 160*beta/(8*iv.pi**2)
    density = 4/(2*iv.pi**2*C)
    assert 0 < K < edge and phase < 2
    if eta > I('1e-9'):
        assert K < kh

    def moments(x):
        B = density*A*(x**2/2 + slope*x**4/4)
        V = density*A*(x**3/3 + slope*x**5/5)
        pair = (p*iv.exp(T)*B + 2*V)/initial
        # Test both moments by integrating the rescaled envelope on [0,1].
        sx = midpoint(slope*x*x)
        for n, val in ((2,B), (3,V)):
            num = quad(lambda r: r**(n-1)*(1+sx*r*r), 0, 1)[0]
            assert isclose(num, midpoint(val/(density*A*x**n)), rel_tol=1e-12)
        return B, V, pair
    soft, unit = moments(edge), moments(K)
    ball = 4*iv.pi*C*unit[0]/(3*kh**3)
    assert all(0 < x < y for x,y in zip(unit,soft,strict=True))
    # Derivative of k times occupation, using the mean absolute time lag.
    R = 1/mu
    Lmax = 2*(iv.exp(T/2)-1)/(g*Q)
    amplitude = (1+edge/(2*p))/p+R**2*edge/(2*p**2)
    lag = Lmax/2*(1+edge/p+R**2*edge**2/(4*p**2))
    change = A/kappa*(amplitude+lag)
    assert 0 < change < 1
    result = (eta,T,A,cap,K,K/edge,K/kh,phase,*soft,*unit,ball,change)
    assert all(x.delta < I('1e-25')*x for x in result)
    return list(map(midpoint,result))


def main(source,write):
    seed, = [r for r in data(source/'HDBLAST_SEQUENCE_20261215'/'late.csv')
             if (r['case'],r['stretch'],r['drag'],r['start'],r['model'],r['q0']) ==
             ('0-16384','1','0.3','20','sweep','0.333333333333')]
    beta, W = I(seed['beta']), qi**2*I(seed['hidden_start'])
    rows = data(source/'HDBLAST_PLASMA_20261215'/'duration.csv')
    assert [float(r['eta']) for r in rows] == [1e-10,1e-8,1e-6,1e-4]
    table = []
    for row in rows:
        assert I(row['all_above_edge']) < 1
        table.append(bounds(I(row['eta']),I(row['horizon']),beta,W))
    path = HERE/'bounds.csv'
    if write:
        with path.open('w',newline='') as f:
            w = csv.writer(f,lineterminator='\n')
            w.writerow(FIELDS)
            w.writerows([[format(x,'.13g') for x in row] for row in table])
    stored = data(path)
    assert list(stored[0]) == FIELDS
    for row, values in zip(stored,table,strict=True):
        for field,val in zip(FIELDS,values,strict=True):
            assert isclose(float(row[field]),val,rel_tol=1e-11)
    print('Verified four infrared bounds. Largest unit-cell pair ratio',
          max(r[-3] for r in table))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--source',type=Path,default=HERE.parent)
    parser.add_argument('--write',action='store_true')
    args = parser.parse_args()
    main(args.source,args.write)
