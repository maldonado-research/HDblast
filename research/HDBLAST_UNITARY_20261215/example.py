"""Exact finite pulse certificate and independent high-precision checks.

Run python3 -I -B example.py alongside threshold.py. Only the diagnostic
quadrature needs mpmath. All inequalities for the witness use fractions.
"""
from fractions import Fraction as F
from math import comb, factorial, lcm
from pathlib import Path
import runpy

import mpmath as mp


M = 17
U = F('98.06372957567407')
B = F('.02')
E = F('.5')
X0 = F('-.99058')
TAU = F('.05775')
QL, QU = F('.4998999899979'), F('.4998999899981')
PL, PU = F('3.14159265358979'), F('3.14159265358980')


def direct_legendre(j, x):
    # Integer Horner evaluation of P_j(1-2u) at u=(1-x)/2.
    u = (1-x)/2
    p, q = u.numerator, u.denominator
    value, scale = 0, 1
    for k in range(j, -1, -1):
        value = p*value + (-1)**k*comb(j,k)*comb(j+k,k)*scale
        scale *= q
    return F(value,q**j)


def check_thresholds():
    rows = runpy.run_path(str(Path(__file__).with_name('threshold.py')))['TESTS']
    for _, width, m, floor, _ in rows:
        edge = F(floor)/F(width)
        assert 0 < edge < 1
        # All leading determinants of the shifted Jacobi matrix are
        # positive, evaluated by an explicit sum instead of a recurrence.
        assert all(direct_legendre(j,1-2*edge)>0 for j in range(1,m+1))
        if m <= 16:
            # Direct Gram matrix of (x-edge) dx on [0,1] in monomials.
            matrix = [[F(1,i+j+2)-edge*F(1,i+j+1)
                       for i in range(m)] for j in range(m)]
            for k in range(m):
                assert matrix[k][k] > 0
                for i in range(k+1,m):
                    ratio = matrix[i][k]/matrix[k][k]
                    for j in range(k+1,m):
                        matrix[i][j] -= ratio*matrix[k][j]
    print('Verified polynomial edges for', len(rows), 'threshold rows')


def pulse():
    # Build A(z) = (z+1)^(M-1) K(2(z-1)/(i*tau*(z+1))-1, x0).
    # First form the coefficients of K(2x-1,x0) in ascending powers of x.
    coeff = [F(0)]*M
    for j in range(M):
        scale = (2*j+1)*direct_legendre(j,X0)
        for i in range(j+1):
            coeff[i] += scale*(-1)**(j-i)*comb(j,i)*comb(j+i,i)
    # Each power gives (z-1)^i (z+1)^(M-1-i) times a pure real or
    # imaginary factor. Scale all entries to Gaussian integers.
    pairs = [[F(0),F(0)] for _ in range(M)]
    for i,c in enumerate(coeff):
        mult = c*(-1)**((i+1)//2)/TAU**i
        for j in range(i+1):
            part = mult*comb(i,j)*(-1)**(i-j)
            for k in range(M-i):
                pairs[j+k][i % 2] += part*comb(M-1-i,k)
    scale = lcm(*(x.denominator for pair in pairs for x in pair))
    integers = [(int(scale*x),int(scale*y)) for x,y in pairs]
    assert all(F(j,scale)==x for p,q in zip(pairs,integers,strict=True)
               for x,j in zip(p,q,strict=True))
    return integers


def interval_moments(coeff, degree):
    step = U/M
    norm = sum(x*x+y*y for x,y in coeff)
    assert norm > 0
    # Positive lags carry twice the real part after conjugate pairing.
    corr = []
    for lag in range(M):
        a = b = 0
        for j in range(lag,M):
            x,y = coeff[j]
            u,v = coeff[j-lag]
            a += x*u+y*v
            b += y*u-x*v
        factor = 2 if lag else 1
        corr.append((factor*a,factor*b))
    assert corr[0] == (norm,0)
    values = [F(0)]*3
    for j in range(degree+1):
        total = 0
        for r,pair in enumerate(corr):
            stencil = (r+1)**(j+2)+(r-1)**(j+2)-2*r**(j+2)
            total += pair[j % 2]*stencil
        total *= (-1)**((j+1)//2)  # real part of i^j times the correlation
        scale = step*(step*B)**j*total/(norm*factorial(j+2))
        for k in range(3):
            values[k] += scale*B**(k+1)/(j+k+1)
    intervals = []
    for k,val in enumerate(values):
        err = U*B**(k+1)*(B*U)**(degree+1)/(factorial(degree+1)*(degree+k+2))
        assert val > err
        intervals.append((val-err,val+err))
    return intervals


def certificate(coeff):
    def atan_series(q,n):
        return sum(F((-1)**j,q**(2*j+1)*(2*j+1)) for j in range(n))
    # Machin bounds with alternating series.
    assert PL < 16*atan_series(5,14)-4*atan_series(239,5)
    assert PU > 16*atan_series(5,15)-4*atan_series(239,6)
    assert QL**2 < E**2 * F('.9996') < QU**2
    # The specified decimal interval also fits inside the exact duration.
    assert U < 2*sum(F('.0005')**j/factorial(j) for j in range(1,9))/(20*F('5.1e-7'))
    at_zero = sum(a for a,b in coeff)**2 + sum(b for a,b in coeff)**2
    assert 0 < at_zero < M*sum(a*a+b*b for a,b in coeff)*F('9e-28')**2
    intervals = interval_moments(coeff,120)
    lower,upper = zip(*intervals,strict=True)
    y0 = 2*QL*lower[0]+lower[1]
    y1 = 2*QU*upper[0]+upper[1]
    yl,yh = y0/(2*PU*(E+QU)),y1/(2*PL*(E+QL))
    dl,dh = (2*QL*lower[1]+lower[2])/y1,(2*QU*upper[1]+upper[2])/y0
    assert F("1.177870223620e-57") < yl <= yh < F("1.177870223622e-57")
    assert F(".00009432389527770") < dl <= dh < F(".00009432389527779") < E-QU
    print('Yield interval',float(yl),float(yh))
    print('Mean d interval',float(dl),float(dh))
    return intervals


def numeric(coeff, intervals, digits, nodes):
    def real(x):
        return mp.mpf(x.numerator)/x.denominator

    def legendre_values(x):
        a,b = mp.mpf(1),x
        for j in range(1,M+1):
            yield a
            a,b = b,((2*j+1)*x*b-j*a)/(j+1)

    with mp.workdps(digits):
        # Recover the transform directly by integrating each time bin.
        # Also reconstruct its shape with a conventional Legendre recurrence.
        step = real(U)/M
        values = [mp.mpc(a,b) for a,b in coeff]
        norm = step*sum(abs(y)**2 for y in values)
        points,weights = mp.gauss_quadrature(nodes,'legendre')
        sums = [mp.mpf(0)]*3
        seed = list(legendre_values(real(X0)))
        amplitude = None
        difference = mp.mpf(0)
        for node,wt in zip(points,weights,strict=True):
            d = real(B)*(1+node)/2
            arg = 1j*d*step
            actual = mp.fsum(c*mp.exp(j*arg)*mp.expm1(arg)/(1j*d)
                             for j,c in enumerate(values))
            x = 2*mp.tan(d*step/2)/real(TAU)-1
            kernel = mp.fsum((2*j+1)*p*q for j,(p,q) in
                            enumerate(zip(seed,legendre_values(x),strict=True)))
            alt = (1+mp.exp(arg))**(M-1)*kernel*mp.expm1(arg)/(1j*d)
            if amplitude is None:
                amplitude = actual/alt
            difference = max(difference,abs(actual/(amplitude*alt)-1))
            for k in range(3):
                sums[k] += wt*real(B)/2*d**k*abs(actual)**2/norm
        discrepancy = max(abs(s/real((lo+hi)/2)-1)
                          for s,(lo,hi) in zip(sums,intervals,strict=True))
        assert amplitude is not None and amplitude.real > 0
        assert difference < mp.mpf('1e-45')
        assert discrepancy < mp.mpf('1e-35')
        print(digits,'digits,',nodes,'nodes, shape and moment relative errors',
              mp.nstr(difference,4),mp.nstr(discrepancy,4))


def main():
    check_thresholds()
    coeff = pulse()
    intervals = certificate(coeff)
    numeric(coeff,intervals,90,32)
    numeric(coeff,intervals,125,48)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    main()
