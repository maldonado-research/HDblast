"""Exact path bound and floating impulsive 64-contact comparison."""
import csv
import sys
from pathlib import Path
from fractions import Fraction as F

import numpy as np

K = 64
SCALE = 10**8
ANGLES = (np.pi/2, np.pi/4, np.pi/64)
HEADER = ['x','hermite','cap','full','half','weak']
HERE = Path(__file__).resolve().parent


def feasible(s, z2, k=K):
    """Test lambda_max <= sqrt(z2) at S=s/SCALE by leading minors."""
    if z2 == 0:
        return s <= SCALE
    before, now = 1, z2*SCALE
    for j in range(1,k):
        link = s-j*SCALE
        if link <= 0:
            break
        if now <= 0:
            return False
        before, now = now, z2*SCALE*(now - link*before)
    return now >= 0


def bounds(n, k=K):
    """Conservative integer multiples of 1/SCALE. Here x=n/4."""
    assert n >= 0 and k >= 1
    if n == 0:
        return SCALE, SCALE
    low, high = SCALE, k*SCALE
    if feasible(high,n,k):
        low = high
    while high-low > 1:
        s = (high+low)//2
        if feasible(s,n,k):
            low = s
        else:
            high = s
    assert feasible(low,n,k) and (low == high or not feasible(high,n,k))
    # pi*x rounded upwards before squaring.
    q = F(3141592654,10**9)*F(n,4)
    envelope = 1+min(q, q*q)
    cap = min(high, -((-envelope.numerator*SCALE)//envelope.denominator))
    return high, cap


def vectors(x,k=K):
    phase = np.arange(k)-(k-1)/2
    times = np.arange(k)*x/(k-1)
    return np.exp(2j*np.pi*np.outer(times,phase)/k)/np.sqrt(k)


def output(u, angle):
    """Cumulative shell-to-shell block B gives mean K-tr(B B*)."""
    k = u.shape[1]
    block = np.eye(k,dtype=complex)
    for v in u:
        block -= (1-np.cos(angle))*np.outer(v,v.conj() @ block)
    return k-np.vdot(block,block).real


def samples():
    for n in range(4*(K-1)+1):
        x = n/4
        h, c = bounds(n)
        u = vectors(x)
        values = [output(u,angle) for angle in ANGLES]
        assert min(values) >= -1e-10 and max(values) <= c/SCALE+1e-10
        if n == 0:
            np.testing.assert_allclose(values, 1-np.cos(ANGLES)**(2*K), atol=1.e-11, rtol=0)
            assert h == c == SCALE
        if n == 4*(K-1):
            np.testing.assert_allclose(values, K*np.sin(ANGLES)**2, atol=1.e-11, rtol=0)
            assert h == c == K*SCALE
        yield [f'{v:.12g}' for v in [x,h/SCALE,c/SCALE,*values]]


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    rows = list(samples())
    if sys.argv[1:] == ['--write']:
        with (HERE/'delay.csv').open('w',newline='',encoding='utf8') as fh:
            csv.writer(fh,lineterminator='\n').writerows([HEADER,*rows])
    print(*HEADER)
    for i in (0,1,2,4,8,16,40,64,128,192,240,252):
        print(*rows[i])
