"""Exact checks of free two-contact data, independent of the scattering grids."""
from collections import defaultdict
from fractions import Fraction as F


def evolve(v):
    w = defaultdict(F)
    for key, value in v.items():
        for axis in range(3):
            for r in (-1,1):
                a = list(key)
                a[axis] += r
                w[tuple(a)] += value/6
    return w


def norm_residual(m, x):
    """1 - x^t H^(-1) x by exact elimination of the positive Gram matrix H."""
    n = len(x)
    a = [[m[i+j] for j in range(n)]+[x[i]] for i in range(n)] + [x+[F(1)]]
    for k in range(n):
        assert a[k][k]>0
        for i in range(k+1,n+1):
            coeff = a[i][k]/a[k][k]
            for j in range(k,n+1):
                a[i][j] -= coeff*a[k][j]
    return a[n][n]


def check():
    origin, neighbor = (0,0,0), (1,0,0)
    v = {origin:F(1)}
    m,x = [],[]
    for _ in range(16):
        m.append(v.get(origin,F(0)))
        x.append(v.get(neighbor,F(0)))
        v = evolve(v)
    assert m[0]==1 and m[1]==0 and m[2]==F(1,6)
    assert x[:-1]==m[1:]
    for n in range(2,9):
        assert norm_residual(m,x[:n])==F(5,6)
    # Equal amplitudes at all six neighboring sites give the opposite control.
    assert norm_residual(m,x[:2])==1-6*x[1]**2
    assert 6*(1-norm_residual(m,x[:2]))==1
    # Allow one percent absolute error in each dimensionless primitive moment.
    e = F(1,100)
    lower = 1-e-(e*e+(F(1,6)+e)**2)/(F(1,6)-2*e)
    assert lower>F(77,100)
    print("Cross moments through degree 14 agree. Residual 5/6 at orders 2 through 8.")
    print("Lower bound with 0.01 absolute errors",float(lower))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    check()
