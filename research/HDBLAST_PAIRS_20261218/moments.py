"""Gaussian quadrature for the local spectral measure at a simple cubic site."""
from fractions import Fraction
from math import factorial, sqrt
from functools import lru_cache
import numpy as np
from scipy.linalg import eigh_tridiagonal


def walks(r):
    return sum(factorial(2*r)//(factorial(i)*factorial(j)*factorial(r-i-j))**2
               for i in range(r+1) for j in range(r+1-i))


@lru_cache(None)
def cubic_rule(n):
    # Jacobi matrix for the adjacency operator, monic recurrence by symmetry.
    moments = [walks(k//2) if k%2 == 0 else 0 for k in range(2*n)]
    prev, poly = [], [Fraction(1)]
    norm, recurrence = Fraction(1), []
    for k in range(1,n):
        nxt = [Fraction(0)] + poly
        for i,c in enumerate(prev):
            nxt[i] -= ratio*c
        # Monic and orthogonal to all lower powers, so <p,p> = <p,z^k>.
        norm2 = sum(c*moments[k+i] for i,c in enumerate(nxt))
        ratio = norm2/norm
        assert ratio>0
        recurrence.append(sqrt(ratio))
        prev, poly, norm = poly, nxt, norm2
    z,U = eigh_tridiagonal(np.zeros(n), recurrence)
    weights = U[0]**2
    assert max(abs(z))<6 and min(weights)>0
    for r,m in enumerate(moments):
        assert abs(weights @ (z/6)**r - m/6**r)<3e-14
    return 6.-z,weights
