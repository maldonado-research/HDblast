"""Exact finite-mode tests for theory.md. No solver, data files or dependencies."""
from fractions import Fraction as F
from itertools import product
from math import comb, factorial

if not __debug__:
    raise SystemExit("Run with assertions enabled")


def times(a, b):
    """Complex product over the rational numbers."""
    (x, y), (u, v) = a, b
    return x*u-y*v, x*v+y*u


def fock(A, B, order=8):
    """Moments on 1 in the polynomial realization c=d/dw, c^dagger=w."""
    p = {0: (F(1), F(0))}
    moments = [F(1)]
    for _ in range(order):
        out = {}
        for m, v in p.items():
            for j, a, factor in ((m-2, A, m*(m-1)), (m, (B, 0), m),
                                 (m+2, (A[0], -A[1]), 1)):
                if factor:
                    r, i = out.get(j, (0, 0))
                    x, y = times(a, v)
                    out[j] = (r+factor*x, i+factor*y)
        r, i = out.get(0, (0, 0))
        assert not i
        moments.append(r)
        p = out
    return moments


def analytic(s, B, order=8):
    """Derivatives at zero from D(t) M(t)^2 = exp(-Bt)."""
    disc = B*B-4*s
    D = [disc**(j//2)*(-B if j % 2 else 1) / F(factorial(j))
         for j in range(order+1)]
    M = [F(1)]
    for j in range(1, order+1):
        known = sum(D[j-u-v]*M[u]*M[v]
                    for u in range(j) for v in range(min(j, j-u+1)))
        M.append(((-B)**j/F(factorial(j))-known)/2)
    return [v*factorial(j) for j, v in enumerate(M)]


def cumulants(m):
    assert m[0] == 1 and m[1] == 0
    return m[2], m[3], m[4]-3*m[2]**2


def formula(s, B):
    return 2*s, 4*B*s, 16*s*s+8*B*B*s


def check_one(A, B):
    s = sum(x*x for x in A)
    m = fock(A, B)
    assert m == analytic(s, B)
    assert cumulants(m) == formula(s, B)
    return s


def check_gradient(n, u, v, w):
    """Pull u X² + v{X,P} + w P² back to normalized launch variables."""
    def total(x, y, N):
        a, b = x/n, y/n
        return (n*n*(1+2*N)*(u*((1+a)**2+b*b)-4*v*b+w*((1-a)**2+b*b))
                / (2*(1-a*a-b*b)))

    h = F(1, 7)
    # Cancel the known squeeze normalization in each odd difference.
    scale = (1-(h/n)**2)/(2*h)
    gx = (total(h, 0, 0)-total(-h, 0, 0))*scale
    gy = (total(0, h, 0)-total(0, -h, 0))*scale
    gN = (total(0, 0, h)-total(0, 0, 0))/h
    A, B = (gx/(2*n), gy/(2*n)), gN/n**2
    assert A == ((u-w)/2, -v) and B == u+w
    s = check_one(A, B)
    assert 2*n*n*s == (gx*gx+gy*gy)/2
    return s, B


def check_free(n, a, b):
    # Symplectic map S = [[1, a], [b, 1+ab]] to the final free period.
    d = 1+a*b
    u, v, w = (n*(1+b*b)/2, n*(a+b*d)/2, n*(a*a+d*d)/2)
    s, B = check_gradient(n, u, v, w)
    occ = (1+a*a+b*b+d*d-2)/4
    assert B == n*(1+2*occ) and s == n*n*occ*(1+occ)
    # A physical pure squeeze saturates the moment inequality.
    z2 = (a*a+b*b)/16
    assert 0 <= z2 < 1
    N = z2/(1-z2)
    assert (N+F(1, 2))**2-z2/(1-z2)**2 == F(1, 4)
    assert (F(1, 4)-z2 < F(1, 4)) == (z2 > 0)


def check_sum(K):
    # Two independent histories with opposite weights. Sum moments directly.
    moments = [F(1), F(0), F(0), F(0), F(0)]
    expected = [F(0)]*3
    s1 = s2 = F(0)
    for n, sign in product((1, 2, 3), (1, -1)):
        A = (F(sign*n, 3), F(sign, 5))
        B = F(sign, n)+F(1, 2)
        s = sum(x*x for x in A)
        d = n*n
        for j, k in enumerate(formula(s, B)):
            expected[j] += d*k/K**(j+1)
        s1 += d*s/K
        s2 += d*s*s/K**3
        q = fock(tuple(x/K for x in A), B/K, order=4)
        for _ in range(K*d):
            moments = [sum(comb(j, r)*q[r]*moments[j-r] for r in range(j+1))
                       for j in range(5)]
    k2, k3, k4 = cumulants(moments)
    assert (k2, k3, k4) == tuple(expected)
    assert k4/k2**2 >= k3**2/k2**3 + 4*s2/s1**2


def check_onset(n, a, b):
    """Taylor coefficients Q=<q²>, P=<p²>, C=<{q,p}>/2, V=a t³+b t⁴."""
    V = [F(0)]*9
    V[3], V[4] = a, b
    Q, P, C, w, inv = [1/(2*n)], [n/2], [F(0)], [n], [1/n]

    def mul(x, y, j):
        return sum(x[i]*y[j-i] for i in range(j+1))

    for j in range(1, len(V)):
        Q.append(2*C[j-1]/j)
        P.append(-2*(n*n*C[j-1]+mul(V, C, j-1))/j)
        C.append((P[j-1]-n*n*Q[j-1]-mul(V, Q, j-1))/j)
        w.append((V[j]-sum(w[i]*w[j-i] for i in range(1, j)))/(2*n))
        inv.append(-sum(w[i]*inv[j-i] for i in range(1, j+1))/n)
    E, delta = [], []
    for j in range(len(V)):
        assert mul(Q, P, j)-mul(C, C, j) == (F(1, 4) if j == 0 else 0)
        E.append(n*n*(P[j]+n*n*Q[j]+mul(V, Q, j)-w[j])/2)
        delta.append(n*n*(Q[j]-inv[j]/2))
        assert 2*j*E[j] == sum(i*V[i]*delta[j-i] for i in range(1, j+1))
    assert not any(Q[1:5]) and Q[5] == -a/(20*n)
    assert not any(delta[:3]) and delta[3:5] == [a/(4*n), b/(4*n)]
    assert not any(E[:6]) and E[6:8] == [a*a/(16*n), a*b/(8*n)]


if __name__ == "__main__":
    counts = [0]*4
    for x, y, b in product(range(-2, 3), range(-2, 3), range(-3, 4)):
        check_gradient(F(7), F(x), F(y, 2), F(b))
        counts[0] += 1
    for n, a, b in product((1, 2, 9, 512), range(-2, 3), range(-2, 3)):
        check_free(F(n), F(a, 2), F(b, 3))
        counts[1] += 1
    for K in (1, 2, 7):
        check_sum(K)
        counts[2] += 1
    for n, a, b in product((1, 2, 9, 512), (1, 2, 3), range(-2, 3)):
        check_onset(F(n), F(a, 3), F(b, 5))
        counts[3] += 1
    print(*counts, "passed (quadratics, free energies, independent sums, onsets)")
