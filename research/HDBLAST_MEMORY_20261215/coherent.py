"""Coherent reservoir example. Fraction checks and a direct Hermitian replay."""
from fractions import Fraction as Q
from math import factorial, sqrt

import numpy as np

# Each ordered (a,b) maps to t=4s^2=ab/64 and L=(a-b)/8.
PLUS = [(10, 9), (15, 12), (18, 14), (14, 5), (21, 10), (20, 7), (19, 2), (31, 2)]
MINUS = [(15, 14), (10, 7), (14, 10), (21, 12), (20, 9), (18, 5), (19, 2), (31, 2)]
I = np.eye(2)
OBS = np.array([0., .5, .5, 1., 1.])


def check(a, b, tol=3e-11):
    np.testing.assert_allclose(a, b, atol=tol, rtol=0)


def sectors(pairs):
    return [(Q(a*b, 64), Q(a-b, 8)) for a, b in pairs]


def gain(t, L):
    """Infinite-exposure on minus off, t>0 and L>0."""
    return L*(2+L)*(t-L)/(2*(L**2+4*t)*(4+2*L-t))


def mean(seq):
    vals = list(seq)
    return sum(vals)/len(vals)


def series(t, L, n=5):
    """Taylor coefficients of the energy fraction in powers of x^2."""
    # z and sqrt(t) w are the two even entries of (-M)^i e_0.
    z, w = Q(1), Q(0)
    a, b, d = [], [], []
    for i in range(n+1):
        a.append(z/factorial(2*i))
        b.append(w/factorial(2*i))
        d.append(w/factorial(2*i+1))
        z, w = -2*z-t*w, -z-(2+L)*w

    def square(v, k):
        return sum(v[j]*v[k-j] for j in range(k+1))

    return [((i == 0)-square(a, i)+t*square(b, i)+L*t*square(d, i-1))/2
            for i in range(n+1)]


def exact():
    A, B = sectors(PLUS), sectors(MINUS)
    assert [L for t, L in A] == [L for t, L in B]
    for key in (lambda a, b: a, lambda a, b: b, lambda a, b: a*b):
        assert sorted(key(*p) for p in PLUS) == sorted(key(*p) for p in MINUS)
    for j in range(3):
        for r in range(5-2*j):
            assert sum(L**r*t**j for t, L in A) == sum(L**r*t**j for t, L in B)
    coefs = [mean(u)-mean(v) for u, v in zip(zip(*(series(*p) for p in A)),
                                               zip(*(series(*p) for p in B)))]
    assert coefs == [0]*5 + [Q(-113, 99090432)]
    assert gain(Q(9, 4), Q(1)) == Q(1, 20)
    assert gain(Q(1, 4), Q(1)) == Q(-9, 92)
    gp, gm = [mean(gain(*p) for p in rows) for rows in (A, B)]
    assert Q('.00198') < gp < Q('.00200')
    assert Q('-.00141') < gm < Q('-.00140')
    for t, L in A+B+[(Q(9, 4), Q(1)), (Q(1, 4), Q(1))]:
        assert Q(1, 4) <= t <= Q(252, 64) < Q('1.99')**2
        assert 0 < L <= Q(29, 8) and 4+L < 8
        c, c0 = series(t, L), series(t, Q(0))
        assert c[:3] == c0[:3] == [0, 1, (t-8)/12]
        assert c[3]-c0[3] == -t*L/180
    assert Q(1, 20)-Q(15, 1000) == Q('.035')
    assert Q(-9, 92)+Q(15, 1000) < Q('-.082')
    # Optional finite-momentum estimate in the previous one-dimensional F model.
    gamma = Q(1, 10**14)
    assert 29 < 6**2 and 2+Q(3, 2)*6 == 11 and Q('.7')**2 < Q(4, 8)
    eta = gamma*8**2*11/6*(2+3*10**5*11/(2*Q('.7')))
    assert eta < Q('.00000277') and 2*gamma*11/7 < Q('3.2e-14')
    error = Q(15, 10**5)+2*eta+14*eta**2
    assert gp-error > Q('.0018') and gm+error < Q('-.00124')
    return A, B


def build(rows, on):
    """Full site-by-label Hamiltonian with two labels in each conserved sector."""
    n = 2*len(rows)
    H = np.zeros((5*n, 5*n), dtype=complex)
    for i, (t, L) in enumerate(rows):
        s = sqrt(t)/2
        # cos(phi)=2s-1, use the upper semicircle.
        h = 2*s-1
        u = complex(h, sqrt(1-h*h))
        X = np.array([[1, 1], [1, -1]])/sqrt(2)
        Y = np.array([[1, u.conjugate()], [u, -1]])/sqrt(2)
        for U in (X, Y):
            check(U @ U, I)
            check(U, U.conj().T)
            check(abs(U)**2, .5)
        check(X @ Y + Y @ X, 2*s*I)

        def sl(site):
            return slice(n*site+2*i, n*site+2*i+2)
        for j, k, U in ((0, 1, X), (0, 2, Y), (1, 3, Y), (2, 3, X),
                        (3, 4, sqrt(L)*on*I)):
            H[sl(k), sl(j)] = U
            H[sl(j), sl(k)] = U.conj().T
    return H


def eigen_replay(rows, on, limit):
    """Use the full eigensystem, retaining all interference in degenerate spaces."""
    H = build(rows, on)
    n = 2*len(rows)
    E, V = np.linalg.eigh(H)
    source = V[:n, :].conj().T @ V[:n, :]/n
    measure = V.conj().T @ (np.repeat(OBS, n)[:, None]*V)
    C = (source*measure.T).real
    dif = E[:, None]-E[None, :]
    inf = C[abs(dif) < 1e-10].sum()
    finite = (C*np.sinc(dif*limit/np.pi)).sum()
    target = .5+float(mean(gain(t, L) for t, L in rows))*on
    check(inf, target)
    assert abs(finite-target) < 7.5/limit
    # Independently compare all energy Taylor coefficients through x^10.
    for k, seq in enumerate(zip(*(series(t, L*on) for t, L in rows))):
        check((C*dif**(2*k)).sum()*(-1)**k/factorial(2*k), float(mean(seq)))
    return H, E, inf, finite


def main():
    A, B = exact()
    for label, first, second, limit in (
        ('two', [(Q(9, 4), Q(1))], [(Q(1, 4), Q(1))], 1000),
        ('sixteen', A, B, 100000),
    ):
        runs = []
        for on in (0, 1):
            a, b = [eigen_replay(rows, on, limit) for rows in (first, second)]
            check(abs(a[0]), abs(b[0]))
            if label == 'sixteen':
                check(a[1], b[1])
            runs.append(np.array([a[2:], b[2:]]))
        difference = runs[1]-runs[0]
        assert min(difference[0]) > 0 > max(difference[1])
        for tag, (inf, fin) in zip(('A', 'B'), difference):
            print(f'{label} labels {tag}   gain long {inf:+.10f}   X={limit} {fin:+.10f}')
    # Exact destructive interference makes both the second pair and d unreachable.
    for on in (0, 1):
        H = build([(Q(0), Q(1))], on)
        check((H @ H)[:, :2], 2*np.eye(10)[:, :2])
    print('coherent checks passed')


if __name__ == '__main__':
    main()
