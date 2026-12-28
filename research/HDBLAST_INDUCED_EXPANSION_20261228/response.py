"""Exact tests for squeeze gradients, symmetrized noise and shell constraints."""
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise SystemExit("Run with assertions enabled")


def quadratic(S, n, v, energy):
    """q^2 or H pulled back to (sqrt(n) q, p/sqrt(n)) at launch."""
    (a, b), (c, d) = S
    assert a*d-b*c == 1
    q, p = (a, b), (c, d)
    w2 = n*n+v
    def entry(i, j):
        xx = q[i]*q[j]/n
        return (n*p[i]*p[j]+w2*xx)/2 if energy else xx
    return [[entry(i, j) for j in range(2)] for i in range(2)]


def wick(A, B):
    """Real vacuum contraction after subtracting the disconnected part."""
    J = [[0, 1], [-1, 0]]
    return sum(A[i][j]*B[k][l]*((i == k)*(j == l)-J[i][k]*J[j][l])
               for i, j, k, l in product(range(2), repeat=4))/2


def gradient(A, n):
    """Recover the exact derivative from a symmetric pair of squeezes."""
    def expectation(x, y):
        # Identity shifts cancel in the difference.
        u, v = x/n, y/n
        return n*n*(A[0][0]*((1+u)**2+v*v)+A[1][1]*((1-u)**2+v*v)
                    -4*A[0][1]*v)/(2*(1-u*u-v*v))
    h = F(1, 11)
    scale = (1-(h/n)**2)/(2*h)
    return [scale*(expectation(x, y)-expectation(-x, -y))
            for x, y in [(h, 0), (0, h)]]


def check_mode(n, s, t):
    # Two different real symplectic maps and two different projections.
    S = ((F(1), t), (s, 1+s*t))
    T = ((1+s*t, -s), (-t, F(1)))
    rows = []
    for U, v in [(S, F(0)), (T, F(7, 5))]:
        (a, b), (c, d) = U
        f2 = ((a*a-b*b)/(2*n), -a*b/n)
        p2 = (n*(c*c-d*d)/2, -n*c*d)
        h = [(p+(n*n+v)*q)/2 for p, q in zip(p2, f2)]
        for energy, pair in [(False, f2), (True, h)]:
            A = quadratic(U, n, v, energy)
            g = gradient(A, n)
            assert g == [2*n*x for x in pair]
            rows.append((A, g))
    # Compare the full two-time joint covariance with independent Wick contractions.
    for (A, g), (B, j) in product(rows, repeat=2):
        assert sum(x*y for x, y in zip(g, j))/2 == n*n*wick(A, B)
    # The energy of the first map is free at readout.
    N = (squared_norm(S)-2)/4
    assert N >= 0
    assert sum(x*x for x in rows[1][1])/2 == 2*n**4*N*(1+N)
    # A response that combines multiple times must sum amplitudes first.
    weights = (F(-1, 3), F(4, 7), F(1), F(-2, 5))
    total = [sum(w*g[i] for w, (_, g) in zip(weights, rows)) for i in range(2)]
    direct = sum(w*z*n*n*wick(A, B) for w, (A, _) in zip(weights, rows)
                 for z, (B, _) in zip(weights, rows))
    assert sum(v*v for v in total)/2 == direct


def squared_norm(S):
    return sum(x*x for row in S for x in row)


def check_shell(R, k, J, P, r):
    """Linearized junction at fixed age and at the displaced crossing."""
    rho, p = F(1, 25), F(-1, 60)
    sigma = F(9, 8)+rho
    m = R**4*(k*k-sigma*sigma+1+1/R**2)
    # Rates in receiver proper time.
    Rd = R*k
    sd = 2*J-3*k*(rho+p)
    md = -4*R**4*(sigma*J+k*P)
    kd = 1/R**2-2*m/R**4-3*sigma*(rho+p)-2*P
    radial = 2/R**3-4*m/R**5
    assert 2*k*kd == 2*sigma*sd+md/R**4+radial*Rd
    # Construct a tangent satisfying the fixed-age algebraic constraint.
    ds, dm = F(1, 7), F(-2, 5)
    dk = (2*sigma*ds+dm/R**4+radial*r)/(2*k)
    dt = -r/Rd
    ks, ss, ms = dk+dt*kd, ds+dt*sd, dm+dt*md
    assert 2*k*ks == 2*sigma*ss+ms/R**4
    # The fixed-radius tangent evolves consistently with the acceleration.
    dJ, dP, dp = F(3, 7), F(-4, 9), F(1, 6)
    dsd = 2*dJ-3*ks*(rho+p)-3*k*(ss+dp)
    dmd = -4*R**4*(ss*J+sigma*dJ+ks*P+k*dP)
    dkd = -2*ms/R**4-3*ss*(rho+p)-3*sigma*(ss+dp)-2*dP
    # Vary d/dR = (R k)^(-1) d/dtau, multiplying through by R k.
    lhs = 2*kd*ks+2*k*(dkd-kd*ks/k)
    rhs = 2*sd*ss+2*sigma*(dsd-sd*ks/k)+(dmd-md*ks/k)/R**4-4*k*ms/R**4
    assert lhs == rhs


if __name__ == "__main__":
    modes = shells = 0
    for n, s, t in product((1, 2, 7, 23, 512), range(-3, 4), range(-3, 4)):
        check_mode(F(n), F(s, 3), F(t, 5))
        modes += 1
    for R, k, J, P, r in product((2, 3, 4), (1, 2, 3), range(-2, 3),
                                 range(-1, 2), (-1, 0, 1)):
        check_shell(F(R), F(k, 4), F(J, 12), F(P, 15), F(r, 5))
        shells += 1
    print(modes, "rational squeeze, vacuum covariance and free-energy cases passed")
    print(shells, "rational constraint, equal-radius and acceleration cases passed")
