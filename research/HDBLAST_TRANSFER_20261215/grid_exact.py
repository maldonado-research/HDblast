"""Integer Taylor certificate for the two model B examples in grid.md.

Run python3 -I -B grid_exact.py. This implementation uses the standard
library, independent state enumeration and no floating point in proof tests.
With --cross-check also compare to grid.py (NumPy and SciPy).
"""
from fractions import Fraction as F
from math import factorial, isqrt
from functools import lru_cache

S = 2**80
N = 128
DEG = 24


def pi_floor():
    def bracket(q):
        value = sum(F((-1)**k, (2*k+1)*q**(2*k+1)) for k in range(30))
        return value, value+F(1, 61*q**61)
    a, b = bracket(5)
    c, d = bracket(239)
    lo = (16*a-4*d)*S
    hi = (16*b-4*c)*S
    assert int(lo) == int(hi)
    return int(lo)


PI = pi_floor()


@lru_cache(maxsize=None)
def pulse(step):
    # Local Taylor series of sin²(pi*(step+x)/N), 0 <= x <= 1.
    # Use a degree-48 sine/cosine Taylor approximation on [-pi, pi].
    a = step if step < N//2 else step-N
    angle = 2*a*PI//N
    frequency = 2*PI//N
    for endpoint in (PI, PI+1):
        assert abs(2*a*endpoint-N*angle) <= 2*N
        assert abs(2*endpoint-N*frequency) <= 2*N
    assert 7*abs(angle) < 22*S and 0 < frequency < S
    trig = [sum((-1)**(k//2)*angle**k*S**(48-k)*(factorial(48)//factorial(k))
                for k in range(parity, 49, 2)) // (factorial(48)*S**47)
            for parity in range(2)]
    cos, sin = trig
    values = [(-[cos, -sin, -cos, sin][j % 4]*frequency**j)
              // (2*factorial(j)*S**j) for j in range(DEG)]
    values[0] += S//2
    assert sum(map(abs, values)) < 2*S
    return values


def system(scattering):
    # State (k,l,p) records the two boson momenta (None if absent)
    # and the first fermion momentum. r is fixed by total momentum.
    # The flag marks two d fermions. Otherwise a present boson implies c.
    modes = (None, -1, 0, 1)
    states = []
    for k in modes:
        for ell in modes:
            for p in range(-11, 12):
                r = -(k or 0)-(ell or 0)-p
                if abs(p) < (8 if k is None else 12) and abs(r) < (8 if ell is None else 12):
                    states.append((k, ell, p, False))
                if k is not None and ell is not None and abs(p) <= 1:
                    assert abs(r) <= 3
                    states.append((k, ell, p, True))
    lookup = {s: i for i, s in enumerate(states)}
    assert len(lookup) == len(states) == 331
    start = lookup[None, None, 3, False]
    rows = [[] for _ in states]
    obs = [[] for _ in range(7)]
    step = PI//4
    donor_sq = 2*S*(S+isqrt(S*S+9*step*step))

    def link(i, target, num, den):
        j = lookup[target]
        value = isqrt(S*S*num//den)
        assert value > 0 and i != j
        rows[i].append((j, value))
        rows[j].append((i, value))

    def weight(p):
        return min(6, 12-abs(p))

    def decay(i, target, q, b):
        link(i, target, min(4, 8-abs(q))*(4-2*abs(b))*weight(q-b), 4*8*6)

    for i, (k, ell, p, diverted) in enumerate(states):
        r = -(k or 0)-(ell or 0)-p
        for j in (-1, 0, 1):
            if k is None:
                decay(i, (j, ell, p-j, False), p, j)
            if ell is None:
                decay(i, (k, j, p, False), r, j)
            if scattering and k is not None and ell is not None and not diverted:
                link(i, (k, ell, j, True), weight(p)*weight(r)*(4-2*abs(j)), 36*64)
        e = [0]*4
        n = 0
        for b, q in ((k, p), (ell, r)):
            if b is None:
                e[0] += isqrt(donor_sq+(q*step)**2)
            else:
                e[1] += isqrt(S*S+(b*step)**2)
                e[3 if diverted else 2] += isqrt(S*S+(q*step)**2)
                n += 1
        for column, val in zip(obs, [S*n, 2*S*int(diverted), *e, sum(e[1:])]):
            column.append(val)

    delta = [sum(v)-obs[2][start] for v in zip(*obs[2:6])]
    assert max(map(abs, delta))+160 < 13*S and min(delta)-160 > -7*S
    assert max(obs[6])+160 < 20*S
    assert sum(map(len, rows)) == 720+1194*scattering
    for row in rows:
        assert len(row) == len(dict(row)) <= 32
        assert sum(h+1 for _, h in row) < 5*S
    return start, rows, delta, obs+[delta]


def inspect(duration, scattering):
    start, rows, delta, obs = system(scattering)
    diag = [d*S for d in delta]
    real, imag = [[0]*len(rows) for _ in range(2)]
    real[start] = S
    den = N*S*S
    for step in range(N):
        g = pulse(step)
        assert sum(a*a+b*b for a, b in zip(real, imag)) <= 4*S*S
        u, v = [real], [imag]

        def action(series, j, t):
            # Floor once per coordinate at each Taylor degree.
            conv = [sum(c*y for c, y in zip(g, column))
                    for column in zip(*reversed(series))]
            divisor = den*(j+1)
            return [(t*(d*x+sum(h*conv[k] for k, h in row)))//divisor
                    for d, x, row in zip(diag, series[-1], rows)]

        for j in range(DEG):
            x, y = action(v, j, duration), action(u, j, -duration)
            assert sum(a*a+b*b for a, b in zip(x, y)) <= (128*S)**2
            u.append(x)
            v.append(y)
        real, imag = [list(map(sum, zip(*parts))) for parts in (u, v)]
    probs = [a*a+b*b for a, b in zip(real, imag)]
    return [F(sum(z*p for z, p in zip(col, probs)), S**3) for col in obs]


def bounds():
    assert F(22, 7)**49/factorial(49) < F(1, S)
    assert 7*(PI+1) < 22*S
    # cosh(x) <= 1/(1-x²/2) at x=8π/N and exp(x)<=1/(1-x)
    # at x=2π/N, both by coefficient comparison.
    x = F(8*22, 7*N)
    assert x < 1 and (1-x*x/2)**(-2) < F(11, 10)
    assert 1+(1/(1-x/4)-1)/2 < 2
    # Rounded pulse errors are <= 8/S per coefficient. For the
    # trigonometric factor, allow 2/S phase, 1/S tail, 1/S floor.
    # For omega^j/j!, the derivative is bounded by 1 for omega <= 1.
    assert F(2+1+1+2, 2)+1 <= 8
    # ||D||<13, ||V||<5. Sum of absolute exact pulse coefficients <2.
    # Exact local Taylor tail, via Cauchy at radius 8 and input norm <=2.
    assert F(15, N)*8*(13+5*F(11, 10)) < 18
    tail = F(2*3**18*8, 7*8**(DEG+1))
    # Error from floors in the matrix, scalar pulse, and vector coefficients.
    defect = 26+F(15, N)*(160*128+32*2*128+5*DEG*8*128)
    growth = F(15, N)*(13+2*5)
    running = 0
    for j in range(DEG):
        running = max(running, defect+growth*running/(j+1))
    err = N*(tail+DEG*running/S)
    assert err < F(1, 10**10)
    assert 20*(2*err+err**2)+F(160*4, S) < F(1, 10**8)


def main():
    bounds()
    import sys
    numeric = None
    if '--cross-check' in sys.argv:
        from pathlib import Path
        from runpy import run_path
        numeric = run_path(str(Path(__file__).with_name('grid.py')))['run']
    print('B: T lambda N N_d E_a E_b E_c E_d E_out W')
    for t in (5, 15):
        x, y = (inspect(t, lam) for lam in (0, 1))
        for lam, row in enumerate((x, y)):
            print(t, lam, ' '.join(f'{float(z):.10f}' for z in row))
            if numeric is not None:
                values = numeric('B', 1., t, lam, tol=1e-12)[0]
                mismatch = max(abs(float(z)-values[k]) for z, k in
                               zip(row, (0, 1, 2, 3, 4, 5, 6, 9)))
                print('DOP853 max difference', mismatch)
                assert mismatch < 1e-8
        h = F(1, 10000)
        e = F(1, 10**8)
        assert y[0]-x[0] > 20*h + 2*e
        if t == 5:
            assert x[6]-y[6] > 200*h + 2*e
            assert y[0]-x[0] > F('0.00301')+2*e and y[6]-x[6] < F('-0.049')-2*e
        else:
            assert y[6]-x[6] > 200*h + 2*e
            assert -y[7] > 100*h + e and x[7] > 100*h + e
            assert y[0]-x[0] > F('0.1351')+2*e and y[6]-x[6] > F('0.3962')+2*e
            assert y[7] < F('-0.0854')-e and x[7] > F('0.0187')+e


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    main()
