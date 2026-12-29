"""Three phase-averaged responses versus single and fluctuating temperatures."""
import csv
from fractions import Fraction as F
from math import asin, prod, sin
from pathlib import Path
import sys

root = Path(__file__).resolve().parent
half = F(1, 2)


def f(t):
    return t*t/(1-t+t*t)


def g(t):
    return t*(1+t)/(1-t+t*t)


def gibbs(t):
    # t = z/(1+z), z = exp(-beta).
    z = t/(1-t)
    return tuple(z**n/(1-z**n) for n in (1, 2, 3))


def populations(path):
    groups = {}
    with path.open() as stream:
        for a in csv.DictReader(stream):
            n = int(a['n'])
            d = groups.setdefault((a['run'], a['stage']), {})
            assert 1 <= n <= 3 and n not in d
            d[n] = (n*F(a['Q'])+F(a['P'])/n-1)/2
    for key, d in groups.items():
        assert set(d) == set(range(1, len(d)+1))
        if len(d) != 3:
            continue
        x = tuple(d[n] for n in (1, 2, 3))
        if max(map(abs, x)) <= F(1, 10**9):
            continue
        assert min(x) > 0
        yield key, x


def classify(x):
    X, Y, Z = x
    r, s = Y/X, Z/X
    d, e = X-2*Y, X-3*Z
    single = 0 < r < half and f(r) == s
    mixture = 0 < r < half and f(r) <= s < 2*r/3
    calibrated = mixture and d <= r and (e > g(d) or (d == r and e == g(d)))
    return single, mixture, calibrated


def energy(x):
    return dot((1, 8, 27), x)


def decompose(x):
    """Construct a mixture, rescaling the target only when calibration fails."""
    if not classify(x)[1]:
        return None
    gain = 1
    while not classify(x)[2]:
        gain *= 2
        x = tuple(v/2 for v in x)
    X, Y, Z = x
    r, s = Y/X, Z/X
    if s == f(r):
        a, b, weight = F(0), r, 1-X*(1-2*r)/r
        lo = hi = r
    else:
        lo, hi = r, half
        for _ in range(90):
            b = (lo+hi)/2
            a = (b-r)/((2+1/X)*b-1)
            tilted = (b-r)/(b-a)
            if tilted*f(a)+(1-tilted)*f(b) < s:
                lo = b
            else:
                hi = b
        weight = X*tilted*(1-2*a)/a
    assert 0 <= a <= b < half and 0 <= weight <= 1
    recon = [weight*c+(1-weight)*h for c, h in zip(gibbs(a), gibbs(b))]
    assert max(abs(u-v) for u, v in zip(recon, x)) < F(1, 10**16)
    hot = energy(gibbs(lo))
    assert 0 <= energy(gibbs(hi))-hot < F(1, 10**16)
    return a, b, weight, gain, hot


def sine_squares(p):
    # p = sin(b)^2. Use exact multiple-angle polynomials at odd harmonics.
    return {1:p, 3:p*(3-4*p)**2, 5:p*(5-20*p+16*p*p)**2,
         7:p*(7-56*p+112*p*p-64*p**3)**2}


def filter_matrix():
    p = F(1, 10000)
    S = sine_squares(p)

    def term(m, j):
        return (S[m]/(p*m*m))**2*(4*S[m]*(1-S[m]))**j

    return [[F(n, 2)*(term(2*n-1, j)+term(2*n+1, j))
             for n in (1, 2, 3)] for j in range(3)]


def notch_matrix():
    # A different probe that does not need the incoming phase to be random.
    p = F(1, 40000)
    S = sine_squares(p)
    c = {m:1-8*v*(1-v) for m, v in S.items()}  # cos(4 m b)
    matrix, trains = [], []
    for i, j in ((3, 5), (1, 5), (3, 7)):
        taps = (1, -2*(c[i]+c[j]), 2+4*c[i]*c[j], -2*(c[i]+c[j]), 1)
        norm = sum(map(abs, taps))
        assert norm == 4*(1+c[i])*(1+c[j])
        trains.append(tuple(w/norm for w in taps))
        power = {}
        for m in S:
            factor = 4*(c[m]-c[i])*(c[m]-c[j])/norm
            power[m] = (S[m]/(p*m*m)*factor)**2
        assert all(power[2*n-1]*power[2*n+1] == 0 for n in (1, 2, 3))
        matrix.append([F(n, 2)*(power[2*n-1]+power[2*n+1]) for n in (1, 2, 3)])
    return matrix, trains


H = filter_matrix()
J, trains = notch_matrix()


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def response(x):
    return tuple(dot(row, x) for row in H)


def solve(A, b):
    M = [list(row)+[v] for row, v in zip(A, b, strict=True)]
    for i in range(3):
        M[i] = [v/M[i][i] for v in M[i]]
        for j in range(3):
            if j != i:
                M[j] = [v-M[j][i]*u for v, u in zip(M[j], M[i])]
    return tuple(row[-1] for row in M)


def distance(R, chord=False, settings=(0, 1, 2)):
    """Enclose the best relative error with arbitrary positive common gain."""
    def ratios(t):
        x = response((1, t, 2*t/3 if chord else f(t)))
        q = [x[j]/R[j] for j in settings]
        pairs = [v/u for i, u in enumerate(q) for v in q[i+1:]]
        return max(pairs), 1/min(pairs)

    def err(h):
        return (h-1)/(h+1)

    lo, hi = F(0), half
    if ratios(lo)[0] >= ratios(lo)[1]:
        return err(ratios(lo)[0])
    if ratios(hi)[1] >= ratios(hi)[0]:
        return err(ratios(hi)[1])
    for _ in range(48):
        mid = (lo+hi)/2
        up, down = ratios(mid)
        if up <= down:
            lo = mid
        else:
            hi = mid
    lower = err(max(1, ratios(lo)[0], ratios(hi)[1]))
    upper = err(min(ratios(hi)[0], ratios(lo)[1]))
    assert 0 <= upper-lower < F(1, 10**12)
    return lower


def tangent(x, R):
    # Calibrated mixture bound from e >= g(d), and 0 <= d <= 1/2.
    X, Y, Z = x
    d = X-2*Y
    a = max(F(0), min(half, d))
    slope = (1+2*a-2*a*a)/(1-a+a*a)**2
    normals = [((1-slope, 2*slope, -3), slope*a-g(a)),
               ((1, -2, 0), 0), ((-1, 2, 0), half)]
    best = F(0)
    for c, bias in normals:
        w = solve(zip(*H), c)
        assert dot(w, R) == dot(c, x)
        best = max(best, -(bias+dot(c, x))/dot(map(abs, w), R))
    return best


def record(key, x, release):
    X, Y, Z = x
    r, s = Y/X, Z/X
    d, e = X-2*Y, X-3*Z
    one, mix, calibrated = classify(x)
    fit = decompose(x)
    R = response(x)
    blind = tuple(dot(row, x) for row in J)
    assert solve(H, R) == solve(J, blind) == x
    single = distance(R)
    pair = distance(R, settings=(0, 1))
    multi = F(0) if mix else min(single, distance(R, True))
    fixed = max(multi, tangent(x, R))
    assert not calibrated or fixed == 0
    assert pair <= single+F(1, 10**12)
    fields = dict(run=key[0], stage=key[1], X=X, Y=Y, Z=Z, r=r, s=s,
                  lower_slack=s-f(r), upper_slack=2*r/3-s, d=d, e=e,
                  calibrated_slack=e-g(d), single=int(one), mixture=int(mix),
                  calibrated=int(calibrated), R0=R[0], R1=R[1], R2=R[2],
                  blind0=blind[0], blind1=blind[1], blind2=blind[2],
                  pair_ppm=int(10**6*pair), single_ppm=int(10**6*single),
                  mixture_ppm=int(10**6*multi), calibrated_floor_ppm=int(10**6*fixed))
    fields.update(zip(('cold_t', 'hot_t', 'cold_weight', 'gain'), fit[:4] if fit else ('',)*4))
    total = F(release['K'])+F(release['free'])
    assert abs(energy(x)-F(release['free'])) < F(1, 10**8)
    fields.update(free=energy(x), total=total, hot_floor_micro='', within_total='')
    if calibrated:
        hot = fit[4]
        assert abs(hot-total) > F(1, 10**14)
        fields.update(hot_floor_micro=int(10**6*hot), within_total=int(hot < total))
    return {k:format(float(v), '.12g') if isinstance(v, F) else str(v)
            for k, v in fields.items()}


def delay_norm(c):
    # Four cosine nodes correspond to seven start times by reflection.
    nodes = [c+(1-c)*v for v in (0, F(1, 4), F(3, 4), 1)]
    weights = []
    for x in nodes:
        other = [z for z in nodes if z != x]
        weights.append((-sum(other)/2-prod(other))/prod(x-z for z in other))
    assert all(dot(weights, (x**k for x in nodes)) == m
               for k, m in enumerate((1, 0, half, 0)))
    u, v = (1+c)/(1-c), 2/(1-c)
    assert sum(map(abs, weights)) == 4*u**3+6*u*v*v-3*u
    return sum(map(abs, weights))


def ramsey_test():
    """Independent checks on the ideal parity test, taps and energy barrier."""
    from cmath import exp as phase
    from math import cos, exp, pi
    alpha = F(1, 8)
    rat = (alpha-1)/(1+alpha)
    for n in range(0, 128, 2):
        assert rat**n >= 1-F(n, 2)*(1-rat**2)
    for t in [F(0), F(1, 8), F(1, 4), F(49, 100)]:
        x, y, z3 = gibbs(t)
        z = t/(1-t)
        assert x-2*y == z/(1+z)
        assert x-3*z3 == (z+2*z*z)/(1+z+z*z)
        assert alpha/(1+alpha)*(1-z)/(1-rat*z) == alpha*(1-2*t)/(1+alpha*(1-2*t))
    lower = alpha/(1+alpha)*(1-F(3, 4)*(1-rat**2))
    upper = alpha*F(2, 5)/(1+alpha*F(2, 5))
    assert lower == F(19, 243) and upper == F(1, 21)
    error = exp(-float(alpha)*16**2/4)+.001+.01
    assert upper+error < .063 < lower-error
    assert 2*exp(-110000*.01**2/2) < .01

    D = .04
    p, q = cos(2*D), cos(3*D)
    taps = (1, -2*(p+q), 2+4*p*q, -2*(p+q), 1)
    scale = 4*(cos(D)-p)*(cos(D)-q)*(sin(D/4)/(D/4))**2*phase(2.5j*D)
    assert 16/abs(scale)*(1+2/sin(D))*sum(map(abs, taps)) < 2.12e8
    for angle in (0., pi/2, pi/3):
        W = 16*phase(1j*angle)
        v = W/scale
        b = v.imag/sin(D)
        a = v.real-b*cos(D)
        h = [a*i+b*j for i, j in zip((*taps, 0), (0, *taps))]
        if angle == pi/2:
            assert 2.06e8 < sum(map(abs, h)) < 2.07e8
            assert 5.2e12 < (a**2/8)*(sin(D/4)/(D/4))**4 < 5.3e12
        for n in (1, 2, 3):
            val = sum(k*phase(1j*n*(i+.5)*D) for i, k in enumerate(h))
            assert abs(val*(sin(n*D/4)/(n*D/4))**2-W*(n == 1)) < 1.e-6

    # Coefficients in the exact cancellation argument and the necessary peak.
    modes = (-3, -2, 2, 3)
    weights = (-1, 2, 6, -2)  # common denominator 5
    assert sum(weights) == 5
    assert tuple((m-1)*w for m, w in zip(modes, weights)) == (4, -6, 6, -4)
    L = F(36, 100)
    assert 16**2/(8*L**8) > 113430
    assert 8*L**8*601 < F(117, 100)**2


def audit():
    ramsey_test()
    assert delay_norm(F(199, 200)) == 637123599
    assert delay_norm(F(7, 8)) == 36495
    # Independent transform check from the complex amplitudes of shifted tents.
    from cmath import exp
    from math import comb
    b = asin(.01)
    assert 24*b < .241
    for j, row in enumerate(H):
        for n, val in enumerate(row, 1):
            def power(m):
                z = sum(comb(j, i)*(-1)**i*exp(4j*m*b*i)
                        for i in range(j+1))/2**j
                return abs(z)**2*(sin(m*b)/(m*b))**4
            test = n*(power(2*n-1)+power(2*n+1))/2
            assert abs(test-float(val)*(sin(b)/b)**4) < 1.e-12*test
    b = asin(.005)
    assert 40*b < .201
    for row, w in zip(J, trains, strict=True):
        for n, target in enumerate(row, 1):
            def amp(m):
                phase = sum(float(c)*exp(4j*m*b*i) for i, c in enumerate(w))
                return phase*(sin(m*b)/(m*b))**2
            low, high = amp(2*n-1), amp(2*n+1)
            assert abs(low*high) < 1.e-19
            test = n/2*(abs(low)**2+abs(high)**2)
            assert abs(test-float(target)*(sin(b)/b)**4) < 1.e-19
    for i in range(3):
        for j in range(i+1, 3):
            ratios = [v/u for u, v in zip(H[i], H[j])]
            assert ratios[0] < ratios[1] < ratios[2]
    for a in [F(0), F(1, 20), F(1, 4)]:
        b = F(2, 5)
        for p in [F(0), F(1, 2), F(99, 100)]:
            x = tuple(p*c+(1-p)*h for c, h in zip(gibbs(a), gibbs(b)))
            fit = decompose(x)
            assert classify(x)[2] and fit[3] == 1
            assert 0 <= energy(gibbs(b))-fit[4] < F(1, 10**16)
            assert (distance(response(x)) == 0) == (not a or not p)
    # Five temperatures with strictly positive probabilities.
    mix = tuple(sum(gibbs(F(j, 12))[i] for j in range(1, 6))/5 for i in range(3))
    fit = decompose(mix)
    assert fit[3] == 1 and fit[4] < energy(gibbs(F(5, 12)))
    x = tuple(F(3)*v for v in gibbs(F(1, 4)))
    assert classify(x) == (True, True, False)
    assert decompose(x)[3] > 1 and tangent(x, response(x)) > 0
    for z in [F(1, 500), F(1, 4)]:
        x = (F(1), F(1, 4), z)
        assert not classify(x)[1] and distance(response(x)) > 0


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    audit()
    with (root/'release.csv').open() as stream:
        released = {(a['run'], a['stage']): a for a in csv.DictReader(stream)}
    rows = [record(key, x, released[key]) for key, x in populations(root/'moments.csv')]
    assert rows
    output = root/'witness.csv'
    if '--write' in sys.argv:
        with output.open('w', newline='') as file:
            writer = csv.DictWriter(file, rows[0], lineterminator='\n')
            writer.writeheader()
            writer.writerows(rows)
    with output.open() as file:
        assert rows == list(csv.DictReader(file))
    print('Verified', len(rows), 'three-level temperature tests with short probes')
