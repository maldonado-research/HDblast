"""Time-dependent one-pole thermal example. Python 3.12 and NumPy."""
from math import ceil, exp, pi, sin, sqrt
import numpy as np

if not __debug__:
    raise SystemExit("Run with assertions enabled")

Q = 1.1e-8
DELTA = pi/80000
# Age in millionths of one source time unit.
AGES = [0, .01, 10, 40, 160, 320, 640, 1000, 50000, 99990, 100000, 100010,
        100510, 104010]
u, b = 1/sqrt(5), 2/sqrt(5)
c, d = 11/(5*sqrt(5)), 2/(5*sqrt(5))


def source(t):
    e = 1.8
    a = sqrt(1+e*e)
    g = 3*a/e-e/a
    sigma0 = (a-sqrt(a*a-8/e**2))/(2*e)
    if t < .1:
        gate = sin(5*pi*t)
        xi = t/2-sin(10*pi*t)/(20*pi)
    else:
        gate, xi = 1., t-.05
    sigma = g/(8+(g/sigma0-8)*exp(g*xi))
    return gate, 1e6*sqrt(sigma/.10278215)


def carriers(parity):
    step = 1/(1.8*Q**(1/3))
    n = np.arange(2, ceil(22560000/step)+2, dtype=np.float64)
    w = step*np.sqrt(n*n-1)
    ok = (w >= 680000) & (w <= 22560000) & ((w//80000)%2 == parity)
    return w[ok], n[ok]*w[ok]*1e-10


def power(v):
    return np.sum(abs(v)**2)


def diagnostics(t, T, z, H, w, inlet, x, y):
    # The state amplitude in the earlier energy convention is 2*u*y.
    h = 2*u*y
    p, f = x-u*h, -b*h
    back, front = c*p+d*f, -d*p+c*f
    X, Y, R = power(x), power(front), power(back)
    B = T*power(h)
    rate = 2*T*np.sum((h.conjugate()*(u*x/T-z*h)).real)
    residual = abs(X-Y-R-rate)/X
    assert residual < 2e-14
    direct = -d*x
    indirect = front-direct
    corr = np.sum((direct*indirect).real)/sqrt(power(direct)*power(indirect))
    frozen = power(-d*x*(1+4*H))/X
    aligned = 0.
    if t > DELTA:
        old = inlet(t-DELTA)
        aligned = np.sum(x*old*np.cos(z.imag*DELTA))/sqrt(X*power(old))
        assert .63 < aligned < .65
    return Y/X, R/X, rate/X, B/X, frozen, corr, aligned, X


def solve(parity, refinement):
    T = (.00016, .00032)[parity]
    center = (5320000., 5400000.)[parity]
    w, coeff = carriers(parity)
    z = 1/(2*T)+1j*(w-center)
    H = 1/(2*T*z)

    def inlet(t):
        gate, temp = source(t)
        return gate*coeff/np.sqrt(np.expm1(w/temp))

    result = []
    y = np.zeros_like(z)
    x = inlet(0.)
    assert power(x) == power(y) == 0
    for start, stop in zip(AGES, AGES[1:]):
        count = ceil((stop-start)/200)*refinement
        dt = (stop-start)*1e-6/count
        k = z*dt
        r = np.exp(-k)
        avg = -np.expm1(-k)/k
        left, right = H*(avg-r), H*(1-avg)
        for j in range(1, count+1):
            t = (start+(stop-start)*j/count)*1e-6
            new = inlet(t)
            y = r*y+left*x+right*new
            x = new
        result.append(diagnostics(t, T, z, H, w, inlet, x, y))
    data = np.array(result)
    data[:, -1] /= data[AGES.index(100000)-1, -1]
    return data


if __name__ == '__main__':
    for parity in (0, 1):
        values = [solve(parity, r) for r in (1, 2, 4)]
        coarse, fine = [np.max(np.abs(y-x), axis=0)
                        for x, y in zip(values, values[1:])]
        assert coarse[0] > fine[0] and coarse[1] > fine[1]
        assert np.max(fine[:3]) < 6e-10 and fine[3] < 2e-13
        assert fine[5] < 5e-9
        warm = values[-1][AGES.index(100010)-1]
        assert abs(warm[0]-warm[4]) < 5e-7
        assert .033 < warm[0] < .0341 and .965 < warm[1] < .968
        assert .036 < warm[5] < .052 and .636 < warm[6] < .637
        assert values[-1][0,5] > .99 and values[-1][0,7] < 4e-14
        print('Lifetime', (.00016, .00032)[parity], 'modes', len(carriers(parity)[0]))
        print('Max differences, coarse pair', coarse)
        print('Max differences, fine pair', fine)
        print('Age, sent/X, returned/X, storage rate/X, storage/X, frozen sent/X, '
              'real correlation, aligned first return (dash if unavailable), X/X(.1)')
        for tick, row in zip(AGES[1:], values[-1]):
            print(f"{tick/1e6:.8f}", *(f"{v:.10g}" for v in row[:-2]),
                  f"{row[-2]:.9g}" if row[-2] else '-', f"{row[-1]:.7g}")
