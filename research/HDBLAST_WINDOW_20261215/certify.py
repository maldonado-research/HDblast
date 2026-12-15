"""Exact checks of the two majorants, overlap sums and time windows.

Python 3.12, standard library. Decimal output is for orientation only.
"""
from fractions import Fraction as F
from math import comb, factorial


def secant(n, power):
    """Raw (2s)-th derivatives at zero by up/down paths."""
    states = {0: 1}
    raw = [1]
    for k in range(2*n):
        next_states = {}
        for h, count in states.items():
            # For sec: h unmatched daughter pairs, h^2 ways to close.
            # For sec^2: h open bosons, (k-h)/2 previous closures.
            up, down = (1, h*h) if power == 1 else (2+k-h, h)
            next_states[h+1] = next_states.get(h+1, 0) + count*up
            if h:
                next_states[h-1] = next_states.get(h-1, 0) + count*down
        states = next_states
        if k % 2:
            raw.append(states[0])
    return raw


def check_series(n):
    sec, sq = secant(n, 1), secant(n, 2)
    assert sec[:5] == [1, 1, 5, 61, 1385]
    assert sq[:5] == [1, 2, 16, 272, 7936]
    factors = [F(0)]
    cycles = 1
    for s in range(1, n+1):
        # Independent identities from cos(z) sec(z) = 1 and sec(z)^2.
        assert sum((-1)**j*comb(2*s, 2*j)*sec[s-j] for j in range(s+1)) == 0
        assert sum(comb(2*s, 2*j)*sec[j]*sec[s-j] for j in range(s+1)) == sq[s]
        cycles *= 15+s
        factors.append(F(2**(2*s-1)*sec[s]*cycles, 16*factorial(2*s)))
    return factors


def overlap(m):
    assert m > 0 and m % 4 == 0
    r = m//4
    weights = {j: F(r-abs(j), r*r) for j in range(1-r, r)}
    assert sum(weights.values()) == 1
    spread = {}
    for q in range(-m//2, m//2):
        for k, w in weights.items():
            spread[q-k] = spread.get(q-k, 0)+w
    assert sum(spread.values()) == m
    narrow = m*sum(w*w for w in weights.values())
    wide = sum(w*w for w in spread.values())/m
    assert narrow == F(8, 3)+F(64, 3*m*m)
    assert wide == F(53, 60)+F(4, 3*m*m)+F(128, 15*m**4)
    return narrow**3-wide**3


def main():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    d = F(8, 3)**3-F(53, 60)**3
    assert d == F(3947123, 216000)
    assert 64*F(8, 3)**2 > 3*(F(4, 3)+F(16, 15))
    assert overlap(4) == 63
    for m in (*range(4, 68, 4), 128, 256):
        assert d < overlap(m) <= 63
    b, f = (d/4-1)/3, (d/4+1)/3
    assert b == F(3083123, 2592000) and f == F(4811123, 2592000)
    print('Limiting quartic coefficients', b, -f)
    t = F(1, 50)
    L = check_series(120)
    assert L[1:4] == [1, F(85, 3), F(4148, 5)]
    low = sum(L[s]*t**(2*s-4) for s in range(3, 121))
    assert low < F('0.336')
    # A rational upper bound for sqrt(27).
    j = F('5.2')
    assert j*j > 27
    a, w = F(27, 8), F(729, 64)
    assert max(a*w*64*max(j/a, j/w), a*j*max(j/a, 64)) < 4000
    assert sum((-F(9, 4))**k/factorial(2*k) for k in range(4)) > F(1, 15)
    assert 1/(1-2*t) < F('1.05')
    ratio = F(3, 4)
    assert 4000*F('1.05')*t*t*F(4, 9) < ratio
    high = 900*t**(-4)*ratio**121/(1-ratio)
    budget = F('0.34')
    assert high < F('0.000018') and low+high < budget
    print('Error bounds divided by t^4, 6..240 and >=242', float(low), float(high))
    assert b-budget > F('.84') and f-budget > F('1.51')
    # Detuning and residual Fourier norm bounds using pi^2 < 10.
    assert F(120, 300)*(F(1, 16)+F(9, 16))-F(1, 8) == F(1, 8)
    assert F(120, 300)*(F(1, 16)+F(9, 4))-F(1, 8) < 1
    assert 150**2-270 > 149**2 and F(270, 299) < 1
    assert 300**2-270 > 299**2 and F(270, 599)+F(1, 8) < 1
    assert 12*F('3.14')**2*130/(256*301)-F(1, 8)-F(30, 600) > F('.024')
    drift = L[2]*(4*t)**2/2
    assert drift < F('.091')
    assert b-budget-drift-F(1, 768) > F('.73')
    assert f-budget-drift > F('1.42')
    assert b-budget-drift > F('.75')
    exposure = t/3
    assert F('.75')-F(9, 256) > F('.71')
    assert F('2.17')*exposure**4 > F('4.28e-9')
    print('Verified flat, massive and expanding examples through duration', t)


if __name__ == '__main__':
    main()
