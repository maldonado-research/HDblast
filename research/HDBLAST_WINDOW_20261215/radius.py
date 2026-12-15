"""Flat-resonance sign window. Run python3 -I -B radius.py.

All decisions use integers and rational numbers. Only the displayed
estimates use floating point. See radius.md for the all-orders proof.
"""
from collections import defaultdict
from fractions import Fraction as F
from math import comb, factorial


def check_kernel():
    """Prove (1/3 + 2 sqrt(3)/pi)^3 < 3."""
    # atan(1/2) + atan(1/3) = pi/4. Even truncation length gives a lower bound.
    pi_lo = 4 * sum(F((-1)**j, (2*j+1) * k**(2*j+1))
                    for j in range(6) for k in (2, 3))
    root_hi = F(26, 15)
    assert pi_lo > F(314, 100) and root_hi**2 > 3
    assert (F(1, 3) + 2*root_hi/pi_lo)**3 < 3


def check_counts(a, c, last=12):
    """Compare actual weighted paths to the two scalar recursions."""
    # State holds numbers of a fields, c fields and unclosed boson pairs.
    paths = {(1, 1, 1): F(2)}  # first vertex, two orientations
    w, major = [F(0), F(1)], [F(0), F(1)]
    j = (a+c)/2
    for order in range(2, 2*last+1):
        out = defaultdict(F)
        for (x, y, z), count in paths.items():
            if x:
                out[x-1, y+1, z+1] += a*x*count
            if y:
                out[x+1, y-1, z+1] += c*y*count
            if z:
                out[x+1, y+1, z-1] += z*count
        paths = out
        if order % 2:
            continue
        s = order//2
        if s > 1:
            for coeff, product in ((w, a*c), (major, j*j)):
                square = sum(coeff[i]*coeff[s-1-i] for i in range(1, s-1))
                coeff.append((4*(a+c)*coeff[-1]+6*product*square)/(order*(order-1)))
        closed = sum(v for (x, y, z), v in paths.items() if z == 0)
        assert closed == factorial(order)*w[s] and w[s] <= major[s]


def graph_sum(t, last):
    """Sum L_s t^(2s-4) by multiplying the secant series by cos(z)."""
    secant = [1]
    rising = 1
    total = F(0)
    for s in range(1, last+1):
        secant.append(sum((-1)**(s-i+1)*comb(2*s, 2*i)*secant[i]
                          for i in range(s)))
        rising *= 15+s
        bound = F(2**(2*s-1)*secant[s]*rising, 16*factorial(2*s))
        assert bound > 0
        if s >= 3:
            total += bound*t**(2*s-4)
    assert secant[:5] == [1, 1, 5, 61, 1385]
    return total


def main():
    check_kernel()
    t, last, filling = F(9, 250), 160, F(1, 4)
    low = graph_sum(t, last)
    assert low < F(111999, 100000)
    z = F(3, 2)
    assert sum((-1)**i*z**(2*i)/factorial(2*i) for i in range(4)) > F(1, 15)
    ba, bw, bn = F(27, 8), F(729, 64), F(1)
    print("Flat time", t, "through", 2*last, "vertices, low-order budget", float(low))
    for label, bc, jb, jc, target in (
        ("B", bw, 64, 3, F(2835, 2)),
        ("F", bn, 3, 64, F(657, 2)),
    ):
        a, c = 3/ba, jc/bc
        check_counts(a, c)
        j, scale = (a+c)/2, ba*bc*jb
        assert j*scale == target and 1/(filling*j) < 7
        rho = j*scale*(t/z)**2
        assert 0 < rho <= F(81648, 100000)
        tail = 7*225*rho**(last+1)/t**4
        assert tail < F(7, 10**6)
        error = low + tail
        assert error < F(28, 25)
        margin = F(3083123 if label == "B" else 4811123, 2592000) - error
        assert margin > (F(69, 1000) if label == "B" else F(736, 1000))
        print(label, "tail budget", float(tail), "quartic margin", float(margin))


def with_signed_sixth():
    # sixth.py bounds the magnitude at order six by 13 in both models.
    t, z, last = F(1, 25), F(25, 16), 480
    assert sum((-1)**i*z**(2*i)/factorial(2*i) for i in range(6)) > F(1, 125)
    middle = graph_sum(t, last)-F(4148, 5)*t*t
    assert 0 < middle < F('0.06904')
    rho = F(2835, 2)*(t/z)**2
    assert rho < 1
    tail = 7*125**2*rho**(last+1)/t**4
    assert tail < F('0.000020')
    budget = 13*t*t+middle+tail
    assert budget < F('0.09')
    assert F(3083123, 2592000)-budget > F('1.09')
    assert F(4811123, 2592000)-budget > F('1.76')
    # After dividing the order >=8 bound by time^6, all powers are >=2.
    assert (middle+tail)/t**4*F(1, 400)**2 < F(1, 5)
    print('Flat time', t, 'with signed sixth, error / t^4 below', float(budget))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
    with_signed_sixth()
