"""Exact scalar checks for the two-slab grid convergence argument."""
from fractions import Fraction as F
from math import factorial

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def row(*xs):
    return tuple(map(F, xs))


def mat(a, b, c, d):
    return row(a, b), row(c, d)


def diag(a, d):
    return mat(a, 0, 0, d)


def add(x, y):
    return tuple(tuple(a + b for a, b in zip(u, v)) for u, v in zip(x, y))


def mul(x, y):
    return tuple(tuple(sum(a*b for a, b in zip(u, v)) for v in zip(*y))
                 for u in x)


def less(x, y):
    return all(a < b for u, v in zip(x, y) for a, b in zip(u, v))


def norm_lt(x, limit):
    (a, b), (c, d) = x
    k = F(limit)
    # A nonnegative symmetric matrix has spectral radius its largest eigenvalue.
    return (b == c and min(a, b, c, d) >= 0 and
            k > a and (k-a)*(k-d) > b*c)


def inv_one_minus(x):
    (a, b), (c, d) = x
    assert max(a+b, c+d) < 1 and min(a, b, c, d) >= 0
    det = (1-a)*(1-d) - b*c
    return mat((1-d)/det, b/det, c/det, (1-a)/det)


def verify(wide):
    Elo, Ehi = row("4.999", "5.001")
    delta = F(1, 8)
    if wide:
        W, C = row(".96", ".86")
        lo, hi, angle = row("5.14", "2.67", ".102")
        p, kmax, q, h = row("8.15", "18.4", "6.82", "1.66")
        clos_err, imag_lo, t = row("3.54", "1.64", ".31")
        epp, epc, ecc = row(".18", ".18", ".03")
        r = mat(".12", ".16", ".16", ".59")
        g = mat("1.13", ".165", ".165", ".024")
        R = mat(".44", ".27", ".27", ".63")
        rnorm, gnorm, Rnorm, atten = row(".65", "1.16", ".85", ".000001")
    else:
        W, C = row(".32", ".9858")
        lo, hi, angle = row("5.0142", "1.39", ".07")
        p, kmax, q, h = row("9.6", "17.7", "8.49", ".51")
        clos_err, imag_lo, t = row("4.32", ".507", ".1")
        epp, epc, ecc = row(".121", ".12", ".014")
        r = mat(".075", ".12", ".12", ".86")
        g = mat("1.04", ".112", ".112", ".026")
        R = mat(".22", ".17", ".17", ".88")
        rnorm, gnorm, Rnorm, atten = row(".88", "1.06", ".93", ".0072")

    # The centered adjacency moments through order six hold even for
    # the Radau termination with four nodes. Bound the rest geometrically.
    w = C-delta+W/2
    ratio = W/(2*w)
    assert 0 < ratio < 1
    half = [1, 1, 2, 5]
    cubic = [sum(factorial(2*l)//(factorial(i)*factorial(j)*factorial(l-i-j))**2
                 for i in range(l+1) for j in range(l+1-i)) for l in range(4)]
    assert cubic == [1, 6, 90, 1860]
    for J, moments in [(W/4, half), (W/12, cubic)]:
        approx = sum(m*(J/w)**(2*i) for i, m in enumerate(moments))
        assert (approx + ratio**7/(1-ratio))/w < C

    free_bot, free_top = -2*delta, 2*(W-delta)
    edge, top = F(49, 8), F(81, 8)
    assert (lo, hi) == (edge-C-delta, free_top+1)
    assert F(63, 1024) < F(1, 4)**2
    assert angle*(lo-hi) > F(1, 4)
    pmax, k, qmax = row("10.25", "4.18", "11.2")
    assert p**2 < 20*(Elo-free_top) and pmax**2 > 20*(Ehi-free_bot)
    assert k**2 < 20*(edge+free_bot-Ehi)
    assert kmax**2 > 20*(2*top+free_top-Elo)
    assert q**2 < 20*(Elo-hi) and qmax**2 > 20*(Ehi-free_bot+1)
    assert h**2 < 20*(lo-Ehi)

    opp = angle+F(1, 4)
    a, b, c, d = 20/(p+q), 20*opp/p, 20*opp/q, 20/(k+h)
    assert (a+b*angle)/p < epp
    assert (a*angle+b)**2 < epc**2 * p*k
    assert d + angle*c < clos_err
    assert h*(1-angle**2) > imag_lo
    assert imag_lo/(imag_lo+clos_err) > t
    assert 1+clos_err/k < F("2.04") < 1/t
    assert qmax*angle**2/k < ecc

    I = diag(1, 1)
    errors = mat(0, epc, epc, ecc)
    base = diag(epp/(2-epp), (1-t)/(1+t))
    feedback = mul(diag(1/(2-epp), 1/(1+t)), errors)
    assert max(map(sum, feedback)) < 1
    assert less(add(base, mul(feedback, add(I, r))), r)
    assert norm_lt(r, rnorm)
    assert atten * sum((h*F("9.7"))**n/factorial(n) for n in range(31)) > 1
    assert pmax/p < g[0][0]**2
    assert max(pmax/k, kmax/p)*(angle*(1+atten))**2 < g[0][1]**2
    assert kmax/k * (angle**2 + atten)**2 < g[1][1]**2
    assert norm_lt(g, gnorm)
    assert rnorm*gnorm < 1

    s = mul(g, mul(r, g))
    loops = inv_one_minus(mul(r, s))
    bound = add(r, mul(add(I, r), mul(s, mul(loops, add(I, r)))))
    assert less(bound, R)
    assert norm_lt(R, Rnorm)
    print("Bandwidth", float(W), "slab reflection majorant before rounding")
    for line in bound:
        print(" ".join(f"{float(x):.9f}" for x in line))
    print("Slab reflection norm <", float(Rnorm))


if __name__ == "__main__":
    verify(False)
    verify(True)
    print("All rational inequalities passed.")
