"""Rational inequalities for split kinetic stress, fixed shells and coherent production."""
from fractions import Fraction as F
from math import isqrt

N = 160
M = F('.01')
G = F('5.1e-7')
K = F('.99979')
B0, B1 = F('1.477'), F('1.478')
FRACTION = F(157, N)
DMAX = F('1e-4')
EPS = F('2.01e-8')
MIN_MASS = M*(1-DMAX/2)
EXTRA = F('.007')
STEP = 10**8
CAPS = ('0', '0.1', '1', '4', '16')
# Exponents, incoming ceiling, original mixing limit, previous coherent limits
ROWS = [(4, '.26', 91, [111, 111, 105, 93, 72]),
        (5, '.032', 197, [217, 216, 206, 184, 144]),
        (6, '.009', 424, [407, 405, 388, 348, 276]),
        (8, '.0061', 3861, [1957, 1932, 1758, 1471, 1034]),
        (10, '.0061', 83203, [42178, 41625, 37351, 28504, 16202]),
        (12, '.0061', 1792561, [908715, 896798, 804712, 614110, 349082])]


def down(x):
    return F((x*STEP).__floor__(), STEP)


def root(x):
    a = F(isqrt((x*STEP**2).__floor__()), STEP)
    b = a+F(1, STEP)
    assert a >= 0 and a*a <= x < b*b
    return a, b


def volume(a):
    return 2*(a**3-1)/(3*N*B0)


def primitive(a, cutoff=None):
    z = a if cutoff is None else min(a, cutoff)
    return 3*z**5-5*z**3+2+5*(z*z-1)*(a**3-z**3)


def revised(A, fn):
    # Lower bounds on a²q starting at 1, 6, 10 and 12.
    value = F(0)
    for l, r, floor in [(1, 6, 20), (6, 10, 46), (10, 12, 58), (12, A, 60)]:
        if A > l:
            value += F(20, floor)*(fn(min(A, r))-fn(l))
    return value


def correction(delta):
    ell = 2*delta/(2-delta)
    return 9*ell/4 + 6*ell*(F('.786')+ell/4) + F('.006')


def verify_constants():
    assert K**2 < 1-4*M**2
    assert (1-EPS)**2 < 1+4*M*M*((1-DMAX/2)**2-1)
    assert (1+EPS)**2 > 1+4*M*M*((1+DMAX/2)**2-1)
    assert correction(DMAX) < EXTRA
    assert F('.59')*M**2/(5*N*B0*G*20) < F('.0049')
    assert 3*F('.59')*M*volume(16)/(2*G) < 200520
    assert 200520 == 2*20*5013
    for a, floor in [(6,46), (10,58), (12,60)]:
        lower = 399*a-(1+EPS)*(F(a**4-1,4)-(a-1))/(3*B0)
        assert lower > floor**2
    # The momentum integral divided by y increases on each piece.
    for l, floor in [(1,20), (6,46), (10,58), (12,60)]:
        assert 3*F(20,floor)*l**3 > revised(l, lambda a: a**3)
    pre = F('.59')*M**2*revised(16, lambda a: a**3)/(20*G*K*16)
    for power, trace, _, _ in ROWS:
        delta = F(1, 10**power)
        before = correction(delta)+F(21,5)*delta*pre
        assert before < F(trace)
        print('Pre-jump dark ceiling', power, float(before))
    early = 2*(399-4)/(1+EPS) - (3+EXTRA)*volume(16)
    early -= F('.0049')*DMAX*F(21,5)*revised(16, primitive)
    assert early*MIN_MASS > 4
    print('Through 16, crossing would require at least', float(early))


def wide_tests():
    # Additional wide-grid checks at cap B=1. No early-injection estimate.
    eps = F('2.1e-5')
    assert (1-eps)**2 < 1+4*M*M*(F('.95')**2-1)
    assert (1+eps)**2 > 1+4*M*M*(F('1.05')**2-1)
    assert F('.62')*M**2/(5*N*B0*G*20) < F('.00515')
    for a, floor in [(6,46), (10,58), (12,60)]:
        assert 399*a-(1+eps)*(F(a**4-1,4)-(a-1))/(3*B0) > floor**2
    for power, a in [(1,12),(2,19),(3,30)]:
        delta = F(1, 10**power)
        minimum = M*(1-delta/2)
        loss = (3+correction(delta))*volume(a)
        loss += F('.00515')*delta*F(6,5)*revised(a,primitive)
        needed = (2/(1+eps)-F('.01')/minimum)*399
        assert 0 < loss < needed
        print('Wide grid', power, a, 'loss upper, necessary lower', float(loss), float(needed))


def inject(pre, resolution=64):
    # Count all outgoing states. The true dark projector need not coincide
    # with the rotated input projector used in the reverse triangle bound.
    L = F(0)
    for j in range(63*resolution):
        left, right = 1+F(j, resolution), 1+F(j+1, resolution)
        upper_volume = 2*(right**2-left**2)/(3*N*B0)
        lower_volume = upper_volume*K**3*B0/B1
        candidate = L+N*upper_volume
        j_floor = 399-(1+EPS)*candidate/2
        assert j_floor > 0
        z = B0*j_floor/(20*right)
        poly = F(1)
        for k in range(8,0,-1):
            poly = 1+z*poly/k
        s = 1-1/poly
        a, _ = root(s*(154-pre))
        _, b = root((1-s)*pre)
        production = max(F(0), a-b)**2
        L = down(L+lower_volume*production)
        assert L <= candidate
    U = down(L-(3+EXTRA)*volume(16))
    assert U > 4/MIN_MASS and MIN_MASS*U < 20**2/16
    print('Incoming bound', float(pre), 'all outgoing', float(L), 'protected budget', float(U))
    return U


def energy(u, a):
    if u <= 0:
        return False
    spare = (4*a)**2-(MIN_MASS*a*u)**2
    return spare <= 0 or F(3,8)**6*(3*B0/(2*FRACTION))**2*u**8 >= spare**3


def tests(a, u, kd):
    p = u - F('.0049')*kd*revised(a, lambda x: primitive(x,16))
    m = u - 5013*kd*revised(a, lambda x: x*x-1)
    # Drop the beneficial -1 on the left of the feedback inequality.
    headroom = root(MIN_MASS*u**3)[0]-8/MIN_MASS
    assert headroom > 0
    return energy(p,a), energy(m,a), (200520*kd)**2*a**3 <= headroom**2


def last(u, kd):
    lo, hi = 16, 32
    assert any(tests(lo,u,kd))
    while any(tests(hi,u,kd)):
        lo, hi = hi, 2*hi
    while hi-lo > 1:
        a = (lo+hi)//2
        if any(tests(a,u,kd)):
            lo = a
        else:
            hi = a
    assert any(tests(lo,u,kd)) and not any(tests(lo+1,u,kd))
    return lo


def main():
    verify_constants()
    wide_tests()
    budgets = {p: inject(F(p)) for p in dict.fromkeys(r[1] for r in ROWS)}
    print("Full spread", *CAPS, "caps preserving earlier mixing integer")
    for power, trace, old, previous in ROWS:
        u = budgets[trace]
        values = [last(u, (1+F(c)/5)/10**power) for c in CAPS]
        assert all(a >= b for a,b in zip(values, previous, strict=True))
        assert values[1] >= old
        print(f"1e-{power}", *values, [c for c,a in zip(CAPS,values) if a >= old])


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    main()
