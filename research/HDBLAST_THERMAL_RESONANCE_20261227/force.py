"""Rational certificate for the two-moment launch test. Python 3.12 -IB."""
from fractions import Fraction as F
from math import factorial, isqrt
from functools import lru_cache

if not __debug__:
    raise SystemExit("Enable assertions")

scale = 10**15
e, ref, offset = F('1.8'), F('.10278215'), F('1e-8')
tau, w = F('.00016'), F('.0005')
start, end = F('.10001'), F('.52')
last = end - w
fast, slow = (F('.032')+F('.7744')/(2*i+F('.8')) for i in (1, 2))
L = (1/fast + 1/slow)/2
mult = F('1.00004')
beta = F('.01')
edge = F('1.25')


def root3(n):
    if n == 0:
        return 0
    y = 1 << ((n.bit_length()+2)//3)
    while True:
        z = (2*y + n//(y*y))//3
        if z >= y:
            assert y**3 <= n < (y+1)**3
            return y
        y = z


def cube(x, up=0):
    return F(root3(x.numerator*scale**3//x.denominator)+up, scale)


def square(x, up=0):
    return F(isqrt(x.numerator*scale**2//x.denominator)+up, scale)


def exp_low(x):
    assert 0 <= x <= 7
    return sum(x**i / factorial(i) for i in range(25))


def lower(x):
    return F(int(x*scale), scale)


def upper(x):
    return lower(x)+F(1, scale)


def shape_bound():
    # G is increasing. Lower sum with exact, downward-rounded cube roots.
    n = 100000
    roots = [root3(i*scale**3//n) for i in range(n+1)]
    total = 0
    for i in range(n):
        y = max(0, i*scale//n + (roots[i]+scale-roots[n-i]-1)//8)
        total += root3(y*y*scale)
    assert F(total, scale*n) > F('.70236')
    # Jensen's estimates on the shift derivative and fourth moment.
    assert F(8, 27) > F('.77')**3 * F('.6252')
    assert F('.625')**4 > F('.53')**3


shape_bound()
A0 = square(1+e*e)
A1 = square(1+e*e, 1)
g0, g1 = 3*A0/e-e/A0, 3*A1/e-e/A1
si1 = (A1-square(1+e*e-8/e**2))/(2*e)
si0 = (A0-square(1+e*e-8/e**2, 1))/(2*e)


@lru_cache(maxsize=None)
def state(t):
    r, s = g0*(t-F('.05')), g1*(t-F('.05'))
    assert 0 < r < s < 2
    sl = lower(g0/(8+(g1/si0-8)*(exp_low(s)+2*s**25/factorial(25))))
    sh = upper(g1/(8+(g0/si1-8)*exp_low(r)))
    assert F('.109') < sl < sh < F('.193') and g1 < F('2.56')
    scale2 = (F('1.01')/800)**2*ref**5
    fl = square(scale2*(g0-8*sh)**2/sh**3)
    fh = square(scale2*(g1-8*sl)**2/sl**3, 1)
    assert F('.00005') < fl < fh < F('.0002')
    return sl, sh, fl, fh


assert g0 > 8*si1 and g1 < F('2.56')
assert 16*state(F('.10'))[1]-g0 < 1
assert 16*state(end)[0]-g1 > -1
assert g1*g1/32 < F('.205')
delay = F('.00001')
assert start-delay == F('.10')
assert F('1.000011')*(1-delay) > 1
assert F(2,3)/(1-F('.004')) < F('.67')
assert 1-F('.67')*F('3.84')*delay > F('.999973')
assert (1-delay)*F('.999973') > F('.99996')
assert 3*g1/2 < F('3.84') and 3*g0/2-4*si1 > 0
# Full cone allowance at delayed density, even without any storage tax.
rho = 1 + F('.205')*delay/F('.109')
assert rho**2 * square(rho,1) < F('1.00005')
assert 2*e*g1 < 8*A0
assert exp_low(2*w/tau) > 500
# One-pass full-cone and per-direction thermal ceilings.
for k, cap in [(1,2),(2,3),(3,F('6.5')),(4,F('25.125'))]:
    total = factorial(k)*sum(F(1,i**(k+1)) for i in range(1,10))
    assert total + F(factorial(k),k*9**k) < cap
I4 = F('24.88')
assert total > I4
R = 70000
assert (e*10**6)**3 * edge * F('.00005') > R**3
extra = (F(39,R) + F(36,R**2) + F(16,R**3))/I4
assert (edge+offset/F('.00005'))*F('1.01')*(1+extra) < F('1.264')
h = F('.000075')
assert (h*e*10**6)**3 * beta*F('.00005') > 1
assert exp_low(F('3.92')) > 50
assert F('3.92')**3 * F('.08') < 5
assert (10*h+h*h*(3+4*h))/I4 < mult-1
assert F('.998')*(L*(1-delay)-F('1.264')*F('1.00005'))*(1-F('2.56')*w)/2 > F('1.4')
assert ((edge+F('.0002'))*F('.0002'))**2 < F('.004')**3
assert 1/(1+square(F('.996')))**2 < F('.251')


def upper_D(x, r):
    s = cube(x, 1)**2
    return s + F('.251')*r*s*s


def verify(delta):
    # Allowed delay interval [0,delta] includes any fixed normalized kernel.
    jl = 1 - delta
    jh = F('1.000011') if delta else F(1)
    dilute = F('.999973') if delta else F(1)
    tax = F('.99996') if delta else F(1)
    margin = F('3e-9') if delta else F('5e-9')
    print("Maximum averaging delay", float(delta))

    def cell(l, t, apply_heat=True):
        # Dimensionless moment bounds in units r/2 where r=f^(2/3).
        _, sh, fl, _ = state(l)
        sl, _, _, fh = state(t)
        r0, r1 = cube(fl)**2, cube(fh, 1)**2
        z0, z1 = offset/fh, offset/fl
        assert 0 < z0 <= z1 < F('.0002')
        dm = F('.70236') + F('.77')*z0 + F('.53')*r0/4
        cut_hi = upper_D(beta+z1, r1)
        cut_lo = cube(beta+z0)**2
        assert dilute*dm > cut_hi
        need = jl*(dilute*dm - cut_hi)
        peak = upper_D(edge+z1,r1) - cut_lo
        j0, j1 = sl*(g0-8*sh), sh*(g1-8*sl)
        chi = e*(g0-8*sh)/(6*(A1-2*e*sh))
        U = 1 + F('.205')*delta/sl
        assert U**2*square(U,1)<F('1.00005')
        if apply_heat:
            U -= tax*chi*dm*r0/2+F(2,3)*F('1.4')*tau*(g0-8*sh)
        assert sl*U > ref
        def integral(k):
            a = cube(edge+z1,1)**(k+3)
            b = cube(beta+z1)**(k+3)
            return 3*(a-b)/(k+3)
        area = integral(2)+F('.251')*r1*integral(4)-(edge-beta)*cut_lo
        cap = F('1.01')*mult*U**2*square(U,1)*area
        return tuple(map(lower,(j0*r0/2, need)))+tuple(map(upper,(j1*r1/2,cap,peak)))


    # Weighted pressure inventory at the start, in absolute energy per area.
    _, _, jhi, _, peak = cell(start,start)
    initial = F('.0002435')*jh*jhi*peak
    assert initial < F('3.68e-8')
    # Force-weighted storage still required at the start of the final window.
    lo, need, hi, cap, peak = cell(last,end,False)
    cost = need/slow-(1/slow-1/fast)*jh*peak/2
    assert cost > 0
    remaining = F('.998')*tau/2 * (lo*cost-hi*cap)
    assert remaining > F('3.72e-8')
    # Integrate over whole cells, separating the sign of the excess.
    total = 0
    n = 80
    step = (last-start)/n
    for i in range(n):
        lo, need, hi, cap, _ = cell(start+i*step,start+(i+1)*step)
        diff = F('.8')*cap - need
        total += step*diff*(hi if diff >= 0 else lo)/F('1.6')
    print("Initial weighted energy below", float(initial))
    print("Final window requires more than", float(remaining))
    print("Change in weighted energy below", float(total))
    print("Incompatibility gap above", float(remaining-initial-total))
    assert total < -margin
    assert remaining-initial-total > margin


verify(F(0))
verify(delay)
