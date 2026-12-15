"""Directed integer bounds on the continuum moving-band example in spectrum.md."""
from bisect import bisect_left, bisect_right
from fractions import Fraction as F
from math import factorial

S = 10**24
C = F('.000663201231')
BETA = F('1.4773856488888')
G = F('5.1e-7')
K0, K1 = F('.999799979995'), F('.999799979997')
L0,L1 = (1-K1)/4, (1-K0)/4
R0,R1 = (1+K0)/4, (1+K1)/4


def down(x):
    return x.numerator//x.denominator


def up(x):
    return -down(-x)


def exp_range(x):
    partial = sum(x**j/factorial(j) for j in range(61))
    return partial, partial+x**61/factorial(61)/(1-x/62)


def integral_table():
    # At j/10000 bracket exp(-j/10000), rounding out at each product.
    step = 10**4
    unit = S//step
    assert step*unit == S
    elo, ehi = [S], [S]
    x = F(1,step)
    lo = down(S*(1-x+x*x/2-x**3/6))
    hi = up(S*(1-x+x*x/2))
    for _ in range(32*step):
        elo.append(elo[-1]*lo//S)
        ehi.append(-(-ehi[-1]*hi//S))

    # Endpoints in t for integrating exp(-t) d log(t). The mesh uses
    # t_next = t + floor(t/1000) in units of 1/S.
    t = S//10**14
    grid,lower,upper = [t],[0],[0]
    while t < 10**4*S:
        d = t//1000
        # For delta = d/t, delta - delta²/2 <= log(1+delta) <= delta.
        # Add one more term to the upper sum for a tighter bound.
        e0 = elo[-(-(t+d)//unit)] if t+d <= 32*S else 0
        e1 = ehi[min(t//unit,32*step)]
        lower.append(lower[-1]+e0*d*(2*t-d)//(2*t*t))
        upper.append(upper[-1]-(-e1*d*(6*t*t-3*d*t+2*d*d)//(6*t*t*t)))
        t += d
        grid.append(t)
    return grid,lower,upper


def kernel():
    assert K0**2 < F('.9996') < K1**2
    # At small z, bound the exponential by 1-z/L and 1.
    assert exp_range(F('9.2100'))[1] < R0/L1
    assert exp_range(F('9.2104'))[0] > R1/L0
    zero_low = down(S*F('9.2100')*(1-F('1e-11')/L0)/(K1/2))
    zero_high = up(S*F('9.2104')/(K0/2))
    grid, lower, upper = integral_table()
    a,b,c,d = [int(S*x) for x in (L0,L1,R0,R1)]
    assert all(F(i,S)==v for i,v in zip((a,b,c,d),(L0,L1,R0,R1)))
    wh,wl = d-a,c-b

    def low(z):
        if z <= S//10**11:
            return zero_low
        i = bisect_left(grid,-(-z*S//c))
        j = bisect_right(grid,z*S//b)-1
        assert 0 <= i < j < len(grid)
        return (lower[j]-lower[i])*S//wh

    def high(z):
        if z <= S//10**11:
            return zero_high
        i = bisect_right(grid,z*S//d)-1
        j = bisect_left(grid,-(-z*S//a))
        assert 0 <= i < j < len(grid)
        return -(-(upper[j]-upper[i])*S//wl)

    return low,high


def bound(cells,low,high,save=None):
    h = 100*cells                   # reciprocal step
    n650 = n700 = 0
    f650 = up(S*exp_range(F(650,h))[1])
    f700 = down(S*exp_range(F(700,h))[0])
    dl,dh = [0],[0]                 # integrated optical depths
    weights, expterms = [],[]
    il = ih = rem_lo = rem_hi = energy_lo = energy_hi = 0
    for i in range(cells):
        u,v = F(i,h),F(i+1,h)
        w = 4*C*(v*v-u*u)
        kl = down(S*160*BETA*(1+u/2)/(F('3.141593')*G*20))
        kh = up(S*160*BETA/(F('3.141592')*G*20*(1-v/2)))
        # Past cells, upper slope. No same-cell attenuation is needed.
        past = 0
        for j,(_,wu) in enumerate(weights):
            z = (dl[i]-dl[j+1])*expterms[j][0]//S
            past += wu*high(z)
        current = up(S*w/(1+2*u))
        slope_hi = -(-(past+current*high(0))*kh//(S*S))
        dh.append(dh[-1]-(-slope_hi//h))

        # Lower slope ignores births in the same cell. Upper optical
        # increment through the current cell is now available.
        past = 0
        for j,(wl,_) in enumerate(weights):
            z = -(-(dh[i+1]-dh[j])*expterms[j][1]//S)
            past += wl*low(z)
        slope_lo = past*kl//(S*S)
        dl.append(dl[-1]+slope_lo//h)
        assert 0 <= slope_lo <= slope_hi
        weights.append((down(S*w*(1-2*v)),current))
        expterms.append((down(S*(1-v)),up(S/(1+u))))

        # Count and energy fluxes D'=(Z')²/K and B'=(I-D)Z'.
        ih += up(S*w/(1+u))
        entrants_lo = slope_lo**2//(kh*h)
        entrants_hi = -(-slope_hi**2//(kl*h))
        rem_hi += entrants_hi
        energy_hi += -(-(ih-rem_lo)*slope_hi//(S*h))
        energy_lo += max(0,il-rem_hi)*slope_lo//(S*h)
        rem_lo += entrants_lo
        il += down(S*w*(1-v))
        assert rem_lo <= rem_hi and rem_lo <= ih
        # Inject first entrants at the start for an upper bound, and at
        # the end for a lower bound, on exponential number growth.
        n650 = -(-f650*(n650+entrants_hi)//S)
        n700 = f700*n700//S+entrants_lo
        if save is not None:
            save(slope_lo,slope_hi,dl[-1],dh[-1],rem_lo,rem_hi,energy_lo,energy_hi,il,ih)
    out = tuple(F(v,S) for v in (energy_lo,energy_hi,rem_lo,rem_hi))
    print('cells, energy bounds, count bounds',cells,*(float(z) for z in out))
    if cells == 1024:
        assert F(n650,S) < F('3.805e-7') < F('4.018e-7') < F('3.883')*F('.004695')**3
        assert F(n700,S) > F('4.578e-7')
        assert F('4.578e-7')**4 > F('3.887')**4*F('.541')**12*out[1]**3
        print('650 upper, 700 lower',n650/S,n700/S)
    return out


def main():
    low, high = kernel()
    for n in (256,512,1024):
        b0,b1,d0,d1 = bound(n,low,high)
    assert F('5.714e-9') < b0 < b1 < F('5.914e-9')
    assert F('4.190e-8') < d0 < d1 < F('4.400e-8')
    assert F('.54')**4*b0 > F('.004695')**4
    assert (F('.541')*d1)**4 < F('.0363')**4*b0**3
    assert b0 < F('5.8122174e-9') < b1
    assert d0 < F('4.2909281e-8') < d1
    print('effective c lower, upper bound on cD/B',.54*float(b0)**.25,
          .541*float(d1)/float(b0)**.75)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    main()
