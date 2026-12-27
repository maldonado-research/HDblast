"""Enclose the launch threshold and verify the clipped feed's local budgets.

Python 3.12, standard library, with assertions enabled. All checks use integers
and fractions. Decimal output is for readability only. See pressure.md.
"""
from fractions import Fraction as Q
from math import factorial, isqrt

M = 10**24
e, reference, offset = Q('1.8'), Q('.10278215'), Q('1e-8')
reserve = Q('5e-6')
L = Q('2.56')
Jmin, Jmax = Q('.13'), Q('.205')
tau = Q('.0001624')
admit = Q('.000162313989')
exclude = Q('.000162313991')


def floor_root(n):
    """Integer cube root by Newton iteration from above."""
    if n == 0:
        return 0
    y = 1 << ((n.bit_length()+2)//3)
    while True:
        z = (2*y+n//(y*y))//3
        if z >= y:
            assert y**3 <= n < (y+1)**3
            return y
        y = z


def sqrt_bounds(x):
    n = isqrt(x.numerator*M*M//x.denominator)
    return Q(n, M), Q(n+1, M)


def exp_bounds(x):
    assert 0 <= x < 2
    lower = sum(x**k/factorial(k) for k in range(25))
    return lower, lower+2*x**25/factorial(25)


a0, a1 = sqrt_bounds(1+e*e)
b0, b1 = sqrt_bounds(1+e*e-8/e**2)
g0, g1 = 3*a0/e-e/a0, 3*a1/e-e/a1
s0, s1 = (a0-b1)/(2*e), (a1-b0)/(2*e)


def state(age):
    """Effective age. Bound Sigma, b, K, J0 and f, in that order."""
    x = Q(age)
    sl = g0/(8+(g1/s0-8)*exp_bounds(g1*x)[1])
    sh = g1/(8+(g0/s1-8)*exp_bounds(g0*x)[0])
    assert 0 < sl < sh and 8*sh < g0
    bl, bh = a0-2*e*sh, a1-2*e*sl
    kl, kh = e/(6*bh), e/(6*bl)
    jl, jh = sl*(g0-8*sh), sh*(g1-8*sl)
    v = (Q('1.01')/800)**2*reference**5
    fl = sqrt_bounds(v*(g0-8*sh)**2/sh**3)[0]
    fh = sqrt_bounds(v*(g1-8*sl)**2/sl**3)[1]
    return (sl, sh), (bl, bh), (kl, kh), (jl, jh), (fl, fh)


def angle_integral(fl, fh):
    """Jensen and chord bounds for integral D(offset+f G). Units of 1/M."""
    n = 16384
    R = 2*n**3
    grid = [i**3 for i in range(n)]
    grid += [n**3] + [R-j for j in reversed(grid)]
    of = int(offset*M)
    assert Q(of, M) == offset
    f0, f1 = int(M*fl), int(M*fh)+1

    def shape(j):
        x = floor_root(j*M**3//R)
        y = floor_root((R-j)*M**3//R)
        # 8*G = 8*u + 1 + x - y with roots rescaled by M.
        lo = (8*j*M+R*(M+x-y-1))//(8*R)
        hi = (8*j*M+R*(M+x-y+1))//(8*R)+1
        # The first omitted amount in this weighted root sum is at most R.
        return max(0, lo), hi, j*x + (R-j)*y

    def deficit(z, upper):
        q = of + z*(f1 if upper else f0)//M + int(upper)
        r = floor_root(M*q*q) + int(upper)
        assert 0 < 2*r < M
        return M-isqrt(M*(M-r))-int(not upper)

    lo = hi = 0
    ga, ha, ra = shape(0)
    da = deficit(ga, False)
    for a, b in zip(grid[:-1], grid[1:], strict=True):
        gb, hb, rb = shape(b)
        db = deficit(gb, False)
        width = b-a
        # Bound the exact cell mean of G by integrating the cube roots.
        fixed = (16*(a+b)+4*R)*M*width
        den = 32*R*width
        lower = (fixed+3*R*(rb-ra-R))//den
        upper = (fixed+3*R*(rb-ra+R))//den + 1
        # The interpolation weight increases with mean G and decreases
        # with both endpoints. Saturate its lower bound at zero.
        assert ga <= gb and ha < hb and da <= db and lower <= hb
        cell = da+(db-da)*max(0, lower-ha)//(hb-ha)
        lo += width*cell
        hi += width*deficit(upper, True)
        ga, ha, ra, da = gb, hb, rb, db
    return Q(lo, R*M), Q(hi, R*M)


def launch():
    (sl, sh), (bl, bh), (kl, kh), (jl, jh), (fl, fh) = state('.05')
    assert sh < Q('.193') and sl > Q('.192')
    assert 0 < 16*sl-g1 < 16*s1-g0 < Q('.70')
    assert kl > Q('.219')+reserve/Jmin
    assert (offset+5*fh/4)**2 < (Q('.000803')*(2-Q('.000803')))**3
    assert 2*(kh*Q('.000803')-reserve/jh) < Q('.000302')
    assert 1-Q('.000604')*(L+3*Q('3.84')) > 0
    dl, dh = angle_integral(fl, fh)
    print('Launch cosine deficit', float(dl), float(dh))
    hl = kl*dl-reserve/jl
    hh = kh*dh-reserve/jh
    print('Twice H at full power', float(2*hl), float(2*hh))
    return dl, dh, hl, hh


def threshold(dl, dh, hl, hh):
    """Check the minimum near turn-on and the full-power monotone lower bound."""
    (_, sh), (bl, _), (_, kh), (jl, _), (fl, _) = state('.04999')
    (sl, _), (_, bh), (kl, _), (_, jh), _ = state('.05')
    assert 0 < jl < jh and 0 < bl < bh and 0 < kl < kh and 0 < sl < sh
    kloc = 3*g0/2-4*sh
    kmax = 3*g1/2-4*sl
    assert fl > Q('.037')**3 and offset/fl < Q('.000195')
    assert kloc > Q('3.06')
    # After turn-on use d >= 0.3 f^(2/3) and f increasing.
    assert 3*offset/(2*(1-Q('.0071'))) < Q('.001')*Q('.3')*fl
    assert Q('3.06')/3*(2-Q('.001'))-2*e*Jmax/b0 > Q('1.4')
    assert Q('1.4')*kl*dl > L*reserve/Jmin
    # Turn-on upper derivative regardless of the offset.
    ramp = Q('.000803')
    mu = (2+ramp/(1-ramp))*kmax/3
    assert mu < Q('2.05')
    assert e/(6*b0)*mu*ramp + Q('.70')*reserve/Jmin < Q('.0005')
    assert Q('.219')*(5*Q('3.14'))**2*Q('.00001') > Q('.0005')
    # During the last 10^-5 of effective launch time, both Sigma and
    # J0 are bounded by their endpoint enclosures since Z is positive.
    lower_d = dl*(1-mu*Q('.00001'))
    err = 3*offset/(2*Q('.037')*(1-ramp))
    assert kloc/3*(2*lower_d-err)-2*e*jh*dh/bl > 0
    slope_lo = kl*(kloc/3*(2*lower_d-err)-2*e*jh*dh/bl)+reserve*(16*sl-g1)/jh
    slope_hi = kh*(mu*dh-2*e*jl*lower_d/bh)+reserve*(16*sh-g0)/jl
    print('Slopes near launch', float(slope_lo), float(slope_hi))
    assert kl-reserve/jl > Q('.2196') and kh-reserve/jh < Q('.2198')
    assert Q('.0001762') < slope_lo < slope_hi < Q('.0001766')
    # A lower bound over all y, and an upper bound at y=0.000001626.
    low = 2*hl-Q('.0001766')**2/(2*Q('.2196')*(5*Q('3.14159'))**2)
    y = Q('.000001626')
    x = 5*Q('3.14160')*y
    small = Q('.999999')
    assert 1-x*x > small
    high = 2*(hh-Q('.0001762')*small*y+Q('.2198')*(x/small)**2)
    print('Enclosed threshold', float(low), float(high))
    assert admit < low < high < exclude
    assert Q('.9')*Q('.192')*(g0-8*s1) > Jmin
    assert Jmin*(low-Q('.00016'))/2 > Q('1.5e-7')
    assert Jmin*(Q('.1')*kl-tau/2)-reserve > Q('1.5e-7')
    print('Launch reserve margin at 0.00016 exceeds 1.5e-7.')


def clipping():
    """No dependence on the tighter speed calculation in capacity.py."""
    fmin = Q('.000199')
    assert state('.47')[4][0] > fmin
    assert 3*Q('.132')*Q('.09') < 180*fmin
    assert Q('.09')**2 > Q('.008')
    for T, c in ((tau, Q('.25')), (2*tau, Q('.36'))):
        k = (1/T-L-3*Q('3.84'))/180
        assert k > 0
        # For x >= 0.4, even 1-k*x^3 < 0.
        assert k*Q('.4')**3 > 1
        n = 10000
        for i in range(4000):
            l, h = Q(i, n), Q(i+1, n)
            assert h*h/(h*h+Q(1,24))-k*l**3 < c
    speed = Q('.132')
    memory = 5*speed/4/(1-2*tau*L)
    shift = tau*(Q('.25')+2*Q('.36'))*memory/2
    print('Bound on absolute mean cosine error', float(shift))
    assert shift < Q('.0000131')
    deviation = Q('.0000131')
    assert fmin**2 > Q('.0034')**3
    spare = Jmin*(e/(6*a1)*(Q('.3')*Q('.0034')-deviation)-tau/2)-reserve
    print('Guaranteed margin after steering starts', float(spare))
    assert spare > Q('.000003')
    return memory


def rates(memory):
    assert Q('2.55') < g0 and g1 < L and b0 > Q('1.33')
    assert 0 < 8*s1 < g0 and s1 < Q('.203')
    assert 2*e*g1 < 8*a0 and 3*g0/2-4*s1 > 0
    assert g1*g1/32 < Jmax
    for s in (Q('.064'), Q('.203')):
        assert s*(g0-8*s) > Jmin
    (sl, _), _, _, _, (_, f) = state('.75')
    assert sl > Q('.064') and f < Q('.000532')
    assert e*(g1-8*sl)/(6*(a0-2*e*sl)) < Q('.336')
    assert e*(g1-8*Q('.192'))/(6*b0) < Q('.24')
    assert 1-Q('.24')-tau*L > Q('.75')
    delta = Q('.004')
    pi = Q(22,7)
    speed = Q('.132')
    assert delta**2*27*pi**2/(16*Q('.124')**2) < speed**2
    assert (delta*(2-delta))**3 < Q('.000714')**2
    for length, lim in ((Q(5,4),Q('.0071')), (Q(5,8),Q('.00518'))):
        assert (offset+Q('.000714')+length*f)**2 < (lim*(2-lim))**3
    edge = Q('.0071')
    dmax = Q('.0052')
    assert Q('.00518')+Q('.0000131') < dmax
    assert (5*f/8)**2 < Q('.0048')**3
    width = Q('.0063')
    assert Q('3.84')*Q('.0048')/(3*(1-edge)) < width
    assert 3*L/2 == Q('3.84')
    # During ramp, retain the sign of w' in the converter upper bound.
    k = e/(6*b0)
    assert Jmax*(1+2*k*(Q('.70')+2*e*Jmax/b0+5*pi+width)) < 2
    assert 30*(1-edge)/2 > Q('.70')+width
    assert k*(Q('.70')*edge+width) < Q('.003')
    assert k*((L+2*e*Jmax/b0)*edge+width) < Q('.007')
    assert Jmax*(1+2*Q('.007')) < Q('.21')
    # After s=.52, Z is negative and J0 decreases.
    (_, sh), (bl, _), _, (_, jh), _ = state('.47')
    assert bl > Q('1.66') and 16*sh-g0 < 0 and jh < Q('.184')
    assert 16*sl-g1 > -Q('1.536')
    assert 2*e*jh/bl < Q('.4')
    steer = speed+width+(Q('.25')+Q('.36'))*memory/2
    assert steer < Q('.1887')
    positive = e/(6*bl)*steer
    absolute = e/(6*bl)*(steer+Q('1.936')*dmax)
    print('Post-steering upper and absolute bounds on Vstar derivative / J',
          float(positive), float(absolute))
    assert positive < Q('.0341') and absolute < Q('.036')
    assert jh*(1+2*absolute) < Q('.198')
    assert Q('.4')*delta**2/2 <= reserve
    assert Q('.4')*delta*speed/Jmin < Q('.00254')
    assert Q('.0341')+L*tau/2+Q('.00254') < Q('.037')*(1-3*L*tau/2)
    print('Required entropy excess below 0.037, pressure rates checked.')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    threshold(*launch())
    rates(clipping())
