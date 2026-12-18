"""Common launch slice, arrival bracket, radiation intervals and radial bounds.

Run python3 -I -B bounds.py with the adjacent static-emitter study present.
No third-party modules. Numerical integration uses only interval arithmetic.
"""
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise RuntimeError('Assertions must be enabled')
path = Path(__file__).resolve().parents[1]/'HDBLAST_STATIC_EMITTER_20261218'/'certificate.py'
assert sha256(path.read_bytes()).hexdigest() == 'fe66504a8a30e5a71695362054e53eeecddc33991c490fd179a79a68e587039c'
base = run_path(str(path))
I, Jet, num, jets, scale = (base[k] for k in ('I','Jet','num','jets','SCALE'))
zero, one, two, half, e, B = num(0), num(1), num(2), num(1,2), num(9,5), num(9,8)


def point(s):
    q = Q(s)
    return num(q.numerator,q.denominator)


def between(a,b):
    return I(point(a).lo,point(b).hi)


def series(x, kind, n):
    """Degree n Taylor coefficients, exact input or interval of base points."""
    unit, eight, tension = [Jet([v]+[zero]*n) for v in (one,num(8),B)]
    y = Jet([x,one]+[zero]*(n-1))
    yy = y*y
    if kind=='gap':
        return (yy/(yy+yy*yy-eight)).a
    H = (tension*tension-unit-yy+eight*yy*yy).root()
    return (unit/(H*(H+tension))).a


def integrate(left, right, kind, panels=48, order=10):
    """Integrate n-1 Taylor terms plus a degree n interval remainder per panel."""
    h = (right-left)/num(panels)
    assert h.lo>0
    out = zero
    for j in range(panels):
        x = left+num(j)*h
        box = I(x.lo,x.hi+h.hi)
        rem = series(box,kind,order)[-1]
        coefficients = series(x,kind,order-1)
        t = rem/num(order+1)
        for k in range(order-1,-1,-1):
            t = coefficients[k]/num(k+1)+h*t
        out = out+h*t
    return out


def travel():
    delay = integrate(e,two,'gap')
    lo, hi = point('2.46674813014828680'),point('2.46674813014828682')
    assert integrate(one/lo,half,'free').hi<delay.lo
    assert integrate(one/hi,half,'free').lo>delay.hi
    free = integrate(num(1,6),half,'free',96,12)
    assert integrate(point('1.57202045'),two,'gap',256,12).lo>free.hi
    assert integrate(point('1.57202046'),two,'gap',256,12).hi<free.lo
    def margin(r):
        a = (one+r*r).root()
        return num(4)*(one+r*r-num(8)/(r*r)).root()-two*a+one/a
    assert margin(point('1.63577309')).hi<0<margin(point('1.63577310')).lo
    # Every static radius admitting positive power can switch on in time for a=4.
    assert integrate(point('1.63577309'),two,'gap',96).hi < integrate(num(1,4),half,'free').lo
    assert delay.inside(Q('.08556416312025'),Q('.08556416312026'))
    return delay,I(lo.lo,hi.hi)


def active(arrival,steps=128,order=9):
    """Apply the earlier Taylor equations over the shortened post-arrival leg."""
    z0 = one/arrival
    h = (z0-num(1,6))/num(steps)
    state = [num(8),zero,zero,zero,zero,zero]
    for i in range(steps):
        z = z0-num(i)*h
        local = jets(z,state,order-1)
        tube = [q+I(-r*h.hi,r*h.hi) for q,r in zip(state,(19,6,2,3,40,40),strict=True)]
        top = jets(I(z.lo-h.hi,z.hi),tube,order)
        for j,(a,b) in enumerate(zip(local,top,strict=True)):
            y = b.a[order]
            for coefficient in reversed(a.a):
                y = coefficient+h*y
            state[j] = y
    mu,Y,u,eta,b,v = state
    return mu,Y,u,eta,(Y-b)/two


def confinement():
    """Control the nonlinear emitter up to the last ray, even with antidamping."""
    g = (num(3)+two*e*e)/(e*(one+e*e).root())
    assert g.lo>point('2.55').hi
    def energy(r,v):
        return ((one+r*r+v*v).root()-g*r/two)/(r*r*r)
    lower, upper, vmax = point('1.75'),point('1.85'),point('.1')
    min_energy = energy(e,zero)
    for r in (lower,upper):
        assert (energy(r,zero)-min_energy).lo>point('.00011').hi
    assert (energy(e,point('.01'))-min_energy).hi<point('.00000417').lo
    amax = (one+upper*upper+vmax*vmax).root()
    assert amax.hi<point('2.11').lo
    assert (vmax*vmax/(two*amax*upper*upper*upper)).lo>point('.00011').hi
    sigma0 = ((one+e*e).root()-(one+e*e-num(8)/(e*e)).root())/(two*e)
    assert sigma0.hi < point('.203').lo
    assert Q('.203')*(Q('1.8')/Q('1.75'))**6 < Q('.241')
    assert Q('2.55')-8*Q('.241')-Q('.1')>0
    assert Q('2.21')*(1/Q('2.46')-Q(1,6))/(Q('1.582')*Q('.457'))<Q('.734')
    # exp(t) <= (1-t/n)^(-n)
    assert Q('.00000417')*(1-Q('4.22')*Q('.734')/128)**(-128)<Q('.00011')


if __name__=='__main__':
    base['verify_bounds']()
    delay,arrival = travel()
    print('Gap delay',delay.show())
    print('First receiver radius',arrival.show(17))
    confinement()
    print('Radial and velocity barriers verified')
    result = active(arrival)
    bounds = [('mass','4.97857710347','4.97857710349'),
              ('Y','.93104480265','.93104480266'),
              ('active u','.29484362155','.29484362157'),
              ('active eta','.47910105063','.47910105065'),
              ('visible Y','.26354219250','.26354219251')]
    for value,(label,lo,hi) in zip(result,bounds,strict=True):
        print(label,value.show())
        assert value.inside(Q(lo),Q(hi)),label
    before = between('1.2335324340157','1.2335324340158')
    vis_before = between('.4273753247661','.4273753247662')
    for label,ratio,lo,hi in (
            ('total',result[1]/before,'24.52','24.53'),
            ('visible',result[4]/vis_before,'38.33','38.34')):
        penalty = num(100)*(one-ratio)
        assert penalty.inside(Q(lo),Q(hi))
        print('Percent reduction in',label,penalty.show(8))
