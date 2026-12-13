"""Complete input histories, field travel time and a necessary condition at H=0."""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import runpy

if not __debug__:
    raise SystemExit('Keep assertions enabled.')

base = runpy.run_path(str(Path(__file__).with_name("model.py")))
E,H,T = F('.0132'), F('.03'), F('.0145')
u = F('.168')
p = F('.01272')
v0 = F('.0012')
gap = F('1e-17')


def potential(x):
    return p*x*x*(3-2*x)


def clock(x):
    # Lower Darboux sum on [0,x] for the time needed under the energy cap.
    assert 0 < x <= 1
    N = 8192
    dx = x/N
    scale = 10**15
    return dx*sum(isqrt((scale*scale*v0*v0)//(2*(E-potential(j*dx)))) for j in range(N))/scale


def extension():
    tiny = F('5e-53')
    a = F('.9995')
    trace = F('4e-5')
    start = F('.00004531')
    pressure = F('.01313')
    assert 1-H*T > a and F('4.699')*a > F('4.696')
    assert (F('.028')*base['K'])**2*base['eps']*E < (trace*a)**2
    assert (tiny+pressure+H*T*trace)/(1-6*H*T) < E
    assert 2*E < u*u
    assert 1/F('4.696')**2+2*H**2+4*base['shift']+2*gap+(1+E)*(6*E+trace) < F('.14')
    assert base['h1']+F('.14')*T+2*E < H
    assert start+F('.99999')*F('.0130065')-F('.009')*T > F('.0129')
    for name,case in base['data']['inputs'].items():
        knots = [(F(t),F(y)) for t,y in case['incident']]
        end = knots[-1][0]
        flux = base['integrals'](knots,end)[0]
        assert F('.00613') < end < F('.00614') and flux < pressure
        assert start+F('.99999')*flux-F('.009')*end > F('.013058')
        print(name,'final time, flux integral (rounded)',float(end),float(flux))
    loss = F('.00032')
    assert F('.002')*F('1.859e-5') < E*(F('.002')-loss)**2
    assert clock(F(1)) > T-loss
    assert clock(F('.65')) > F('.00614')-loss
    assert clock(F('.788')) > F('.00838')-loss
    print('Time to scalar values .65, .788, 1 before delay (lower, rounded)',
          *[float(clock(x)) for x in (F('.65'),F('.788'),F(1))])


def turning():
    # h=1/alpha; h in [1,10^4]. Maximize the two trace contributions.
    k = F('.000314')
    assert (F('.028')*base['K'])**2*base['eps'] < k*k
    err1 = F('.0000103')
    assert (err1/3)**3 > (k*(1+p)/4)**4
    err2 = F(27,256)*k**4*10**8
    assert err1 + err2 + 2*gap < F('.0000105')
    floor = F('.0452588')
    assert 1/F('4.7')**2-F('.0000105') > floor
    cost = lambda V: 4*V+2*V*V
    assert cost(F('.01125')) < floor
    assert cost(p)*F('.94')**2 < floor
    assert potential(F('.788')) < F('.01125') and potential(F('1.19')) < F('.01125')
    assert cost(p)-floor < F('.006')
    print('Verified necessary radius, potential, speed and flux restrictions at a turn.')


def recovery():
    # Squared radius comparison from the last H = -b to a candidate first turn.
    b, A, C = F('.013058'), F('.0452588'), 4*p+2*p*p
    k2 = 2*C
    assert b < H and base['xi']*H**2 < F('2.2e-48')
    assert C > A and C*F('.9401')**2 < A
    a = F('.98104')
    assert 0 < C-A/a**2 and (C-A/a**2)**2 < b*b*k2
    ratio2 = b*b*k2/(C-A)**2
    assert 0 < ratio2 < 1
    assert (C-A)**2 < F('.01858')**2*k2 and F('.01858') < H
    delay = b/(C-A)*sum(ratio2**j/(2*j+1) for j in range(16))
    assert delay > F('2.72817') > 440*F('.00614')
    upper = C*F('.98310')**2-A
    assert upper > 0 and upper**2 > (C-A)**2-k2*b*b
    print('Verified final approach time > 2.72817 and required radius ratio in (.9401, .98310).')


if __name__=='__main__':
    extension()
    turning()
    recovery()
