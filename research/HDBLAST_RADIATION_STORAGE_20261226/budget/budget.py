"""Check the inequalities of budget.md with rational arithmetic, Python 3.12."""
from fractions import Fraction as F
from math import factorial

e, ref = F('1.8'), F('.10278215')
a0, a1 = F('2.05912602'), F('2.05912603')
b0, b1 = F('1.33073821'), F('1.33073822')
g0, g1 = 3*a0/e-e/a0, 3*a1/e-e/a1
s0, s1 = (a0-b1)/(2*e), (a1-b0)/(2*e)
L, B, Jmax, Jmin = F('2.56'), F('1.33'), F('.205'), F('.13')
D, edge = F('.0061'), F('.0071')
reserve, t = F('.000005'), F('.000162')
tm = 2*t


def exp_bounds(x):
    assert 0 <= x < 2
    v = sum(x**k/factorial(k) for k in range(21))
    return v, v+2*x**21/factorial(21)


def state(age):
    """Effective age. Return density, lapse and f squared as interval pairs."""
    x = F(age)
    lo = g0/(8+(g1/s0-8)*exp_bounds(g1*x)[1])
    hi = g1/(8+(g0/s1-8)*exp_bounds(g0*x)[0])
    assert 0 < lo < hi and 8*hi < g0
    v = (F('1.01')/800)**2*ref**5
    return ((lo,hi), (a0-2*e*hi,a1-2*e*lo),
            (v*(g0-8*hi)**2/hi**3,v*(g1-8*lo)**2/lo**3))


def root(n):
    """Integer cube root by Newton steps from above."""
    if n == 0:
        return 0
    y = 1 << ((n.bit_length()+2)//3)
    while True:
        z = (2*y+n//(y*y))//3
        if z >= y:
            assert y**3 <= n < (y+1)**3
            return y
        y = z


def moments():
    # Left and right rectangle sums. Bound G and (G+offset)^(2/3)
    # on a fixed-point grid. All divisions except F() round down.
    n = 16384
    m = 10**14
    h = [root(i*m**3//n) for i in range(n+1)]
    lower = upper = 0
    for i in range(n+1):
        # G(u)=u+(u^(1/3)+1-(1-u)^(1/3))/8
        v = m+h[i]-h[n-i]
        lo = max(0,i*m//n+(v-1)//8)
        hi = i*m//n+1+(v+1)//8+1
        if i < n:
            lower += root(m*lo**2)
        if i:
            upper += root(m*(hi+195*m//10**6)**2)+1
    assert F(lower,n*m) > F('.70233')
    assert F(upper,n*m) < F('.70258')
    print('Angular moment lower and shifted upper sums',float(F(lower,n*m)),float(F(upper,n*m)))


def verify():
    assert a0*a0 < 1+e*e < a1*a1 and b0*b0 < 1+e*e-8/e**2 < b1*b1
    assert b0>B and F('2.55')<g0<g1<L and s1<F('.203')
    assert 2*e*g1 < 8*a0 and 3*g0/2-4*s1>0
    assert g1*g1/32<Jmax
    for sigma in (F('.064'),F('.203')):
        assert sigma*(g0-8*sigma)>Jmin
    (sl,sh),(bl,bh),(fl,fh) = state('.05')
    assert sl>F('.192') and sh<F('.193')
    assert state('.47')[1][0]>F('1.66')
    (end,_),_,(_,f2) = state('.75')
    f = F('.000532')
    assert end>F('.064') and f2<f*f
    assert e*(g1-8*sl)/(6*B)<F('.24')
    assert e*(g1-8*end)/(6*(a0-2*e*end))<F('.336')
    assert 0 < 16*sl-g1 < 16*s1-g0 < F('.70')
    assert max(16*s1-g0,g1)<L and F('.70')<30*(1-D)
    peak, offset = F('.005'), F('1e-8')
    assert (peak*(2-peak))**3 < F('.001')**2
    assert (offset+F('.001')+5*f/4)**2 < (edge*(2-edge))**3
    assert (offset+F('.001')+5*f/8)**2 < (D*(2-D))**3
    assert edge*(2-edge)<F(1,2)
    pi = F(22,7)
    assert peak**2*27*pi**2/(16*F('.124')**2)<F('.165')**2
    assert (5*f/8)**2<F('.0048')**3
    assert (3*L/2)*F('.0048')/(3*(1-edge))<F('.0063')
    assert F('.165')+F('.0063')<F('.172')
    moments()

    # At the end of launch, upper bounds using the extremal angle or the taper.
    kl, kh = e/(6*bh),e/(6*bl)
    jl,jh = sl*(g0-8*sh),sh*(g1-8*sl)
    assert offset**2<fl*F('.000195')**2
    fhi = F('.0000513797')
    assert fh < fhi**2
    dmax = F('.000803')
    assert (offset+5*fhi/4)**2 < (dmax*(2-dmax))**3
    assert 2*kh*dmax<F('.000353') and 2*(kh*dmax-reserve/jh)<F('.000302')
    for room,upper in ((0,F('.0002135')),(reserve,F('.0001624'))):
        assert (2*kh*F('.70258'))**3*fh < ((upper+2*room/jh)*(2-dmax))**3
    print('Excluded with reserve from 0.000302 using support or 0.0001624 using taper.')

    # Lower bound for K times the delayed cosine deficit.
    c = F('.000106539')
    assert (kl*F('.70233')*(1-L*tm)/2)**3*fl > c**3
    assert kl > F('.219') and kl*(1-D)*100>21
    # During turn-on, bound constant + quadratic - linear by its minimum.
    p = L*c+F('.70')*reserve/Jmin
    assert c-reserve/jl-p*p/(4*21)>t/2
    assert g0-8*s1/3-2*e*Jmax/B > F('1.4')
    assert F('1.4')*c > L*reserve/Jmin
    print('Positive residual store above reserve for tau <=',float(t))

    # Delayed derivative and local entropy requirement.
    ramp = F('.0063')/(1-L*tm)
    assert Jmax+2*e*Jmax/(6*B)*(F('.70')+2*e*Jmax/B+5*pi+ramp)<2
    assert 30*(1-D)/2 > F('.70')+ramp
    assert e/(6*B)*(F('.70')*D+ramp)<F('.003')
    for b,rate in ((B,F('.0063')),(F('1.66'),F('.172'))):
        assert e/(6*b)*(rate/(1-L*tm)+(L+2*e*Jmax/b)*D)<F('.036')
    assert Jmax*(1+2*F('.036'))<F('.220')
    assert F('.4')*peak*F('.165')/Jmin<F('.00254')
    assert F('.4')*peak**2/2<=reserve
    assert F('.036')+L*t/2+F('.00254') < F('.04')*(1-3*t*L/2)
    print('Pressure and local entropy thresholds verified.')

    # Demand relative to the full continuum at each angle.
    assert 1-F('.24')-t*L>F('.75')
    jac = F('1.1322')
    assert (12*(jac-1))**3 < 4
    r = F('1.01')*jac*F('.8802')
    assert r*(1-F('2.5')*(F('.336')*D+t*L))>1+tm*F('.70')
    quad = 1-r*F('2.5')*F('.24')
    const = r*(1-F('2.5')*(F('.24')*D+t*L))-1-tm*F('.70')
    assert quad>0 and 4*quad*const>(tm*10*pi)**2
    print('Each branch needs less than 0.4401 of full continuum power per dq.')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    verify()
