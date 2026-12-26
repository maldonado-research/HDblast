"""Test signed feed and obligatory angular errors for a leaky store.

Run with Python 3.12 and assertions enabled. No external data or packages.
"""
from math import cbrt, cos, exp, fsum, pi, sin, sqrt

E = 1.8
A = sqrt(1+E**2)
g = 3*A/E-E/A
sigma0 = (A-sqrt(A*A-8/E**2))/(2*E)
times = (.0001,.00016,.00125,.0025,.005,.01,.02,.04)
taps = {
    'fixed': (),
    'A': ((.25,0.),(.75,.12)),
    'B': ((.75,.06),(.25,.18)),
    'short_A': ((.25,0.),(.75,.0474)),
    'short_B': ((.75,.0237),(.25,.0711)),
}


def gate(t,lag):
    """Value and derivative of the relaxed unit command."""
    out = 0.
    for begin,end,sign in ((.52,.60,-1),(.60,.635,0),(.635,.697,1)):
        if t<=begin:
            return out,0.
        length = end-begin
        elapsed = min(t,end)-begin
        w = pi/length
        x = w*elapsed
        m = (3+4*sign*cos(x)+cos(2*x))/8 if sign else 1.
        if lag:
            decay = exp(-elapsed/lag)
            def response(k):
                u = k*w*lag
                return (cos(k*x)+u*sin(k*x)-decay)/(1+u*u)
            out = out*decay + ((3*(1-decay)+4*sign*response(1)+response(2))/8
                                if sign else 1-decay)
            rate = (m-out)/lag
        else:
            out = m
            rate = -w*(4*sign*sin(x)+2*sin(2*x))/8 if sign else 0.
        if t<=end:
            assert -1e-13<out<1+1e-13
            return max(0.,out),rate
    if not lag:
        return 0.,0.
    tail = out*exp(-((t-.697)/lag))
    return tail,-tail/lag


def source(mode,s):
    assert .1<=s<=.8000001
    a = rate = 0.
    for weight,delay in taps[mode]:
        h,dh = gate(s-delay,0. if mode.startswith('short') else .005)
        a += .004*weight*h
        rate += .004*weight*dh
    sigma = g/(8+(g/sigma0-8)*exp(g*(s-.05)))
    J = sigma*(g-8*sigma)
    width = 1.01*J/(800*(sigma/.10278215)**2.5)
    shift = sqrt(a*(2-a))
    lower = 1e-8+shift**3
    r = 3*(1-a)*shift*rate/width
    return J,width,lower,16*sigma-g,1.5*g-4*sigma,r


def factors(x):
    """Return G(x^3), x^2 G'(x^3), -x^5 G''(x^3) on the lower half."""
    u = x**3
    y = cbrt(1-u)
    return (u+(x+u/(1+y+y*y))/8, x*x+(1+(x/y)**2)/24, (1-(x/y)**5)/36)


def deficit(src,T):
    """Return the forced removal fraction and length in quantile space."""
    _,_,_,j,p,r = src
    r = max(r,-r-1.25*p)
    if r<=0:
        return 0.,0.
    C = 1+T*j
    H = C-T*p
    assert H>2*T*p>0
    lo,hi = 0.,cbrt(.5)
    for _ in range(48):
        x = (lo+hi)/2
        y,d,b = factors(x)
        if H*x*d*d < T*b*(r+p*y):
            lo = x
        else:
            hi = x
    x = lo
    y,d,b = factors(x)
    return max(0.,T*(r+p*y)*x*x/d-C*x**3),x**3


def cdf(y):
    if y<=0:
        return 0.
    if y>=1.25:
        return 1.
    if y>.625:
        return 1-cdf(1.25-y)
    lo,hi = 0.,cbrt(.5)
    for _ in range(48):
        x = (lo+hi)/2
        if factors(x)[0]<y:
            lo = x
        else:
            hi = x
    return lo**3


def pair(mode,s,T):
    """Two ages separated by 3T. Use symmetry for the upper cap."""
    t = s-3*T
    J,f,l,*_ = source(mode,t)
    K,d,z,*_ = source(mode,s)
    p = cdf((z-l)/f)+cdf((l-z+1.25*(f-d))/f)
    assert 0<=p<=1
    return exp(-3)*J*p/(K+exp(-3)*J)


def independent(mode,s,T):
    """Integrate the negative part directly in u with Simpson quadrature."""
    J,f,l,j,p,r = source(mode,s)
    inward = r>0
    n = 4096
    def part(x):
        if not x:
            return 0.
        y,d,b = factors(x)
        return max(0.,3*x*(T*b*(r+p*y)/(d*d)-(1+T*(j-p))*x))
    expected,u = deficit(source(mode,s),T)
    assert expected>1e-14
    if r<0:
        r = -r-1.25*p
    h = cbrt(u)/n
    actual = h/3*fsum((1 if k in (0,n) else 4 if k%2 else 2)*part(k*h)
                       for k in range(n+1))
    assert abs(actual/expected-1)<1e-10
    # Independently difference the feed CDF holding the physical cutoff fixed.
    G = u+(cbrt(u)+1-cbrt(1-u))/8
    q = l+f*(G if inward else 1.25-G)
    def cap(t):
        K,d,z,*_ = source(mode,t)
        return K*cdf((q-z)/d if inward else (z+1.25*d-q)/d)
    h = min(1e-5,T/250)
    derivative = (8*(cap(s+h)-cap(s-h))-cap(s+2*h)+cap(s-2*h))/(12*h)
    check = -(cap(s)+T*derivative)/J
    assert abs(check/expected-1)<1e-6,(mode,s,T,expected,check)


def scan(mode,n):
    """Simpson integral and peak samples from age .52 to .80 inclusive."""
    states = [source(mode,.52+i*.28/n) for i in range(n+1)]
    weights = [a[0]*(1 if i in (0,n) else 4 if i%2 else 2)
               for i,a in enumerate(states)]
    norm = fsum(weights)
    assert abs((norm*.28/(3*n))-
               (g/(8+(g/sigma0-8)*exp(.47*g))-g/(8+(g/sigma0-8)*exp(.75*g))))<1e-13
    for T in times:
        rows = [deficit(a,T)[0] for a in states]
        total = fsum(x*y for x,y in zip(weights,rows,strict=True))/norm
        peak = max(rows)
        s = .52+rows.index(peak)*.28/n
        yield T,total,peak,s


def main():
    if not __debug__:
        raise SystemExit('Enable Python assertions.')
    # Test both directions of the moving edge and the two tap spacings.
    for mode,s in [('A',.69),('B',.656),('B',.724),('short_A',.72),('short_B',.611)]:
        for T in (.0001,.00016,.005,.04):
            independent(mode,s,T)
    worst = 0.
    print('mode,T,integrated_removal,sampled_peak,peak_age,pair_end,pair_bound')
    for mode in taps:
        for old,new in zip(scan(mode,2240),scan(mode,4480),strict=True):
            T,total,peak,s = new
            if mode=='fixed':
                assert total==peak==0
                continue
            worst = max(worst,abs(old[1]/total-1))
            bound,t = max((pair(mode,.52+i*.001,T),.52+i*.001) for i in range(281))
            assert 0<bound<1 and 0<total<peak
            print(f'{mode},{T},{total:.10g},{peak:.10g},{s:.6f},{t:.3f},{bound:.10g}')
    print('Maximum relative change in integrated removal',worst)
    assert worst<2e-6
    for T,removal,variation in ((.0001,136,45),(.00016,431,144)):
        value = deficit(source("B",.6425),T)[0]*1e6
        assert removal < value < removal+2
        assert variation < pair("B",.643,T)*1e6 < variation+2
    # The soft-edge asymptotic applies for fixed positive edge speed as T tends to zero.
    state = source("B",.6425)
    T = 1e-9
    assert abs(deficit(state,T)[0]/(2048*(T*state[-1])**3)-1)<1e-6


if __name__=='__main__':
    main()
