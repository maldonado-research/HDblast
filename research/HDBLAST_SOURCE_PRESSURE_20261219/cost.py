"""Pressure rates in emitter proper time. Python 3.12+, standard library."""
from fractions import Fraction as F
from math import ceil, exp, factorial, log, sqrt

if not __debug__:
    raise RuntimeError("Enable assertions")


def exp_bounds(t):
    # Positive series, geometric bound for the omitted tail.
    assert 0 <= t < 18
    lo = sum(t**i/factorial(i) for i in range(17))
    return lo, lo+t**17/factorial(17)/(1-t/18)


def source_bounds():
    e = F('1.8')
    a0,a1 = F('2.059126028197'), F('2.059126028198')
    b0,b1 = F('1.330738215251'), F('1.330738215252')
    assert a0**2 < 1+e**2 < a1**2 and b0**2 < 1+e**2-8/e**2 < b1**2
    g0,g1 = 3*a0/e-e/a0, 3*a1/e-e/a1
    s0,s1 = (a0-b1)/(2*e), (a1-b0)/(2*e)
    assert g0 > 8*s1 > 8*s0 > g1/2

    def sigma(t0,t1):
        return (g0/(8+(g1/s0-8)*exp_bounds(t1*g1)[1]),
                g1/(8+(g0/s1-8)*exp_bounds(t0*g0)[0]))

    # Event and limiting labels from the preceding timing enclosures.
    start,late = F('.5049094069'), F('.5049094071')
    end = F('.7891000303')
    low,high = sigma(start,late)
    assert F('.1027821517') < low < high < F('.1027821520') < g0/16
    assert sigma(end,end)[0] > F('.05958')
    assert low*(g0-8*high) > F('.17837454')
    assert high*(g1-8*low) < F('.178374542')
    assert F('.20443527') < g0**2/32 < g1**2/32 < F('.204435273')
    assert F('1.689') < a0-2*e*high < a1-2*e*low < F('1.69')
    assert e**2*(1+e*e-F('1.69')**2) > F('4.48')
    C = 2*a1-1/a1
    # h lies between zero and one, so p0 and D both increase with density.
    assert C < 4*F('1.689') and (2*a0*a0-1) > a1*a1
    assert a1*C < 4*F('1.689')**2
    return e,a0,a1,C,end-start


def visible():
    e,a0,a1,C,T = source_bounds()
    sig_min,sig_max = F('.1027821517'),F('.1027821520')
    def floor_hi(sig):
        return sig*(C/(a0-2*e*sig)-1)/3

    # Rigorous forward table. Round the density ceiling up at each step.
    N = 8192
    h = T/N
    scale = 10**14
    for P,goal in [(F('.178374542'),F('.764')), (F('.204435273'),F('.523')),
                   (F('.271'),F('.001'))]:
        S = sig_max
        bound = F(1)
        for j in range(1,N+1):
            plow = sig_min-P*j*h
            floor = floor_hi(S)
            # (p - floor)/(S - floor) decreases with floor when p <= S.
            assert floor < plow <= S
            bound = min(bound,(plow-floor)/(S-floor))
            loss = 3*(a0-2*e*S)*(plow-floor)/e
            S = F(ceil(scale*(S-loss*h)),scale)
        assert bound > goal
        print('At P <=', float(P),'the visible fraction exceeds',float(goal))

    # A first shutdown followed by full power, treating P as an upper limit.
    P,fmax = F('.407'),F('.178375')
    q = fmax/P
    r = q/(2+q)
    k = 2*(r+r**3/3)/q  # below log(1+q)/q
    for S in (F('.05958'),sig_max):
        floor = floor_hi(S)
        assert sig_min-floor+k*(S-floor) > P*T
    print('Visible off-then-full history requires a pressure rate above', float(P))


def ramp_bounds():
    e,a0,a1,C,T = source_bounds()
    B,delta = F('1.125'),F(17,64)
    # First-light and first-reply radii and background bounds from earlier work.
    assert F('.133')*F('7.47206707') < 1 < F('.134')*F('7.47206705')
    m = F('4.48')
    assert m+B*(8-m)/F('1.844') > F('6.62')
    assert delta-1/(4*F('6.62')) > F('.477')**2
    assert F('7.47206707') < F('2.46674')*exp_bounds(F('.477')*F('2.34'))[0]
    zlo,zhi = F('.133'),F('.134')
    H,HH = F('.497'),F('.516')
    assert delta-zhi**2 > H*H and 10*zhi*zhi < 1 and HH*HH > delta
    # b grows on the ramps by an integrated log increment at most "extra".
    flo,fhi = F('.165'),F('.179')
    b,big = F('1.689'),F('1.736')
    extra = e*fhi*zhi/(B+H)
    assert F('1.69')*exp_bounds(extra)[1] < big
    g0,g1 = 3*a0/e-e/a0,3*a1/e-e/a1
    sl,sh = (a0-big)/(2*e),(a1-b)/(2*e)
    assert 0 < sl < sh < g0/16
    assert sl*(g0-8*sl) > flo and sh*(g1-8*sh) < fhi
    assert F('.493') < ((2*a0*a0-1)/big**2-1)/3
    assert g1-16*sl+4*e*fhi/b < F('1.886') and 3*big/e < F('2.894')
    assert e*flo/(3*big) > F('.057') and e*fhi/(3*b) < F('.064')
    def lower(dt):
        return (B+H)/(big*zhi)*exp_bounds(H*dt)[0]
    def upper(dt):
        return (B+HH)/(b*zlo)*exp_bounds(HH*dt)[1]
    # End of the rise strictly dominates both halves of the fall.
    gap = F('3.671')-F('2.34')
    assert 2*F('.057')*lower(gap)-fhi > F('1.36')
    for j in (1,2):
        assert 2*F('.064')*upper(F(j,4))+fhi*(3-j)/2 < F('1.31')
    for left,right in [(F(0), F('.75')), (F('.75'),F(1))]:
        rhs = F('1.886')*right+F('2.894')*(2*right-(2*right-1)*F('.493'))
        assert H*lower(gap-(1-left)/2) > rhs
    print('Rising pressure rate increases and dominates the falling ramp')


e,B = 1.8,9/8
A = sqrt(1+e*e)
C,g = 2*A-1/A,3*A/e-e/A
sigma0 = (A-sqrt(A*A-8/e**2))/(2*e)
star = .50490940702548449
opening,c = 3.671418026706,.988496907515444


def source(q):
    sigma = g/(8+(g/sigma0-8)*exp(g*q))
    b = A-2*e*sigma
    f = sigma*(g-8*sigma)
    return sigma,b,f,e*f/(3*b),(A*C/b**2-1)/3


def rates(row,alpha):
    u,q,z,Y = row
    sigma,b,f,D,h = source(q)
    mu = e*e*(A*A-b*b)
    H = sqrt((B+Y*z**4)**2-1-z*z+mu*z**4)
    x = B+Y*z**4+H
    clock = b*z/x
    return clock,alpha*clock,-z*H,2*e**3*b*alpha*f*clock/x


def measure(row,alpha,slope):
    sigma,b,f,D,h = source(row[1])
    N = 1/rates(row,alpha)[0]
    drift = -alpha*f*(h+(1-h)*alpha)
    ramp = D*N*slope
    return row[0],N,sigma-(1-alpha)*D,drift,ramp,drift+ramp


def advance(row,dt,a,b,n):
    count = max(1,ceil(dt*n))
    size = dt/count
    for i in range(count):
        def step(d,v):
            return tuple(y+d*size*k for y,k in zip(row,v,strict=True))
        left = a+(b-a)*i/count
        middle = a+(b-a)*(i+.5)/count
        right = a+(b-a)*(i+1)/count
        k = rates(row,left)
        l = rates(step(.5,k),middle)
        m = rates(step(.5,l),middle)
        r = rates(step(1,m),right)
        row = step(1/6,tuple(x+2*y+2*z+w for x,y,z,w in zip(k,l,m,r,strict=True)))
    return row


def compute(n):
    init = (0.,0.,.40539201703575862,0.)
    time = 2.24
    for _ in range(4):
        turn = advance(init,time,1.,1.,n)
        time -= (turn[0]-star)/rates(turn,1.)[0]
    assert abs(turn[0]-star) < 1e-13 and abs(time-2.23774287387)<1e-9
    down = advance(turn,.5,1.,0.,n)
    up = advance(down,opening-c/2-(time+.5),0.,0.,n)
    finish = advance(up,.5,0.,1.,n)
    first = measure(turn,1.,-2.)
    second = measure(down,0.,-2.)
    third = measure(up,0.,2.)
    last = measure(finish,1.,2.)
    assert abs(second[2]-third[2]) < 1e-13
    # Differentiate pressure and source clock independently at ramp end.
    def back(delta):
        earlier = advance(up,.5-delta,0.,1-2*delta,n)
        prior = measure(earlier,1-2*delta,2.)
        return (last[2]-prior[2])/(last[0]-prior[0])
    assert abs(2*back(.0001)-back(.0002)-last[-1]) < 5e-8
    return [(time,*first),(time+.5,*second),(opening-c/2,*third),(opening+(1-c)/2,*last)]


if __name__=='__main__':
    visible()
    ramp_bounds()
    print('Saturated maximum, from launch and from first return',g*g/32,source(star)[2])
    print('Age of maximum rate at full power',log(8/(g/sigma0-8))/g)
    print('t, u, dt/du, pressure, drift, ramp term, total pressure rate')
    coarse,fine = compute(256),compute(512)
    for p in fine:
        print(*(f'{v:.12g}' for v in p))
    err = max(abs(x-y) for l,r in zip(coarse,fine,strict=True) for x,y in zip(l,r,strict=True))
    assert err < 1e-9 and abs(fine[-1][-1]-1.57437642) < 1e-8
    print('Maximum absolute step change',err)
