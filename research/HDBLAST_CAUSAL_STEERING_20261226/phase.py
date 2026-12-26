"""Exact tap checks and independent time-domain work integrals for phase.md."""
from fractions import Fraction as Q
from math import comb, fsum, pi, sin


def weights(n, parity):
    return [Q(comb(n,j) if j%2==parity else 0, 2**(n-1)) for j in range(n+1)]


def moment(w, power):
    return sum(v*i**power for i,v in enumerate(w))


def exact():
    for n in range(3,32,2):
        a,b = weights(n,0),weights(n,1)
        assert a == b[::-1] and min(a+b)>=0
        assert moment(a,0)==1
        assert all(moment(a,k)==moment(b,k) for k in range(n))
        assert moment(a,n)!=moment(b,n)
        # The Laurent coefficients of the squared Fourier magnitude.
        corr = lambda v,k:sum(x*y for x,y in zip(v,v[k:]))
        assert all(corr(a,k)==corr(b,k) for k in range(n+1))
    for step in (Q('.06'), Q('.0237')):
        for parity in (0,1):
            w = weights(3,parity)
            mu = step*moment(w,1)
            var = step**2*moment(w,2)-mu*mu
            assert mu==3*step/2 and var==3*step**2/4
            third = sum(x*(j*step-mu)**3 for j,x in enumerate(w))
            assert third==(2*parity-1)*Q(3,4)*step**3
            if step==Q('.06'):
                assert third+2*Q('.005')**3==Q(['-.00016175','.00016225'][parity])
        if step==Q('.06'):
            assert mu+Q('.005') == Q('.095')
            assert var+Q('.005')**2 == Q('.002725')
        else:
            assert Q('.697')+3*step == Q('.7681')
    print('Exact delay moments and autocorrelations verified for odd orders 3 to 31.')


def drive(s):
    if s<=.52 or s>=.697:
        return 0.
    if .6<=s<=.635:
        return 1.
    return sin(pi*((s-.52)/.16 if s<.6 else (.697-s)/.124))**4


def integral(parity, intervals):
    # Advance the normalized actuator, drive work and drag by RK4.
    tau = .005
    taps = ((.25,0.),(.75,.12)) if not parity else ((.75,.06),(.25,.18))
    def rhs(t,x):
        m = sum(w*drive(t-t0) for w,t0 in taps)
        v = (m-x)/tau
        return v, m*v, tau*v*v

    # Multiples of 1000 intervals per unit put command joins on mesh points.
    h = 1/intervals
    x = 0.
    p, d = [],[]
    for i in range(520*intervals//1000,877*intervals//1000):
        t = i*h
        a = rhs(t,x)
        b = rhs(t+h/2,x+h*a[0]/2)
        c = rhs(t+h/2,x+h*b[0]/2)
        e = rhs(t+h,x+h*c[0])
        dx,work,heat = (h*(u+2*v+2*w+y)/6 for u,v,w,y in zip(a,b,c,e,strict=True))
        x += dx
        p.append(work)
        d.append(heat)
        if i+1==800*intervals//1000:
            partial = fsum(d)
    # All remaining elastic energy decays after .877.
    cost = fsum(p)
    assert abs(cost-fsum(d)-x*x/2)<2e-9
    return cost, partial


def work():
    scale = .4*.004**2
    for n in [10000,20000]:
        values = [integral(i,n) for i in range(2)]
        assert abs(values[0][0]-values[1][0])<1e-9
        assert abs(values[0][1]-values[1][1])>1e-4
        print('Intervals per unit',n,'total work and drag through age .8',
              [(scale*w,scale*d) for w,d in values])
        if n==20000:
            assert max(abs(u-v) for a,b in zip(values,prev,strict=True)
                       for u,v in zip(a,b,strict=True))<1e-8
        prev = values


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    exact()
    work()
