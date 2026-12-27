"""Prompt coherent bypass. Exact bounds and independent nonstationary test."""
from fractions import Fraction as F
from math import cos, sin, exp, sqrt, pi, isqrt

if not __debug__:
    raise SystemExit("Enable assertions")


def bounds():
    t = F('.00032')
    m = F(1)-F('2.56')*t
    assert m > F('.99918')
    # (sqrt(5)/2 - 1/(sqrt(5)m)) and r/m both increase with m.
    z = F('.99918')
    a = (5*z-2)**2/(20*z*z)
    r = a-1/(5*z*z)
    assert r > 0
    lower = lambda x: F(isqrt(x.numerator*10**24 // x.denominator),10**12)
    p = F(1,20)/(lower(a)+lower(F(4,5)*r))**2
    assert p < F('.04008')
    assert F(5,4)*((1+F('.70')*t)**2 + (10*F(22,7)*t)**2) < F('1.251')
    assert F(5,4)*(1+F('.70')*t)**2 < F('1.251') < F('1.264')
    print('Upper bound on direct power / output',float(p))


def pulse(s):
    # Smooth positive benchmark, zero through launch. These are amplitudes.
    y = sin(pi*s/2)**3 * exp(-s/5)
    dy = 3*pi/2*sin(pi*s/2)**2*cos(pi*s/2)*exp(-s/5)-y/5
    return y,dy


def example(T,n):
    # Dimensionless example with resolved lifetime to check the dynamics.
    # No HDblast input cap is assumed for this synthetic pulse.
    u,b=1/sqrt(5),2/sqrt(5)
    def inlet(s):
        y,dy=pulse(s)
        return (y+2*T*dy)/(2*u)
    def f(s,h):
        return (-h/2+u*inlet(s))/T
    dt=1/n
    h=err=bal=0.
    for i in range(n):
        s=i*dt
        k1=dt*f(s,h)
        k2=dt*f(s+dt/2,h+k1/2)
        k3=dt*f(s+dt/2,h+k2/2)
        k4=dt*f(s+dt,h+k3)
        h+=(k1+2*k2+2*k3+k4)/6
        s=(i+1)*dt
        y,dy=pulse(s)
        x=inlet(s)
        a=x/y-u
        r=sqrt(a*a+b*b-1)
        sn=(a-b*r)/(1+r*r)
        cs=(a*r+b)/(1+r*r)
        ret=cs*(x-u*h)-sn*b*h
        out=-sn*(x-u*h)-cs*b*h
        err=max(err,abs(h-y),abs(out+y),abs(ret-r*y))
        bal=max(bal,abs(x*x-ret*ret-out*out-2*T*h*f(s,h)))
        assert abs(cs*cs+sn*sn-1)<2e-15
    print('T, steps, max amplitude error and energy residual',T,n,err,bal)
    assert bal < 1e-13
    return err


if __name__=='__main__':
    bounds()
    for T in (.01,.02):
        errors=[example(T,n) for n in (500,1000,2000)]
        assert errors[2]<1e-9 and errors[0]>10*errors[1]>100*errors[2]
