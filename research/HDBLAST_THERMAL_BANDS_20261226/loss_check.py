"""Numerical check using the angular antiderivative. No interval claims."""
from math import asin, cbrt, exp, hypot, pi, sin, sqrt

e = 1.8
A = hypot(1,e)
g = 3*A/e - e/A
initial = (A-sqrt(A*A-8/e**2))/(2*e)


def cosine_integral(q):
    # Integral of 3 sin^2(theta) cos^2(theta) dtheta from zero.
    theta = asin(cbrt(q))
    return 3/8*(theta-sin(4*theta)/4)


def loss(s, offset):
    sigma = g/(8+(g/initial-8)*exp(g*(s-.05)))
    power = sigma*(g-8*sigma)
    deficit = .004*sin(pi*(.697-s)/.124)**4
    q = offset+(deficit*(2-deficit))**1.5
    width = 1.01*power/(800*(sigma/.10278215)**2.5)
    c = (cosine_integral(q+width)-cosine_integral(q))/width
    thermal = sigma-e*power*(1-c)/(6*(A-2*e*sigma))
    return 100*(1-power/(width*800*(thermal/.10278215)**2.5))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    for offset in (0.,1.e-8):
        dt = .062/6200
        s = min((.635+i*dt for i in range(6201)),key=lambda t:loss(t,offset))
        a,b = s-dt,s+dt
        assert .635<a<b<.697
        for _ in range(18):
            left,right = (2*a+b)/3,(a+2*b)/3
            if loss(left,offset)<loss(right,offset):
                b = right
            else:
                a = left
        s = .5*(a+b)
        y = loss(s,offset)
        print('Offset, approximate limiting age and loss in percent',offset,s,y)
        assert .63535<s<.63537 and .63180<y<.63183
