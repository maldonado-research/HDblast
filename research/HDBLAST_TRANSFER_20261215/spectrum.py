"""Numerical checks of the detuning averages in spectrum.md. Standard library."""
from cmath import exp as cexp
from functools import lru_cache
from math import cos, exp, fsum, pi, sin


@lru_cache(None)
def nodes(n):
    """Gauss-Legendre quadrature on [0,1]."""
    data = []
    for i in range(n):
        x = cos(pi*(i+.75)/(n+.5))
        for _ in range(20):
            last, p = 1., x
            for j in range(2, n+1):
                last, p = p, ((2*j-1)*x*p-(j-1)*last)/j
            slope = n*(last-x*p)/(1-x*x)
            if abs(p/slope) < 2e-16:
                break
            x -= p/slope
        data.append(((1+x)/2, 1/((1-x*x)*slope*slope)))
    for j in (0, 1, 2*n-1):
        assert abs(fsum(w*x**j for x, w in data) - 1/(j+1)) < 1e-13
    return data


def gate(t):
    return sin(pi*t)**2


def clock(t):
    return .5*t-sin(2*pi*t)/(4*pi)


def primitive(t, gap):
    """Integrate the three Fourier modes of sin²(pi*t) exp(i*gap*t)."""
    def wave(freq):
        x = freq*t/2
        return t if x == 0 else t*cexp(1j*x)*sin(x)/x
    return .5*wave(gap)-.25*(wave(gap+2*pi)+wave(gap-2*pi))


def triangle(y, gap1, gap2, n=48):
    """Original complex two-time expression at two fixed mismatches."""
    def p(t):
        return gate(t)*.5*(cexp(1j*gap1*t)*primitive(t, gap2)
                           + cexp(1j*gap2*t)*primitive(t, gap1))

    out = []
    for s, ws in nodes(n):
        q = 2*p(s) - gate(s)*.5*(cexp(1j*gap1*s)*primitive(1, gap2)
                                  + cexp(1j*gap2*s)*primitive(1, gap1))
        for v, wv in nodes(n):
            u = s*v
            loss = 2*sin(.5*y*(clock(s)-clock(u)))**2
            out.append(-2*ws*wv*s*(q.conjugate()*p(u)).real*loss)
    return fsum(out)


GAPS = (2.1, -.85)


def ordered(y, n):
    """Integrate over t1<t2<t3<t4 for several mismatch laws at once."""
    def sym(v, w):
        d, e = GAPS
        return .5*(cos(d*v+e*w)+cos(e*v+d*w))

    sums = [0.]*7
    grid = nodes(n)
    for t2, w2 in grid:
        for i, wi in grid:
            t1 = i*t2
            a = t2-t1
            for j, wj in grid:
                t4 = t2+(1-t2)*j
                factor = -2*w2*wi*wj*t2*(1-t2)*gate(t1)*gate(t2)*gate(t4)
                # Split at c=a to integrate the shared Cauchy cusp separately.
                mid = max(t2, t4-a)
                for left, right in ((t2, mid), (mid, t4)):
                    if left >= right:
                        continue
                    for x, wx in grid:
                        t3 = left+(right-left)*x
                        b, c = t3-t2, t4-t3
                        weight = factor*wx*(right-left)*gate(t3)
                        early = weight*(1-cos(y*(clock(t4)-clock(t3))))
                        diff = weight*(cos(y*(clock(t3)-clock(t2)))
                                       - cos(y*(clock(t4)-clock(t2))))
                        z = a+2*b+c
                        sums[0] += 2*early+diff
                        sums[1] += early*(cos(4*pi*(a-c))+cos(4*pi*(a+c))) + diff*cos(4*pi*z)
                        sums[2] += (.5*early*(sym(-a,c)+sym(-a-b,b+c)+sym(a,c)+sym(-b,a+b+c))
                                    + .5*diff*(sym(a+b,b+c)+sym(b,a+b+c)))
                        sums[3] += (early*(exp(-.5*(a-c)**2)+exp(-.5*(a+c)**2))
                                    + diff*exp(-.5*z*z))
                        sums[4] += early*(exp(-abs(a-c))+exp(-a-c)) + diff*exp(-z)
                        pair = .5*(exp(-.5*((a+b)**2+(b+c)**2)) + exp(-.5*(b*b+(a+b+c)**2)))
                        sums[5] += early*exp(-.5*(a*a+c*c)) + (early+diff)*pair
                        sums[6] += early*exp(-a-c) + (early+diff)*exp(-z)
    return sums


def main():
    y = 10.  # total angle 5, beyond the small-angle criterion
    low, high = ordered(y, 20), ordered(y, 26)
    change = max(abs(a-b) for a,b in zip(low, high))
    z = y/2
    resonant = -(1/6+2*sin(z)/z**3-4*(1-cos(z))/z**4)/16
    direct = [resonant, triangle(y, 4*pi, 4*pi), triangle(y, *GAPS)]
    discrepancy = max(abs(a-b) for a,b in zip(high, direct))
    print('Refinement change and independent discrepancy', change, discrepancy)
    assert change < 1e-9 and discrepancy < 1e-11
    labels = ('resonance', 'shared 4pi', 'unequal fixed', 'shared Gaussian',
              'shared Cauchy', 'independent Gaussian', 'independent Cauchy')
    for label, result in zip(labels, high):
        print(label, f'{result:.12g}')
    # Both centered distributions have unit scale, and the phase clock is t.
    for result, d in zip(high[3:], [exp(-2), exp(-2), exp(-1), exp(-2)]):
        assert result < d*resonant < 0
    assert high[1] > 0 and triangle(.01, 4*pi, 4*pi) > 0
    rounded = [-.00917121, .00008414, -.00853272, -.00665191, -.00852243, -.00590888]
    assert all(abs(a-b) < 5e-9 for a,b in zip(high[:2]+high[3:], rounded))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    main()
