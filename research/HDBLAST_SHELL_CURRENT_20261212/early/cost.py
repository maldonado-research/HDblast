"""Early precursor test. Exact bounds for the propagator and for endpoint energy."""
from fractions import Fraction as Q
from math import isqrt, factorial


def need(ok, label):
    if not ok:
        raise ArithmeticError(label)


def certify():
    q, pi_hi = Q('.303'), Q(22, 7)
    M, L = Q('2.435e18'), Q('50e-6')/Q('1.973269804e-16')
    Omega4 = q*q * 6*(M/L)**2 * Q('2e-27')
    mass = Q('.906')
    need(Q('.90')**4 * Omega4 < Q('.000511')**4 < mass**4 * Omega4,'mass')
    dur, radius = 3200, Q(5)
    v0, v1, variation = Q('.85'), Q('1.01'), Q('.00006')
    delta = Q('1e-6')
    D = Q(2700)
    need(dur*v0/(1+delta)>D and dur*v1/(1-delta)<3300, 'impulse interval')
    drift = dur*mass*delta/(1-delta) + mass*delta/radius
    need(drift<Q('.003'), 'mass drift and two joins')
    coeff = Q(0)
    for i in range(1, 9):
        l = Q(i,10)
        upper = mass**2+l**2
        gap = Q(isqrt(10**6*upper.numerator//upper.denominator)+1,1000)
        need(gap**2>upper,'gap')
        g = pi_hi*gap**2/(2*v0)
        lz = sum((-g)**j/factorial(j) for j in range(16))
        tail = (gap*v1/(2*radius**3)+gap*variation/(8*radius**2)
                + gap**2*v1/(32*radius**4))
        core = 2*variation/v0**2 * (radius**3/3 + gap*radius**2/2)
        amp = lz - 4*tail - core - Q('.003')
        a = Q(1000*amp.numerator//amp.denominator,1000)
        need(amp>a>0,'rounded amplitude')
        coeff += a*a*Q(2*i-1,200)
        bound = q*q*coeff/(2*pi_hi**2) * (D**2/3-2*radius**2)
        print(f'{float(l):.1f}   {float(gap):.3f}   {float(a):.3f}   {float(bound):.5f}')
        if i==4:
            need(bound>Q('21.2'),'first four annuli')
    need(bound>Q('34.7'),'eight annuli')
    return coeff, bound


if __name__=='__main__':
    F, lower=certify()
    print('Integral factor', F, 'endpoint sum >', float(lower))


def integrated():
    from math import factorial
    def series(x,n):
        return sum((-x)**k/factorial(k) for k in range(n+1))
    q=Q('.303')
    pi_hi=Q(355,113)
    gap=Q('1.21')
    c=Q('.906')**2
    z=Q('.8')**2
    R=Q(5)
    dv=Q('6e-5')
    v0,v1=Q('.85'),Q('1.01')
    A=pi_hi/(2*v0)
    need(gap**2>c+z,'uniform gap')
    tail=gap*v1/(2*R**3)+gap*dv/(8*R**2)+gap**2*v1/(32*R**4)
    core=2*dv/v0**2*(R**3/3+gap*R**2/2)
    eps=Q('.033')
    need(core+4*tail+3200*Q('.906')/999999+Q('.906e-6')/R<eps,'uniform loss')
    need(series(A*(c+z),21)>eps,'positive amplitude')
    # Lower bound for integral over 0 <= z' <= .64 against dz'/2.
    first=(series(2*A*c,25)-series(2*A*(c+z),26))/(2*A)
    second=(series(A*c,26)-series(A*(c+z),25))/A
    value=(first-2*eps*second+eps**2*z)/2
    result=value*q*q/(2*pi_hi**2)*(Q(2700)**2/3-2*R**2)
    print('Integral test',float(value),float(result))
    need(result>Q('39.9'),'integrated estimate')


if __name__=='__main__':
    integrated()
