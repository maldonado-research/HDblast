"""A rational enclosure of each first maximum in the finite-acceleration control."""
from fractions import Fraction as Q

# Constant drive, early level, late level, lower peak, upper peak, birth ceiling.
CASES = [
    ('0.5', '.020', '.027', '.028176', '.0281768', '4.6e-9'),
    ('u=.156', '.023', '.030', '.031896', '.0318973', '1.5e-8'),
]
SCALE = 10**40
PI_LO, PI_HI = Q('3.14159265358'), Q('3.14159265359')
M_LO, M_HI = Q('.286118907'), Q('.286118908')
Q0, R = Q('.303'), Q('.31')


def check(condition, label):
    if not condition:
        raise ArithmeticError(label)


def power(x, upper):
    """Bound exp(-x) using upward or downward rounding of integer squares."""
    k = 40
    if upper:
        p = 1/(1+x/2**k)
        v = -((-SCALE*p.numerator)//p.denominator)
        for _ in range(k):
            v = -((-v*v)//SCALE)
    else:
        p = 1-x/2**k
        check(p > 0, 'exponent range')
        v = SCALE*p.numerator//p.denominator
        for _ in range(k):
            v = (v*v)//SCALE
    return v


def source(y, upper):
    pi, m = (PI_LO, M_LO) if upper else (PI_HI, M_HI)
    return Q0**2*y*power(pi*m*m/y, upper)/(2*pi**3*SCALE)


def potential(y, upper):
    n = 4096
    pi, m = (PI_LO, M_LO) if upper else (PI_HI, M_HI)
    if upper:
        # Trapezoids. The zero endpoint vanishes.
        h = y/n
        a = pi*m*m/h
        total = sum(j*j*power(a/j, True) for j in range(1, n))
        total += Q(n*n*power(a/n, True), 2)
        return Q0**2*h**3*total/(2*pi**3*SCALE)
    # Midpoints.
    h = y/(2*n)
    a = pi*m*m/h
    total = sum(j*j*power(a/j, False) for j in range(1, 2*n, 2))
    return Q0**2*h**3*total/(pi**3*SCALE)


def check_case(key, y0, y1, lo, hi, cap):
    y0, y1, lo, hi, cap = map(Q, (y0, y1, lo, hi, cap))
    L = Q('50e-6')/Q('1.973269804e-16')
    omega4 = Q0**2*6*(Q('2.435e18')/L)**2*Q('2e-25')
    check(M_LO**4*omega4 < Q('.000511')**4 < M_HI**4*omega4, 'mass ratio')
    rate0, rate1 = Q('452540941.06'), Q('452540941.07')
    check(rate0**4 < L**4*omega4 < rate1**4, 'time scale')
    r0 = Q('4.7')
    n = Q('5201356182.053545')*Q('.156')-3/r0
    if key == 'u=.156':
        g0, g1 = n/rate1, n/rate0
    else:
        g0 = g1 = Q(key)
    l0, l1 = 3*g0/(r0*rate1), 3*g1/(r0*rate0)
    check(0 < y0 < y1 < lo < hi < R, 'field order')
    check(M_HI**2+hi/PI_LO < R**2, 'transverse energy')
    check(source(hi, True) < cap and R*2**14 > 4000, 'lag bounds')
    dmax = 8*R**2*cap
    check(0 < dmax and cap > l1, 'excess')
    check(Q('1e-18')**2 < g0**2*Q('1e-35') <= g1**2*Q('1e-35') < Q('1e-17')**2,
          'seed force')
    check(Q('1e-17') < l0 and Q('2e-17')+l1 < Q('1e-4')**2, 'first interval')
    check(source(Q('1e-4'), True)*(1+R) < Q('1e-18'), 'startup')
    check(source(y0, True) < l0/4 and 1-(1+R)/4 > Q('.6'), 'low slope')
    check(Q('.3')*l0*(1000**2-1) > y0**2/2, 'low level arrival')
    for y in [y0, y1]:
        check(l0*y*y/2-potential(y, True) > Q('9e-14'), 'middle concavity')
    check(2*(Q('9e-14')-cap*dmax) > (Q('4e-7')+cap*R)**2, 'middle slope')
    check((y1**2-y0**2)/2 < 1000*Q('4e-7'), 'middle arrival')
    check(source(y1, False) > 3*l1, 'negative upper acceleration')
    check(Q(2001)-2*(4000-2000) < 0, 'stationary point')
    check(y1**2 > Q('2e-17')+l1, 'positive lag room')
    # Over the last unit of potential the field is above this lower floor.
    y_last = y1-Q('.0005')
    check(y_last**2/2 < y1**2/2-4001*l1, 'preceding unit')
    check(source(y_last, False) > 2*l1, 'recent source')
    check(4*M_LO**4 > R**4*(1+R**2), 'recent curvature')
    # Bounds at the two peak candidates.
    check(potential(hi, False) > l1*(hi**2/2+dmax)+Q('1e-34')/2, 'upper peak')
    check(l0*lo**2/2-potential(lo, True) > (cap*R)**2/2+(cap-l0)*dmax, 'lower peak')
    print('Certified first peak', key, float(lo), float(hi))


if __name__ == '__main__':
    for case in CASES:
        check_case(*case)
