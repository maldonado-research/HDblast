"""Rational first-ascent exclusions. See ascent.md for the comparison proof."""
from fractions import Fraction as F
from math import factorial, isqrt

# Each row gives the start of the comparison interval and a bracket for
# the unseeded speed. Bounds on the numerical cut are tested separately.
BOXES = ((F('.00105123'), F('.040000'), F('.040001')),
         (F('.00105359'), F('.038857'), F('.038859')))
D, HEIGHT = F('.0012'), F('.01272')
END = D-F('1e-12')
SCALE = 10**12


def require(condition):
    if not condition:
        raise ArithmeticError('First-ascent comparison failed')


def potential(q):
    z = q/D
    return HEIGHT*z*z*(3-2*z)


def check_cut(tail, f):
    """Check the rounded cut supplied by the caller, projecting mu at fixed H."""
    a, h, phi, u = (F(str(tail[k])) for k in ('a', 'H', 'phi', 'u'))
    start, low, high = BOXES[f]
    e = potential(phi)+u*u/2
    mu = a**4*(h*h+a**-2-e*(2+e))
    require(F('4.69') <= a <= F('4.70') and F('9.42') <= mu <= F('9.46'))
    require(F('-.014') <= h <= F('-.013') and F('.00105') <= phi <= start)
    require(low <= u <= high)


def bounds():
    """Bounds on a first ascent up to 0.1 in proper time."""
    a, amin = F('4.7'), F('4.5')
    e, u, h, b2 = F('.02'), F('.041'), F('.04'), F('.02')
    require((HEIGHT+u*u/2)*(a/amin)**6 < e)
    require(1050**2 > 16**5 and 95**2/(16*(1+F(1050, 69)**2)**2) < b2)
    require(amin**2 > 20)
    require(2*a**4*(1+e+h)*b2*u*u < F('.05'))
    require(20/amin**4+(1+e)*6*e+b2*u*u < F('.2'))
    require(F('.014')+F('.2')/10 < h and F('.013') > 1/(10*amin**2))
    require(F('4.69')*(1-h/10) > amin and F('9.46')+F('.05')/10 < 10)
    require(6*HEIGHT*F('.00105')/D**3 > 200**2)
    require((D-END)*sum(F(20**(2*i), factorial(2*i)) for i in range(15))
            > D-F('.00105'))


def certificate(f, delta, K, cells=256):
    """Return an exact lower speed exceeding the available post-debit speed."""
    start, low, high = BOXES[f]
    seed = delta*low**2/2
    root = F(isqrt(isqrt(int(seed*SCALE**4))), SCALE)
    require(root**4 <= seed and K*root**3 > F('.12') and 0 < delta < 1)
    dx = (END-start)/cells
    gap = [potential(END)-potential(start+i*dx) for i in range(cells+1)]
    speed = [F(0)]*(cells+1)
    for iteration in range(1, 41):
        area = F(0)
        cost = []
        for i, vi in enumerate(speed):
            if i:
                area += dx*vi
            cost.append((root+K*area/4)**4-F('.12')*area)
        speed = [F(isqrt(int(2*(dv+cost[-1]-ci)*SCALE**2)), SCALE)
                 for dv, ci in zip(gap, cost)]
        if speed[0]**2 > (1-delta)*high**2:
            return iteration, speed[0]
    raise ArithmeticError('Insufficient bound')


if __name__ == '__main__':
    bounds()
    for f, floor in enumerate(('.005', '.0055')):
        for delta, K in [(floor, 100000), ('.01', 92000), ('.0001', 140000)]:
            steps, minimum = certificate(f, F(delta), K)
            print(f, delta, K, steps, float(minimum))
