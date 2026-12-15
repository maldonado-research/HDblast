"""Pooled massless binary processing. Exact rational checks for pooled.md."""
from fractions import Fraction as F


H = F('.01')
G = F('5.1e-7')
COUNT = F('.00288')
K_LO = 7_370_000
K_HI = 7_460_000
R = (1/F('.035'), 1/F('.465'))
PI_LOW, PI_HIGH = F('3.14'), F(22, 7)
LEVEL = F('.00467')
LO_TARGET = (LEVEL/F('.541'))**4
HI_TARGET = (LEVEL/F('.54'))**4


def variational_constant():
    # G(x) is a polynomial in (1-x)^(1/3). Integrate its square.
    terms = {0:F(81,40), 2:-3, 5:F(3,5), 8:F(3,8)}
    assert sum(terms.values()) == 0
    first = sum(a*b*F(3,3+i+j) for i,a in terms.items() for j,b in terms.items())
    # Integral of 2x / phi(x)^2, using a geometric derivative and beta moments.
    moment = F(9,40)
    upper = F(0)
    order = 12
    for j in range(order+1):
        upper += F(j+1,3**j)*moment
        moment *= F(3*j+6,3*j+11)
    upper += F(9*(order+2),4*3**(order+1))*moment
    upper *= F(8,9)
    assert first*upper/3 < F('.24431')**2
    print('Weight integrals, second rounded up by series',float(first),float(upper))
    return first*upper/3


def down(x):
    return F((x*10**20).__floor__(),10**20)


def two_lines(cells):
    # Compare with two scalar lower equations, using only the cumulative
    # upper bound for the other line. Round down each accepted endpoint.
    step = H/cells
    left = [F(0),F(0)]
    total = F(0)
    for j in range(cells):
        u, v = j*step,(j+1)*step
        right = []
        for i,r in enumerate(R):
            top = left[i]+step*F('.0024')*v
            other = F('.00144')*v*v
            slope = F('.0024')*u-K_HI*r*top*(r*top+R[1-i]*other)
            right.append(max(F(0),down(left[i]+step*slope)))
        minima = [min(a,b) for a,b in zip(left,right,strict=True)]
        total += step*K_LO*sum(minima)*sum(r*m for r,m in zip(R,minima,strict=True))
        left = right
    return total


def main():
    assert F('.54')**4 < 90*160*F('1.477')/(F('106.75')*24*PI_HIGH**4)
    assert F('.541')**4 > 90*160*F('1.478')/(F('106.75')*24*PI_LOW**4)
    # Generic bound K <= factor * xi, followed by xi = 16*pi with cancellation.
    factor = 160*F('1.478')/(16*PI_LOW**2*G*20*(1-H))
    assert K_LO < 160*F('1.477')/(PI_HIGH*G*20)
    assert K_HI > 160*F('1.478')/(PI_LOW*G*20*(1-H))
    bound_sq = variational_constant()*factor*H*(COUNT*H**2)**3
    assert bound_sq < F('1.46e-9')**2
    assert 14*F('1.46e-9')**2 < LO_TARGET**2
    assert 16*PI_HIGH*bound_sq < F('1.04e-8')**2
    print('Threshold energy between',float(LO_TARGET),'and',float(HI_TARGET))
    assert 4*F('.25') == 2*sum(1/r for r in R) == 1
    mono = 4*K_HI*COUNT**2*H**5/5
    assert mono < F('4.96e-9') < LO_TARGET
    print('Equal momenta, upper bound',float(mono))
    for cells in (1024,4096):
        lower = two_lines(cells)
        print('Unequal momenta, lower bound',cells,float(lower))
        assert lower > HI_TARGET
    assert lower > F('5.77e-9')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    main()
