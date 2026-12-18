"""Rational checks for sharp.md. Standard library only."""
from fractions import Fraction as F


def require(condition, name):
    if not condition:
        raise ArithmeticError(name)


def verify():
    delta = F(1, 8)
    length = F('9.7')
    q = F('.314')
    eps = F('.005')
    alpha = F('.855')
    cut = F('.04')
    base = F('.73')
    jump = F('.22')
    pole = F('.0067')
    # Machin identity with alternating Taylor bounds.
    x, y = F(1, 5), F(1, 239)
    p = x - x**3/3 + x**5/5 - x**7/7
    require(16*p-4*y > F('3.1415'), 'pi lower')
    require(16*(p+x**9/9)-4*(y-y**3/3) < F('3.1416'), 'pi upper')
    u = F('.048')
    require(q*length < F('3.1415') and F('3.1416')-q*length < 2*u, 'phase')
    require(q*q < 20*eps, 'trial rates')
    require(20*(1+delta+4*F('.09')-delta) < 6**2, 'coarse exterior')
    require(q*(1-u*u/2)/u > 6, 'trial trace')
    t = F('.98')-delta
    mean = t+F('.18')
    for degree, j in ((2,F('.09')), (6,F('.03'))):
        require(degree*j == F('.18') and (degree if degree == 6 else 1)*j*j < F('.01'),
                'contact moments')
    require(1/mean+F('.01')/(mean*mean*t) < F('.98'), 'large hopping bound')
    require(t == alpha, 'alpha')
    low, high = F('3.1415'), F('3.1416')
    require(cut < delta and F('1.73')**2 < 3, 'endpoint cutoff')
    j, h = F('.038'), F('.05')
    require(1-F('.5')-F('.865')*(h-h**3/6) < 1-cut/(2*j), 'angle cutoff')
    require(F(1,3)-F('1.73')/(4*high)+2*h/low < F('.25'), 'endpoint mass')
    require(base+jump/4+pole/j < 1 and base+pole/delta < 1, 'weighted endpoint')
    j, r = F('.0128'), F('2.2')
    require(1-r**2/12+r**4/360-r**6/20160 > F('.65'), 'cosine lower')
    require(r < low and F('.65')*j*r*r > cut, 'inner radius')
    require(r**3/(6*high**2) > F('.179') and r**3/(6*low**2) < F('.18'),
            'cubic contact mass')
    inverse = (r/(2*low**2*F('.65')*j) + (high/6-F('.179'))/cut
               + (1-low/6)/(4*j))
    require(inverse < F('31.4') and base+jump*F('.18')+pole*F('31.4') < 1,
            'cubic contact weight')
    f0 = (1+3/alpha)/(4*alpha)
    require(eps*f0 < pole, 'small spectator energies')
    bins = (('.005', '.9246', '0',     '1.319'),
            ('.015', '.9327', '.0999', '1.044'),
            ('.04',  '.946',  '.187',  '.861'),
            ('.05',  '.9513', '.2121', '.815'),
            ('.075', '.9643', '.2645', '.727'))
    require(F(bins[0][0]) == eps, 'coverage')
    for i, row in enumerate(bins):
        lo, k, a, upper = map(F, row)
        require(k*k <= alpha+lo and a*a <= lo-eps, 'rates')
        lower = base
        if i+1 < len(bins):
            hi = F(bins[i+1][0])
            require(lo < hi, 'ordered bounds')
            lower += pole/hi + (jump if hi <= cut else 0)
        require((1+(3*k+a)/(k+a)**3)/(4*k*k) < upper < lower,
                'spectator energy bin')
    print('Sharp comparison checked for both contact measures and all spectator energies.')


if __name__ == '__main__':
    verify()
