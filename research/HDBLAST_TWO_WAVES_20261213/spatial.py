"""Check the volume averages in spatial.md with exact moments and error bounds."""
from fractions import Fraction as F
from math import comb, isqrt
from functools import lru_cache
import numpy as np

MU = F('.28612')
PI = (F('3.14159265358979'), F('3.14159265358980'))
DEG = 40
SCALE = 10**15
SHIFT = 14
N = 1 << SHIFT
UNIT = 10**24
POW = 40


def require(ok, item):
    if not ok:
        raise ArithmeticError(item)


def ceil(x, y):
    return (x + y - 1) // y


def field(i, kappa, n=N):
    # Enclose sqrt(X) and exp(-kappa/sqrt(X)) in units 1/UNIT at X=13i/n.
    root = isqrt(13*i*UNIT**2 // n)
    lo, hi = kappa
    scale = 1 << POW
    a = lo.numerator * UNIT**2 // (lo.denominator*(root+1))
    b = ceil(hi.numerator * UNIT**2, hi.denominator*root)
    lower = UNIT-ceil(b, scale)
    upper = ceil(UNIT**2*scale, UNIT*scale+a)
    require(0 < lower <= upper <= UNIT, 'exp bounds')
    for _ in range(POW):
        lower = lower*lower // UNIT
        upper = ceil(upper*upper, UNIT)
    return root, lower, upper


def polynomial(r, half):
    # The floating-point interpolant only proposes a polynomial. All checks
    # after the rounding of its coefficients use integers and fractions.
    def f(z):
        x = 6.5*(1+z)
        return x**(1+.5*half)*np.exp(-np.pi*float(MU)**2/float(r)/np.sqrt(x))
    q = [round(float(c)*SCALE) for c in np.polynomial.chebyshev.chebinterpolate(f, DEG)]
    # Power coefficients of SCALE * P(X), multiplied by 13^DEG. The recurrence
    # here generates 13^j * T_j(2X/13-1) at step j.
    prev, term = [0], [1]
    out = [0]*(DEG+1)
    for j, coeff in enumerate(q):
        for i, v in enumerate(term):
            out[i] += coeff * 13**(DEG-j)*v
        temp = [0]*(j+2)
        for i, v in enumerate(term):
            temp[i] -= 26*v
            temp[i+1] += 4*v
        for i, v in enumerate(prev):
            temp[i] -= 169*v
        prev, term = term, temp if j else [-13,2]
    # T_j''(1) gives the absolute second derivative bound on [-1,1].
    m = F(4*sum(abs(c)*j*j*(j*j-1) for j,c in enumerate(q)), 3*169*SCALE)
    require(m < F('.3'), ('second derivative',m))
    return out


def certify(r):
    kappa = [p*MU**2/r for p in PI]
    require(kappa[0] > 7, 'mass scale')
    polys = [polynomial(r,half) for half in (0,1)]
    den = SCALE*13**DEG
    grid = [[(v*13**j)<<((DEG-j)*SHIFT) for j,v in enumerate(p)][::-1] for p in polys]
    scale = den << (DEG*SHIFT)
    for i in range(N+1):
        root, lo, hi = field(i,kappa) if i else (0,0,0)
        for half in (0,1):
            a, b = (root,root+1) if half else (UNIT,UNIT)
            t = 0
            for coeff in grid[half]:
                t = t*i+coeff
            # Enclose the residual between both ends of the function interval.
            centre = t*N*UNIT**2
            diff = max(abs(centre-scale*13*i*lo*a),abs(centre-scale*13*i*hi*b))
            require(diff*10**9 < 5*scale*N*UNIT**2,('grid error',r,i,half))
    error = F(5,10**9) + F(169,8*N*N)
    return [[F(x,den) for x in p] for p in polys], error


@lru_cache(None)
def moment(c, kind, n):
    x = 1-c
    if kind=='cells':
        return sum(comb(2*n,2*j)*x**j*c**(n-j) for j in range(n+1))
    require(kind in ['same','opposite'],'profile')
    return sum(F(comb(n,j)**2, (1+j+10*(n-j))*(1 if kind=='same' else comb(j+10*(n-j),j))) *
               (2*x)**j*(11*c)**(n-j) for j in range(n+1))


# Thousandths of the uniform-field result. Each row lists the two-cell,
# coincident-maximum and disjoint-maximum rates, then the three power slopes.
TABLE = [
    [1000, 4625, 4625, 1000, 6004, 6004],
    [9279, 43669, 4236, 12675, 100344, 5925],
    [12316, 86742, 26150, 17418, 229394, 53733],
    [1000, 165128, 165128, 1000, 466569, 466569],
    [1000, 3529, 3529, 1000, 4548, 4548],
    [6683, 22429, 3105, 9129, 50507, 4228],
    [8604, 41409, 14229, 12168, 107547, 28783],
    [1000, 75937, 75937, 1000, 212019, 212019],
]


def main():
    # Exact antipodal counterexample, using the beta integral for disjoint maxima.
    require(11*F(1,12)==F(11,12) and 11*F(1,12*comb(11,1))==F(1,12),
            "overlaps of the profiles")
    rows = iter(TABLE)
    for r in (F('.03'),F('.035')):
        polys, error = certify(r)
        _, base_lo, base_hi = field(1,[p*MU**2/r for p in PI],13)
        for c in (F(0),F(1,4),F(1,2),F(1)):
            row=next(rows)
            for index,kind in enumerate(['cells','same','opposite']):
                require(moment(c,kind,0)==moment(c,kind,1)==1,'normalization')
                for half,p in enumerate(polys):
                    val=sum(v*moment(c,kind,j) for j,v in enumerate(p))
                    a=(val-error)*UNIT/base_hi
                    b=(val+error)*UNIT/base_lo
                    v=row[index+3*half]
                    require(F(v-1,1000)<a<=b<F(v+1,1000),'rounding')
            print('RMS',float(r),'fraction',float(c),*[f'{v/1000:.3f}' for v in row])
    print('Checked all 48 ratios within 0.001 absolute error.')


if __name__=='__main__':
    main()
