"""Exact integer calculation for a site with two donors, including resets.

See README.md and certificate.md. All thresholds use integer comparisons.
The printed decimals are for orientation only.
"""
from math import factorial
from fractions import Fraction as F

ORDER = 256
SCALE = 400
DEN = 100*SCALE
TIMES = range(960, 981)  # hundredths
TAYLOR = 4*F(60**ORDER, factorial(ORDER))
assert TAYLOR < F(1, 10**40)
FACTORS = [1]
for k in range(1, ORDER):
    FACTORS.append(FACTORS[-1]*DEN*k)
DIVISOR = 4*FACTORS[-1]
WEIGHTS = (0, 2, 1, 1, 2)  # twice the fraction, sites 0,2,1,1',d


def generator(s4, ell, rate100):
    """Return integer rows for 400 times the real density generator.

    Each stored entry with different memory indices has an implicit
    factor u = sqrt(1-s^2). A memory flip in R supplies one more u.
    """
    assert s4 in (1, 3) and ell in (0, 1) and 0 <= rate100 <= 100
    rot = [[] for _ in range(10)]
    for odd, even, kind in [(2,0,1),(3,0,2),(2,1,2),(3,1,1),(4,1,0)]:
        for i in range(2):
            for j in range(2):
                if i != j:
                    val = SCALE if kind == 2 else 0  # times u
                elif kind == 0:
                    val = SCALE*ell
                else:
                    val = (-1)**i * (SCALE if kind == 1 else SCALE*s4//4)
                if val:
                    a, b = 2*odd+i, 2*even+j
                    rot[a].append((b, val))
                    rot[b].append((a, -val))

    def adjusted(x, source, other):
        if source % 2 != other % 2:
            assert x % 16 == 0
            return x*(16-s4**2)//16
        return x

    rows = []
    for i in range(10):
        for j in range(10):
            # R rho + rho R^T, with rotation of either tensor index.
            row = [(10*a+j, adjusted(x,a,j) if (i-a)%2 else x)
                   for a,x in rot[i]]
            row += [(10*i+b, adjusted(x,b,i) if (j-b)%2 else x)
                    for b,x in rot[j]]
            if i%2 == j%2:
                row += [(10*i+j,-2*rate100),(10*(i^1)+(j^1),2*rate100)]
            else:
                row += [(10*i+j,-4*rate100)]
            rows.append(row)
    return rows


def coefficients(s4, ell, rate100):
    rows = generator(s4, ell, rate100)
    state = [0]*100
    state[0] = state[11] = 1  # two times the initial density matrix
    result = []
    for k in range(ORDER):
        assert sum(state[::11]) == (2 if k == 0 else 0)
        result.append(sum(WEIGHTS[i//2]*state[11*i] for i in range(10)))
        state = [sum(x*state[j] for j,x in row) for row in rows]
    return result


def values(s4, rate100):
    off,on = [coefficients(s4, ell, rate100) for ell in (0, 1)]
    poly = [(b-a)*(FACTORS[-1]//f) for a,b,f in zip(off,on,FACTORS)]
    for t in TIMES:
        val = 0
        for term in reversed(poly):
            val = t*val+term
        yield val


def main():
    # Linear interpolation at spacing 1/100 in r, nearest grid point in T.
    cost = 2*TAYLOR + F(1,100) + F(98,10)**2/20000
    print("Maximum total interpolation and Taylor cost per contrast", float(cost))
    for s4 in (3, 1):
        a = s4 == 3
        low = F(30 if a else 23,100)
        fast = F(7,100)
        for i,j,sign,margin in [(0,10,1 if a else -1,low),(75,100,1,fast)]:
            worst = DIVISOR
            for rate in range(i,j+1):
                vals = list(values(s4,rate))
                worst = min(worst, min(sign*v for v in vals))
                if rate in (0,10,75,100):
                    print('s',s4/4,'r',rate/100,'T=9.7 contrast',vals[10]/DIVISOR)
            bound = F(worst,DIVISOR)-cost
            print('signed bound',i,j,float(bound))
            assert bound > margin

        # Sharp checks for the noiseless center, and both full and partial filling.
        base = (1 if a else -1)*F(list(values(s4,0))[10], DIVISOR)
        assert base-2*TAYLOR > F(579 if a else 585,1000)
        for p,j in [(F(1),F(5,1000)), (F(3,4),F(3,1000))]:
            err = 4*6*(j*F(98,10))**2/p
            print('minimum p',float(p),'max |J|',float(j),
                  'slow',float(p*low-err),'fast',float(p*fast-err))
            if p == 1:
                assert p*low-err > F(24 if a else 17,100)
                assert p*fast-err > F(1,100)
            else:
                assert p*low-err > F(19 if a else 14,100)
                assert p*fast-err > F(2,100)
    print('All time, rate, filling and hopping bounds passed.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    main()
