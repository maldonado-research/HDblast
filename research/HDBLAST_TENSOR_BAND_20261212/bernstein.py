"""Exact sign tests for Hermite curves through stored binary64 samples."""
from fractions import Fraction as F
from math import comb, isqrt


def split(b, x):
    """de Casteljau control points on [0,x] and [x,1]."""
    left, right = [b[0]], [b[-1]]
    while len(b) > 1:
        b = [(1-x)*u+x*v for u, v in zip(b, b[1:])]
        left.append(b[0])
        right.append(b[-1])
    return left, right[::-1]


def poly(y0, y1, d0, d1, h, u, v):
    """Degree-five Bernstein coefficients of H times dH/dt on [u,v]."""
    y0, y1, d0, d1 = (F(float(x)) for x in (y0, y1, d0, d1))
    b = [y0, y0+h*d0/3, y1-h*d1/3, y1]
    c = [d0, 3*(y1-y0)/h-d0-d1, d1]
    a = [F(0)]*6
    for i in range(4):
        for j in range(3):
            a[i+j] += b[i]*c[j]*comb(3,i)*comb(2,j)/comb(5,i+j)
    if v < 1:
        a = split(a, v)[0]
    if u > 0:
        a = split(a, u/v)[1]
    return a


def products(t, receiver, shear, sign, window):
    """Order 2 and 256 first, followed by every order from 1000 to 1048."""
    # Cover both the nominal exact decimal interval and its floating endpoints.
    lo = min(F(1089,80000), F(float(window[0])))
    hi = max(F(1111,80000), F(float(window[1])))
    grid = [F(float(x)) for x in t]
    if not (sign in (-1,1) and grid[0] <= lo < hi <= grid[-1]):
        raise ValueError("Check sign and time coverage")
    bound, weights, margins = None, F(9,100), []
    count = 0
    witness = None
    for i, (l,r) in enumerate(zip(grid, grid[1:])):
        if l >= r:
            raise ValueError("Time must increase")
        if r <= lo or l >= hi:
            continue
        count += 1
        h = r-l
        u, v = max(0,(lo-l)/h), min(1,(hi-l)/h)
        coeff = [poly(receiver[i,j], receiver[i+1,j], shear[i,j], shear[i+1,j],
                      h, u, v) for j in range(51)]
        endpoint = F(1089,80000)
        if sign == -1 and l <= endpoint < r:
            x = (endpoint-l)/h
            def value(j):
                return poly(receiver[i,j], receiver[i+1,j], shear[i,j], shear[i+1,j],
                            h, x, x)[0] if x else F(float(receiver[i,j]))*F(float(shear[i,j]))
            sharp_high, sharp_low = value(2), value(0)
            witness = sharp_high+F(302,1000)**2*sharp_low
        for col in zip(*coeff):
            if sign == 1:
                margins.append(min(col))
            else:
                if min(col[:2]) <= 0:
                    raise ArithmeticError("Low-order product sign unresolved")
                # Worst pair at this same segment and basis index.
                low, high = max(col[:2]), max(col[2:])
                margins.append(-high-weights*low)
                q = -high/low
                bound = q if bound is None else min(bound, q)
    margin = min(margins)
    floor = ceiling = None
    if bound is not None:
        # A coefficientwise lower bound suffices for all allocations.
        # Check a specific two-mode witness one millionth above it.
        scaled = isqrt(max(0,int(bound*10**12)))
        if not (bound > F(scaled,10**6)**2 and
                sharp_high+F(scaled+1,10**6)**2*sharp_low > 0):
            raise ArithmeticError("No tight endpoint bracket")
        floor, ceiling = scaled/10**6, (scaled+1)/10**6
    return dict(segments=count,
                witness_0302_at_start=None if witness is None else float(witness), positive_rate_products=(51 if sign==1 else 2)
                if margin > 0 else None, margin_030=float(margin),
                passes_030=margin > 0, ratio_floor=floor, ratio_ceiling=ceiling)
