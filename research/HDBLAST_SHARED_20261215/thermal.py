"""Integer lower probabilities and exact primal/dual bounds. See thermal.md."""
from fractions import Fraction as F
from math import comb, isqrt

N = 1000
HALF = N//2
M = 240
BITS = 88
W = 1 << BITS


def pi_bracket():
    def atan(q, n):
        return sum(F((-1)**i, (2*i+1)*q**(2*i+1)) for i in range(n))
    lo = 16*atan(5, 34)-4*atan(239, 11)
    hi = 16*atan(5, 35)-4*atan(239, 10)
    unit = 10**35
    base = int(lo*unit)
    assert F(base, unit) <= lo < hi < F(base+1, unit)
    return F(base, unit), F(base+1, unit)


def rate_units():
    # r=(1-cos(sqrt(z)))/2. Increasing for 0 < sqrt(z) < pi.
    # Even cutoff underestimates r, odd overestimates.
    def series(z, count):
        term, total = F(1), F(0)
        for j in range(1, count+1):
            term *= -z/((2*j)*(2*j-1))
            total -= term
        return total/2
    lo, hi = pi_bracket()
    jump, stay = [], []
    for k in range(1, M+2):
        zlo, zhi = k*lo**2/1024, k*hi**2/1024
        assert 0 < zlo < zhi < 3
        a, b = series(zlo, 18), series(zhi, 19)
        assert 0 < a < b < 1
        jump.append(int(W*a))
        stay.append(int(W*(1-b)))
        assert W-2 <= jump[-1]+stay[-1] < W
    return jump, stay


def joint():
    """Lower probabilities for first-half and final counts, scaled by W."""
    jump, stay = rate_units()

    def advance(start, mass):
        u = [0]*(M+1)
        u[start] = mass
        for t in range(HALF):
            for k in range(min(start+t+1, M), start, -1):
                u[k] = (u[k]*stay[k]+u[k-1]*jump[k-1]) >> BITS
            u[start] = u[start]*stay[start] >> BITS
        return u

    early = advance(0, W)
    return [advance(i, v) for i, v in enumerate(early)]


def thermal(p, lost):
    """Boson comparison to the geometric distribution at its mean."""
    first = sum(k*x for k, x in enumerate(p))
    mean = F('9.94353812816')
    radius = max(abs(F(x, W)-mean) for x in [first, first+N*lost])
    q = mean/(1+mean)
    power = 1-q
    overlap = 0
    for val in p:
        overlap += min(val, int(W*power))
        power *= q
    upper = 1-F(overlap, W)+radius
    lower = 1-F(overlap+M+1+lost, W)-radius
    print('Mean radius, TV bounds', float(radius), float(lower), float(upper))
    assert radius < F('1e-8')
    assert F('.00608465') < lower <= upper < F('.00608469')


def product(p, lost):
    """Optimum overlap of the diagonal law with a product, up to lost mass."""
    ordered = sorted(p, reverse=True)
    left, right, mass = W, W, 0
    for x in ordered:
        cap = isqrt(x*W)
        if right < cap:
            break
        assert left >= cap+1
        left -= cap+1
        right -= cap
        mass += x
    else:
        raise ArithmeticError('Caps do not exhaust budget')
    lower = 1-F(mass+lost, W)-F(right, W)**2
    upper = 1-F(mass, W)-F(left, W)**2
    print('Product TV bounds', float(lower), float(upper))
    assert F('.73383887') < lower <= upper < F('.73383888')


def exchangeable(table):
    """A test and a comparison distribution. No numerical optimizer required."""
    choose = [comb(HALF, i) for i in range(M+1)]
    weights = [[choose[i]*choose[k-i] for i in range(k+1)] for k in range(M+1)]
    totals = [comb(N, k) for k in range(M+1)]
    c = F(sum(weights[16][:7]), totals[16])
    rate, q = 0, []
    for k, row in enumerate(weights):
        assert sum(row) == totals[k]
        target = totals[k]*c.numerator
        for i, mass in enumerate(row):
            capacity = mass*c.denominator
            if target <= capacity:
                rate += table[i][k]*target//capacity
                q.append(table[i][k]*totals[k]//mass)
                break
            rate += table[i][k]
            target -= capacity
        else:
            raise ArithmeticError('Invalid quantile')
    # Allocate all unassigned mass to the column defining c.
    q[16] += W-sum(q)
    assert min(q) >= 0 and sum(q)==W
    overlap = sum(min(table[i][k], q[k]*mass//totals[k])
                  for k, row in enumerate(weights) for i, mass in enumerate(row))
    lower = F(rate, W)-c
    upper = 1-F(overlap, W)
    print('Null score, observed lower, exchangeable TV bounds',
          float(c), float(F(rate, W)), float(lower), float(upper))
    assert F('.48311292') < lower <= upper < F('.48311294')


def main():
    table = joint()
    counts = [sum(col) for col in zip(*table)]
    lost = W-sum(counts)
    print('Missing mass upper', lost/W)
    assert 0 <= lost < F('1e-12')*W
    thermal(counts, lost)
    product(counts, lost)
    exchangeable(table)
    early = sum(i*sum(row) for i,row in enumerate(table))
    late = sum((k-i)*v for i,row in enumerate(table) for k,v in enumerate(row))
    for value, target in [(early,'2.32205716'),(late,'7.62148097')]:
        assert abs(F(value, W)-F(target))+HALF*F(lost,W) < F('1e-8')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    main()
