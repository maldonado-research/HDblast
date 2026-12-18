"""An exact interval for the normalized simple cubic Watson integral.

Run python3 -I -B watson.py. Standard library only. See watson.md.
"""
from fractions import Fraction as Rational

N = 8192
LOWER = Rational("1.516386059146")
UPPER = Rational("1.516386059152")
SHIFT = Rational(3, 20)


def require(claim):
    if not claim:
        raise ArithmeticError("Watson bound failed")


def verify_algebra():
    # Polynomial identity in n and k of degree at most 4 in each.
    for n in range(2, 7):
        for k in range(5):
            d = n - k
            left = n**4 - (10*n*n - 10*n + 3)*d*d + 9*d*d*(d-1)**2
            right = 2*(2*k+1)*d*d*(3*k+3-4*n) - k**3*(3*k-4*n)
            require(left == right)

    # Difference of polynomials of degree at most 8 in n. Nine points suffice.
    for t in (Rational(0), SHIFT):
        for n in range(4, 13):
            q = 2*(n-2)**2 + t
            r = 2*n*n + n + t
            a = 2*(2*n-1)*(10*n*n - 10*n + 3)
            b = (n-1)*(2*n-1)*(2*n-3)
            residual = (a*(n-1)*q*r
                        - b*(n-2)*(2*(n-1)**2 + n-1+t)*r
                        - 36*n**4*(2*(n-1)**2 + t)*q)
            if t == 0:
                expected = 3*n*(n-1)*(n-2)*(8*n*n-27*n+7)
            else:
                expected = -Rational(3, 400)*(3520*n**4 - 13240*n**3
                                               + 11489*n*n + 619*n - 840)
            require(residual == expected)
    require(8*4 > 27 and 3520*4 > 13240 and 11489*16 > 840)
    base = Rational(1860, 36*90)
    require(Rational(4, 7) < base < (4+SHIFT/2)/(7+SHIFT/3))


def enclosure(count=N):
    """Rational endpoints for the sum through count plus a proven tail."""
    if count < 3:
        raise ValueError("Use count >= 3")
    previous, current = 1, 6
    denominator, partial = 36, 42
    for n in range(2, count+1):
        first = 2*(2*n-1)*(10*n*n - 10*n + 3)
        second = 36*(n-1)*(2*n-1)*(2*n-3)
        new, remainder = divmod(first*current - second*previous, n**3)
        require(remainder == 0 and new > 0)
        previous, current = current, new
        denominator *= 36
        partial = 36*partial + current
    bound = partial + 2*count*current
    return (Rational(bound, denominator),
            Rational(20*count*bound+3*current, 20*count*denominator))


if __name__ == "__main__":
    verify_algebra()
    lo, hi = enclosure()
    require(Rational(3, 2) < LOWER < lo < hi < UPPER < Rational(31, 20))
    print("1.516386059146 < W < 1.516386059152")
    print("Exact polynomial identities, ratio bounds and integer sums passed.")
