"""First-light clock, two energy computations and emerging flow. Stdlib."""
from math import sqrt, fsum, isclose


def simpson(f, a, b, n):
    assert n % 2 == 0
    h = (b-a)/n
    return h/3*(f(a)+f(b)+fsum((4 if i % 2 else 2)*f(a+h*i)
                                  for i in range(1, n)))


e, B = 1.8, 9/8
f = lambda r: 1+r*r-8/r**2
H = lambda r: sqrt(B**2-f(r)/r**2)
b = sqrt(f(e))
A = sqrt(1+e*e)
Sigma = (A-b)/(2*e)
j = 3*A/e-e/A-8*Sigma


def catch(n):
    delay = simpson(lambda r: 1/f(r), e, 2, n)
    lo, hi = 2, 3
    for _ in range(48):
        r = (lo+hi)/2
        elapsed = simpson(lambda a: 1/(a*a*H(a)*(B+H(a))), 2, r, n)
        if elapsed < delay:
            lo = r
        else:
            hi = r
    return r


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("Use Python with assertions enabled")
    a = catch(1024)
    assert abs(a-catch(2048)) < 2e-13
    assert abs(a-2.4667481301482868) < 2e-13
    shift = b/(a*(B+H(a)))
    gamma = B*a/sqrt(f(a))
    speed = H(a)/B
    assert isclose(gamma**2*(1-speed**2), 1., rel_tol=1e-14)
    assert isclose(shift, b/sqrt(f(a))*gamma*(1-speed), rel_tol=1e-14)
    transfer = 2*Sigma*(e/a)**3*shift**2
    slope = j*transfer
    # Check via power in the Vaidya mass law and two-copy balance.
    power = 4*e**3*b*b*Sigma*j
    assert isclose(slope, power/(2*a**5*(B+H(a))**2), rel_tol=1e-14)
    # Divide the angular momentum equation at first order by
    # the background initial slope and by the age since arrival.
    velocity = -1/(8*j)
    assert abs(8*velocity/3+1/(3*j)) < 1e-14
    assert 0 < shift < 1 and slope > 0 and velocity < 0
    for name, value in [('radius', a), ('frequency ratio', shift),
                        ('j0', j), ('background slope', slope),
                        ('slope per unit marker', transfer),
                        ('fractional slope per unit marker', 1/j),
                        ('covariant velocity slope per unit marker', velocity)]:
        print(name, '%.13g' % value)
