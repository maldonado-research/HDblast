"""Check constants and limiting controls in broad.md, using only Python."""
from fractions import Fraction as F
from math import factorial, sqrt

E = F(9, 5)
R = F(2)
M = F(8)


def h(r):
    return 1 + r*r - M/r**2


B2 = h(E)


def constants():
    # Multiply every speed bound by b before using rational arithmetic.
    h_integral = R-E + 1/E-1/R + M*(1/R**3-1/E**3)/3
    massless = E**2*(1/E-1/R)
    massive = R-E
    assert 0 < massless < massive
    for lam in (F(35), F(63)):
        # All comparisons before dividing by b are affine in lambda.
        delta_b = (F(3, 2)*h(R)/R + F(9, 4)*h_integral
                   + lam*(1/E-1/R))/2
        alpha = (lam-F(9, 4)*B2)/(8*E**2)
        cap = lam/(8*E**2)
        assert 0 < alpha < cap and 4*massive*cap < delta_b
        floor_b = 4*(delta_b-4*massive*alpha)
        assert floor_b > 0 and floor_b**2 > F(361, 100)**2*B2
        print("eigenvalue", int(lam), "delta", float(delta_b)/sqrt(B2))
        for label, k_b in [('null', massless), ('massive allowed', massive)]:
            print(label, 'stress bound', float(4*k_b*cap)/sqrt(B2),
                  'net bound', float(4*k_b*alpha)/sqrt(B2),
                  'receiver floor', float(4*(delta_b-4*k_b*alpha))/sqrt(B2))


def moments():
    # Integrals on [0,1] of (1-t)^n t^m / n!.
    def weight(n, m):
        return F(factorial(m), factorial(m+n+1))
    assert weight(1, 3) == F(1, 20) and weight(0, 4) == F(1, 5)
    assert weight(2, 3) == F(1, 120) and weight(1, 4) == F(1, 30)
    for i in range(-100, 101):
        v = F(i, 100)
        inc = max(v, 0)
        slack = inc-(v**2+v)/2
        assert slack == abs(v)*(1-abs(v))/2
        assert (1-v**2)/4-slack == (1-abs(v))**2/4
    # Algebraic controls on the paired return estimate.
    # Assume each normal speed and |z_s-1| at most 3*elapsed here.
    for U in (F(1, 100), F(1, 1000)):
        for i in (1, 7, 10):
            w = U*i/10
            for j in (1, 4, 10):
                elapsed = w*j/10
                later = w-elapsed
                for factor in (-3, 0, 3):
                    z = 1+factor*elapsed
                    budget = w*(1-3*elapsed)-z*later*(1+3*elapsed)
                    loss = (w*w-z*later*later)/2
                    assert budget >= elapsed*(1-10*U)
                    assert loss <= (U+F(3, 2)*U**2)*elapsed
                    assert loss <= 2*U*budget


def flight(d, mass_fraction, velocity):
    """Static initial geometry. Unit emission energy. R(u) = R0 + velocity*u."""
    e, r0, b = float(E), float(R), sqrt(B2)
    m2 = mass_fraction*d*(2-d)
    ell2 = (1-mass_fraction)*d*(2-d)*e**2

    def ray(r):
        # Use outgoing energy and radial velocity in the static frame,
        # rationalizing 1/sqrt(1-h*X/b²)-1 in the light time difference.
        x = m2+ell2/r**2
        f = 1+r*r-8/r**2
        v = sqrt(1-f*x/b**2)
        return x/(b*v*(1+v)), x/(1+v)

    def integral(radius):
        steps = 128
        step = (radius-e)/steps
        value = ray(e)[0]+ray(radius)[0]
        for i in range(1, steps):
            value += (2+2*(i % 2))*ray(e+i*step)[0]
        return value*step/3

    delay = 0.
    for _ in range(12):
        delay = integral(r0+velocity*delay)
    radius = r0+velocity*delay
    assert abs(integral(radius)-delay) < 1e-14
    z = 1 + velocity*ray(radius)[1]/b
    target = (mass_fraction*(r0-e)
              + (1-mass_fraction)*e*e*(1/e-1/r0))/b
    assert abs(z-1) <= 6*d
    return abs(delay/d-target)


def run():
    constants()
    moments()
    for velocity in (0., 4.):
        for portion in (0., .5, 1.):
            errors = [flight(d, portion, velocity)
                      for d in (1e-3, 1e-4, 1e-5, 1e-6)]
            assert all(later < earlier/5 for earlier, later in zip(errors, errors[1:]))
            assert errors[-1] < 1e-6
            print("receiver slope", velocity, "mass fraction of deficit", portion,
                  "last delay slope error", format(errors[-1], ".6g"))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
