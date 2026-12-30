"""Clock splitting at weak launch, using vacuum geodesics and the moving wall."""
import csv
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
# Signed weights of A minus B, expressed as fractions of reflected power.
PAIR = ((F(1, 4), F(1, 2)), (F(3, 4), F(1)),
        (-F(1, 28), F(1, 5)), (-F(27, 28), F(9, 10)))


def check_algebra():
    for law, expected_a, difference in (
            (lambda m: 1, 1, 0),
            (lambda m: m, F(7, 8), 0),
            (lambda m: 1/m, F(5, 4), 0),
            (lambda m: (1-m)**2/(1+m), F(1, 24), F(1, 57))):
        assert sum(w*law(m) for w, m in PAIR[:2]) == expected_a
        assert sum(w*law(m) for w, m in PAIR) == difference
    # Check the polynomial from differentiating a p g/r^2 along a ray.
    # Scale a to 1 and subtract the common logarithmic lapse derivative.
    # After clearing r^4 the degrees in r,m,q,interaction are <= 6,1,2,1.
    for r in map(F, range(1, 8)):
        for m in (0, 8):
            h = 1+r*r-m/r**2
            for q in (0, 1, 3):
                for interaction in (0, 2):
                    v = (q-h)/2
                    logp = r+m/r**3-q/r+interaction
                    qdot = -2*q*(logp+v/r)
                    g = 2*r+(1-2*q)/r
                    gdot = (2-(1-2*q)/r**2)*v-2*qdot/r
                    actual = (interaction+logp-2*v/r)*g+gdot
                    p0 = (2*r+1/r)**2-h*(1-1/(2*r*r))
                    p1 = -6-F(15, 2)/r**2+7*m/r**4
                    expected = p0+p1*q+3*q*q/r**2+2*(2*r+1/r)*interaction
                    assert actual == expected


def dec(x):
    return D(x.numerator)/x.denominator


def integrate(u, panels, fun):
    """Composite Boole rule, exact through polynomial degree five."""
    return u*sum(w*fun(u*(4*i+j)/(4*panels))
                 for i in range(panels)
                 for j, w in enumerate((7, 32, 12, 32, 7)))/(90*panels)


def evolve(state, duration, steps, rhs):
    dt = duration/steps
    for _ in range(steps):
        def stage(slope, weight):
            return rhs(*(x+dt*y/weight for x, y in zip(state, slope)))
        a = rhs(*state)
        b = stage(a, 2)
        c = stage(b, 2)
        d = stage(c, 1)
        state = tuple(x+dt*(i+2*j+2*k+l)/6
                      for x, i, j, k, l in zip(state, a, b, c, d))
    return state


def solve(n, panels, steps):
    s, R0, m, sigma, f = D('1.8'), D(2), D(8), D('1.125'), D('0.5')
    a = 1/(1+s*s-m/s**2).sqrt()
    pair = [(dec(w), dec(mu)) for w, mu in PAIR]

    def wall(R):
        k = (sigma**2-1-1/R**2+m/R**4).sqrt()
        X = R*(sigma+k)
        XR = sigma+k+(1/R**2-2*m/R**4)/k
        return X, a*X*R*k, XR

    X0 = wall(R0)[0]
    C0 = a*X0
    predicted = (6*a*a*f*X0**3 /
                 (57*R0**4*C0*(n+1)*(n+2)*(n+3)))

    @lru_cache(None)
    def radius(v):
        return evolve((R0,), v, steps, lambda r: (wall(r)[1],))[0]

    def pulse(u, v):
        if v == 0 or v == u:
            # The launch vanishes at zero. At v=u both means agree exactly.
            return D(0)
        R = radius(v)
        X = wall(R)[0]
        total = D(0)
        for weight, mu in pair:
            p = (1+mu)/X
            ell2 = R**2*(1-mu**2)
            angular = ell2/(p*R**2)**2

            def rhs(z, d):
                return (a*(1+z*z-m*z**4-angular*d*d)/2, a*z*(1-2*m*z*z)*d)

            z, d = evolve((1/R, D(1)), u-v, steps, rhs)
            total += weight*p*R**2*z**4/d
        return f*v**n*total/(a*X)

    @lru_cache(None)
    def split(u):
        return integrate(u, panels, lambda v: pulse(u, v)) if u else D(0)

    for power in (3, 4, 5, 6):
        u = D(10)**-power
        X, speed, XR = wall(radius(u))
        lag = 2*integrate(u, panels, split)
        normalized = (2*X*split(u)+XR*speed*lag)/X0
        ratio = normalized/(predicted*u**(n+3))
        yield (n, u, predicted, normalized, ratio)


def main():
    check_algebra()
    with localcontext() as context:
        context.prec = 60
        coarse = [row for n in (1, 2) for row in solve(n, 1, 2)]
        fine = [row for n in (1, 2) for row in solve(n, 2, 4)]
        change = max(abs(a[-1]-b[-1]) for a, b in zip(coarse, fine))
        print('maximum ratio change', change)
        assert change < D('2.7e-8')
        for n, u, prediction, response, ratio in fine:
            print(n, u, 'coefficient', format(prediction, '.12g'),
                  'ratio', format(ratio, '.12g'))
            assert abs(ratio-1) < 50*u
        fields = ['N', 'U', 'leading_coefficient', 'relative_clock_response', 'ratio']
        output = [[format(x, '.17g') if isinstance(x, D) else str(x) for x in row]
                  for row in fine]
    if sys.argv[1:]:
        with Path(sys.argv[1]).open('x', newline='') as file:
            csv.writer(file, lineterminator='\n').writerows([fields, *output])
    else:
        with (HERE/'clock.csv').open(newline='') as file:
            assert list(csv.reader(file)) == [fields, *output]


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Keep assertions enabled')
    main()
