"""One normal incident channel, one pole, two inelastic continua.
Run with assertions enabled. Optional argument gives a new table path.
"""
import cmath
import csv
from math import atan, cos, exp, expm1, fsum, isclose, pi, sin, sqrt
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent


def scattering_checks():
    # The four components represent chi, two disjoint pair bins and wall radiation.
    # Positive widths include all phase space. The background phases are arbitrary.
    phase = [cmath.exp(1j*t) for t in (-pi/4, -1.2, -2.2, 0.)]
    for widths in ((2., .3, .7, 1.), (.24, .5, .2, 1.), (1., 0., 0., 0.)):
        v = [sqrt(g) for g in widths]
        gamma = sum(widths)
        for delta in (-1.9, -.3, 0., .03, 2.):
            z = gamma/2 - 1j*delta
            cols = [[phase[i]*phase[j]*((i == j)-v[i]*v[j]/z)
                     for i in range(4)] for j in range(4)]
            for i, a in enumerate(cols):
                for j, b in enumerate(cols):
                    assert abs(sum(x.conjugate()*y for x, y in zip(a, b))
                               - (i == j)) < 2e-15
                    assert abs(a[j]-b[i]) < 1e-15
            r, p, q, h = (abs(y)**2 for y in cols[0])
            scale = widths[0]/abs(z)**2
            assert abs(p+q - scale*(widths[1]+widths[2])) < 2e-15
            assert abs(h - scale*widths[3]) < 2e-15
            if delta == 0 and widths[0] == 2.:
                assert r < 1e-29 and abs(h-.5) < 1e-15
            # One occupied port. Test the local balance with stored coherence,
            # including both gain from and release into the incident channel.
            f, a = .8-.13j, .6*cmath.exp(1j*delta)
            da = v[0]*f-gamma*a/2
            current = abs(f)**2-abs(f-v[0]*a)**2-sum(widths[1:])*abs(a)**2
            assert abs(current-2*(a.conjugate()*da).real) < 2e-15
    # Direct solution of the harmonic wall equations with a local sample loss.
    # M = 1 and the real shift cancels at the design frequency.
    K, lam = 1., .2
    other = lam**2/(1+K*K)
    mass2 = 1 + K*other
    for w in (.7, .98, 1., 1.02, 1.3):
        z = 1j*w-K
        d0 = mass2-w*w-1j*w*other
        s = -2j*w*lam/(z*d0+lam*lam)
        r = (1j*w+K+lam*s)/z
        assert abs(d0*s+lam*(1+r)) < 1e-14
        assert abs(abs(r)**2+other*abs(s)**2-1) < 1e-14
        g = lam**2/(K*K+w*w)
        assert abs(r*z/(1j*w+K)-1-2j*w*g/(d0+lam*lam/z)) < 1e-14
        if w == 1:
            assert abs(r) < 2e-15

    # Hold the three vertices and chi boundary coefficient fixed, with the
    # bare mass adjusted to keep the pole at the same real frequency.
    with (HERE/'decay.csv').open(newline='') as fp:
        widths = {float(row['h']): float(row['width_ratio']) for row in csv.DictReader(fp)}
    z = widths[1.]/widths[.1]
    gamma = 2+z+1
    fractions = ((1-4/gamma)**2, 8*z/gamma**2, 8/gamma**2)
    assert abs(sum(fractions)-1) < 1e-15
    assert tuple(round(f, 6) for f in fractions) == (.107870, .009759, .882371)
    print('Line-center fractions at h=1 after matching h=0.1', *fractions)


def least_reflection(X):
    """Smallest possible integrated elastic fraction for duration X."""
    lo, hi = 0., pi/X
    for _ in range(70):
        q = (lo+hi)/2
        if X*q < 2*atan(1/q):
            lo = q
        else:
            hi = q
    return q*q/(1+q*q)


def raised_sine(u):
    return sin(pi*u)**4 if 0 < u < 1 else 0.


def bump(u):
    return exp(4-1/(u*(1-u))) if 0 < u < 1 else 0.


def asymptotic(shape):
    """Integral of squared derivative divided by integral of squared input."""
    if shape == raised_sine:
        return 16*pi*pi/7
    grid = [i/16384 for i in range(1, 16384)]
    return (fsum((shape(u)*(1-2*u)/(u*(1-u))**2)**2 for u in grid)
            / fsum(shape(u)**2 for u in grid))


def exact_sine(X):
    """Normalized sin^4, integrated elastic fraction and energy still stored."""
    a = (2*pi/X)**2
    p0 = sqrt(2/(35*X))*12*a*a/((1+a)*(1+4*a))
    factor = -expm1(-X)
    R = (16*a/(1+a)+4*a/(1+4*a))/35+p0*p0*factor
    return R, (p0*factor)**2


def pulse(shape, X, n):
    """Fourth-order Runge-Kutta plus exact exponential release after turn-off."""
    h = X/n
    A, f = 0., shape(0.)
    incoming, reflected, converted, moment = [], [], [], []
    for i in range(n):
        m, g = shape((i+.5)/n), shape((i+1)/n)
        t = (i-n/2)*h
        # Each stage stores incident amplitude, reflected amplitude and wall state.
        r1 = f-A
        B = A+h*r1/2
        r2 = m-B
        C = A+h*r2/2
        r3 = m-C
        D = A+h*r3
        r4 = g-D
        incoming.append((f*f+4*m*m+g*g)*h/6)
        reflected.append((r1*r1+2*(r2*r2+r3*r3)+r4*r4)*h/6)
        converted.append((A*A+2*(B*B+C*C)+D*D)*h/6)
        moment.append((t*A*A+(2*t+h)*(B*B+C*C)+(t+h)*D*D)*h/6)
        A += h*(r1+2*(r2+r3)+r4)/6
        f = g
    norm = fsum(incoming)
    U = A*A/norm
    R, I = fsum(reflected)/norm+U/2, fsum(converted)/norm+U/2
    shift = (fsum(moment)/norm+U*(X+1)/4)/I
    return R, I, U, shift


def solve():
    refinement = balance = sine_error = 0.
    rows = []
    for shape in (raised_sine, bump):
        coef = asymptotic(shape)
        for X in (.25, 1., 4., 16., 32., 64., 128., 256.):
            coarse = pulse(shape, X, 4096)
            fine = pulse(shape, X, 8192)
            R, I, U, shift = fine
            refinement = max(refinement, *(abs(x-y) for x, y in zip(coarse, fine)))
            balance = max(balance, abs(1-I-R))
            if shape == raised_sine:
                exact_R, exact_U = exact_sine(X)
                sine_error = max(sine_error, abs(R-exact_R), abs(U-exact_U))
            floor = least_reflection(X)
            assert floor < R < min(1., coef/X**2)
            assert 0 < U < 1 and 0 < shift < 1
            if X == 256:
                assert abs(X*X*R/coef-1) < .002 and abs(1-shift) < .001
            rows.append(dict(shape=shape.__name__, X=X, min_elastic=floor,
                             elastic=R, pair=I/2, heat=I/2, stored_at_end=U,
                             mean_delay=shift, scaled_elastic=X*X*R, limit=coef))
    print('Max refinement change', refinement, 'balance error', balance,
          'sine error', sine_error)
    assert refinement < 1e-10 and balance < 1e-11 and sine_error < 1e-11
    return rows


def main():
    scattering_checks()
    X = 2*sqrt(99)*atan(sqrt(99))
    print('Necessary duration for 1% elastic', X)
    assert abs(least_reflection(X)-.01) < 1e-15
    for duration in (.25, 1., X, 64.):
        floor = least_reflection(duration)
        q = sqrt(floor/(1-floor))
        def eigenmode(u):
            return cos(q*duration*(u-.5))
        assert abs(pulse(eigenmode, duration, 8192)[0]-floor) < 1e-11
    rows = solve()
    if len(sys.argv) == 2:
        with Path(sys.argv[1]).open('x', newline='') as f:
            out = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator='\n')
            out.writeheader()
            out.writerows(rows)
    elif len(sys.argv) == 1:
        with (HERE/'resonance.csv').open(newline='') as f:
            for row, old in zip(rows, csv.DictReader(f), strict=True):
                assert row['shape'] == old['shape'] and old.keys() == row.keys()
                for key in row.keys()-{'shape'}:
                    assert isclose(row[key], float(old[key]), abs_tol=1e-12,
                                   rel_tol=1e-8), (key, old[key], row[key])
        print('Scattering and pulse checks passed')
    else:
        raise SystemExit('usage: python3 -IB resonance.py [new.csv]')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Keep assertions enabled')
    main()
