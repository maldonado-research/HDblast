"""Two identical outgoing Vaidya-AdS collars and a radiation wall.

Run python3 -I -B vaidya.py with the standard library. No files are written.
"""
from fractions import Fraction
from math import exp

A0, R0, H0 = 2., .05, .25
M0, M1 = 3.36, 1.28
D0 = A0*(1+R0+H0)
WIDTHS = (.01, .005, .0025, .00125, .000625, .0003125)


def mass(s):
    """Mass and derivative in s=u/width, with a smooth constant extension."""
    if s <= 0:
        return M0, 0.
    if s >= 1:
        return M1, 0.
    x, y = exp(-1/s), exp(-1/(1-s))
    shape = x/(x+y)
    slope = x*y*(s**-2+(1-s)**-2)/(x+y)**2
    return M0+(M1-M0)*shape, (M1-M0)*slope


def read_wall(a, d, m):
    """Read R and H from the angular junction and the induced metric."""
    f = 1+a*a-m/a**2
    return (d*d+f)/(2*a*d)-1, (d*d-f)/(2*a*d)


def rhs(s, state, width):
    m, ms = mass(s)
    a, d, _, _, _, _, b, r, h = state
    # Metric evolution. D=d(tau)/du, dF/dr is taken at fixed u.
    rad, hub = read_wall(a, d, m)
    tau_s = width*d
    a_s = tau_s*a*hub
    d_s = width*(d*d*(1-3*rad)-d*(a+m/a**3))
    input_energy_s = -ms/(2*d)
    work_s = rad*a*a*a_s
    # Integrate the mass balance by parts, without a mass derivative.
    correction_s = d*work_s-a**3*rad*d_s

    # Independent radiation continuity and normal-pressure equations.
    lapse = b*(1+r+h)
    dt = width*lapse
    source = -ms/(2*b**3*lapse)  # 2 J d(tau)/ds
    b_s = dt*b*h
    r_s = source-4*dt*h*r
    h_s = dt*((1-3*r)*(1+r)-1-m/b**4-h*h)-source
    return a_s, d_s, tau_s, input_energy_s, work_s, correction_s, b_s, r_s, h_s


def advance(y, k, ds):
    return tuple(v+ds*t for v, t in zip(y, k))


def solve(width, steps):
    """RK4 in scaled retarded time. Zero width means the limiting equations."""
    ds = 1/steps
    y = A0, D0, 0., 0., 0., 0., A0, R0, H0
    check = [0., 0., 0., 0.]
    for i in range(steps):
        s = i*ds
        k1 = rhs(s, y, width)
        k2 = rhs(s+ds/2, advance(y, k1, ds/2), width)
        k3 = rhs(s+ds/2, advance(y, k2, ds/2), width)
        k4 = rhs(s+ds, advance(y, k3, ds), width)
        y = tuple(v+ds*(w+2*x+2*z+t)/6 for v, w, x, z, t in zip(y, k1, k2, k3, k4))
        m, ms = mass((i+1)*ds)
        a, d, tau, input_energy, work, correction, b, r, h = y
        rad, hub = read_wall(a, d, m)
        assert 2-1.e-13 <= a < 2.1 and 1.25 < d/a <= 1.30+1.e-13
        assert M1-1.e-13 <= m <= M0 and ms <= 0 and 1+a*a-m/a**2 > 0
        assert 0 < rad < .11 and .15 < hub < .26
        used = 2*(d*a**3*rad-D0*A0**3*R0+correction)
        errors = (max(abs(a-b), abs(rad-r), abs(hub-h)),
                  abs(h*h-r*(2+r)-m/b**4+1/b**2),
                  abs(a**3*rad-A0**3*R0+work-input_energy),
                  abs(used-(M0-m)))
        check = list(map(max, check, errors))
    return (tau, a, rad, hub, input_energy, work), check


def exact():
    """Rational checks for the collar bounds and leading width dependence."""
    q = Fraction
    a, r, h, m, end = map(q, ('2', '.05', '.25', '3.36', '1.28'))
    assert tuple(map(float, (a, r, h, m, end))) == (A0, R0, H0, M0, M1)
    c = 1+r+h
    assert h*h == r*(2+r)+m/a**4-1/a**2
    gain = (m-end)/(2*a**4*c)
    assert gain == r and h-gain == q('.2')
    assert 1+q('1.5')**2-m/q('1.5')**2 > 0
    l, top = q('1.25'), q('2.1')
    low, high = q('1.016'), q('1.185')
    assert low < 1+1/top**2-m/a**4 and 1+1/a**2-end/top**4 < high
    assert l*l > high
    assert (l-high/l)/2 > q('.15') and (c-low/c)/2 < q('.26')
    assert (l+low/l)/2 > 1 and (c+high/c)/2 < q('1.11')
    assert top**2*c*q('.26') < q('1.50')
    assert top*c*(2*(c-1)**2+1/a**2) < q('1.18')
    da = (a*a*c*c-1-a*a+(m+end)/(2*a*a))/2
    dc = -a*c*(2*(c-1)**2+1/a**2)
    dr = (h-gain)*dc/c+(2*end-a*a)*da/(a**5*c)
    assert (da, dc, dr, dc-dr) == tuple(map(q, ('1.17', '-1.118', '-.2125', '-.9055')))


def main():
    if not __debug__:
        raise RuntimeError('Keep assertions enabled')
    exact()
    print('Steps, peak chart disagreement, constraint, wall energy, mass balance')
    previous = None
    for steps in (64, 128, 256, 512, 1024):
        _, checks = solve(.01, steps)
        print(steps, *checks)
        if previous:
            assert 13 < previous/checks[0] < 19
        previous = checks[0]
    assert max(checks) < 1.e-11
    print('Width, proper duration, a, R, H, input_energy, work, R slope, H slope')
    last = None
    for width in WIDTHS:
        end, checks = solve(width, 1024)
        tau, a, r, h, input_energy, work = end
        slopes = ((a-2)/width, (r-.1)/width, (h-.2)/width)
        print(width, *end, *slopes[1:])
        assert max(checks) < 1.e-11 and 0 < work < input_energy
        assert R0 < r < .1 and 0 < h < .2
        if last:
            extrapolated = tuple(2*v-u for u, v in zip(last, slopes))
        else:
            ref = (.025968116622, 2.011481420383, .097945070323, .191097465237,
                   .400468625240, .003335863606)
            assert max(abs(u-v) for u, v in zip(end, ref)) < 1.e-10
        last = slopes
    print('Two-width estimates of radius, density and H slopes', *extrapolated)
    assert max(abs(u-v) for u, v in zip(extrapolated, (1.17, -.2125, -.9055))) < 1.e-5
    limit, checks = solve(0., 1024)
    expected = 0., 2., .1, .2, .4, 0.
    assert max(checks) < 1.e-11
    assert max(abs(u-v) for u, v in zip(limit, expected)) < 1.e-11
    print('Zero-width equations', *limit)
    print('All Vaidya checks passed')


if __name__ == '__main__':
    main()
