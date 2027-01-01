"""Finite radiation intervals on a closed shell. Standard library, no output files."""
from argparse import ArgumentParser
from csv import DictReader
from decimal import Decimal as D, localcontext
from math import exp, log, sqrt
from pathlib import Path

# Recorded cutoff, in order N, phi, v, r and m. The constraint fixes H.
CUT = ('67.88191582735287', '4.717836197379152e-08', '2.2275710985377406e-08',
       '1.006873663844331e-06', '0.5465708034089942')


def durations(lam, b):
    """Durations for pure radiation, no net sink, and unrestricted exchange."""
    a, invB = (1-b)/b, (1-lam).sqrt()
    h0 = (a*a-lam).sqrt()
    hi = a+h0
    lo = lam/hi

    def ratio(z):
        return (2*z+z*z+lam)/(1+z+invB)**2

    def falling(start):
        return (ratio(start)/ratio(lo)).ln() / (4*b*invB)

    # Unique maximum. The positive stationary root is rationalized.
    c = a-b*h0*h0/2
    h = min(h0, 2*c/(1+(1+6*b*c).sqrt()))
    zs = a+h
    zt = a-h if h < h0 else lo
    w = b*(h0*h0-h*h)/2
    pure = (hi/lo).ln()/4
    one = ((zs-w)/(zt-w)).ln()/4 + falling(zt)
    free = falling(hi)
    assert pure <= one+D('1e-80') and one <= free+D('1e-80')
    assert abs(2*(zs-w)-b*(2*zs+zs*zs+lam)) < D('1e-90')
    assert abs(2*(zt-w)-b*(2*zt+zt*zt+lam)) < D('1e-90')
    if h < h0:
        assert abs(zt-w-2*b*h*h) < D('1e-90')
    else:
        assert zt-w >= 2*b*h*h and w == 0
    return pure, one, free


def threshold(duration, b, mode):
    """Invert monotonically decreasing durations using lambda = 1 - B^(-2)."""
    a = (1-b)/b
    lo, hi = D(0), min(a*a, 8*a*a*(-4*b*duration).exp())
    assert durations(hi,b)[mode] < duration
    for _ in range(128):
        mid = (lo+hi)/2
        if durations(mid,b)[mode] < duration:
            hi = mid
        else:
            lo = mid
    assert durations(lo,b)[mode] >= duration > durations(hi,b)[mode]
    assert (hi-lo) < D('1e-34')*lo
    if mode == 0:
        # Algebraic inversion for pure radiation.
        d = (-4*duration).exp()
        assert lo <= 4*a*a*d/(1+d)**2 <= hi
    s = (1-hi).sqrt()
    return hi/(s*(1+s))


def comparison():
    with localcontext() as ctx:
        ctx.prec = 150
        b = D('.99')
        for duration in [D(2).ln(),D(10),D(59)]:
            roots = [threshold(duration,b,i) for i in range(3)]
            assert roots[0] <= roots[1] < roots[2]
            if duration < 1:
                assert roots[0] == roots[1]
            print(f'D = {duration:.6f}, B-1', *(f'{x:.13e}' for x in roots))


def numerical_check():
    """Independent direct quadrature and a scan over possible starting densities."""
    b = .99
    a = (1-b)/b
    for lam in (5.e-5, 4.e-6, 1.e-8, 2.e-20):
        h0 = sqrt(a*a-lam)
        lo = lam/(a+h0)
        c = a-.5*b*h0*h0
        optimum = min(h0, 2*c/(1+sqrt(1+6*b*c)))
        target = [float(t) for t in durations(D(str(lam)),D('.99'))]

        def integral(start, mode, count):
            # Integrate in log z to resolve the fall over many decades.
            def value(z):
                r = b*(2*z+z*z+lam)/2
                if mode == 0:
                    r = z
                if mode == 1:
                    stored = b*(h0*h0-(start-a)**2)/2
                    r = max(r, z-stored)
                return z/(4*r)
            delta = log(start/lo)/count
            return delta*sum(value(lo*exp((i+.5)*delta)) for i in range(count))

        starts = [a+h0, a+optimum, a+h0]
        errors = [abs(integral(s,i,65536)-target[i]) for i,s in enumerate(starts)]
        assert max(errors) < 3e-9, errors
        best = max(integral(a+h0*i/96,1,4096) for i in range(97))
        assert -1e-6 < target[1]-best < 1e-4, (lam,best,target[1])
        print(f'lambda {lam:g}, quadrature max error {max(errors):.4g}, grid gap {target[1]-best:.4g}')


def continuation(cut):
    """Verify numerical margins at the cutoff and bound curvature events."""
    with localcontext() as ctx:
        ctx.prec = 150
        n, x, v, r, m = map(D,cut)
        k = (-2*n).exp()/4
        u = m*k*k
        t = (40*x).exp()
        S = v*v/2+D('.1')*((t-1)/(t+1))**2
        eta = S/r
        alpha = k/(2*r)
        assert 0 < S < D('1e-13') and D('1e-6') < r < D('1.01e-6')
        assert 0 < alpha < D('1.5e-54') and 0 <= u/(2*r) < D('1e-100')
        cap = D('1.011e-6')
        H, gamma, beta = D('.0015'),D('.05'),D('.025')
        assert 2*cap+cap**2 + 2*cap*D('1e-100') < H*H
        slope = 1-D('.001')**2
        assert D('.1')*(D('.001')*slope)**2 > D('1e-13')
        assert 80*slope*slope > 79 and 2*slope > D('1.99')
        assert beta/D(79).sqrt() < D('.003')
        rate = min(2*(gamma-beta),D('1.99')*beta)-beta*(3*H+gamma)/D(79).sqrt()
        assert rate > D('.049')*D('1.003')
        assert D('1.003')/D('.997') < D('1.007')
        assert D('.049') - 4*H == D('.043')
        loss = D('1.007')*H/D('.043')
        assert 2*loss < D('.071') and 4*loss < D('.141')
        assert (1+D('1.007e-7'))*(1+cap/2) + D('1e-100') < 1/D('.999999')
        assert D('1.01e-6')/2*(-4*D(59)).exp()*(1+D('1.141e-7'))**2 + D('1e-100') < D('2e-100')
        print(f'From the cut S/r = {eta:.15e}, k/(2r) = {alpha:.15e}')
        for f, name in [(D(101),'one percent'),(D(1),'turnaround')]:
            lower = ((1+D('.929')*eta)/(f*alpha)).ln()/2
            upper = ((1+D('1.141')*eta+D('2e-100'))/(f*alpha)).ln()/2
            universal = -(D('1.5e-54')*f).ln()/2
            assert lower > universal > 59 and lower < upper < lower+D('1e-8')
            if f == 101:
                assert D('59.70974617') < lower < upper < D('59.70974619')
            else:
                assert D('62.01730643') < lower < upper < D('62.01730645')
            print(f'{name}   cut-region lower {universal:.11f}   recorded [{lower:.13f}, {upper:.13f}]')
        # In x=alpha exp(2n), the nearly constant scaled energy has tiny slope.
        x0 = D('1e-20')
        assert D('1.5e-54')*D(76).exp() < x0
        term = 4*D('1.007e-7')*(-D('.043')*38/H).exp()*(1+cap)
        quad = 2*D('1.01e-6')*D(-152).exp()*(1+D('1.141e-7'))**2
        slope = (term+quad)/(2*x0)
        assert slope < D('1e-50')
        assert (1+D('1.141e-7'))*(1+cap/2)+D('1e-100') < 2
        scale = alpha*(2*r).sqrt()
        low = ((1+D('.929')*eta).sqrt()-D('1e-19'))/scale
        high = ((1+D('1.141')*eta+D('2e-100')).sqrt()+D('1e-19'))/scale
        assert D('5.1945200e56') < low < high < D('5.1945202e56')
        assert 2*x0 + 10*slope < D('1e-19')
        assert 1-(D(100)/101).sqrt() < D('.005')
        print(f'Time from cut to turn in AdS units [{low:.11e}, {high:.11e}]')
        print('Fraction of time to turnaround at 1 percent', f'{1-(D(100)/101).sqrt():.13f}')
        print('Log growth left at 1 percent', f'{D(101).ln()/2:.13f}')


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('events', nargs='?', type=Path, help='optional path to the study events.csv')
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit('Enable assertions')
    if args.events:
        with args.events.open(newline='') as stream:
            saved = next(row for row in DictReader(stream) if row['event']=='cut')
        assert [D(saved[k]) for k in ('N','phi','v','r','m')] == list(map(D,CUT))
    comparison()
    with localcontext() as context:
        context.prec = 120
        numerical_check()
    continuation(CUT)
