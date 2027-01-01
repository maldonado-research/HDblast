"""Checks for ceiling.md. No dependencies or output files. Run python3 -IB ceiling.py."""
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from itertools import product
from math import exp, sqrt


def exact():
    """Check both signs of J and h, including the turning-region algebra."""
    counts = dict(samples=0, negative_h=0, zero_h=0, increasing_q=0,
                  positive_J=0, negative_J=0, late=0, empty=0)
    B, q0 = F(1), F(1, 6)
    V = lambda r: (2 * B + r) * r
    grid = product((F(1, 16), F(1, 4)),
                   (F(0), F(1, 16), q0),
                   (F(1, 64), F(1, 8), F(1, 4), F(1, 2), F(3, 4)),
                   (F(-1), F(0), F(1)), (F(0), F(1, 3)),
                   (F(-1), F(1, 3), F(1)))
    # Include an exact h=0 case (C = (17/16)^2) and an empty bulk.
    extra = [(F(33, 256), F(0), F(1, 16), F(1), F(0), F(-1)),
             (F(1, 4), q0, F(1, 3), F(0), F(0), F(-1))]
    for k, r, H, J, surplus, w in list(grid) + extra:
        s, P, p = B + r, abs(J) + surplus, w * r
        x, C = s + H, 1 + k
        u = C + H**2 - s**2
        q, h = r + u/(2*x), H - u/(2*x)
        if u < 0 or q > q0:
            continue
        counts['samples'] += 1
        counts['negative_h'] += h < 0
        counts['zero_h'] += h == 0
        counts['empty'] += u == 0
        assert 2*q == x + C/x - 2*B and 2*h == x - C/x
        if h <= 0:
            assert q <= (C - B**2)/(2*B) < q0
        rn = 2*J/H - 3*(r+p)
        un = -4*u - 4*(s*J/H + P)
        Hn = (k - 2*u - 3*s*(r+p) - 2*P)/H
        En = 2*s*rn + un
        assert 2*H*Hn == En + 2*k
        assert En == -4*u - 6*s*(r+p) - 4*P <= 0
        assert En + 4*(V(r)+u) == -4*r*r - 6*s*(p-r/3) - 4*P
        qn = rn + un/(2*x) - u*(Hn+rn)/(2*x*x)
        assert H*x*qn == -(H-h)*k - h*(2*u + 3*x*(r+p) + 2*(P-J))
        assert h < 0 or qn <= 0
        counts['increasing_q'] += qn > 0
        for d in (F(1, 16), F(1, 2), F(1)):
            sd = B+d*r
            for z in (F(1, 2), F(3, 4), F(1)):
                W = V(d*r) + u*d*z
                Wn = 2*sd*d*rn + d*z*(un+4*u)
                assert Wn == d*(4*(sd-z*s)*J/H - 4*z*P - 6*sd*(r+p))
                if W > V(d*q0):
                    assert u > 0 and z*x > sd and H > r and Wn <= 0
                    counts['positive_J'] += J > 0
                    counts['negative_J'] += J < 0
            if w >= F(1, 3) and H >= r:
                Wn = 2*sd*d*(rn+4*r) + d*(un+4*u)
                assert Wn == d*(4*(sd-s)*J/H - 4*P - 6*sd*(p-r/3)) <= 0
                counts['late'] += 1
    assert min(counts.values()) > 0
    print('Rational checks', counts)


def pulse(B, width):
    """Spend m=8 in 0<=N<=width with P=J and p=-rho. Integrate rho independently."""
    q0 = .25/(B + sqrt(B*B-.75))
    V = lambda r: r*(2*B+r)

    def state(t, r):
        N = t*width
        u = .5*exp(-4*N)*(1-t)**2*(1+2*t)
        H = sqrt(B*B-1 + V(r) + u - .25*exp(-2*N))
        return H, u

    def rhs(t, r):
        H, _ = state(t, r)
        # t is the fractional progress N/width, with dm/dt = -48 t (1-t).
        return 1.5*t*(1-t)*exp(-4*t*width)/(B+r+H)

    r, step = 0., 1/512
    for j in range(512):
        t = j*step
        H, u = state(t, r)
        assert r + u/(2*(B+r+H)) <= q0 + 1e-12
        assert u+V(r) <= max(.5*exp(-4*t*width), V(q0)) + 1e-12
        a = rhs(t, r)
        b = rhs(t+step/2, r+step*a/2)
        c = rhs(t+step/2, r+step*b/2)
        g = rhs(t+step, r+step*c)
        r += step*(a+2*b+2*c+g)/6
    assert state(1, r)[1] == 0 and 0 < r < q0
    return q0-r


def q(B):
    return 1/(4*(B+(B*B-D('0.75')).sqrt()))


def tension(duration, mode):
    d = (-4*duration).exp()

    def gap(B):
        y = q(B)
        limit = {'general': D('0.5'), 'late': y*(2*B+y), 'release': y*(2*B+d*y)}[mode]
        return (B-1)*(B+1) - d*limit

    lo, hi = D(1), D('1.25')
    for _ in range(180):
        mid = (lo+hi)/2
        if gap(mid) > 0:
            hi = mid
        else:
            lo = mid
    assert gap(lo) <= 0 < gap(hi)
    return hi-1


def share_bound(duration):
    """Invert the integrated full-budget condition for 99 percent linear radiation."""
    b = D('.99')
    a = (1-b)/b
    lo, hi = D(1), 1/(1-a*a).sqrt()
    for _ in range(180):
        B = (lo+hi)/2
        h = ((B*a)**2 - (B-1)*(B+1)).sqrt()
        m, p = B*(1+a)-h, B*(1+a)+h
        limit = B/(4*b)*(((p-1)*(m+1))/((p+1)*(m-1))).ln()
        if limit > duration:
            lo = B
        else:
            hi = B
    assert abs(limit-duration) < D('1e-30')
    return hi-1


def numbers():
    with localcontext() as context:
        context.prec = 75
        for B in (D(1), D(9)/8):
            y = q(B)
            H = (B*B-D('0.75')).sqrt()
            V = y*(2*B+y)
            n = (1/(2*V)).ln()/4
            late = (1/(4*B*y)).ln()/4
            assert y < H and 2*B*y > D('0.25')
            assert 0 < n < late and V > D('0.25')
            assert abs((H-y)**2 - (B*B+V-D('1.25'))) < D('1e-72')
            if B == 1:
                assert y == D(1)/6 and abs(V-D(13)/36) < D('1e-72')
            else:
                L = B*B-1
                durations = [(D('0.5')/L).ln()/4, (V/L).ln()/4,
                             (y*((B*B+L).sqrt()+B)/L).ln()/4]
                assert 0 < durations[2] < durations[1] < durations[0] < D(2).ln()
                print('Durations', *(f'{a:.14f}' for a in durations))
                print('Growth', *(f'{a.exp():.14f}' for a in durations))
            print('B, q0, V, crossover, late', *(f'{a:.14f}' for a in (B,y,V,n,late)))
            errors = [pulse(float(B), w) for w in (.01, .005, .0025, .00125)]
            assert all(1.9 < a/b < 2.1 for a,b in zip(errors, errors[1:]))
            print('Pulse gaps', *(f'{v:.6g}' for v in errors))
        for duration in (D(2).ln(), D(10)):
            d = (-4*duration).exp()
            limits = [tension(duration,m) for m in ('general','late','release')]
            assert abs(limits[0]-((1+d/2).sqrt()-1)) < D('1e-53')
            assert 0 < limits[2] < limits[1] < limits[0]
            share = share_bound(duration)
            assert 0 < share < limits[-1]
            print('99 percent B minus one', f'{share:.12e}')
            print('B minus one', *(f'{a:.12e}' for a in limits))
            y = q(D(1))
            A = duration + (101/(4*y*(2+d*y))).ln()/2
            flatten = 4*(2*(A+duration)).exp()*y*d*(2+d*y)
            assert abs(flatten-101) < D('1e-68')
            print('Minimum preparation for one percent', f'{A:.13f}')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    exact()
    numbers()
