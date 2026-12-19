"""Minimum internal pressure variation for a late spherical exposure.

Python standard library. Verify the comparison constants, integrate in wall
proper time, and check the analytic emitter trajectory on each segment.
"""
from fractions import Fraction
from math import ceil, exp, factorial, sqrt

if not __debug__:
    raise RuntimeError("Enable assertions")


def comparisons():
    q = Fraction
    # Use the enclosures from the preceding radial and concavity proofs.
    assert q('2.54')+36/(2*q('1.8')**2*q('1.689')**2) < q('4.5')
    k = q('.134')/(q('1.588')*q('.463'))
    v = q('4.5')*k
    assert k < q('.183') and v < 1
    bound = sum(v**i/factorial(i) for i in range(9))+v**9/factorial(9)/(1-v/10)
    assert q('.00105')*bound < q('.0024')
    assert q('.25')-5*q('.0024') == q('.238')


e, B = 1.8, 9/8
A = sqrt(1+e*e)
g = 3*A/e-e/A
s, t1, t2 = 2.2377428738681, 3.671418026706, 4.671418026706
initial = ((A-sqrt(A*A-8/e**2))/(2*e), .40539201703575862, 0., 0., 0., 0., 0.)


def capacity(sigma):
    b = A-2*e*sigma
    return e*sigma*(g-8*sigma)/(3*b)


def exact(sigma, gap, elapsed):
    # Sigma' = 8 Sigma^2 - (g+6D) Sigma + 3AD/e in emitter proper time.
    k = g+6*gap
    v = sqrt(k*k-96*A*gap/e)
    lower, upper = (k-v)/16, (k+v)/16
    ratio = (sigma-lower)/(sigma-upper)*exp(-v*elapsed)
    return (lower-ratio*upper)/(1-ratio)


def segment(initial_state, duration, gap, n):
    steps = ceil(duration*n)
    dt = duration/steps

    def deriv(row):
        sigma, z, Y = row[:3]
        b = A-2*e*sigma
        mu = e*e*(A*A-b*b)
        H = sqrt((B+Y*z**4)**2-1-z*z+mu*z**4)
        x = H+B+Y*z**4
        clock = b*z/x
        loss = (sigma*(g-8*sigma)-3*b*gap/e)*clock
        assert loss >= -1e-14
        gain = (2*e**3*b/x)*loss
        return -loss, -z*H, gain, clock, gain*z**4, gain*z, H*Y*z

    row = initial_state
    for _ in range(steps):
        def shift(k, f):
            return tuple(y+f*dt*v for y,v in zip(row,k,strict=True))
        k1 = deriv(row)
        k2 = deriv(shift(k1,.5))
        k3 = deriv(shift(k2,.5))
        k4 = deriv(shift(k3,1.))
        row = shift(tuple(a+2*b+2*c+d for a,b,c,d in zip(k1,k2,k3,k4,strict=True)),1/6)
    sigma, z, Y, u, _, heat, work = row
    assert abs(sigma-exact(initial_state[0],gap,u-initial_state[3])) < 2e-10
    assert abs(z*Y-initial_state[1]*initial_state[2]-(heat-work)) < 2e-10
    return row


def run(n):
    history = segment(initial,s,0.,max(512,n))
    sigma = history[0]
    h = capacity(sigma)
    assert abs(history[3]-.5049094070254845) < 2e-12

    def window(fraction):
        opening = segment(history[:4]+(0.,0.,0.),t1-s,h*fraction,n)
        end = segment(opening[:4]+(0.,0.,0.),t2-t1,0.,n)
        return end[4]/(t2-t1), end[1]**4*end[2], opening[3], opening[0]

    mean, rho, u, _ = window(0.)
    assert abs(u-.65)<1e-9
    assert abs(mean/8.3978854333097e-7-1)<1e-7
    def ratio(fraction):
        return window(fraction)[0]/mean

    grid = [ratio(i/8) for i in range(9)]
    assert all(a<b for a,b in zip(grid,grid[1:]))
    assert abs(grid[-1]-1.07396202881) < 2e-8
    lo, hi = 0., 1.
    # Match the gain of the previous receiver-clock constrained optimum.
    target = 1.0568242627433
    for _ in range(40):
        mid = (lo+hi)/2
        if ratio(mid) < target:
            lo = mid
        else:
            hi = mid
    c = (lo+hi)/2
    print('step density',n,'initial Sigma, pressure range',sigma,h)
    print('fraction  D  mean flux ratio  closing density ratio  opening u  opening Sigma')
    out = []
    for fraction in (0.,.25,.5,.75,c,1.):
        value,density,u,at = window(fraction)
        values = (fraction,h*fraction,value/mean,density/rho,u,at)
        print(*(f'{v:.12g}' for v in values))
        out.extend(values)
    print('target cost / Sigma at return',c*h/sigma)
    elapsed = .65-history[3]
    disp = c*h
    print('target cost / available emitter time',disp/elapsed)
    print('Riccati rate floor',(disp+sigma-exact(sigma,disp,elapsed))/elapsed)
    return out


def pressure_envelope(history, P, n):
    """Relax the preparation using the largest possible source time per ray.

    Evolve a saturated reference, an auxiliary pressure ramp sampled by its clock,
    and an upper comparison solution for the later cap. At opening, discard the
    pressure constraint and allow an instantaneous reset to saturation.
    """
    initial_sigma = history[0]

    def field(sigma, z, Y):
        b = A-2*e*sigma
        mu = e*e*(A*A-b*b)
        H = sqrt((B+Y*z**4)**2-1-z*z+mu*z**4)
        x = B+Y*z**4+H
        return b, -z*H, b*z/x, 2*e**3*b/x

    def deriv(row):
        f,z0,y0,elapsed,aux,v,z,y,u = row
        _,dz0,k0,c0 = field(f,z0,y0)
        ref = f*(g-8*f)*k0
        pressure = initial_sigma-P*elapsed
        cap = aux-pressure
        b0 = A-2*e*aux
        raw = aux*(g-8*aux)-3*b0*cap/e
        b,dz,k,c = field(v,z,y)
        loss = max(0.,v*(g-8*v)-3*b*cap/e)*k
        return (-ref,dz0,c0*ref,k0,-max(0.,raw)*k0,-loss,dz,c*loss,k)

    row = (*history[:3],0.,initial_sigma,*history[:4])
    dt = (t1-s)/n
    for _ in range(n):
        def shift(slope, f):
            return tuple(y+f*dt*v for y,v in zip(row,slope,strict=True))
        a = deriv(row)
        b = deriv(shift(a,.5))
        c = deriv(shift(b,.5))
        d = deriv(shift(c,1.))
        row = shift(tuple(w+2*x+2*y+z for w,x,y,z in zip(a,b,c,d,strict=True)),1/6)
    assert abs(row[3]+history[3]-.65)<1e-8
    assert row[-1] <= row[3]+history[3]+1e-10
    end = segment(row[-4:]+(0.,0.,0.),t2-t1,0.,128)
    return end[4]/(t2-t1)


def ramp(n):
    history = segment(initial,s,0.,512)
    ref = 8.3978854333097e-7
    def ratio(P):
        return pressure_envelope(history,P,n)/ref
    target = 1.0568242627433
    low, high = .7, .75
    assert ratio(low)<target<ratio(high)
    for _ in range(26):
        mid = (low+high)/2
        if ratio(mid) < target:
            low = mid
        else:
            high = mid
    print('ramp steps and threshold estimate',n,(low+high)/2)
    out = [(low+high)/2]
    for P in (.18,.25,.4,.5,.7,.75,1.):
        value = ratio(P)
        out.append(value)
        print(P,f'{value:.10g}')
    return out


if __name__ == '__main__':
    comparisons()
    low, high = run(64),run(128)
    error = max(abs(a-b) for a,b in zip(low,high,strict=True))
    print('largest change',error)
    assert error < 1e-7
    a,b = ramp(384),ramp(768)
    delta = max(abs(x-y) for x,y in zip(a,b,strict=True))
    print('largest ramp change',delta)
    assert delta < 5e-6
