"""Radial scalar in four space dimensions. Run python3 -I -B scalar.py."""
from math import sqrt
import numpy as np

T = 1/64


def slope(r):
    """Derivative of exp(1 - 1/(1-x^2)), x=2r-3, extended by zero."""
    x = 2*r-3
    s = 1-x*x
    interior = s > 0
    out = np.zeros_like(r)
    z = s[interior]
    out[interior] = -4*x[interior]*np.exp(1-1/z)/z**2
    return out


def reference(panels):
    """Composite Gauss integration on [1,2], independent of the evolution grid."""
    x, w = np.polynomial.legendre.leggauss(16)
    r = 1+(np.arange(panels)[:, None]+(x+1)/2)/panels
    a = w*slope(r)**2/(2*panels)
    return np.array([(a*r**3).sum(), 3*(a*r**2).sum(), 4.5*(a*r).sum()])


def evolve(n, substeps=1):
    dr = 1/n
    dt = dr/substeps
    steps = round(T/dt)
    r = np.arange(n//4, 11*n//4+1)*dr
    assert steps*dt == T and 8*(steps+2)*dr < .75
    vol = r**3*dr
    f = slope(r)
    state = np.array([-f, f])

    def rhs(y):
        # The numerical support stays away from both ends throughout the run.
        grad = np.zeros_like(y)
        grad[:, 2:-2] = (y[:, :-4]-y[:, 4:]+8*(y[:, 3:-1]-y[:, 1:-3]))/(12*dr)
        grad[1] += 3*y[1]/r
        return grad[::-1]

    def step(y):
        a = rhs(y)
        b = rhs(y+dt*a/2)
        c = rhs(y+dt*b/2)
        d = rhs(y+dt*c)
        return y+(dt/6)*(a+2*b+2*c+d)

    p_history = []
    samples = {}
    e0 = (vol*f*f).sum()
    drift = 0.
    for i in range(steps+3):
        u, w = state
        energy = (vol*(u*u+w*w)).sum()/2
        drift = max(drift, abs(energy-e0)/e0)
        if abs(i-steps) <= 2:
            p_history.append(-(vol*u*w).sum())
        if 0 < i <= steps and (i & (i-1)) == 0:
            t = i*dt
            pressure = (u-w)*(u+w)/2
            j = (vol*abs(pressure)).sum()
            deficit = (vol*(u+w)**2).sum()/2
            assert 0 < deficit < energy and j > 0
            assert j*j <= deficit*(2*energy-deficit)*(1+1.e-12)
            samples[t] = [j, deficit, j/t, deficit/t**2]
        if i == steps:
            final = state.copy()
            rate = 3*(vol*(u*u-w*w)/(2*r)).sum()
        if i < steps+2:
            state = step(state)
    a, b, _, c, d = p_history
    derivative = (a-d+8*(c-b))/(12*dt)
    return final, samples, drift, derivative, rate


def distance(y, z):
    """Relative field difference, after restricting to the coarser nodes."""
    m = y.shape[1]-1
    stride = (z.shape[1]-1)//m
    r = .25+2.5*np.arange(m+1)/m
    return sqrt((r**3*(y-z[:, ::stride])**2).sum()/(r**3*y**2).sum())


def refinement(label, fields):
    changes = [distance(a, b) for a, b in zip(fields, fields[1:])]
    ratio = changes[-2]/changes[-1]
    print(label, 'relative changes', *changes, 'last ratio', ratio)
    assert 14 < ratio < 18


def main():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    target = reference(64)
    np.testing.assert_allclose(target, reference(32), rtol=1.e-11, atol=0)
    np.testing.assert_allclose(target, [23.55681057959, 42.94269631008, 40.85723388553],
                               rtol=1.e-10, atol=0)
    print('Reference E0, J/t, (E-P)/t^2', *target)
    fields = []
    print('N, peak relative energy drift, P derivative, pressure integral, difference')
    for n in (256, 512, 1024, 2048, 4096):
        field, samples, drift, derivative, rate = evolve(n)
        print(n, drift, derivative, rate, derivative-rate)
        fields.append(field)
    assert drift < 1.e-10 and abs(derivative-rate) < 1.e-7
    np.testing.assert_allclose(samples[T][:2], [.6531776894, .00978890628],
                               rtol=1.e-7, atol=0)
    print('At T, J and E-P', *samples[T][:2])
    refinement('Joint', fields)
    refinement('Space', [evolve(1024, 4)[0], evolve(2048, 2)[0], field])
    refinement('Time', [fields[1], evolve(512, 2)[0], evolve(512, 4)[0]])

    # Decrease observation time at fixed fine mesh and time step.
    _, short, _, _, _ = evolve(4096, 4)
    print('t, J/t, (E-P)/t^2, relative errors')
    for t in sorted(short, reverse=True):
        ratios = np.array(short[t][2:])
        errors = ratios/target[1:]-1
        print(t, *ratios, *errors)
    assert max(abs(errors)) < 5.e-5
    estimate = 2*ratios-np.array(short[2*t][2:])
    print('Two-point estimates', *estimate)
    assert max(abs(estimate/target[1:]-1)) < 1.e-6
    print('All radial scalar checks passed')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Use Python with assertions enabled')
    main()
