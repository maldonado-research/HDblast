"""Independent floating-point checks for the resonator test. Python, NumPy, SciPy."""
from math import ceil, expm1, pi, sin, sqrt

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import minimize_scalar
from scipy.special import zeta


def shell():
    radius = 1.8
    a = sqrt(1 + radius**2)
    g = 3*a/radius - radius/a
    initial = (a - sqrt(a*a - 8/radius**2))/(2*radius)

    def loss(s, sigma):
        weight = sin(5*pi*s)**2 if s < 0.1 else 1.0
        return -weight * sigma * (g - 8*sigma)

    def integrate(start, end, y, grid):
        sol = solve_ivp(loss, (start, end), y, method="DOP853", t_eval=grid,
                        rtol=1e-12, atol=1e-15)
        assert sol.success
        return sol.y[0]

    start, = integrate(0, .10, [initial], [.10])
    density = integrate(.10, .10051, [start], [.10001, .10051])
    for index, sigma in enumerate(density):
        power = sigma * (g - 8*sigma)
        width = 1.01*power / (800*(sigma/.10278215)**2.5)

        def deficit(u):
            q = 1e-8 + width*(u + (u**(1/3) + 1 - (1-u)**(1/3))/8)
            return 1 - sqrt(1 - q**(2/3))

        mean, err = quad(deficit, 0, 1, epsabs=1e-14, epsrel=1e-11, limit=500)
        assert err < 2e-13
        k = radius / (6*(a - 2*radius*sigma))
        cap = 3*(k*mean - 5e-6/power)
        expected = [.00024347670676, .00024374135826][index]
        assert abs(cap - expected) < 1e-12
        print("Unsmoothed B/J ceiling at age", [.10001, .10051][index], cap)
        if index == 0:
            first = power, 1e-8 + 1.25*width
    return first


def young():
    c = 1.264
    p0, p1 = .0002435, .0002439

    def maximum(fn):
        result = minimize_scalar(lambda a: -fn(a), bounds=(1.0001, 30),
                                 method="bounded", options={"xatol": 1e-10})
        assert result.success
        return result.x, -result.fun

    def retained(a, tau):
        return -expm1(-(a-1)*.004/tau)

    # Use the worst permitted lifetime to evaluate the finite-interval factor.
    a, extra = maximum(lambda a: (1-c/a)*retained(a, p0/1.5)/(a-1))
    assert .37267 < extra < .37268 and 1.841 < a < 1.842
    print("Optimized weight and excess", a, extra)
    print("Numerical passive lifetime ceiling", p0/(1.5+extra))
    for tau, expect in zip((.00014, .00015, .00016), (.13936, .33367, .68931)):
        z = p0/tau - 1.5
        _, peak = maximum(lambda a: 1-c/a-(a-1)*z/retained(a, tau))
        assert abs(peak-expect) < 1e-5
        print("Peak work fraction lower estimate", tau, peak)
    z = p1/.00016 - 1.5
    net = 1+z-2*sqrt(c*z)-(p0-1.5*.00016)/.0005
    assert .66631 < net < .66633
    print("Integrated work fraction lower estimate at 0.00016", net)
    return extra


def mode_sum(power, q, extra):
    temperature = 1.41e6
    w = 1.8*temperature*q**(1/3)
    h = 6*pi*800/(1.8**3 * 1e30 * 24*zeta(5))

    def coefficient(stop):
        total = 0.0
        for low in range(2, stop+1, 200000):
            n = np.arange(low, min(low+200000, stop+1), dtype=float)
            x = np.sqrt(n*n-1)/w
            total += np.sum(n*n*x/np.expm1(x))
        return h*temperature*total/power

    small = coefficient(ceil(40*w))
    large = coefficient(ceil(60*w))
    assert abs(small/large-1) < 1e-11
    count = .0001*(1.5+extra)/large
    assert 36.70 < count < 36.71 and ceil(count) == 37
    print("Thermal inventory coefficient and mode count", large, count)


def wave():
    # Deterministic on-resonance example in a rotating frame. Time in units of tau.
    lifetimes = np.array([1., 2.])
    fraction = (1 - sqrt(1-1/1.25))/2
    coupling = np.sqrt(fraction/lifetimes)
    x = np.sqrt(.625)*np.exp(1j*np.array([.6, -.8]))

    def flux(b):
        j = np.sum((1-fraction)*np.abs(b)**2/lifetimes)
        r = np.sum(np.abs(x-coupling*b)**2)
        return j, r

    def rhs(s, state):
        b = state[:2]
        j, r = flux(b)
        return np.r_[coupling*x-b/(2*lifetimes), 1.25-r-j]

    sol = solve_ivp(rhs, (0, 100), np.zeros(3, complex), method="DOP853",
                    t_eval=np.linspace(0, 100, 401), rtol=1e-11, atol=1e-13)
    assert sol.success
    inventory = np.sum(np.abs(sol.y[:2])**2, axis=0)
    residual = np.max(np.abs(sol.y[2]-inventory))
    j, r = flux(sol.y[:2, -1])
    expected = 1.5/(1-fraction)
    assert residual < 1e-9 and abs(j-1) < 1e-9 and abs(r-.25) < 1e-9
    assert abs(inventory[-1]/j-expected) < 1e-9
    print("Wave energy residual and final B/(tau J)", residual, inventory[-1]/j)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    mode_sum(*shell(), young())
    wave()
