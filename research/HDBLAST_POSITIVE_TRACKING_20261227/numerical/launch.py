"""Independent numerical launch minima with and without causal smoothing.
Requires NumPy and SciPy. Run python3 -IB launch.py with assertions enabled.
"""
from math import pi, sqrt
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import roots_legendre

e = 1.8
A = sqrt(1+e**2)
sigma_i = (A-sqrt(A*A-8/e**2))/(2*e)
g = 3*A/e-e/A
reserve = 5e-6
end = 0.1
width = 1e-5


def integrate(steps):
    """Use the balance equation directly, splitting at the full-power event."""
    def rhs(s, sigma):
        w = np.sin(5*pi*s)**2 if s < end else 1.
        return -w*sigma*(g-8*sigma)

    def solve(a, b, initial):
        sol = solve_ivp(rhs, (a,b), initial, method="DOP853", dense_output=True,
                        rtol=2e-13, atol=1e-15, max_step=end/steps)
        assert sol.success
        return sol

    ramp = solve(0.,end,[sigma_i])
    full = solve(end,end+4*width,ramp.y[:,-1])

    def state(s):
        assert np.all((0. <= s) & (s <= end+4*width))
        out = np.empty_like(s)
        early = s < end
        for sol, mask in ((ramp,early),(full,~early)):
            if np.any(mask):
                out[mask] = sol.sol(s[mask])[0]
        return out

    return state


def quadrature(order):
    """Angular nodes for both ends and lag nodes on the unit interval."""
    z, b = roots_legendre(order)
    t = (z+1)/2
    b = b/2
    u = t**9/2
    small = u + (t**3/np.cbrt(2) + 1-np.cbrt(1-u))/8
    G = np.concatenate((small,1.25-small))
    du = np.tile(b*4.5*t**8,2)
    assert abs(du.sum()-1)<2e-13

    def lag(y, smoothed):
        if not smoothed:
            return np.array([0.]), np.array([1.])
        # y is s-end. The delayed launch changes formula at delay y.
        if 0 < y < width:
            r = np.concatenate((t*y,t*(width-y)+y))
            w = np.concatenate((b*y,b*(width-y)))
        else:
            r, w = width*t, width*b
        w = w*(2/width)*np.sin(pi*r/width)**2
        assert abs(w.sum()-1)<2e-13
        return r, w/w.sum()

    return G, du, lag


def evaluate(steps, order):
    state = integrate(steps)
    G, du, lag = quadrature(order)

    def objective(y, smoothed):
        # Average currents first. Then impose the junction on their source.
        r, weights = lag(y, smoothed)
        dy = y-r
        sigma = state(end+dy)
        x = np.minimum(dy,0.)*5*pi
        off = np.sin(x)**2
        w, wp = 1-off, -5*pi*np.sin(2*x)
        J0 = sigma*(g-8*sigma)
        J = w*J0
        J0p = J*(16*sigma-g)
        Jp = w*J0p+wp*J0
        f = 1.01*J0/(800*(sigma/.10278215)**2.5)
        z = f[:,None]*G[None,:]
        cube = np.cbrt(z+1e-8)
        normal = np.sqrt(1-cube**2)
        d = ((cube**2/(1+normal))*du).sum(axis=1)
        dp = w*(1.5*g-4*sigma)*((z/(3*cube*normal))*du).sum(axis=1)
        mass = weights@sigma
        power, powerp = weights@J, weights@Jp
        gap = A-2*e*mass
        K = e/(6*gap)
        # J0(mean Sigma)-mean J = mean[(1-w)J0]+8 Var(Sigma).
        dev = sigma-mass
        variance = weights@(dev**2)
        covariance = weights@(dev*(J-power))
        drive = weights@(off*J0+J*d)+8*variance
        drivep = weights@(off*J0p-wp*J0+Jp*d+J*dp)-16*covariance
        check = mass*(g-8*mass)-power+weights@(J*d)
        assert abs(check-drive) < 2e-15
        value = 2*(K*drive-reserve)/power
        slope = (2*K*(drivep-2*e*power*drive/gap)-value*powerp)/power
        return value, slope, 16*K*variance/power

    results = []
    for smooth in (False, True):
        # Bracket a local minimum in the neighborhood of turn-on.
        def slope(u):
            return objective(u*1e-6,smooth)[1]

        offsets = np.arange(-10.,21.)
        slopes = np.array([slope(u) for u in offsets])
        assert slopes[0] < 0 < slopes[-1]
        assert np.count_nonzero(np.diff(np.sign(slopes))) == 1
        y = brentq(slope,-10.,20.,xtol=1e-11)*1e-6
        value, rate, correction = objective(y,smooth)
        assert abs(rate)<1e-12
        for step in (-1e-6,1e-6):
            assert objective(y+step,smooth)[0] > value
        results.append((end+y,value,correction))
        print('Steps, order, smoothed, age, shorter lifetime, variance term',
              steps, order, smooth, f'{end+y:.14f}',f'{value:.17f}',
              f'{correction:.8g}')
    return np.array(results)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    coarse = evaluate(24,48)
    fine = evaluate(48,96)
    print('Maximum absolute changes', np.max(abs(coarse-fine),axis=0))
    print('Smoothed minus original age and shorter lifetime',fine[1,:2]-fine[0,:2])
    assert np.all(np.max(abs(coarse-fine),axis=0) < [1e-11, 1e-14, 1e-16])
    assert .000162313989 < fine[0,1] < .000162313991
    assert 0 < fine[1,0]-end < width
    assert 5.235e-6 < fine[1,0]-fine[0,0] < 5.236e-6
    assert 3.237e-10 < fine[1,1]-fine[0,1] < 3.239e-10
    assert 2.248e-12 < fine[1,2] < 2.250e-12
    print('Relative lifetime increase in ppm',1e6*(fine[1,1]/fine[0,1]-1))
