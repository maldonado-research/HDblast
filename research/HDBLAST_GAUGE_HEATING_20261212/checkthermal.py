"""Independent proper-time check of the first post-cut events.

Direct radiation density, radius, expansion rate and mass. Radau collocation
restarts at both potential joins. Times are measured from the seed debit.
For delta=0 this solver follows the exactly cold branch by convention.
"""
from math import isfinite, sqrt

import numpy as np
from scipy.integrate import solve_ivp


def check(tail, delta, K):
    """Reproject the gap mass at fixed H and stop at the first decisive event."""
    a0, H0, mass, field, velocity = (tail[k] for k in ('a', 'H', 'mu', 'phi', 'u'))
    if not (0 <= delta < 1 and 0 <= K and isfinite(K) and H0 < 0 and
            velocity > 0 and a0 > 0 and mass > 0):
        raise ValueError('Check cut, seed fraction or damping')
    height, crest_field, shoulder, omega = .01272, .0012, .00003, .05
    span = sqrt(2*height)/omega

    def potential(phi):
        # Continue each smooth expression on trial steps beyond the join.
        if branch == 0:
            s = phi/crest_field
            return height*(3-2*s)*s**2, (6*height/crest_field)*s*(1-s)
        if branch == 1:
            s = (phi-crest_field)/shoulder
            d = span - shoulder*(s**3-s**4/2)
            return (omega*d)**2/2, -omega**2*d*(3-2*s)*s**2
        d = phi - (crest_field+shoulder/2+span)
        return (omega*d)**2/2, omega**2*d

    t, branch = 0., 0
    e0 = potential(field)[0] + velocity**2/2
    r0, u0 = delta*velocity**2/2, sqrt(1-delta)*velocity
    mu0 = a0**4*(H0**2+1/a0**2-e0*(2+e0))
    if not (0 < field < crest_field and a0**2 > 2*mu0 > 0):
        raise ValueError('Cut outside test region')
    # Integrated work and leakage, gap mass source, heat and fourth-root source.
    state = np.array([a0, H0, mu0, field, u0, r0, 0., 0., 0., 0.])
    errors = dict(friedmann=0., energy=0., mass=0., heat=0., root=0.)
    out = dict(crest=None, turn=None, lock=None, reverse=None,
               errors=errors, shift=mu0-mass)

    def rhs(t, z):
        a, H, mu, phi, u, r = z[:6]
        V, slope = potential(phi)
        e = V+u*u/2+r
        p = u*u/2-V+r/3
        x = phi*1e6
        b2 = 95**2/((x*x+.01)**.2*(1+(x/69)**2)**2)
        lost = b2*u*u
        # Extend the fractional power to negative trial stages only.
        rate = K*max(r, 0.)**.75 if delta else 0.
        dm = 2*a**4*(1+e-H)*lost
        return [a*H, 1/a**2-2*mu/a**4-(1+e)*(3*u*u+4*r)-lost,
                dm, u, -(3*H+b2+rate)*u-slope, rate*u*u-4*H*r,
                a**3*(3*H*p+lost), dm, a**4*rate*u*u, a*K*u*u/4 if delta else 0.]

    def join(t, z): return z[3] - (crest_field+branch*shoulder)
    def turn(t, z): return z[1]
    def lock(t, z): return z[0]**2-2*z[2]
    def reverse(t, z): return z[4]
    for event in (join, turn, lock, reverse):
        event.terminal = True
        event.direction = 1 if event in (join, turn) else -1

    for branch in range(3):
        events = (turn, lock, reverse, join) if branch == 0 else (
            (turn, lock, join) if branch == 1 else (turn, lock))
        # Use the seed density as a scale even if it is extremely small.
        small = min(r0, 1e-8) if r0 else 1e-12
        sol = solve_ivp(rhs, (t, 100.), state, method='Radau',
                        events=events, max_step=(1e-4, 1e-4, .25)[branch],
                        rtol=2e-11, atol=2e-11*np.array([
                            1., 1e-5, 1., 1e-6, 1e-5, small,
                            1e-7, 1e-8, small*a0**4, 1e-7]))
        if not sol.success or not np.isfinite(sol.y).all():
            raise ArithmeticError(sol.message)
        for a, H, mu, phi, u, r, work, gain, heat, root in sol.y.T:
            if r < 0 or a <= 0 or 1+a**-2 <= mu/a**4:
                raise ArithmeticError('Density, radius or exterior condition failed')
            e = potential(phi)[0]+u*u/2+r
            residuals = dict(friedmann=H**2+1/a**2-e*(2+e)-mu/a**4,
                             energy=a**3*e-a0**3*e0+work,
                             mass=mu-mu0-gain, heat=a**4*r-a0**4*r0-heat,
                             root=a*r**.25-a0*r0**.25-root)
            for key, value in residuals.items():
                errors[key] = max(errors[key], abs(float(value)))
        t, state = float(sol.t[-1]), sol.y[:, -1]
        hit = next((event for event, times in zip(events, sol.t_events) if len(times)), None)
        if hit is not join:
            if hit:
                out[hit.__name__] = t
            break
        if branch == 0:
            out['crest'] = t
    out.update(t=t, a=float(state[0]), r=float(state[5]), phi=float(state[3]))
    return out
