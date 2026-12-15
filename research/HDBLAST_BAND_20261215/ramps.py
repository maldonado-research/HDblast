"""Raised-cosine switch tests for the isolated, doubly occupied cell."""
from math import cos, pi, sin
from pathlib import Path
from runpy import run_path

base = run_path(str(Path(__file__).with_name('check.py')))
import numpy as np
from scipy.integrate import solve_ivp
from scipy.sparse.linalg import expm_multiply

RISE = (.2, 1., 2.)


def ramp(psi, h0, v, tau, up, rtol):
    """Propagate both preparations and integrate the power in each."""
    shape = psi.shape
    u0 = np.r_[psi.ravel(), 0j, 0j]

    def rhs(u, state):
        angle = pi*u/tau
        g = (1-up*cos(angle))/2
        dg = up*pi*sin(angle)/(2*tau)
        p = state[:-2].reshape(shape)
        vp = v@p
        out = np.empty_like(state)
        out[:-2] = (-1j*(h0@p + g*vp)).ravel()
        out[-2:] = dg*np.sum(p.conj()*vp, axis=0).real
        return out

    sol = solve_ivp(rhs, (0., tau), u0, t_eval=[tau], method='DOP853',
                    rtol=rtol, atol=rtol/100)
    if not sol.success:
        raise RuntimeError(sol.message)
    last = sol.y[:, -1]
    return last[:-2].reshape(shape), last[-2:].real


def smooth(omega, delta, s, ell, t, tau, n=96, rtol=2e-12):
    """Return the same means as check.py, with work from integrated power."""
    assert 0 < tau <= t
    p, e0, henv, nb, h0, v = base['prepare'](omega, 1., 1., delta, s, ell, n)
    p, rise = ramp(p, h0, v, tau, 1, rtol)
    p = expm_multiply((-1j*(t-tau))*(h0+v), p)
    p, fall = ramp(p, h0, v, tau, -1, rtol)
    return base['measure'](p, delta, e0, henv, nb, rise+fall, [],
                           max(3e-11, 100*rtol))


def main():
    residual = coarse_residual = drift = 0.
    print('omega delta T phase tau dE/4 dL/4 dA/4 dW/4 W_off/4 W_on/4')
    for omega in (3, 8):
        for delta, t in base['CASES']:
            for phase, s in base['PHASES']:
                for tau in (0., *RISE):
                    pair = []
                    for ell in (0, 1):
                        if tau == 0:
                            fine, err = base['means'](omega, 1, 1, delta,
                                                      s, ell, t)
                            coarse, err1 = fine, err
                        else:
                            args = omega, delta, s, ell, t, tau
                            coarse, err1 = smooth(*args, n=64, rtol=2e-10)
                            fine, err = smooth(*args)
                        residual = max(residual, err)
                        coarse_residual = max(coarse_residual, err1)
                        pair.append((coarse, fine))
                    pair.append(np.subtract(pair[1], pair[0]))
                    drift = max(drift, *(max(abs(a-b)) for a, b in pair))
                    off, on, change = [fine for _, fine in pair]
                    signs = np.sign([change[0], off[3], on[3]])
                    if tau == 0:
                        square_signs = signs
                    assert np.array_equal(signs, square_signs)
                    if (omega, delta, phase) == (8, 0., 'A'):
                        if tau == 0:
                            assert change[3] < -.0035
                        if tau == 2:
                            assert change[3] > .000012
                    print(omega, delta, t, phase, tau,
                          *(f'{x:+.8f}' for x in (*change, off[3], on[3])))
    assert drift < 2e-8
    print(f'max residual {residual:.3g}, coarse {coarse_residual:.3g}, '
          f'max refinement drift {drift:.3g}')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    main()
