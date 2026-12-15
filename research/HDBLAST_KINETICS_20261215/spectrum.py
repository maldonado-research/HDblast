"""Massless first collisions on a moving emission band. Numerical convergence tests."""
from math import exp, expm1, pi, sqrt

import numpy as np
from scipy.integrate import solve_ivp

BETA = 1.4773856488888
G = 5.1e-7
END = .01
C = .000663201231
KAPPA = sqrt(.9996)
SMALL, LARGE = (1-KAPPA)/4, (1+KAPPA)/4
SCALE = 160*BETA/(8*pi*pi)
TC = (30*SCALE/(106.75*pi*pi))**.25
V = C*END**2
INJECTED = 8*C*(-expm1(-END)-END*exp(-END))


def solve(size, xi):
    # Fixed comoving momentum cells. Integrate the injection exactly against
    # the two linear basis functions in each cell to preserve both moments.
    k = np.geomspace(SMALL,LARGE*exp(END),size+1)
    left, right, width = k[:-1], k[1:], np.diff(k)
    inv = 1/k

    def rhs(n, pop):
        a = exp(n)
        lo = np.maximum(SMALL*a,left)
        hi = np.minimum(LARGE*a,right)
        mass = np.maximum(hi-lo,0.) * (8*C*n/a/((LARGE-SMALL)*a))
        high = mass*((lo-left)+(hi-left))/(2*width)
        power = xi*SCALE*sqrt(a)/(40*G)
        d = -power*(inv@pop)*inv*pop
        d[:-1] += mass-high
        d[1:] += high
        return d

    read = [END]
    sol = solve_ivp(rhs,(0,END),np.zeros(size+1),method='DOP853',
                    rtol=2e-10,atol=1e-26,max_step=END/64,t_eval=read)
    assert sol.success and np.min(sol.y) >= -1e-21
    out = []
    for t, pop in zip(sol.t,sol.y.T,strict=True):
        incoming = 8*C*(-expm1(-t)-t*exp(-t))
        b = C*t*t-k@pop
        d = incoming-np.sum(pop)
        assert abs(b) < 1e-9*C*t*t if xi == 0 else 0 < b < C*t*t
        assert abs(d) < 1e-9*incoming if xi == 0 else 0 < d < incoming
        out.append((b,d))
    return np.array(out)


def main():
    print('No-scattering residual',solve(512,0)[0])
    for xi in [1,14,16*pi]:
        v = [solve(size,xi)[0] for size in (512,1024,2048)]
        assert np.max(abs(v[-1]/v[-2]-1)) < 2e-5
        if xi == 16*pi:
            direct = np.array([5.812217402836e-9,4.29092807486e-8])
            assert np.max(abs(v[-1]/direct-1)) < 4e-6
            b,d = v[-1]
            c = TC*b**.25
            needed = 95.5*1.2020569031595943*c**3/(pi*pi*SCALE)
            assert 9.508 < needed/d < 9.510
            print('Required thermal count / processed count',needed/d)
        print('xi',xi,'mesh results',v)
        print('fractions',v[-1]/[V,INJECTED], 'equivalent c',TC*v[-1][0]**.25)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Keep assertions enabled.')
    main()
