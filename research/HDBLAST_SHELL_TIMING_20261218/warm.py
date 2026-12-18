"""Finite-radius warm-start checks. Python 3 standard library, no files needed."""
from math import exp, log, sqrt


B = 1 + 1/8
A0, AF = 2., 6.
MU0, R0 = 8., 1/8
T = log(AF/A0)


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def free(N):
    """Free continuation from N=0 with no transfer."""
    a = A0*exp(N)
    u = MU0/a**4
    R = R0*exp(-4*N)
    H = sqrt((B+R)**2-1-a**-2+u)
    x = B+R+H
    return R, H, x, a**-2-4*x*R-2*u


def optimum():
    """First free zero of F, clipped to the observation interval."""
    if free(0)[3] >= 0:
        return 0.
    if free(T)[3] <= 0:
        return T
    lo, hi = 0., T
    for _ in range(60):
        mid = (lo+hi)/2
        if free(mid)[3] < 0:
            lo = mid
        else:
            hi = mid
    return (lo+hi)/2


def final_after_jump(N):
    """Drain the mass at N at fixed x, then dilute the resulting radiation."""
    _, _, x, _ = free(N)
    a = A0*exp(N)
    return ((x+(1+a**-2)/x)/2-B)*exp(-4*(T-N))


def pulse(Nstar, width, steps):
    """RK4 for R,H during an incoming null pulse of width 'width' in N.

    Use v in [0,1] with N=left+width*v. The mass decreases by a quintic
    smooth step. Evolve H by the acceleration equation and check the constraint.
    """
    left, right = Nstar-width/2, Nstar+width/2
    check(0 <= left < right <= T, 'pulse interval')
    R, H, _, _ = free(left)

    def rates(v, r, h):
        a = A0*exp(left+width*v)
        u = MU0*(1-v)**3*(1+3*v+6*v*v)/a**4
        sigma = B+r
        transfer = 15*MU0*v*v*(1-v)**2/(a**4*(sigma+h))
        check(min(r, h) > 0 and u >= 0, 'expanding physical branch')
        return (-4*width*r+transfer,
                width*(a**-2-4*sigma*r-2*u)/h-transfer)

    dv = 1/steps
    for j in range(steps):
        v = j*dv
        a, b = rates(v, R, H)
        c, d = rates(v+dv/2, R+a*dv/2, H+b*dv/2)
        e, f = rates(v+dv/2, R+c*dv/2, H+d*dv/2)
        g, h = rates(v+dv, R+e*dv, H+f*dv)
        R += dv*(a+2*c+2*e+g)/6
        H += dv*(b+2*d+2*f+h)/6
    check(abs(H**2-(B+R)**2+1+(A0*exp(right))**-2) < 1e-11,
          'end-of-pulse Friedmann constraint')
    return R*exp(-4*(T-right))


def verify():
    check(B*B > 1+A0**-2 and R0 > 0, 'warm start')
    photon = sqrt(2*MU0)
    Nstar = optimum()
    astar = A0*exp(Nstar)
    xstar = free(Nstar)[2]
    check(photon < astar < AF, 'distinct interior optimum')
    check(abs(astar**2-2*MU0-4*A0**4*R0*xstar) < 1e-11, 'switch equation')
    ceiling = (A0**4*R0+MU0/(2*xstar))/AF**4
    check(abs(ceiling-final_after_jump(Nstar)) < 1e-14, 'ceiling formula')
    grid = max(final_after_jump(T*i/20000) for i in range(20001))
    check(-1e-14 <= ceiling-grid < 1e-11, 'grid over single jumps')
    print('Initial-mass photon radius, best radius', photon, astar)
    print('Final R after immediate, photon, optimal and final jumps')
    print(*(f'{final_after_jump(n):.15f}' for n in (0, log(photon/A0), Nstar, T)))
    print('Width in log radius, finite-pulse final R, deficit, deficit / width^2')
    previous = None
    for width in (.1, .05, .025, .0125):
        r = pulse(Nstar, width, 2048)
        check(abs(r-pulse(Nstar, width, 1024)) < 1e-14, 'RK4 refinement')
        gap = ceiling-r
        check(gap > 0, 'finite-pulse deficit')
        if previous is not None:
            check(3.7 < previous/gap < 4.3, 'quadratic approach')
        previous = gap
        print(width, f'{r:.15f}', f'{gap:.6g}', f'{gap/width**2:.6g}')


if __name__ == '__main__':
    verify()
