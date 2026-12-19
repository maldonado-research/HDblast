"""Minimum tidal norm for one scalar endpoint with freely prescribed E and M.

Run python3 -I -B tides.py. Only the Python standard library is needed.
The terminal target is X(T)=1 from X(0)=1 with all other reduced states
initially zero. This is a numerical control problem on the surface. The
minimizing traces need not be compatible with a bulk Einstein solution.

The reduced system in response.md supplies the continuous adjoint p,
with p_X(T)=1 and the other terminal components zero. In the inner product
weighted by (1,lambda), the endpoint gradient with respect to (E,M) is
k = (p_theta - d p_speed / D, -p_speed / D). If I = ||k||^2, then
X(T) = p_X(0) + <k,(E,M)>. The nearest control attaining X(T)<=1 is
-(p_X(0)-1) k / I. The forward test uses the original curvature equations
in intrinsic.md and evolves the background density as an extra variable.
"""
from math import cosh, exp, fsum, inf, sinh, sqrt


e = 9/5
A = sqrt(1+e**2)
a, c = e/A, A/e
d, g = c-a, 3*c-a
lam, D = 8/e**2, 5/e**2
s2 = D-1/A**2
s = sqrt(s2)
B = (3*c+a)*D
sigma0 = (A-sqrt(A*A-8/e**2))/(2*e)


def critical(T):
    N = sqrt((sinh(2*s*T)/(4*s)-T/2)/s2)
    return D*(cosh(s*T)-1)/(sqrt(d*d+lam)*N)


def rk4(rhs, y, t, dt):
    def add(scale, derivative):
        return tuple(u+scale*v for u, v in zip(y, derivative))

    k1 = rhs(t, y)
    k2 = rhs(t+dt/2, add(dt/2, k1))
    k3 = rhs(t+dt/2, add(dt/2, k2))
    k4 = rhs(t+dt, add(dt, k3))
    return add(dt/6, (i+2*j+2*k+l for i, j, k, l in zip(k1, k2, k3, k4)))


def kernel(p):
    return p[3]-d*p[1]/D, -p[1]/D


def check_profiles(T, dt, profile, free):
    """Check the two impulse kernels H and w on the reverse-time grid."""
    def integral(f):
        # Composite Simpson rule on the half-step grid.
        return dt/6*fsum((1 if i in (0, len(profile)-1) else 2+2*(i % 2))
                         * w*f(T-i*dt/2) for i, (H, w) in enumerate(profile))

    J = B*integral(lambda t: 1)
    baseline = cosh(s*T)+B*integral(lambda t: cosh(s*t))
    H0 = sinh(s*T)/s+B*integral(lambda t: sinh(s*t)/s)
    tol = 1e-10
    if max(abs(free-baseline), abs(profile[-1][0]-H0)) > tol:
        raise ArithmeticError('Impulse kernel identity')
    for i, (H, w) in enumerate(profile):
        S = sinh(s*i*dt/2)/s
        if not (-tol <= w <= .04*S+tol and S-tol <= H <= (1+J)*S+tol):
            raise ArithmeticError('Impulse kernel bound')


def minimum(T, modes, steps):
    """Modes are pairs of response time and gain. Use zero or inf for limits."""
    if not (all(t >= 0 and h > 0 for t, h in modes)
            and abs(fsum(h for t, h in modes)-1) < 1e-14):
        raise ValueError('Mode data')
    instant = fsum(h for t, h in modes if t == 0)
    rates = [(1/t, h) for t, h in modes if 0 < t < inf]

    # Reverse time r=T-t. Forward response states are -delta z_i.
    def adjoint(r, p):
        X, speed, y, theta, q, integral, *markers = p
        sigma = g/(8+(g/sigma0-8)*exp(g*(T-r)))
        b = g/2+4*sigma
        R = speed+3*c*theta+q
        dy = (instant*R+sum(u*z for (u, _), z in zip(rates, markers)))/4
        dz = (h*R-u*z for (u, h), z in zip(rates, markers))
        E, M = kernel(p)
        return s2*speed+B*theta, X, dy, y-2*q, lam*theta/2+b*q, E*E+lam*M*M, *dz

    # Half steps supply the terminal gradient at every forward RK stage.
    dt = T/steps
    p = (1., 0., 0., 0., 0., 0.)+(0.,)*len(rates)
    kernels = [kernel(p)]
    profile = [(p[1], p[3])]
    for i in range(2*steps):
        p = rk4(adjoint, p, i*dt/2, dt/2)
        kernels.append(kernel(p))
        profile.append((p[1], p[3]))
    free, integral = p[0], p[5]
    check_profiles(T, dt, profile, free)
    scale = (1-free)/integral
    norm = (free-1)/sqrt(integral)
    controls = [(scale*E, scale*M) for E, M in reversed(kernels)]

    # Independent forward variables are kappa, b_K, nu, theta, q and delta z_i.
    # Every forward stage coincides with a stored half-step control.
    def forward(t, state):
        kappa, mixed, nu, theta, q, sigma, cost, *markers = state
        E, M = controls[round(2*t/dt)]
        F = instant*nu/4+sum(h*z for (_, h), z in zip(rates, markers))
        j = g-8*sigma
        dk = -lam*mixed-d*theta
        dm = F-kappa-d*q/2+M
        dtheta = lam*q/2+(3*c+a)*kappa-3*c*F+E
        dq = (8*sigma+j/2)*q-2*theta-F
        dz = (u*(nu/4-z) for (u, _), z in zip(rates, markers))
        return dk, dm, -theta, dtheta, dq, -sigma*j, E*E+lam*M*M, *dz

    state = (D, 0., 0., 0., 0., sigma0, 0.)+(0.,)*len(rates)
    for i in range(steps):
        state = rk4(forward, state, i*dt, dt)
    return free, norm, state[0]/D, sqrt(state[6])


def main():
    cases = [('none', [(inf, 1.)]), ('10', [(10., 1.)]), ('1', [(1., 1.)]),
             ('0.1', [(.1, 1.)]), ('0.01', [(.01, 1.)]), ('instant', [(0., 1.)]),
             ('split', [(.1, .5), (1., .5)])]
    print('Single times and an equal split between 0.1 and 1')
    for T in (.43696943498694177, .78910003014914645, .8):
        limit = critical(T)
        print(f'T={T:.15g}, lower bound {limit:.12f}')
        print('Response   free X(T)     minimum norm    excess       X(T)-1    norm error')
        changes = []
        for label, modes in cases:
            coarse = minimum(T, modes, 256)
            fine = minimum(T, modes, 512)
            free, norm, final, measured = fine
            changes.append(max(abs(x-y) for x, y in zip(coarse, fine)))
            if not (max(abs(final-1), abs(norm-measured)) < 1e-9 and norm >= limit-1e-10):
                raise ArithmeticError('Forced endpoint or norm check')
            if label == 'none' and max(abs(free-cosh(s*T)), abs(norm-limit)) > 1e-10:
                raise ArithmeticError('No-response equality')
            print(f'{label:8} {free:.12f} {norm:.12f} {norm-limit: .4e} '
                  f'{final-1: .3e} {measured-norm: .3e}')
        if not max(changes) < 1e-8:
            raise ArithmeticError('Grid refinement')
        print(f'Maximum change from 256 to 512 steps {max(changes):.3e}')


if __name__ == '__main__':
    main()
