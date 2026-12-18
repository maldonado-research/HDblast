"""Check the coupled emitter response in emitter proper time.

Python 3.10+ with mpmath 1.3.0. Run python3 -I -B check_clock.py.
The emitter and receiver events in each state lie on the same outgoing
ray. The initial state pairs emitter launch with first arrival at the wall.
The grid comparison is a numerical check without rigorous error bounds.
"""
from mpmath import mp


def first_light(e, B):
    """Inverse wall radius q on the first ray, from the vacuum gap delay."""
    delay = mp.quad(lambda r: 1/(1+r*r-8/r**2), [e, 2])

    def integrand(q):
        H = mp.sqrt(B*B-1-q*q+8*q**4)
        return 1/((B+H)*H)

    def residual(q):
        return mp.quad(integrand, [q, mp.mpf(1)/2])-delay

    q = mp.findroot(residual, (mp.mpf(1)/3, mp.mpf(1)/2))
    if not (2 < 1/q < 6 and abs(residual(q)) < mp.mpf('1e-35')):
        raise ArithmeticError('First arrival')
    return q


def extrapolate(f, y, step, levels):
    """Modified midpoint with polynomial extrapolation in substep size squared."""
    initial = f(y)
    previous = []
    for i in range(1, levels+1):
        h = step/(2*i)
        left = y
        mid = tuple(a+h*b for a, b in zip(y, initial))
        for _ in range(1, 2*i):
            left, mid = mid, tuple(a+2*h*b for a, b in zip(left, f(mid)))
        row = [tuple((a+b+h*c)/2 for a, b, c in zip(left, mid, f(mid)))]
        for j, earlier in enumerate(previous, 1):
            # The earlier column begins at 2*(i-j) substeps.
            scale = mp.mpf((i-j)**2)/(i*i-(i-j)**2)
            row.append(tuple(a+scale*(a-b) for a, b in zip(row[-1], earlier)))
        previous = row
    return row[-1]


def solve(e, B, q0, T, step, levels):
    g = (3+2*e**2)/(e*mp.sqrt(1+e**2))
    v0 = mp.mpf(1)/100
    A0 = mp.sqrt(1+e**2+v0**2)
    sigma0 = (A0-mp.sqrt(A0**2-8/e**2))/(2*e)
    # Evolve surface density by local conservation. Reconstruct the mass
    # from the angular jump and also integrate its flux independently.
    def rhs(y):
        r, v, z, sigma, q, Y, b, c, loss, u, eta = y
        A = mp.sqrt(1+r*r+v*v)
        D = A-2*r*sigma
        mu = r*r*(A-D)*(A+D)
        response = g+(z-mp.mpf(1)/2)  # h = 1
        J = sigma*(response-8*sigma)
        if not (0 < z < 1 and J > 0 and D > abs(v) and r*q < 1):
            raise ArithmeticError('Emitter branch')
        dv = 3*A*A/r-r-A*response
        dz = ((e/r)**3*(1-z)-z)/(2*T)
        dsigma = -6*sigma*v/r-J
        dloss = 4*r**3*J*(D+v)
        du = 1/(D+v)

        rho = B+Y*q**4
        H = mp.sqrt(rho**2-1-q*q+mu*q**4)
        x = H+rho
        deta = x*du
        dq = -H*deta
        dY = dloss/(2*x)
        db = dY+(4*c-2*b)*deta
        dc = (-4*b-2*c)*deta
        return v, dv, dz, dsigma, dq, dY, db, dc, dloss, du, deta

    target = mp.mpf(1)/6
    tau = mp.zero
    y = (e, v0, mp.mpf(1)/2, sigma0, q0, *(mp.zero for _ in range(6)))
    while tau < 1:
        end = extrapolate(rhs, y, step, levels)
        if end[4] <= target:
            break
        y = end
        tau += step
    else:
        raise ArithmeticError('Missing wall crossing')

    # Locate q = 1/6 using a fresh shortened step for each Newton iterate.
    dt = step*(y[4]-target)/(y[4]-end[4])
    for _ in range(8):
        if not 0 < dt <= step:
            raise ArithmeticError('Crossing outside the final step')
        end = extrapolate(rhs, y, dt, levels)
        residual = end[4]-target
        if abs(residual) < mp.mpf('1e-32'):
            break
        dt -= residual/rhs(end)[4]
    else:
        raise ArithmeticError('Crossing failed to converge')

    r, v, z, sigma, q, Y, b, c, loss, u, eta = end
    mu = 4*r**3*sigma*(mp.sqrt(1+r*r+v*v)-r*sigma)
    if not (0 < mu < 8 and Y > 0 and b*b+c*c <= Y*Y):
        raise ArithmeticError('Final state')
    return r, v, z, mu, Y, (Y-b)/2, tau+dt, u, eta, mu+loss-8


def main():
    from pathlib import Path
    from runpy import run_path
    # Load the standard solver only for a final comparison of the outputs.
    wall = run_path(str(Path(__file__).resolve().with_name('evolve.py')))['solve']
    with mp.workdps(50):
        e, B = mp.mpf(9)/5, mp.mpf(9)/8
        q0 = first_light(e, B)
        print('First arrival radius', mp.nstr(1/q0, 24))
        print('Proper-time step and extrapolation levels change from 1/20 and 10 to 1/40 and 12')
        W = 3/e**2+1/(1+e**2)
        d = W-3*mp.sqrt(1+e**2)/(4*e)
        optimal = 2*mp.sqrt(d)/(W+d)
        for T in (mp.mpf('0.1'), optimal, mp.one):
            low = solve(e, B, q0, T, mp.mpf(1)/20, 10)
            high = solve(e, B, q0, T, mp.mpf(1)/40, 12)
            print('T =', mp.nstr(T, 18), 'at wall radius 6')
            labels = ('r', 'v', 'z', 'mass', 'Y', 'visible Y', 'emitter time',
                      'retarded duration', 'conformal exposure', 'mass residual')
            for label, value in zip(labels, high, strict=True):
                print(label, mp.nstr(value, 22))
            delta = max(abs(a-b) for a, b in zip(low, high))
            print('Maximum change under refinement', mp.nstr(delta, 5))
            if not max(delta, abs(high[-1])) < mp.mpf('1e-20'):
                raise ArithmeticError('Refinement or mass check')
            row = wall(1., float(T), .01, 1024)[0]
            direct = row.r, row.v, row.z, row.mu, row.Y, row.visible, row.tau, row.u, row.eta
            error = max(abs(a-b) for a, b in zip(high[:-1], direct, strict=True))
            print('Difference from radius integration', mp.nstr(error, 6))
            if error > mp.mpf('1e-12'):
                raise ArithmeticError('Solver disagreement')


if __name__ == '__main__':
    main()
