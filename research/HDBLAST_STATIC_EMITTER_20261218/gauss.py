"""Numerical reference for the saturated static emitter.

Requires Python 3.10+ and mpmath 1.3.0. Run python3 -I -B gauss.py.
Gauss collocation in N = log(a/2) uses 70 decimal digits of working
precision. The difference between two grids is an empirical check.
This standalone calculation does not use the interval Taylor solver.
"""
from mpmath import mp


def collocation(order):
    """Integrated Lagrange basis at Gauss points on the unit interval."""
    x, w = mp.gauss_quadrature(order, 'legendre')
    c = (x+mp.ones(order, 1))/2
    powers = mp.matrix([[t**j for j in range(order)] for t in c])
    integrals = mp.matrix([[t**(j+1)/(j+1) for j in range(order)] for t in c])
    return c, w/2, integrals*powers**-1


def integrate(panels, order):
    """Evolve D, Y and the two clocks. Integrate the mixing response separately."""
    e, B = mp.mpf(9)/5, mp.mpf(9)/8
    A = mp.sqrt(1+e*e)
    state = mp.matrix([[mp.sqrt(A*A-8/e**2), 0, 0, 0]])
    c, w, matrix = collocation(order)
    step = mp.log(3)/panels
    matrix *= step
    rate = mp.mpc(2, 4)
    signal = mp.mpc(0)

    for panel in range(panels):
        z = [mp.exp(-step*(panel+t))/2 for t in c]
        base = mp.ones(order, 1)*state
        stage = base.copy()
        rhs = mp.matrix(order, 4)
        for _ in range(90):
            for i, inv_a in enumerate(z):
                D, Y = stage[i, 0], stage[i, 1]
                mu = e**2*(A*A-D*D)
                sigma = B+Y*inv_a**4
                H = mp.sqrt(sigma**2+mu*inv_a**4-1-inv_a**2)
                x = H+sigma
                deta = inv_a/H
                du = deta/x
                # Differentiate mu=e^2(A^2-D^2) and use dY=-dmu/(2x).
                dD = D*(A-D)*(4*D-2*A+1/A)*du/e
                rhs[i, 0], rhs[i, 1] = dD, e**2*D*dD/x
                rhs[i, 2], rhs[i, 3] = du, deta
            update = base+matrix*rhs
            if mp.norm(update-stage, mp.inf) < mp.mpf('1e-45'):
                break
            stage = update
        else:
            raise ArithmeticError('Gauss stages failed to converge')

        # b+i v at the endpoint is the convolution of dY with
        # exp[-(2+4i)(eta_final-eta)]. This integral uses the Gauss stages.
        signal += step*mp.fsum(w[i]*rhs[i, 1]*mp.exp(rate*stage[i, 3])
                               for i in range(order))
        state += step*w.T*rhs

    D, Y, u, eta = state
    mu = e**2*(A*A-D*D)
    b = mp.re(signal*mp.exp(-rate*eta))
    visible = (Y-b)/2
    fraction = Y*(B+mp.sqrt(mp.mpf(15)/64))/4
    return mu, Y, u, eta, visible, fraction


def main():
    with mp.workdps(70):
        coarse = integrate(7, 10)
        fine = integrate(10, 16)
        labels = ('mass', 'total Y', 'retarded time', 'conformal time',
                  'visible Y', 'fraction of unrestricted total')
        print('Gauss collocation uses 7 panels of order 10 and 10 panels of order 16')
        print('Quantity, fine value, absolute grid change')
        for label, u, v in zip(labels, coarse, fine, strict=True):
            change = abs(v-u)
            print(label, mp.nstr(v, 26), mp.nstr(change, 6))
            if not mp.isfinite(v) or not change < mp.mpf('1e-22'):
                raise ArithmeticError('Grid comparison failed for '+label)


if __name__ == '__main__':
    main()
