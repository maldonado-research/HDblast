"""Common Schwarzschild-time launch and saturated emission at a fixed radius.

Requires Python 3.10+ and mpmath 1.3.0. Run python3 -I -B reference.py.
The receiver begins at radius 2 on the same Schwarzschild-time slice
as the emitter at 9/5. The first ray crosses the initial mass-8 vacuum.
The active stage ends at radius 6. The clock for conversion starts at
arrival. No input data or other scripts are needed.

The computation uses 90 working digits and displays 50 significant digits.
The convergence checks are numerical and do not certify interval bounds.
"""
from mpmath import mp


def reception(e, B):
    """Travel in the vacuum gap while the receiving wall expands freely."""
    M = 8
    alpha = (mp.sqrt(1+4*M)-1)/2
    horizon, beta = mp.sqrt(alpha), mp.sqrt(1+alpha)

    def tortoise(r):
        # Partial fractions of 1/(1+r^2-M/r^2).
        return (horizon*mp.log((r-horizon)/(r+horizon))/2
                + beta*mp.atan(r/beta))/(1+2*alpha)

    def delay(r):
        return tortoise(2)-tortoise(r)

    def H(z):
        return mp.sqrt(B*B-1-z*z+M*z**4)

    def elapsed(z):
        return mp.quad(lambda t: 1/((B+H(t))*H(t)), [z, mp.mpf(1)/2])

    gap = mp.quad(lambda r: 1/(1+r*r-M/(r*r)), [e, 2])
    latest = elapsed(mp.mpf(1)/6)
    if not (0 < gap < latest and abs(gap-delay(e)) < mp.mpf('1e-70')):
        raise ArithmeticError('Travel-time check failed')
    arrival_z = mp.findroot(lambda z: elapsed(z)-gap, (mp.mpf(1)/6, mp.mpf(1)/2))
    eta = mp.quad(lambda z: 1/H(z), [arrival_z, mp.mpf(1)/2])
    # Equality here means the leading ray arrives exactly at radius six.
    cutoff = mp.findroot(lambda r: delay(r)-latest, (horizon+mp.mpf('1e-6'), e),
                         solver='bisect', maxsteps=350)
    # At launch positive saturated power requires 4D > 2A-1/A. The
    # difference of their squares is strictly increasing in r.
    power_edge = mp.findroot(lambda r: 12*(1+r*r)+4-1/(1+r*r)-128/(r*r),
                             (horizon, e))
    residual = max(abs(elapsed(arrival_z)-gap), abs(delay(cutoff)-latest))
    if not residual < mp.mpf('1e-70'):
        raise ArithmeticError('First-arrival root check failed')
    if not (horizon < cutoff < power_edge < e and 2 < 1/arrival_z < 6):
        raise ArithmeticError('Threshold ordering failed')
    return horizon, cutoff, power_edge, latest, gap, 1/arrival_z, eta


def rule(order):
    """Gauss collocation matrix on [0,1] using integrated Legendre polynomials."""
    g, w = mp.gauss_quadrature(order, 'legendre')
    p = mp.matrix(order, order+1)
    for i, x in enumerate(g):
        p[i, 0], p[i, 1] = 1, x
        for j in range(1, order):
            p[i, j+1] = ((2*j+1)*x*p[i, j]-j*p[i, j-1])/(j+1)
    mat = mp.matrix(order)
    for i in range(order):
        for j in range(order):
            mat[i, j] = (w[j]/4)*(1+g[i]+mp.fsum(
                p[j, k]*(p[i, k+1]-p[i, k-1]) for k in range(1, order)))
    nodes = (g+mp.ones(order, 1))/2
    if mp.norm(mat*mp.ones(order, 1)-nodes, mp.inf) > mp.mpf('1e-70'):
        raise ArithmeticError('Gauss stage check failed')
    return nodes, w/2, mat


def active(e, B, start, panels, order):
    """Evolve from the leading ray to radius six in log(a/start)."""
    A = mp.sqrt(1+e**2)
    D0 = mp.sqrt(A**2-8/e**2)
    state = mp.matrix([[D0, 0, 0, 0]])
    c, w, matrix = rule(order)
    step = mp.log(6/start)/panels
    matrix *= step
    rate = mp.mpc(2, 4)
    signal = 0

    for panel in range(panels):
        inv = [mp.exp(-step*(panel+t))/start for t in c]
        base = mp.ones(order, 1)*state
        stage = base.copy()
        rhs = mp.matrix(order, 4)
        for _ in range(100):
            for i, z in enumerate(inv):
                D, Y = stage[i, 0], stage[i, 1]
                mu = e**2*(A**2-D**2)
                sigma = B+Y*z**4
                H = mp.sqrt(sigma**2+mu*z**4-1-z**2)
                x = H+sigma
                deta = z/H
                du = deta/x
                # From mu=e^2(A^2-D^2), power=-dmu/du, dY=-dmu/(2x).
                dD = D*(A-D)*(4*D-2*A+1/A)*du/e
                rhs[i, 0], rhs[i, 1] = dD, e**2*D*dD/x
                rhs[i, 2], rhs[i, 3] = du, deta
            update = base+matrix*rhs
            if mp.norm(update-stage, mp.inf) < mp.mpf('1e-70'):
                break
            stage = update
        else:
            raise ArithmeticError('Gauss stages failed to converge')

        # Each increment enters the hidden state when it reaches the wall.
        signal += step*mp.fsum(w[i]*rhs[i, 1]*mp.exp(rate*stage[i, 3])
                               for i in range(order))
        state += step*w.T*rhs

    D, Y, u, eta = state
    mu = e**2*(A**2-D**2)
    visible = (Y-mp.re(signal*mp.exp(-rate*eta)))/2
    # Independent integral of the emitter clock, using D alone.
    clock = mp.quad(lambda d: e/(d*(A-d)*(4*d-2*A+1/A)), [D0, D])
    return mu, Y, visible, u, eta, clock-u


def main():
    with mp.workdps(90):
        e, B = mp.mpf(9)/5, mp.mpf(9)/8
        pre = reception(e, B)
        labels = ('horizon radius', 'arrival cutoff radius', 'power cutoff radius',
                  'free retarded time to six', 'gap delay', 'first arrival radius',
                  'conformal time before arrival')
        for label, value in zip(labels, pre, strict=True):
            print(label, mp.nstr(value, 50))
        coarse = active(e, B, pre[5], 8, 20)
        fine = active(e, B, pre[5], 12, 26)
        print('Gauss grids use 8 panels of order 20 and 12 panels of order 26')
        print('Quantity, fine value, absolute grid change')
        labels = ('final mass', 'total Y', 'visible Y', 'active retarded duration',
                  'active conformal exposure', 'emitter clock residual')
        for label, lo, hi in zip(labels, coarse, fine, strict=True):
            change = abs(hi-lo)
            if not (mp.isfinite(hi) and change < mp.mpf('1e-52')):
                raise ArithmeticError('Collocation grid check failed for '+label)
            print(label, mp.nstr(hi, 50), mp.nstr(change, 6))
        mu, y, visible, u, eta, residual = fine
        if not (0 < mu < 8 and 0 < visible < y and u > 0 and eta > 0):
            raise ArithmeticError('Endpoint ordering failed')
        if not abs(residual) < mp.mpf('1e-65'):
            raise ArithmeticError('Emitter clock integration failed')
        print('Total retarded time at six', mp.nstr(pre[4]+u, 50))
        print('Total conformal time at six', mp.nstr(pre[6]+eta, 50))
        print('Visible fraction of received Y', mp.nstr(visible/y, 50))
        print('All reference checks passed')


if __name__ == '__main__':
    main()
