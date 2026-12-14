"""Static ray integrals and shell-only approximations at two working precisions."""
from mpmath import mp


def samples(order):
    a = mp.mpf('4.6')
    mass = mp.mpf('9.44')
    B = mp.sqrt(1 + a**-2 - mass*a**-4)
    A = a*(a**-2 - 2*mass*a**-4)/B
    k = 6*mass/a**2 - 1
    ell = 4*mass*B/a
    m = mass*B**2
    assert 1 < B < mp.mpf('1.03') and 0 < A < mp.mpf('.034')
    nodes, weights = mp.gauss_quadrature(order, 'legendre')
    grid = [((t+1)/2, w/2) for t, w in zip(nodes, weights)]
    gamma = (17*k**2 - 12*A**2*k - 18*A*ell)/40320

    def G(y):
        return 1+y*(2*A-y*(k+y*(ell+m*y)))

    rows = []
    for level in range(7):
        scale = mp.mpf('.114')/2**level
        H = A*scale**2/8
        assert 2*A-2*k*H-3*ell*H**2-4*m*H**3 > 0
        E = mp.sqrt(G(H))
        # y=H(1-t^2) removes the square-root singularity at the turn.
        L = theta = mp.zero
        for t, w in grid:
            r = 1-t*t
            quotient = (2*A-k*H*(1+r)-ell*H**2*(1+r+r**2)
                        - m*H**3*(1+r+r**2+r**3))
            step = 4*w*mp.sqrt(H/quotient)
            L += step*E/G(H*r)
            theta += step
        assert 0 < L < mp.mpf('.12')
        U = 2*mp.sinh(A*L/2)/A
        correction = mp.zero
        for t, w in grid:
            x = L*t
            z = mp.log1p(-mp.exp(A*L)*mp.expm1(-A*x))/A
            correction += L*w*mp.exp(A*(L/2-x))*k*(z-x)**2/8
        C = U - correction
        e5 = U-theta
        e7 = theta-C
        e9 = e7-gamma*A**2*L**7
        assert 0 < e5 < mp.mpf('.0077')*A**2*L**5
        assert abs(e7) < mp.mpf('.0032')*A**2*L**7
        rows.append(dict(depth=H, length=L, theta=theta, gain=theta-L,
                         U_minus_theta=e5, theta_minus_C=e7, theta_minus_corrected=e9,
                         scaled5=e5/(A**2*L**5), scaled7=e7/(A**2*L**7),
                         scaled9=e9/(A**2*L**9)))
    assert abs(rows[-1]['scaled5']-k/240) < mp.mpf('1e-8')
    assert abs(rows[-1]['scaled7']-gamma) < mp.mpf('1e-8')
    return rows


def run():
    with mp.workdps(55):
        coarse = samples(20)
    with mp.workdps(85):
        fine = samples(36)
        for a, b in zip(coarse, fine):
            for name, value in b.items():
                assert abs(a[name]-value) < mp.mpf('1e-16')*abs(value)
        for a, b in zip(fine, fine[1:]):
            for n in ('scaled5', 'scaled7', 'scaled9'):
                assert abs(a[n]/b[n]-1) < mp.mpf('.01')
        return [{key: float(value) for key, value in row.items()} for row in fine]
