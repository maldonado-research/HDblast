"""Check the equilibrium energy and charge covariance behind charge.md."""
from mpmath import mp


def _check(t, T, C, rj):
    """Differentiate the pressure with independent inverse temperature and μ/T."""
    q = mp.sqrt(t)
    kappa = 2*mp.pi*T
    beta = 1/T
    nu = mp.sqrt(3)*mp.pi*rj*q/(1-t)

    def potential(b, v):
        # log Z per volume = b p. Invert v = sqrt(3) pi r_J q/(1-q^2).
        x = v/(mp.sqrt(3)*mp.pi*rj)
        u = 2*x/(1+mp.sqrt(1+4*x*x))
        return C*mp.pi**4*(1+2*u*u)/(2*b**3*(1-u*u)**4)

    def partial(i, j):
        return mp.diff(potential, (beta, nu), (i, j))

    def check(actual, reference):
        assert abs(actual-reference) < mp.mpf('1e-50')*abs(reference), (actual, reference)

    rho = 3*C*(1+2*t)*kappa**4/(32*(1-t)**4)
    n = mp.sqrt(3)*C*q*kappa**3/(4*rj*(1-t)**3)
    check(-partial(1, 0), rho)
    check(partial(0, 1), n)
    rr, rn, nn = partial(2, 0), -partial(1, 1), partial(0, 2)
    check(rr, 4*rho*T)
    check(rn, 3*n*T)
    check(nn, 2*mp.pi**2*C*T**3*(1+5*t)/(rj**2*(1-t)**2*(1+t)))
    assert rr > 0 and rr*nn > rn*rn

    # Compare the Schur complement against an independent closed expression.
    ii = nn-rn**2/rr
    check(ii, 2*mp.pi**2*C*T**3/(rj**2*(1+t)*(1+2*t)))
    check(rn**2/(rr*nn), 9*t*(1+t)/((1+2*t)*(1+5*t)))
    check(ii/nn, (1-t)**2/((1+2*t)*(1+5*t)))

    # Check the steady background balances without choosing an inflaton scale.
    external = nu*T*(1+2*t)/(3*t)
    drag = 9*C*t*kappa**2/(2*rj**2*(1-t)**2*(1+2*t))  # gamma_b F_phi^2/H
    check(drag*external, 3*n)
    check(drag*external**2, 4*rho)
    check(rn/rr, 1/external)
    # Thermal S=I/n in a comoving cell. Perfect anticorrelation of S and
    # Y=d(dot phi)/dot phi would set V Var(Y) = V Var(S)/4.
    kss = ii/n**2
    check(kss, T*(1-t)**2/(4*rho*t*(1+t)))
    qmin = rho*kss/(3*T)
    check(qmin, (1-t)**2/(12*t*(1+t)))
    # Test the determinant of the needed S,Y covariance on both sides.
    for factor in (mp.mpf('0.9'), mp.mpf('1.1')):
        Q = factor*qmin
        kyy = 3*Q*T/(4*rho)
        ksy = -kss/2
        assert (kss*kyy-ksy**2 > 0) == (factor > 1)
    return dict(t=float(t), mu_over_rJT=float(nu/rj),
                drive_over_rJT=float(external/(rj*T)),
                corr_squared=float(rn**2/(rr*nn)),
                residual_fraction=float(ii/nn),
                residual_scaled=float(ii*rj**2/(2*mp.pi**2*C*T**3)),
                Q_min=float(qmin))


def run():
    """Dimensionless rows. Check that changing both units and couplings cancels."""
    if not __debug__:
        raise RuntimeError("Enable assertions for the thermodynamic checks")
    with mp.workdps(80):
        points = [mp.mpf(i)/100 for i in (1, 10, 25, 50, 75, 90)]
        points.insert(2, (mp.sqrt(33)-5)/4)
        rows = []
        for t in points:
            a = _check(t, mp.mpf(1), mp.mpf(1000), mp.mpf(1))
            b = _check(t, mp.mpf('2.7'), mp.mpf(5000), mp.mpf('1.5'))
            assert a == b
            rows.append(a)
        assert rows[2]['residual_fraction'] == rows[2]['Q_min'] == .25
        return rows


if __name__ == "__main__":
    for row in run():
        print(row)
