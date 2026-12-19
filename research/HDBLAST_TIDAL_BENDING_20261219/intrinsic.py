"""Exact sample checks for intrinsic.md. Run python3 -I -B intrinsic.py.

Only the Python standard library is needed. Radii are chosen from right
triangles to make the orthonormal-frame coefficients rational.
"""
from fractions import Fraction as Q


def check(condition, label):
    if not condition:
        raise ArithmeticError(label)


def frame_signs(a, c):
    """Reconstruct the connection terms of the three Weyl identities.

    Indices 0, 1, 2..4 denote U, n and spatial directions. Work in an
    angular frame with intrinsic sphere connection zero at this event.
    The connection terms only use the spatial traces and one gradient.
    """
    E, M, P = Q(15), Q(-7), Q(11)
    tensor = {}

    def put(i, j, k, l, value):
        for p, q, t in ((i, j, 1), (j, i, -1)):
            for r, s, u in ((k, l, 1), (l, k, -1)):
                tensor[p, q, r, s] = tensor[r, s, p, q] = value*t*u

    put(1, 0, 1, 0, E)
    put(0, 1, 0, 2, M)
    put(1, 0, 1, 2, P)
    connection = {(0, 0): (1, a), (0, 1): (0, a)}
    for i in (2, 3, 4):
        put(i, 0, i, 0, -E/3)
        put(i, 1, i, 1, E/3)
        connection[i, 1] = (i, c)
        connection[i, i] = (1, -c)

    def correction(direction, *indices):
        result = Q(0)
        for pos, old in enumerate(indices):
            if (direction, old) in connection:
                new, coefficient = connection[direction, old]
                replaced = indices[:pos]+(new,)+indices[pos+1:]
                result -= coefficient*tensor.get(replaced, 0)
        return result

    def divergence(b, d, e):
        return sum(sign*correction(i, i, b, d, e)
                   for i, sign in enumerate((-1, 1, 1, 1, 1)))

    check(divergence(0, 1, 0) == 4*c*E, 'radial divergence')
    check(divergence(1, 1, 0) == 0, 'time divergence')
    cyclic = [correction(i, j, k, 1, 0)
              for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1))]
    check(cyclic == [a*M, 0, 2*c*M], 'cyclic connection signs')


def surface(r, A, ell):
    a, c = r/A, A/r
    d = c-a
    lam = ell*(ell+2)/r**2
    D = lam-3/r**2
    W = 3/r**2+1/A**2
    check(c*d == 1/r**2 and W == d*(3*c+a), 'background')

    # Test the linear identities on a basis of independent inputs.
    for active in range(11):
        q, theta, kappa, b, F, E, M, P, xi, velocity, psi = (
            Q(i == active) for i in range(11))
        dtheta = lam*q/2+(3*c+a)*kappa-3*c*F+E
        dkappa = -lam*b-d*theta
        db = F-kappa-d*q/2+M
        check(-lam*db-d*dtheta+(W-lam)*kappa == -D*F-lam*M-d*E,
              'forced trace')
        check(4*c*dkappa+2*lam*P == -4*theta/r**2-2*lam*(2*c*b-P),
              'spatial curvature rate')

        # Exactly AdS core, graph with material velocity potential.
        speed = theta
        acceleration = (lam-W)*xi-F
        dvelocity = -a*xi-q/2
        expansion = 3*c*speed-lam*velocity
        mixed = -speed+d*velocity
        check(-lam*mixed-d*expansion == D*speed, 'graph spatial trace')
        check(-acceleration+d*dvelocity == F-D*xi-d*q/2, 'graph mixed curvature')
        check(3*c*acceleration-lam*dvelocity == lam*q/2+(3*c+a)*D*xi-3*c*F,
              'graph expansion')
        check(-(expansion+3*c*mixed)/D == velocity, 'graph shear')

        V = b
        ktrace = D*xi+3*V
        tidal = 2*c*ktrace-2*D*(psi+c*xi)
        split = 2*(D*xi-ktrace)/3
        check(d*tidal+lam*split == -2*D*(V+d*psi), 'longitudinal translation')


def radial(r, A, ell):
    """Radial transformation and exact regular mode, reduced by its amplitude."""
    L = ell*(ell+2)
    lam = L/r**2
    a, c = r/A, A/r
    d = c-a
    potential = (L+Q(3, 4))*(1+1/r**2)-(1+r**2)/4
    # Conjugate (n+a+3c)(n+4c)-lambda by r^(7/2).
    nc = -1/r**2
    check(A**2*(nc/2+a*c/2-c**2/4-lam) == -potential, 'master potential')
    p = ell+Q(3, 2)
    zlog = p/r-r/2
    zsecond = zlog**2-p*(1+1/r**2)-(1+r**2)/2
    check(zsecond+Q((ell+2)**2) == potential, 'regular master wave')
    nlog = (ell-2)*c-(ell+2)*a
    M_over_E = (nlog+4*c)/lam
    check(M_over_E == r/(ell*A), 'regular angular Weyl gradient')
    check((ell+2)**2/(A**2*lam)+(d+nlog+a+c)*M_over_E == 1, 'regular cyclic')
    check(zlog/A+c/2+d == lam*M_over_E+d == (ell+3)*d, 'Robin forcing')


def short_wave():
    """Take k=s=sqrt(2), Q=2, Sigma times graph amplitude equal to one."""
    k2, s2, wave = Q(2), Q(2), Q(2)
    htt, hxx = -10, 4
    hxt_over_s, hxy_over_ik = -6/wave, 6/wave
    E = s2*wave*hxt_over_s-(s2*hxx+wave**2*htt)/2
    M = (s2*hxt_over_s-wave*htt-s2*hxy_over_ik)/2
    P_over_s = (wave*hxy_over_ik+wave*hxt_over_s-hxx)/2
    check((E, M, P_over_s) == (2*k2, 2*wave, -2), 'plane curvature signs')
    check(wave*E == k2*M and E == -k2*P_over_s, 'leading Bianchi')


if __name__ == '__main__':
    for r, A in ((Q(3, 4), Q(5, 4)), (Q(12, 5), Q(13, 5)), (Q(4, 3), Q(5, 3))):
        check(A*A == 1+r*r, 'sample geometry')
        frame_signs(r/A, A/r)
        for ell in (2, 3, 7, 100):
            surface(r, A, ell)
            radial(r, A, ell)
    short_wave()
    print('Surface, Weyl, regular wave, Robin and short wavelength checks passed')
