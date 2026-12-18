"""Independent Frobenius check for the static two-vacuum shell.

Run python3 -I -B independent.py with Python 3.10+ and mpmath 1.3.0.
The center and conformal boundary data are imposed at the true endpoints.
Series continuation to the shell uses polynomial coefficients throughout.
The time coordinate is normalized to proper time on the shell. This
numerical test locates one growing root per sampled harmonic. It does
not certify the roots, their uniqueness or the asymptotic limit.
"""
from math import comb

from mpmath import mp


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def series(M, D, y0, step, order):
    """Evaluate D y' = M y by series. M[j] contains four row-major entries."""
    singular = D[0] == 0
    coeff = [y0]
    if singular:
        a, b, c, d = M[0]
        u, v = y0
        check(max(abs(a*u+b*v), abs(c*u+d*v)) < mp.mpf('1e-40'),
              'Frobenius coefficient at endpoint')
    for n in range(1, order+1):
        # At an ordinary point solve n D[0] y_n = rhs. At a regular
        # singular point the left matrix is n D[1] I - M[0].
        i = n-1+singular
        u = v = mp.zero
        for j in range(int(singular), min(i+1, len(M))):
            a, b, c, d = M[j]
            x, y = coeff[i-j]
            h = (i-j)*D[j+1]
            u += (a-h)*x+b*y
            v += c*x+(d-h)*y
        if singular:
            a, b, c, d = M[0]
            A, B = n*D[1]-a, n*D[1]-d
            det = A*B-b*c
            coeff.append(((B*u+b*v)/det, (c*u+A*v)/det))
        else:
            coeff.append((u/(n*D[0]), v/(n*D[0])))
    u = v = mp.zero
    for x, y in reversed(coeff):
        u, v = x+step*u, y+step*v
    return u, v


def shift(p, center):
    """Ascending coefficients of p(center+t)."""
    return [mp.fsum(p[j]*comb(j, k)*center**(j-k) for j in range(k, len(p)))
            for k in range(len(p))]


def radial(ell, J, P, mu, e, order):
    """Return X/psi at e. The first component X is defined in shell()."""
    if mu == 0:
        # t=r^2/(1+r^2). Remove t^(ell/2) at the regular center,
        # where phi/psi -> -2. The endpoint vector is (1,ell+3).
        M = [(-3-ell, 1, J-3, 1-ell), (ell-3*P, P, -J-9*P, ell+3*P)]
        u, v = series(M, (0, 2, -2), (mp.one, ell+3), e*e/(1+e*e), 3*order)
    else:
        # t=1/r^2. Remove t at the fixed boundary, where phi/psi -> 1.
        # F=1+t-mu t^2 and G=1+3P+mu t^2, D=-2t F G.
        F = [1, 1, -mu]
        G = [1+3*P, 0, mu]
        FG = [mp.zero]*5
        for j, a in enumerate(F):
            for k, b in enumerate(G):
                FG[j+k] += a*b
        D = [0]+[-2*t for t in FG]
        G += [0, 0]
        M = []
        for j, q in enumerate(FG):
            g = P*G[j]
            h = 4*mu*F[j-2] if j >= 2 else 0
            xg = G[j-1] if j else 0
            M.append((-q-3*g+h, q+g, J*xg-3*q-9*g, 3*q+3*g-h))
        u, v = (1+P)/(1+3*P), mp.one
        left = mp.zero
        for right in (mp.mpf('.14'), mp.mpf('.21'), 1/e**2):
            shifted = list(zip(*(shift(column, left) for column in zip(*M))))
            u, v = series(shifted, shift(D, left), (u, v), right-left, order)
            left = right
    return u/v


def shell(ell, s, mu, order, e):
    """Boundary data in normalization psi(e)=1.

    Put f=1+r^2-mu/r^2, P=s^2 f(e)/J, R=P r^2/f, beta=1+3R and
    gamma=4mu/[(1+3P)r^4+mu]. Set X=f[phi+(2+3R)psi]/[3((1+3P)r^2+mu/r^2)].
    With dots denoting log-radius derivatives the radial system reads
      Xdot   = -(2+beta-gamma) X + (1+R) psi
      psidot = (J/f-3beta) X + (beta-gamma) psi.
    """
    J = ell*(ell+2)
    f = 1+e**2-mu/e**2
    P = s*s*f/J
    X = radial(ell, J, P, mu, e, order)
    R = P*e**2/f
    gamma = 4*mu/((1+3*P)*e**4+mu)
    factor = 3*((1+3*P)*e**2+mu/e**2)/f
    phi = factor*X-(2+3*R)
    c = mp.sqrt(f)/e
    a = (e+mu/e**3)/mp.sqrt(f)
    V = c*((J+3*(2*mu/e**2-1))*X/f-gamma)
    U = 3*R*(V-(a-c))-2*V-(a-c)*phi
    dc = c*(a-c)
    da = 1-3*mu/e**4-a*a

    # Reconstruct the log-radius derivatives and check both curvature
    # components and the radial constraint in the original metric variables.
    delta = (a-c)/c
    beta = 1+3*R
    dX = -(2+beta-gamma)*X+1+R
    dpsi = (J/f-3*beta)*X+beta-gamma
    dphi = factor*(dX-(gamma+2*delta)*X)+6*R*delta-(2+3*R)*dpsi
    alpha = -phi-1
    K = J/e**2
    errors = (c*(dpsi-alpha)-V, c*dphi-a*alpha+6*R*(V-a+c)-U,
              (K+3*c*(a-c))*phi-3*(a+3*c*R)*V+9*c*R*(a-c)+3*s*s+2*K-6/e**2)
    check(max(map(abs, errors)) < mp.mpf('1e-40'), 'Radial reconstruction')
    return phi, U+5*V, a, c, da+5*dc


def mismatch(ell, s, order, e):
    """Use both induced-metric conditions at xi=1. Set sound speed squared to 1."""
    fm, km, am, cm, dm = shell(ell, s, 0, order, e)
    fp, kp, ap, cp, dp = shell(ell, s, 8, order, e)
    ym = (am-ap-fp*(cm-cp))/(fp-fm)
    yp = ym+cm-cp
    return kp*yp-km*ym+dp-dm


def radius_check(e, expected):
    """C=1. Check the monopole separately by differentiating its energy integral."""
    A, D = mp.sqrt(1+e**2), mp.sqrt(1+e**2-8/e**2)
    sigma = (A-D)/(2*e)
    p = sigma*(e**2/A+A-D)/(3*D)
    def speed2(r):
        density = ((sigma+p)*(e/r)**6+sigma-p)/2
        return (r*density+2/(r**3*density))**2-1-r*r
    check(abs(speed2(e))+abs(mp.diff(speed2, e)) < mp.mpf('1e-65'), 'Equilibrium')
    q = mp.diff(speed2, e, 2)/2
    check(abs(q-mp.mpf(expected)) < mp.mpf('1e-17'), 'Radial exponent squared')
    print('Radius', mp.nstr(e, 4), 'radial s^2', mp.nstr(q, 22))


def main():
    with mp.workdps(80):
        e = mp.mpf(9)/5
        A, D = mp.sqrt(1+e**2), mp.sqrt(1+e**2-8/e**2)
        sigma = (A-D)/(2*e)
        w = (e**2/A+A-D)/(3*D)
        print('Predicted large-ell offset', mp.nstr(-sigma*mp.sqrt((1+w)/w), 18))
        print('ell   s   s/k   s-k*sqrt(w)   absolute refined mismatch')
        for ell in (2, 3, 4, 6, 10, 20, 40, 80, 160, 320):
            # Use secant steps at 55 digits, then reevaluate at 80 digits
            # with 60 more terms outside and 180 more inside.
            order = ell+80
            with mp.workdps(55):
                seeds = (mp.mpf('.40')*ell, mp.mpf('.44')*ell)
                s = mp.findroot(lambda t: mismatch(ell, t, order, e), seeds,
                                tol=mp.mpf('1e-30'))
            residual = abs(mismatch(ell, s, order+60, e))
            check(s > 0 and residual < mp.mpf('1e-26'), 'Refined root')
            eps = mp.mpf('1e-21')
            check(mismatch(ell, s-eps, order+60, e)*mismatch(ell, s+eps, order+60, e) < 0,
                  'Local sign change')
            k = mp.sqrt(ell*(ell+2))/e
            print(ell, mp.nstr(s, 21), mp.nstr(s/k, 14),
                  mp.nstr(s-k*mp.sqrt(w), 14), mp.nstr(residual, 5))

        radius_check(e, '0.125998663677387988')
        e = mp.mpf(181)/100
        radius_check(e, '-0.280008200620784323')
        rate = mp.findroot(lambda t: mismatch(2, t, 90, e), (mp.mpf('.23'), mp.mpf('.33')))
        check(mp.mpf('.2747658731') < rate < mp.mpf('.2747658733'), 'Second bracket')
        check(abs(mismatch(2, rate, 160, e)) < mp.mpf('1e-26'), 'Second quadrupole')
        print('Radius 1.81 quadrupole s', mp.nstr(rate, 21))


if __name__ == '__main__':
    main()
