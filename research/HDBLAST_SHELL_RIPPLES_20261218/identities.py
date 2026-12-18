"""Exact checks of the vacuum ADM reduction. Run python3 -I -B identities.py.

Primes in the ADM equations are proper radial derivatives. Here dot is
d/d(log r) = prime/c, g = mu/r**2, R = S/K, S = s**2/N**2, K = L/r**2.
Use f = 1+r**2-g and eliminate r**2 as f+g-1. Work with U/c, V/c, cb/s
so the identities are rational. The application has s>0, f>0 and L>=8.
"""
from sympy import cancel, diff, solve, symbols


def check(label, expression):
    residual = cancel(expression)
    if residual != 0:
        raise ArithmeticError(f'{label}: {residual}')
    print('Verified', label)


def main():
    f, g, R, L = symbols('f g R L')
    psi, X, phi, alpha, u, b = symbols('psi X phi alpha u b')
    j = 2*g-1
    C = L+3*j
    d = j/f                         # (a-c)/c = dot(c)/c
    H = 1+d                         # a/c
    v = X/f                         # V/c, X = r sqrt(f) V
    K = L/f                         # K_ADM/c**2
    S = R*K                         # S_ADM/c**2

    # u = U/c and b here is c times the ADM shift divided by s.
    # Angular trace-free, time and angular Codazzi, then Gauss.
    constraints = [
        alpha+phi+psi,
        K*b-6*(v-d*psi),
        u-S*b/2+2*v+d*phi,
        K*phi+(2*K+3*S-6/f)*psi-3*u-3*(H+2)*v,
    ]
    sol, = solve(constraints, (phi, alpha, u, b), dict=True)
    phi, alpha, u, b = [sol[key] for key in (phi, alpha, u, b)]
    check('phi reconstruction', phi-3*(H+3*R)*X/C+(2+3*R-12*g/C)*psi)
    check('U reconstruction', u-3*R*(v-d*psi)+2*v+d*phi)

    # psi' = V+c alpha. Use the spatial trace equation for V' to get dot X.
    dpsi = cancel(v+alpha)
    dX = cancel((2*H-d)*X + f*(alpha*d+(S+K-4/f)*psi-(H+6)*v-u))
    check('psi row', dpsi-((1+3*R-12*g/C)*psi+(1/f-3*(H+3*R)/C)*X))
    check('X row', dX-(((1+R)*L-4+(3*R-1)*j)*psi-3*(1+R)*X))

    def dot(expr):
        return sum(diff(expr, var)*rate for var, rate in (
            (f, 2*f*H), (g, -2*g), (R, -2*d*R), (psi, dpsi), (X, dX)))

    # a'/c^2 = dot(H)+d H and c'/c^2 = d.
    ap = dot(H)+d*H
    check('background a derivative', ap-(1-(2*g+1)/f-H**2))
    check('phi derivative', dot(phi)-(u+H*alpha-S*b))
    check('shift derivative', dot(b)-d*b-(2*(2*psi+alpha)-(H+1)*b))
    check('U derivative', dot(u)+d*u-(
        alpha*ap+K*phi+3*S*psi+S*alpha-(2*H+3)*u-3*H*v))


if __name__ == '__main__':
    main()
