"""Coordinate check of the projected vacuum equations, using exact fractions.

Run python3 -I -B ricci.py with the Python standard library. Use coordinates
(t, z=log r, chi, theta, azimuth) and a unit three-sphere. Build the
metric two-jet from the radial system. Independently compute the coordinate
Christoffel symbols, Ricci tensor and Einstein tensor with Lambda=-6.
The tests are pointwise checks for two independent radial data per side.
"""
from fractions import Fraction as F


I = range(5)
EPS = 5


class Jet:
    """Polynomial in coordinate increments (degree <= 2) and epsilon (<= 1)."""

    def __init__(self, value):
        self.p = value if isinstance(value, dict) else {(): F(value)}

    def __neg__(self):
        return Jet({m: -v for m, v in self.p.items()})

    def __add__(self, other):
        p = self.p.copy()
        for m, v in jet(other).p.items():
            p[m] = p.get(m, 0)+v
        return Jet({m: v for m, v in p.items() if v})

    __radd__ = __add__

    def __sub__(self, other):
        return self+(-other)

    def __rsub__(self, other):
        return other+(-self)

    def __mul__(self, other):
        p = {}
        for m, v in self.p.items():
            for n, w in jet(other).p.items():
                k = tuple(sorted(m+n))
                linear = k.count(EPS)
                if linear <= 1 and len(k)-linear <= 2:
                    p[k] = p.get(k, 0)+v*w
        return Jet(p)

    __rmul__ = __mul__

    def reciprocal(self):
        # Denominators here depend only on background coordinates.
        a = self.p[()]
        u = (self-a)*(F(1)/a)
        return (1-u+u*u)*(F(1)/a)

    def __truediv__(self, other):
        return self*jet(other).reciprocal()

    def __rtruediv__(self, other):
        return other*self.reciprocal()

    def derivative(self, i):
        return Jet({m[:m.index(i)]+m[m.index(i)+1:]: m.count(i)*v
                    for m, v in self.p.items() if i in m})

    def at_point(self):
        return Jet({m: v for m, v in self.p.items() if not m or m == (EPS,)})


def jet(x):
    return x if isinstance(x, Jet) else Jet(x)


def metric(mu, radius, s, ell, psi0, X0, reverse_shift):
    """Use the radial system in (psi,X), with X=r sqrt(f) V."""
    t, z, chi, theta, _, eps = [Jet({(i,): F(1)}) for i in range(6)]
    e, L = F(9, 5), ell*(ell+2)
    r2 = radius**2*(1+2*z+2*z*z)
    j = mu/r2
    f = 1+r2-j
    lapse2 = f/(1+e*e-mu/(e*e))
    g = 2*j-1
    C = L+3*g
    H = (r2+j)/f
    R = s*s*r2/(L*lapse2)
    a = 1+3*R-12*j/C
    b = 1/f-3*(H+3*R)/C
    c = L*(1+R)-4+(3*R-1)*g
    d = -3*(1+R)

    # y_z=M y and y_zz=M_z y+M y_z at the evaluation point.
    psi1 = (a*psi0+b*X0).at_point()
    X1 = (c*psi0+d*X0).at_point()
    psi2 = (a*psi0+b*X0).derivative(1).at_point()+(a*psi1+b*X1).at_point()
    X2 = (c*psi0+d*X0).derivative(1).at_point()+(c*psi1+d*X1).at_point()
    psi = psi0+z*psi1+z*z*psi2/2
    X = X0+z*X1+z*z*X2/2
    phi = 3*(H+3*R)*X/C-(2+3*R-12*j/C)*psi
    alpha = -phi-psi

    # sin(chi_0)=4/5, cos(chi_0)=3/5, sin(theta_0)=12/13, cos(theta_0)=5/13.
    sn = (4+3*chi-2*chi*chi)/5
    cs = (3-4*chi-3*chi*chi/2)/5
    st = (12+5*theta-6*theta*theta)/13
    # Zonal harmonics on S^3. Degree two gives 4 cos^2(chi) - 1.
    lower, zonal = 1, 2*cs
    for _ in range(1, ell):
        lower, zonal = zonal, 2*cs*zonal-lower
    dz = zonal.derivative(2)
    if any((dz.derivative(2)+2*cs*dz/sn+L*zonal).at_point().p.values()):
        raise ArithmeticError('Zonal harmonic')
    Y = (1+s*t+s*s*t*t/2)*zonal
    base = [-lapse2, r2/f, r2, r2*sn*sn, r2*sn*sn*st*st]
    h = [[Jet(0) for b in I] for a in I]
    for i, amplitude in enumerate((phi, alpha, psi, psi, psi)):
        h[i][i] = 2*eps*Y*base[i]*amplitude
    # dx/dz=r/sqrt(f) converts b Y into the t,z component.
    sign = -1 if reverse_shift else 1
    h[0][1] = h[1][0] = sign*eps*Y*6*s*r2*(X-g*psi)/(L*f)
    inv = [1/x for x in base]
    metric = [[(base[i] if i == j else 0)+h[i][j] for j in I] for i in I]
    inverse = [[(inv[i] if i == j else 0)-inv[i]*h[i][j]*inv[j] for j in I] for i in I]
    return metric, inverse


def einstein(g, inv):
    """Compute the coordinate Ricci tensor and return all components of G-6g."""
    dg = {(i, j, k): g[i][j].derivative(k) for i in I for j in I for k in I}
    gamma = {}
    for i in I:
        for j in I:
            for k in I:
                gamma[i,j,k] = sum(inv[i][m]*(dg[m,k,j]+dg[m,j,k]-dg[j,k,m])
                                   for m in I)/2
    point = {idx: x.at_point() for idx, x in gamma.items()}
    ric = {}
    for a in I:
        for b in I:
            derivatives = sum(gamma[i,a,b].derivative(i)-gamma[i,a,i].derivative(b)
                              for i in I).at_point()
            products = sum(point[i,i,m]*point[m,a,b]-point[i,b,m]*point[m,a,i]
                           for i in I for m in I)
            ric[a,b] = derivatives+products
    scalar = sum(inv[a][b].at_point()*ric[a,b] for a in I for b in I)
    return {(a,b): ric[a,b]-(scalar/2+6)*g[a][b].at_point() for a in I for b in I}


def main():
    for mu, r, s in ((0, F(4, 3), F(3, 5)), (8, F(7, 3), F(7, 6))):
        for ell in (2, 3, 6):
            for psi, X in ((1, 0), (0, 1)):
                E = einstein(*metric(mu, r, s, ell, psi, X, False))
                if any(any(x.p.values()) for x in E.values()):
                    raise ArithmeticError('Nonzero vacuum equation')
            bad = einstein(*metric(mu, r, s, ell, 1, 2, True))
            failed = sum(x.p.get((EPS,), 0) != 0 for x in bad.values())
            if not failed or any(x.p.get((), 0) for x in bad.values()):
                raise ArithmeticError('Reversed shift control failed')
            print('mu', mu, 'r', r, 's', s, 'ell', ell, 'two basis checks passed,',
                  failed, 'nonzero components with reversed shift')


if __name__ == '__main__':
    main()
