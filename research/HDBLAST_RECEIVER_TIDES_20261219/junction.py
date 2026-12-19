"""Direct checks of a displaced receiver in an affine null chart.

Python standard library. Dual numbers carry exact rational first variations.
The actual second form uses the coordinate connection and embedding Hessian.
Tests do not require solving the bulk equations or the background junctions.
"""
from fractions import Fraction as Q
from itertools import product
from random import Random

if not __debug__:
    raise RuntimeError("Use Python with assertions enabled")


class Linear:
    def __init__(self, value=0, variation=0):
        self.a, self.b = Q(value), Q(variation)

    def __add__(self, other):
        if isinstance(other, Linear):
            return Linear(self.a + other.a, self.b + other.b)
        return Linear(self.a + other, self.b)

    __radd__ = __add__

    def __neg__(self):
        return Linear(-self.a, -self.b)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        if isinstance(other, Linear):
            return Linear(self.a * other.a, self.a * other.b + self.b * other.a)
        return Linear(self.a * other, self.b * other)

    __rmul__ = __mul__

    def __truediv__(self, other):
        if isinstance(other, Linear):
            return self * Linear(1/other.a, -other.b/other.a**2)
        return Linear(self.a / other, self.b / other)

    def __rtruediv__(self, other):
        return Linear(other) / self

    def __eq__(self, other):
        return (self.a, self.b) == (other.a, other.b)


def trial(rng, ell, solve_tf):
    def pick():
        return Q(rng.randint(-8, 8), 5)

    e = Q(9, 5)
    L = ell * (ell + 2)
    b = Q(rng.randint(5, 10), 5)
    xb = Q(rng.randint(2, 9), 5)
    r = e + b*xb
    bt = pick()
    mu = e**2 * (1+e**2-b**2)
    H = (1+r*r-mu/r**2)/b**2 + 2*bt*xb/b
    Hx = 2*(r+mu/r**3+bt)/b
    Hxx = 2-6*mu/r**4
    Hu, Hux = pick(), pick()
    p, s = b/r, bt*xb/r
    sx = bt/r-p*s
    N = Q(rng.randint(4, 21), 4)
    X1, X2 = (N*N-H)/2, pick()
    J = (s+p*X1)/N
    N1 = (Hu+Hx*X1+2*X2)/(2*N)
    p1 = sx-p*p*X1
    D, D1, D2 = pick(), pick(), pick()
    m, mx, mu_t = pick(), pick(), pick()
    w, wx, wu = pick(), pick(), pick()
    psi, psix, psiu = pick(), pick(), pick()
    h, G, hu = pick(), pick(), pick()
    if solve_tf:
        D = w+r*r*((H+X1)*G-hu)

    # Unit sphere normal coordinates. Y=1 at the evaluation point.
    ang, bulk, wall = range(2, 5), range(5), (0, 2, 3, 4)
    Yi = {i: pick() for i in ang}
    Yij = {}
    for i,j in product(ang,repeat=2):
        if i <= j:
            Yij[i,j] = Yij[j,i] = pick()
    Yij[4,4] = -L-Yij[2,2]-Yij[3,3]

    eps = Linear(0, 1)
    g = {ij: Linear() for ij in product(bulk, repeat=2)}
    dg = {ijk: Linear() for ijk in product(bulk, repeat=3)}
    g[0,0], g[0,1], g[1,0] = -H-eps*(m+Hx*D), Linear(-1), Linear(-1)
    dg[0,0,0] = -Hu-eps*(mu_t+Hux*D)
    dg[1,0,0] = -Hx-eps*(mx+Hxx*D)

    for i in ang:
        dg[i,0,0] = -eps*m*Yi[i]
        g[i,0] = g[0,i] = eps*w*Yi[i]
        dg[1,0,i] = dg[1,i,0] = eps*wx*Yi[i]
        dg[0,0,i] = dg[0,i,0] = eps*wu*Yi[i]
        for j in ang:
            dg[j,0,i] = dg[j,i,0] = eps*w*Yij[i,j]
            g[i,j] = r*r*((1+2*eps*(psi+p*D))*(i==j) + 2*eps*h*Yij[i,j])
            dg[0,i,j] = (2*(s+eps*sx*D)*g[i,j]
                         + 2*eps*r*r*(psiu*(i==j)+hu*Yij[i,j]))
            dg[1,i,j] = (2*(p-eps*p*p*D)*g[i,j]
                         + 2*eps*r*r*(psix*(i==j)+G*Yij[i,j]))
    # Angular derivatives of g_ij multiply a first-order normal component.
    # Their background values vanish in these coordinates.

    lapse = N+eps*(m+Hx*D+2*D1)/(2*N)
    tangent = {0:{0:Linear(1),1:X1+eps*D1}}
    tangent.update({i:{i:Linear(1),1:eps*D*Yi[i]} for i in ang})
    second = {(0,0): X2+eps*D2}
    for i in ang:
        second[0,i] = second[i,0] = eps*D1*Yi[i]
        for j in ang:
            second[i,j] = eps*D*Yij[i,j]

    n = {0:-1/lapse, 1:(X1+eps*D1-g[0,0])/lapse}
    n.update({i: eps*(w-D)*Yi[i]/(N*r*r) for i in ang})
    lowered = {i:sum(n[k]*g[k,i] for k in bulk) for i in bulk}
    assert sum(lowered[i]*n[i] for i in bulk) == Linear(1)
    assert all(sum(lowered[i]*v for i,v in t.items()) == Linear() for t in tangent.values())

    # Lowered first-kind Christoffel contraction with the normal.
    conn = {(i,j):sum(n[k]*(dg[i,j,k]+dg[j,i,k]-dg[k,i,j])/2 for k in bulk)
            for i,j in product(bulk,repeat=2)}
    K = {(i,j):-lowered[1]*second[i,j] -
            sum(ti*tj*conn[a,b_] for a,ti in tangent[i].items()
                for b_,tj in tangent[j].items()) for i,j in product(wall,repeat=2)}
    U = {0:1/lapse}
    U.update({i:-eps*(w-D)*Yi[i]/(N*r*r) for i in ang})
    Kuu = sum(U[i]*U[j]*K[i,j] for i,j in product(wall,repeat=2))

    # Compare with the wall formulas, including off-junction data.
    alpha = (m+Hx*D+2*D1)/(2*N*N)
    alpha1 = ((mu_t+X1*mx+(Hux+X1*Hxx)*D+Hx*D1+2*D2)/(2*N*N)
              -2*alpha*N1/N)
    time = -N1/N**2-Hx/(2*N)
    assert Kuu == time+eps*(-alpha1/N-time*alpha-(mx+Hxx*D)/(2*N))
    M = alpha+p*w-wx/2-p*D
    for i in ang:
        assert sum(U[j]*K[j,i] for j in wall) == -eps*M*Yi[i]
    P1 = psiu+X1*psix+p1*D+p*D1
    density = N*(p*alpha+psix-p*p*D)-P1/N+J*alpha
    shear = N*G-(hu+X1*G-(w-D)/r**2)/N
    for i,j in product(ang,repeat=2):
        assert K[i,j] == (N*p-J)*g[i,j]+eps*r*r*(density*(i==j)+shear*Yij[i,j])

    if solve_tf:
        assert shear == 0
        Ax = psix-L*G/3
        A1 = psiu+X1*psix-L*(hu+X1*G)/3
        assert density == (J*(alpha-p*D)
                           +(N*N*Ax-A1-L*w/(3*r*r)+p*m/2
                             +((L-3)/(3*r*r)+2*mu/r**4)*D)/N)


if __name__ == "__main__":
    rng = Random(191026)
    for ell, tf in product((2,3,6,11), (False,True)):
        for _ in range(6):
            trial(rng,ell,tf)
    print("48 exact graph tests passed, including 24 with isotropic spatial curvature.")
