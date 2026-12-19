"""Affine-null metric checks. Python standard library, exact rational jets.

A Cartesian chart projects a unit three-sphere onto its first three
coordinates. Differentiate the actual metric through second order, form
Riemann from the connection of the first kind, and contract. No background
Einstein equations are used. The angular tests include a trace, a gradient
and a mixed trace-free Hessian of the same harmonic.
"""
from fractions import Fraction as Q
from itertools import product
from math import comb
from random import Random

if not __debug__:
    raise RuntimeError("Use Python with assertions enabled")

# Taylor polynomials in (u, x, z1, z2, z3, perturbation).
# Keep four angular orders in Y, two metric orders, one perturbation order.
origin = (0,)*6
axes = tuple(tuple(int(i==j) for i in range(6)) for j in range(6))


class Jet(dict):
    degree = 4

    def __add__(self, other):
        r = Jet(self)
        if not isinstance(other, Jet):
            other = {origin: other}
        for k,v in other.items():
            r[k] = r.get(k, 0) + v
            if not r[k]:
                del r[k]
        return r

    __radd__ = __add__

    def __neg__(self):
        return Jet((k,-v) for k,v in self.items())

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        if not isinstance(other, Jet):
            return Jet((k,v*other) for k,v in self.items() if other)
        r = Jet()
        for i,a in self.items():
            for j,b in other.items():
                k = tuple(map(int.__add__, i, j))
                if k[5] <= 1 and sum(k[:5]) <= Jet.degree:
                    r[k] = r.get(k, 0) + a*b
        return r

    __rmul__ = __mul__

    def derivative(self, i):
        return Jet((tuple(map(int.__sub__, k, axes[i])), k[i]*a)
                   for k,a in self.items() if k[i])

    def at(self, *directions):
        r = self
        for i in directions:
            r = r.derivative(i)
        return r.get(origin, 0)


u,x,z1,z2,z3,eps = [Jet({k:1}) for k in axes]
z = [z1,z2,z3]
sphere = range(3)
bulk = range(5)


def angular(ell):
    Jet.degree = 4
    r2 = sum(a*a for a in z)
    # Restrict powers (X4+i X1)^n and X2 (X4+i X1)^(n-1) to the sphere.
    def harmonic(n, odd):
        out = Jet()
        power = Jet({origin:1})
        for k in range(min(4,n)+1):
            if k % 2 == odd:
                m = Q(n-k,2)
                out += comb(n,k)*(-1)**(k//2)*power*(1-m*r2+m*(m-1)/2*r2*r2)
            power *= z1
        return out

    Y = harmonic(ell,0)+Q(1,ell)*harmonic(ell,1)+z2*harmonic(ell-1,1)*Q(1,ell-1)
    Jet.degree = 2
    Omega = {(i,j): int(i==j)+z[i]*z[j] for i,j in product(sphere, repeat=2)}
    radial = sum(z[i]*Y.derivative(i+2) for i in sphere)
    Hess = {(i,j): Y.derivative(i+2).derivative(j+2)-Omega[i,j]*radial
            for i,j in product(sphere, repeat=2)}
    assert Y.at() == Y.at(2) == Hess[0,1].at() == 1
    assert sum(Hess[i,i].at() for i in sphere) == -ell*(ell+2)
    return Y,Omega,Hess


def check(ell, rng):
    Y,Omega,Hess = angular(ell)
    L = ell*(ell+2)

    def field():
        return sum(Q(rng.randint(-9,9),3)*m for m in (1,u,x,u*u,u*x,x*x))

    R = Q(rng.randint(3,9),4)+x*Q(rng.randint(1,6),4)+u*(2+x-u)
    H,m,w,h,psi = [field() for _ in range(5)]
    g = {(i,j):Jet() for i,j in product(bulk,repeat=2)}
    g[0,0] = -H-eps*m*Y
    g[0,1] = g[1,0] = Jet({origin:-1})
    for i in sphere:
        g[0,i+2] = g[i+2,0] = eps*w*Y.derivative(i+2)
        for j in sphere:
            g[i+2,j+2] = R*R*((1+2*eps*psi*Y)*Omega[i,j]+2*eps*h*Hess[i,j])

    # Metric inverse at the expansion point through first order.
    radius = R.at()
    inv = {(0,1):-1,(1,0):-1,(1,1):H.at()}
    inv.update({(a,a):1/radius**2 for a in range(2,5)})
    dinv = {(i,j):-sum(v*t*g[a,b].at(5) for (k,a),v in inv.items()
                       for (b,l),t in inv.items() if k==i and l==j)
            for i,j in product(bulk,repeat=2)}
    dinv = {k:v for k,v in dinv.items() if v}

    def connection(*order):
        return {(a,b,c):Q(1,2)*(g[a,c].at(b,*order)+g[a,b].at(c,*order)
                                -g[b,c].at(a,*order))
                for a,b,c in product(bulk,repeat=3)}

    A,B = connection(),connection(5)

    def quadratic(a,b,c,d,metric,left,right):
        return sum(v*(left[k,a,d]*right[l,b,c]-left[k,a,c]*right[l,b,d])
                   for (k,l),v in metric.items())

    def riemann(a,b,c,d,*order):
        v = Q(1,2)*(g[a,d].at(b,c,*order)+g[b,c].at(a,d,*order)
                    -g[a,c].at(b,d,*order)-g[b,d].at(a,c,*order))
        if order:
            return (v + quadratic(a,b,c,d,dinv,A,A) + quadratic(a,b,c,d,inv,B,A)
                    + quadratic(a,b,c,d,inv,A,B))
        return v + quadratic(a,b,c,d,inv,A,A)

    def ric(b,d,*order):
        v = sum(t*riemann(a,b,c,d,*order) for (a,c),t in inv.items())
        if order:
            v += sum(t*riemann(a,b,c,d) for (a,c),t in dinv.items())
        return v

    p,s = R.at(1)/radius,R.at(0)/radius
    tr = psi-Q(L,3)*h
    assert ric(1,1,5) == -3*(tr.at(1,1)+2*p*tr.at(1))
    assert ric(1,2,5) == (2*p*p*w.at()-p*w.at(1)/2-w.at(1,1)/2
                          -2*psi.at(1)+2*h.at(1))
    assert 2*ric(0,1,5) == (m.at(1,1)+3*p*m.at(1)-L*w.at(1)/radius**2
                            -6*tr.at(0,1)+(3*H.at(1)-6*s)*tr.at(1)-6*p*tr.at(0))
    assert ric(2,3,5)-2*h.at()*ric(2,2) == (
        radius**2*(2*h.at(0,1)-H.at()*h.at(1,1)+3*p*h.at(0)
                   +(3*s-3*H.at()*p-H.at(1))*h.at(1))
        -w.at(1)-p*w.at()-psi.at())
    assert riemann(1,2,1,3,5) == -radius**2*(h.at(1,1)+2*p*h.at(1))



def transport(rng):
    """Check the differentiated angular equation and speed cancellation."""
    def rand():
        return Q(rng.randint(-9,9),5)

    e,p0,x0 = (Q(rng.randint(1,9),5) for _ in range(3))
    S = 1+p0*x0
    R,p = e*S,p0/S
    H,Hx,B,Bx,pu = [rand() for _ in range(5)]
    px = -p*p
    hx,hxx,hxxx,hu,w,wx,psi,psix = [rand() for _ in range(8)]
    wxx = 4*p*p*w-p*wx-4*psix+4*hx
    rhs = (wx+p*w+psi)/R**2
    rhsx = (wxx+px*w+p*wx+psix)/R**2-2*p*rhs
    hux = (rhs+H*hxx-3*p*hu-B*hx)/2
    huxx = (rhsx+Hx*hxx+H*hxxx-3*px*hu-3*p*hux-Bx*hx-B*hxx)/2
    C = hxx+2*p*hx
    Cu = huxx+2*pu*hx+2*p*hux
    Cx = hxxx+2*px*hx+2*p*hxx
    B1 = B-Hx+3*p*H/2
    B2 = Bx+p*B/2-4*pu+2*H*px-2*p*B1

    def source(hx,hu,w,wx,psi,psix):
        return (3*p*p*hu/2+(4*hx-3*psix+Q(3,2)*(p*p*w-p*psi-p*wx))/R**2)

    assert 2*Cu-H*Cx+B1*C+B2*hx == source(hx,hu,w,wx,psi,psix)

    v = rand()
    psi = 3*p0*v*x0/(2*S)
    psix = 3*p0*v/(2*S*S)
    w,wx,wxx = -3*v*x0*(1+p0*x0/2),-3*v*S,-3*v*p0
    hu,hux = -3*v*x0/(2*e*e*S),-3*v/(2*R*R)
    assert wxx == 4*p*p*w-p*wx-4*psix
    assert 2*hux+3*p*hu == (wx+p*w+psi)/R**2
    assert source(0,hu,w,wx,psi,psix) == 0


if __name__ == '__main__':
    rng = Random(190012)
    for ell in (2,3,4,8,12,19):
        for trial in range(3):
            check(ell,rng)
    print("18 exact metric jets passed all five projections, degrees 2 to 19.")
    for trial in range(100):
        transport(rng)
    print("100 exact optical transport and speed cancellation checks passed.")
