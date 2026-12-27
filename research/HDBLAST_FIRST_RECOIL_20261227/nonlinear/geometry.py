"""5D outgoing null coordinates. Exact checks with SymPy 1.14.

Unit S^3 metric gamma. The full real multiplet is normalized so its
quadratic angular gradient tensor is lambda * psi**2 * gamma / 3.
Einstein G - 6g = 6T becomes Ric + 4g = 6 sum(dphi tensor dphi).
"""
from functools import cache
from sympy import Function, Rational, cancel, diag, diff, simplify, sin, sqrt, symbols

if not __debug__:
    raise SystemExit("Enable assertions")

u, r, x, y, z = coords = symbols("u r x y z", real=True, positive=True)
ell, e = symbols("lambda e", positive=True)
a, h, m, psi, Y = [Function(name)(u, r) for name in ("a", "h", "m", "psi", "Y")]
H = a*h
metric = diag(-a*H, 0, r**2, r**2*sin(x)**2, r**2*sin(x)**2*sin(y)**2)
metric[0,1] = metric[1,0] = -a
inv = simplify(metric.inv())
dim = range(5)


@cache
def connection(k, i, j):
    return cancel(sum(inv[k,l]*(diff(metric[l,i], coords[j])
                                + diff(metric[l,j], coords[i])
                                - diff(metric[i,j], coords[l]))/2 for l in dim))


@cache
def ric(i, j):
    result = 0
    for k in dim:
        result += diff(connection(k,i,j), coords[k])-diff(connection(k,i,k), coords[j])
        for l in dim:
            result += (connection(k,k,l)*connection(l,i,j)
                       - connection(k,i,l)*connection(l,j,k))
    return simplify(result)


def zero(expr):
    residual = simplify(expr)
    assert residual == 0, residual


# Independent projections from the five-dimensional connection.
rr = ric(1,1)
ru_mixed = sum(inv[1,j]*ric(j,0) for j in dim)
angular = ric(2,2)
zero(rr-3*diff(a,r)/(r*a))
zero(ru_mixed+3*diff(h,u)/(2*r))
zero(angular-(2-2*h-r*diff(H,r)/a))
for i in (3,4):
    zero(ric(i,i)-angular*metric[i,i]/r**2)
print("Ricci projections from 5D metric passed")

pr, pu = diff(psi,r), diff(psi,u)
ar = 2*r*a*pr**2
mr = 2*r**3*(h*pr**2+ell*psi**2/r**2)
mu = 4*r**3*(h*pr-pu/a)*pu
radial = {diff(a,r):ar, diff(h,r):2*r+2*m/r**3-mr/r**2}
massform = {h:1+r**2-m/r**2}

zero((rr-6*pr**2).xreplace(radial))
zero((angular+4*r**2-2*ell*psi**2).xreplace(radial).xreplace(massform))
zero((ru_mixed-6*(h*pr-pu/a)*pu).xreplace({diff(h,u):-mu/r**2}))
zero(diff(H,r).xreplace(radial)-a*(2*r+2*m/r**3-2*ell*psi**2/r))
print("Radial constraints, mass flux and H derivative passed")


def wave(field):
    # Divergence with sqrt(-g) divided by the unit angular volume factor.
    return sum(diff(a*r**3*inv[i,j]*diff(field,coords[j]), coords[i])
               for i in range(2) for j in range(2))-a*r*ell*field


weight = Rational(3,2)*diff(H,r)/r+Rational(3,4)*H/r**2+a*ell/r**2
zero(wave((e/r)**Rational(3,2)*Y)/(e*r)**Rational(3,2)
     +2*diff(Y,u,r)-diff(H*diff(Y,r),r)+weight*Y)
pur = (diff(H*pr,r)+3*(H*pr-pu)/r-a*ell*psi/r**2)/2
zero(wave(psi).xreplace({diff(psi,r,u):pur}))
print("Scalar wave and rescaling passed")

# The residual in m_u is transported radially by (a E)_r = 0.
E = diff(m,u)-mu
transport = diff(a*E,r).xreplace({diff(m,u,r):diff(mr,u)})
transport = transport.xreplace({diff(psi,r,u):pur})
zero(transport.xreplace({diff(a,r):ar, diff(h,u):-diff(m,u)/r**2}))
print("Radial propagation of mass evolution constraint passed")

# Total derivative on an ingoing radial null boundary.
zero(-a*H-2*a*(-H/2))
zero(mu-H*mr/2+4*r**3/a*(pu-H*pr/2)**2+H*ell*r*psi**2)

# Wall proper time gauge a=1/b, b=sqrt(h)>0. N=(-1,b).
b, J = symbols("b J", positive=True)
L = symbols("L", real=True)
v = (L+sqrt(L**2+4*J))/2
wall = {a:1/b, h:b**2, r:e, pu:v, pr:L/b}
zero(v*(v-L)-J)
zero(mu.xreplace(wall)+4*e**3*b*J)
zero(((v-L)**2+v**2-ell*psi**2/e**2)/2 - J - (L**2-ell*psi**2/e**2)/2)
print("Moving null boundary and wall energy and pressure identities passed")

# Remaining independent bulk component. Differentiate the constraints and
# eliminate the mixed wave derivative. Ric^r_u and Ric_ur then fix Ric_uu.
hr = radial[diff(h,r)]
res = ric(0,1)-4*a-6*pu*pr
res = res.xreplace({diff(h,r,2):diff(hr,r), diff(a,r,2):diff(ar,r),
                    diff(a,u,r):diff(ar,u)})
res = res.xreplace({diff(psi,r,u):pur})
res = res.xreplace({diff(m,r):mr, diff(a,r):ar, diff(h,r):hr})
zero(res.xreplace(massform))
print("Remaining bulk equation passed")
