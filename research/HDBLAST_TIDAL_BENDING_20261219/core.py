"""Exact graph and gauge checks for core.md. Run python3 -I -B core.py with SymPy.

At a point choose geodesic coordinates on the spatial shell, unit time lapse
there and background Gaussian normal distance x. The bulk coordinate order
is t, y1, y2, y3, x. Only the first jet of the metric perturbation is used.
"""
from sympy import Matrix, diag, expand, factor, sqrt, symbols


def check(name, residual):
    value = factor(residual)
    if value != 0:
        raise ArithmeticError(f"{name}: {value}")
    print("Verified", name)


def main():
    # Israel in a material orthonormal frame.
    eta = diag(-1, 1, 1, 1)
    density, F, g = symbols("Sigma F g")
    stress = density * diag(1, 1, 1, 1)
    jump = -6*(stress - eta*(eta*stress).trace()/3)
    J = density*(g - 8*density + F)
    check("interior normal equation", J/density - jump.trace()/2 - g - F)

    # Taylor data of the background in x. ap, cp are the derivatives of
    # the mixed curvature eigenvalues. h and dh are arbitrary symmetric jets.
    a, c, ap, cp, eps, xi = symbols("a c ap cp eps xi")
    G = diag(-1, 1, 1, 1, 1)
    B = diag(a, c, c, c, 0)
    Gx = 2*G*B
    Gxx = 2*G*(diag(ap, cp, cp, cp, 0) + 2*B*B)

    def symmetric(name):
        return Matrix(5, 5, lambda i, j: symbols(f"{name}_{min(i,j)}{max(i,j)}"))

    h = symmetric("h")
    dh = [symmetric(f"d{i}h") for i in range(5)]
    dx = symbols("xi_d0:4")
    dd = symbols("xi_dd0:4")
    x = 4
    # First order metric inverse, partial derivatives and normal on x=eps*xi.
    pull = h + xi*Gx
    inverse = G - eps*G*pull*G
    dg = [eps*m for m in dh]
    dg[x] += Gx + eps*xi*Gxx
    n = Matrix([-eps*d for d in dx] + [1+eps*h[x,x]/2])
    normal = inverse*n
    U = [1+eps*pull[0,0]/2] + [eps*v for v in symbols("v1:4")]

    def connection(k, i, j):
        # First-kind Christoffel symbol.
        return (dg[i][k,j]+dg[j][k,i]-dg[k][i,j])/2

    # K_ii = -n_M (X^M_,ii + Gamma^M_AB X^A_,i X^B_,i).
    # Only the diagonals contribute through first order since both
    # background tensors are diagonal. The mixed normal slope terms are
    # included before extracting the first coefficient in eps.
    scalar = 0
    for i in range(4):
        Kii = -eps*dd[i]*n[x] - sum(
            normal[k]*(connection(k, i, i) + 2*eps*dx[i]*connection(k, x, i))
            for k in range(5))
        Qii = inverse[i,i]+2*U[i]**2
        scalar += Qii*Kii
    check("background contraction", scalar.subs(eps, 0) - (3*c-a))
    first = expand(scalar.diff(eps).subs(eps, 0))
    W = ap-3*cp
    metric = first.subs(xi, 0).subs(dict.fromkeys(dd, 0))
    expected = sum(dh[x][i,i]/2 - B[i,i]*h[i,i] - dh[i][x,i] for i in range(4))
    expected -= (3*c-a)*h[x,x]/2
    check("graph curvature and metric forcing", first + sum(dd) + W*xi - expected)

    # Pure coordinate perturbation h = -Lie_zeta G, xi = zeta^x.
    # t_i = partial_i zeta^i, tx_i = partial_x partial_i zeta^i.
    t = symbols("t0:4")
    tx = symbols("tx0:4")
    zx = symbols("zeta_x")
    gauge = {h[x,x]: -2*zx}
    for i in range(4):
        gauge[h[i,i]] = -Gx[i,i]*xi - 2*G[i,i]*t[i]
        gauge[dh[x][i,i]] = (-Gxx[i,i]*xi - Gx[i,i]*(zx+2*t[i])
                             - 2*G[i,i]*tx[i])
        gauge[dh[i][x,i]] = -dd[i] - G[i,i]*tx[i]
    check("pure gauge cancellation", first.xreplace(gauge))

    phi, psi, alpha, phip, psip, bt = symbols("phi psi alpha phip psip bt")
    longitudinal = {h[x,x]: 2*alpha}
    for i in range(4):
        m, mp = (phi, phip) if i == 0 else (psi, psip)
        longitudinal[h[i,i]] = 2*G[i,i]*m
        longitudinal[dh[x][i,i]] = 2*Gx[i,i]*m + 2*G[i,i]*mp
        longitudinal[dh[i][x,i]] = bt if i == 0 else 0
    time, space = phip-a*alpha+bt, psip-c*alpha
    check("longitudinal forcing", metric.xreplace(longitudinal)+time-3*space)

    # AdS values and an independent differentiation of the exact radial law.
    e, q, v = symbols("e q v", positive=True)
    A = sqrt(1+e**2)
    geom = (3+2*e**2)/(e*A)
    frequency = 3/e**2+1/A**2
    check("stationary value", 3*A/e-e/A-geom)
    check("normal derivative", A*geom.diff(e)+frequency)
    r = e+q
    dynamic = sqrt(1+r*r+v*v)
    accel = 3*dynamic**2/r-r-dynamic*(geom+F)
    rest = {q: 0, v: 0, F: 0}
    check("radial displacement", accel.diff(q).subs(rest)+frequency)
    check("radial velocity", accel.diff(v).subs(rest))
    check("radial forcing", accel.diff(F).subs(rest)+A)


if __name__ == "__main__":
    main()
