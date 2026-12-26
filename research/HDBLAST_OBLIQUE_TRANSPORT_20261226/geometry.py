"""Direct 5D Einstein and null geodesic checks. Python 3.12 and SymPy 1.14."""
from functools import cache
from itertools import product
from sympy import Matrix, Rational, cancel, diag, diff, eye, factor, symbols, zeros

r, f, c, B = symbols('r f c B', positive=True)
ms, mss, Ls, Lss, Bs, Bss = symbols('ms mss Ls Lss Bs Bss')
L = r**2*(1-c**2)/f
m = r**2*(1+r**2-f)


def zero(x):
    assert cancel(x) == 0, factor(x)


def deriv(rules):
    def evaluate(x):
        return cancel(sum(diff(x, k)*v for k, v in rules.items()))
    return evaluate


def geometry(h, d0, d1):
    """Christoffel symbols and all Ricci components directly in five dimensions."""
    # Unit 3-sphere metric is dx.dx/(1+x.x/4)^2 in stereographic coordinates.
    # Evaluate tensors at x=0, an arbitrary point by spherical symmetry.
    g = diag(h, r**2, r**2, r**2)
    inv = g.inv().applyfunc(cancel)
    assert (g*inv-eye(5)).applyfunc(cancel) == zeros(5)
    D = range(5)
    A = (d0, d1)
    dg = [g.applyfunc(op) for op in A] + [zeros(5)]*3
    ddg = {}
    for i,j in product(D,repeat=2):
        if i<2 and j<2:
            ddg[i,j] = dg[j].applyfunc(A[i])
        elif i==j:
            ddg[i,j] = diag(0,0,-r**2,-r**2,-r**2)
        else:
            ddg[i,j] = zeros(5)
    for i,j in product(D,repeat=2):
        assert ddg[i,j] == ddg[j,i]

    @cache
    def lower(k,a,b):
        return (dg[a][k,b]+dg[b][k,a]-dg[k][a,b])/2

    @cache
    def gamma(i,a,b):
        return cancel(sum(inv[i,k]*lower(k,a,b) for k in D))

    @cache
    def dgamma(j,i,a,b):
        # Differentiate g_ki Gamma^i_ab and raise the first index.
        return cancel(sum(inv[i,k] * (
            (ddg[j,a][k,b]+ddg[j,b][k,a]-ddg[j,k][a,b])/2
            -sum(dg[j][k,l]*gamma(l,a,b) for l in D)
            ) for k in D if inv[i,k]!=0))

    def ricci(a,b):
        return cancel(sum(dgamma(i,i,a,b)-dgamma(b,i,a,i)
            +sum(gamma(i,i,k)*gamma(k,a,b)-gamma(i,b,k)*gamma(k,a,i)
                 for k in D) for i in D))

    return g, inv, gamma, Matrix(5,5,ricci)


def single_stream():
    # f,c are independent symbols. The derivative rules enforce the definitions
    # m=r^2(1+r^2-f) and L=r^2(1-c^2)/f with m,L depending only on s.
    fs, fr = -ms/r**2, 4*r+2*(1-f)/r
    cs = -(Ls*f+L*fs)/(2*r**2*c)
    cr = (1-c**2)*(2/r-fr/f)/(2*c)
    Br = (Ls-ms*L**2/r**4)/(2*r**2*c**3)
    ds = deriv({f:fs, c:cs, B:Bs, Bs:Bss, ms:mss, Ls:Lss})
    dr = deriv({r:1, f:fr, c:cr, B:Br, Bs:ds(Br)})
    for a,b in [(ds(m),ms),(dr(m),0),(ds(L),Ls),(dr(L),0)]:
        zero(a-b)

    h = Matrix([[-f*B**2,-B/c],[-B/c,-L/(r*c)**2]])
    zero(h.det()+B**2)
    g, inv, gamma, Ric = geometry(h,ds,dr)
    # Null geodesics with k^s=0, k^r=c and squared angular momentum L.
    zero(c**2*g[1,1]+L/r**2)
    for i in range(2):
        zero((c*cr if i==1 else 0)+gamma(i,1,1)*c**2+gamma(i,2,2)*L/r**4)
    for i in range(2,5):
        zero(-2*c/r**3+2*gamma(i,1,i)*c/r**2)

    # Intensity multiplies the shell of isotropically distributed angular directions.
    amp = -ms/(4*r**3*B*c)
    zero(dr(B*r**3*amp*c))
    k = c*g[:,1]
    T = amp*(k*k.T + diag(0,0,L/3,L/3,L/3))
    zero((inv*T).trace())
    # Traceless source and G-6g=6T imply Ric+4g=6T.
    for value in Ric+4*g-6*T:
        zero(value)
    # Hess r(U,U) from the computed Christoffels in an arbitrary boosted
    # radial frame. beta = radial derivative along the unit normal.
    v, beta = symbols('v beta')
    u = Matrix([beta*(1-v/c)/(B*f),beta*v,0,0,0])
    n = Matrix([beta*(v-1/c)/(B*f),beta,0,0,0])
    def frame(x):
        zero(cancel(x).subs(beta**2,f/(1-v**2)))
    def dot(a,b,t):
        return (a.T*t*b)[0]
    frame(dot(u,u,g)+1)
    frame(dot(n,n,g)-1)
    frame(dot(u,n,g))
    J = amp*beta**2*(1-v*c)*(c-v)/f**2
    P = amp*beta**2*(c-v)**2/f**2
    frame(dot(u,n,T)+J)
    frame(dot(n,n,T)-P)
    frame(ms*u[0]/beta+4*r**3*(J+v*P))
    hess = -sum(gamma(1,i,j)*u[i]*u[j] for i,j in product(range(2), repeat=2))
    frame(hess+r+m/r**3+2*r*P)
    print('Boosted projections, proper mass change and Hessian of the radius pass.')
    print('Single stream: null geodesics, conserved intensity, stress trace and all 25 Ricci entries pass.')


def bondi():
    # Independent outgoing coordinate chart. The mass and lapse now depend
    # on both coordinates. Compute the full Ricci tensor before contraction.
    A, Au, Ar, Auu, Aur, Arr = symbols('A Au Ar Auu Aur Arr')
    fu, fr, fuu, fur, frr = symbols('fu fr fuu fur frr')
    du = deriv({A:Au, Au:Auu, Ar:Aur, f:fu, fu:fuu, fr:fur})
    dr = deriv({r:1, A:Ar, Au:Aur, Ar:Arr, f:fr, fu:fur, fr:frr})
    h = Matrix([[-A**2*f,-A],[-A,0]])
    g, inv, _, Ric = geometry(h,du,dr)
    T = (Ric-((inv*Ric).trace()/2+6)*g)/6
    zero(Ar/A-2*r*T[1,1])
    zero(dr(m)+4*r**3*(T*inv)[0,0])
    zero(du(m)-4*r**3*(T*inv)[0,1])

    p, ell = symbols('p ell')
    K = (p*f+ell**2/(r**2*p))/2
    speed = -diff(A*K,p)
    dp = dr(A*K)
    zero(-2*K*p+f*p**2+ell**2/r**2)
    zero(du(K)+speed*dr(K)+dp*diff(K,p)+p*du(m)/(2*r**2)+Ar*K*speed/A)
    zero(dr(speed)+diff(dp,p))
    print('Bondi: Einstein projections, Hamiltonian transport and phase volume pass.')


def junctions():
    # The source time and wall time are separately normalized.
    e, a0, b, sig, pressure = symbols('e a0 b sig pressure')
    normal = 3*b*pressure/e-2*sig**2-e*sig/a0
    temp = (e+(1+e**2-b**2)/e+2*e*normal)/b
    residual = cancel(temp-e/a0-6*pressure-4*sig).subs(b,a0-2*e*sig)
    zero(cancel(residual).subs(a0**2,1+e**2))
    a, R, mu, P, J, H = symbols('a R mu P J H')
    tension = Rational(9,8)
    S = tension+R
    H2 = S**2-1-1/a**2+mu/a**4
    dR = 2*J-4*H*R
    dmu = -4*a**4*(S*J+H*P)
    dH = -4*S*R+1/a**2-2*mu/a**4-2*P
    zero(2*H*dH-2*S*dR-2*H/a**2-(dmu-4*H*mu)/a**4)
    zero((dH+H2+1+mu/a**4+2*P)/S-(tension-3*R))
    print('Stationary emitter pressure, wall Friedmann derivative and temporal junction pass.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    single_stream()
    bondi()
    junctions()
