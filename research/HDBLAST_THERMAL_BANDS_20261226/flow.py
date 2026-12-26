"""Independent local checks of the multistream equations in flow.md.

Run python3 -IB flow.py with SymPy 1.14. No trajectory solver is imported.
"""
from fractions import Fraction as Q
from itertools import combinations

from sympy import Matrix, cancel, diff, factor, sqrt, symbols


def zero(value):
    assert cancel(value) == 0, factor(value)


def check_geometry():
    # Base metric in (T,x). The unit sphere factor has dimension three.
    r, f, k = symbols('r f K', positive=True)
    c, h, ft, fx, ht, hx = symbols('c chi f_T f_x chi_T chi_x')
    def derivative(a, expr):
        df, dh, dr = ((ft, ht, 0), (fx, hx, r**2))[a]
        return diff(expr,f)*df + diff(expr,h)*dh + diff(expr,r)*dr

    g = Matrix([[-f, f*h-r**2], [f*h-r**2, 2*h*r**2-f*h**2]])
    inv = g.inv().applyfunc(cancel)
    zero(g.det()+r**4)
    def hessian(i,j):
        gamma = sum(inv[1,a]*(derivative(i,g[j,a])+derivative(j,g[i,a])
                              -derivative(a,g[i,j]))/2 for a in range(2))
        return cancel(derivative(i,derivative(j,r))-r**2*gamma)
    H = Matrix(2,2,hessian)
    lap = (inv*H).trace()
    # (G_AB - 6 g_AB)/6 from the warped-product Einstein tensor.
    stress = (-H/(2*r)+g*(lap/(2*r)-(1-f)/(2*r**2)-1)).applyfunc(cancel)
    U = Matrix([1/sqrt(f),0])
    N = Matrix([(h*f/r**2-1)/sqrt(f),sqrt(f)/r**2])
    def dot(v,w,G=g):
        return (v.T*G*w)[0]
    zero(dot(U,U)+1)
    zero(dot(N,N)-1)
    zero(dot(U,N))
    rho, J, P = (cancel(x) for x in
                 (dot(U,U,stress),-dot(U,N,stress),dot(N,N,stress)))
    mass = r**2*(1+r**2-f)
    zero(derivative(0,mass)+4*r**3*f*J)
    zero(derivative(1,mass)+h*derivative(0,mass)-4*r**5*(rho-J))
    zero(ht-2*r**3*(rho-2*J+P)/f)
    print('Metric, static frame and three Einstein projections passed.')

    ray = k*(U+c*N)/sqrt(f)
    L = (1-c**2)*r**2/f
    d = (1-c)**2/c
    V = h+L/(c*(1+c))
    zero(dot(ray,ray)+k**2*L/r**2)
    zero((g*ray)[0]+k)
    zero(ray[0]/ray[1]-V)
    # Covariant geodesic equation for k_T = -K includes no angular
    # derivative of the sphere metric, because r_T = 0.
    geo = -dot(ray,ray,g.applyfunc(lambda y: derivative(0,y)))/(2*k*ray[1])
    zero(geo-4*r**3*f*J*d/(2*f**2)+ht)
    zero(geo-2*r**3*((c+1/c)*J-rho-P)/f)
    zero(derivative(1,mass)+V*derivative(0,mass)-4*r**5*(rho-J/c))
    print('Null direction, Kodama energy and polar mass drift passed.')


def check_wall():
    a, S, H, c, rho, h = symbols('a S H c rho chi', positive=True)
    F = S**2-H**2
    J, P = rho*(S-H*c)*(S*c-H)/F, rho*(S*c-H)**2/F
    V = h+(1-c)/(c*F)
    Vw = h+1/(H*(S+H))
    M = 4*a**5*F*rho*c
    incoming = M*(Vw-V)
    cw = (S*c-H)/(S-H*c)
    zero(Vw-V-(S*c-H)/(H*c*F))
    zero(incoming-4*a**5*(S*J+H*P)/H)
    zero(incoming*(S-H*c)/(2*F)-2*a**5*J/H)
    zero((S-H*c)/F-1/(S+H*cw))
    # Two-sided heat equals the emitted proper energy times the wall
    # energy ratio, with the crossing-label increment ds/dx.
    e, K, ds, Je = symbols('e K ds Je', positive=True)
    mass_rate = 4*e**3*K*Je*ds
    zero(mass_rate*(S-H*c)/(2*a*F)-2*e**3*Je*ds*K*(S-H*c)/(a*F))
    print('Moving mass, pressure, incidence and two-sided absorption passed.')


def check_spread():
    F, f, a, b, r = symbols('F f a b r', positive=True)
    la, lb = (1-a**2)/F, (1-b**2)/F
    diff_d = (1-a)**2/a-(1-b)**2/b
    kernel = (la-lb)*diff_d/(2*f**2)
    zero(kernel-(a-b)**2*(a+b)*(1-a*b)/(2*f**2*F*a*b))
    stable = (la-lb)*(la+lb-F*la*lb)/(2*r**4*a*b*(a+b)*(1+a*b))
    zero((diff_d/(2*f**2)).subs(f,r**2*F)-stable)
    zero(1-a*b-(a-b)-(1-a)*(1+b))
    zero(a+b-2*a*b-(a*(1-b)+b*(1-a)))

    # Independent exact-rational comparisons of the local balance.
    # Representative curvatures and weights, unrelated to a particular fit.
    f, F = Q(7), Q(7,9)
    tests = 0
    for n in (1,2,3,4):
        for speeds in combinations([Q(i,10) for i in range(1,11)],n):
            M = [Q(i+1,17) for i in range(n)]
            L = [(1-c*c)/F for c in speeds]
            d = [(1-c)**2/c for c in speeds]
            G = [sum(m*(x-y) for m,y in zip(M,d))/(2*f*f) for x in d]
            assert sum(m*g for m,g in zip(M,G))==0
            loss = sum(m*l*g for m,l,g in zip(M,L,G))
            pair = sum(M[i]*M[j]*(L[i]-L[j])*(d[i]-d[j])/(2*f*f)
                       for i,j in combinations(range(n),2))
            assert loss==pair and (loss==0 if n==1 else loss>0)
            mean = sum(m*c for m,c in zip(M,speeds))/sum(M)
            var = sum(m*(c-mean)**2 for m,c in zip(M,speeds))/sum(M)
            assert (loss*F*f**2)**2 >= 2*sum(M)**4*var**3
            tests+=1
    assert tests==385
    print('Pair kernel, mean cancellation and variance bound passed on',tests,'mixtures.')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled.')
    check_geometry()
    check_wall()
    check_spread()
