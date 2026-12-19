"""Exact local series checks for the source response to a delayed tide.

Only the standard library is required. Taylor arrays hold derivatives,
so products use binomial coefficients. The prescribed spatial shear has
arbitrary subleading coefficients. A short-time expansion of the quiet
core condition is needed only through degree n+2 in M+P.
"""
from fractions import Fraction as Q
from math import comb, exp, factorial, sqrt

if not __debug__:
    raise RuntimeError("Use Python with assertions enabled")


def first(f, order, value):
    assert all(v == 0 for v in f[:order]) and f[order] == value


def test(n, degree, density, amp):
    e = Q(4, 3)
    c, a = Q(5, 4), Q(4, 5)
    d, g = c-a, 3*c-a
    L = degree*(degree+2)
    lam, D = L/e**2, (L-3)/e**2
    core_potential = (L+Q(3,4))/e**2-Q(1,4)
    rates, gains = (1,Q(3,2)), (Q(1,2),Q(1,3))
    N = n+4

    def blank():
        return [Q(0)]*(N+2)

    sigma, j, K, Z, q, theta, kap, bk, psi, nu, E, M, P, F, clock = (
        blank() for _ in range(15))
    fractions = [blank() for _ in rates]
    sigma[0] = density
    K[n] = amp
    for i in range(n+1, N+1):
        K[i] = Q((-2)**i, 13)

    def product(k, f, b):
        return sum(comb(k,i)*f[i]*b[k-i] for i in range(k+1))

    for i in range(N+1):
        j[i] = g*(i==0)-8*sigma[i]
        E[i] = 2*(c*kap[i]-D*psi[i])
        M[i] = -2*(D*K[i]+kap[i])/3
        # Only the first scattering term is retained. The omitted
        # O(t^(n+3)) part cannot enter the orders checked below.
        P[i] = (c*E[i]+core_potential*(E[i-1] if i else 0))/(2*lam)-M[i]
        Z[i] = (3*P[i]/2-theta[i]-3*c*bk[i])/D
        for y, gain, rate in zip(fractions,gains,rates):
            F[i] += gain*y[i]
            y[i+1] = rate*(nu[i]/4-y[i])
        sigma[i+1] = -product(i,sigma,j)
        q[i+1] = (-2*theta[i]+8*product(i,sigma,q)+product(i,j,q)/2-F[i])
        theta[i+1] = lam*q[i]/2+(5*c+a)*kap[i]-3*c*F[i]-2*D*psi[i]
        kap[i+1] = -lam*bk[i]-d*theta[i]
        bk[i+1] = F[i]-5*kap[i]/3-2*D*K[i]/3-d*q[i]/2
        psi[i+1] = (theta[i]+lam*Z[i])/3
        nu[i+1] = -theta[i]
        clock[i+1] = -q[i]/2

    # Trajectory at equal material age. Start with the cut luminosity
    # and subtract its time displacement before comparing derivatives.
    slope = [j[i]-8*sigma[i] for i in range(N+1)]
    luminosity = [product(i,sigma,j) for i in range(N+2)]
    cut = [product(i,slope,q)+F[i] for i in range(N+1)]
    proper = [product(i,sigma,cut)-product(i,clock,luminosity[1:])
              for i in range(N+1)]
    cstar = 2*lam*D*amp/3
    rsum = sum(h*r for h,r in zip(gains,rates))
    first(Z,n,amp)
    first([z-k for z,k in zip(Z,K)], n+1, 3*c*amp/2)
    first(bk,n+1,-2*D*amp/3)
    first(psi,n+1,lam*amp/3)
    first(E,n+1,-cstar)
    first(kap,n+2,cstar)
    first(theta,n+2,-cstar)
    first(nu,n+3,cstar)
    first(q,n+3,2*cstar)
    first(clock,n+4,-cstar)
    first(F,n+4,cstar*rsum/4)
    if slope[0]:
        first(proper,n+3,2*density*slope[0]*cstar)
    else:
        first(proper,n+4,density*cstar*(32*(n+4)*density*j[0]+rsum/4))

    def core(sign):
        return [Q(3,2)/D*(E[i]+(3*c-2*a)*M[i]-2*sign*d*P[i]
                         +2*sign*M[i+1]-2*P[i+1]) for i in range(n+2)]

    first(core(1),n-1,-4*amp)
    first(core(-1),n+1,-3*c*c*amp/4)
    opposite = [x + 18*product(i,sigma,K)-24*product(i,sigma,Z)
                for i,x in enumerate(core(-1))]
    first(opposite,n,-6*density*amp)


def benchmark():
    # Reuse the radius, return time and ray separation from the
    # earlier reflection calculation. This is a normalization check.
    e, r1, ret = 1.8, 2.4667481301482868, 0.50490940702548449
    separation = 3.238526464635444
    A = sqrt(1+e*e)
    b = sqrt(A*A-8/e**2)
    chi = b/(r1*(9/8+sqrt((9/8)**2-1-1/r1**2+8/r1**4)))
    beta = chi*separation
    sigma0, g = (A-b)/(2*e), 3*A/e-e/A
    sr = g/(8+(g/sigma0-8)*exp(g*ret))
    s1 = 2*sigma0*(e/r1)**3*chi**2
    slope = -24*sigma0*e*chi**3/(5*b)*sqrt(r1/e)*(1-(e/r1)**2.5)
    print("beta, density, luminosity derivative", beta,sr,g-16*sr)
    print("n | ordinary coefficients for shear, X, proper local power")
    for n, an in ((2,-slope/4),(3,2*s1/15),(4,-s1/30)):
        amp = factorial(n)*sqrt(e/r1)*beta**(n+1)*an/2
        lam, D = 8/e**2,5/e**2
        cstar = 2*lam*D*amp/3
        values = [amp, cstar/D, 2*sr*(g-16*sr)*cstar]
        print(n, *(v/factorial(n+k) for k,v in zip((0,2,3),values)))
        if n == 2:
            assert abs(-4*amp+0.025887391453819457) < 1e-13
        if n == 3:
            gas = values
        if n == 4:
            assert all(abs(v/w+beta)<1e-13 for v,w in zip(values,gas))


if __name__ == "__main__":
    for n in (2,3,4,5):
        for degree in (2,3,7):
            # g=59/20. The middle choice has stationary local power.
            for density in (Q(1,10),Q(59,320),Q(1,4)):
                for amp in (Q(-3,4),Q(7,5)):
                    test(n,degree,density,amp)
    print("72 exact series cases passed, including 24 stationary-power cases.")
    benchmark()
