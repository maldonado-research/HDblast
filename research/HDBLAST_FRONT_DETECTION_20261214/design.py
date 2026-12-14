"""Calibration of a prescribed TT stress. The reference budget is its L2 norm squared."""
from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial, gamma, pi, sqrt

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.special import roots_legendre, spherical_jn

RHO=F(2,235)
R=float(RHO)
REFERENCE=4.6
HALF=.012

def A(p,z):
    return 2**p*factorial(p)*spherical_jn(p+1,z)/np.asarray(z)**(p+1)

def profile_scale(p):
    return 1/(4*pi*R**3*A(p,R))

@lru_cache(None)
def norm2(p,j):
    """Integral of the squared jth derivative, before N_p, in exact arithmetic."""
    assert 0<=j<=p
    terms=[]
    for i in range(p+1):
        n=2*i+1
        if n>=j:
            terms.append((n-j,(-1)**i*comb(p,i)*factorial(n)//factorial(n-j)))
    return RHO**(3-2*j)*sum(F(u*v,a+b+1) for a,u in terms for b,v in terms)

@lru_cache(None)
def spatial(p,k):
    assert k in (3,4) and p>=k
    s=norm2(p,k)-6*norm2(p,k-1)+9*norm2(p,k-2)-4*norm2(p,k-3)
    assert s>0
    return (2*pi/5)*profile_scale(p)**2*float(s)

@lru_cache(None)
def time2(m):
    """Exact integral of f_m^2 over the two proper-time panels."""
    assert 0<=m
    coeff=[comb(5+j,5) for j in range(6)]
    taper=F(0)
    for j,u in enumerate(coeff):
        for k,v in enumerate(coeff):
            for l in range(2*m+1):
                n=j+k+l
                taper+=F(u*v*comb(2*m,l),13*comb(13+n,n))
    return F(3,250)**(2*m+1)*(F(1,2*m+1)+taper)/factorial(m)**2

def temporal(m,k,radius=None,order=48):
    if radius is None:
        return float(time2(m))*REFERENCE**(-3-2*k)
    x,w=roots_legendre(order)
    v=(x+1)/2
    t=np.r_[v,v+1]*HALF
    y=(1-v)**6*(1+6*v+21*v**2+56*v**3+126*v**4+252*v**5)
    f=np.r_[np.ones_like(v),y]*t**m/factorial(m)
    a=np.asarray(radius(t),float)
    assert (a>0).all() and np.isfinite(a).all()
    return float((HALF/2)*(np.tile(w,2)@(a**(-3-2*k)*f**2)))

def normalization(p,m,tau=None,a=None):
    """One multiplier Q for a common p and the matched times m, m+1."""
    assert (tau is None)==(a is None) and m>=0
    radius=None
    if tau is not None:
        assert tau[0]<=0 and tau[-1]>=2*HALF
        radius=CubicSpline(tau,a,extrapolate=False)
    cost=sum(spatial(p,k)*temporal(m+k-3,k,radius) for k in (3,4))
    return 1/sqrt(cost)

def verify_norm(p,k):
    # Independent quadrature of each derivative of t(1-t)^p(1+t)^p.
    x,w=roots_legendre(64)
    t=(x+1)/2
    def falling(n,j):
        return factorial(n)//factorial(n-j)
    def deriv(j):
        return sum(comb(j,i)*(-1)**i*falling(p,i)*falling(p,j-i)
                   *(1-t)**(p-i)*(1+t)**(p-j+i) for i in range(j+1))
    for j in range(k+1):
        y=t*deriv(j)
        if j:
            y+=j*deriv(j-1)
        est=R**(3-2*j)*(w@(y*y))/2
        assert abs(est/float(norm2(p,j))-1)<1e-12

@lru_cache(None)
def spectrum(p,k):
    # Return the fraction of the full angular stress norm squared at each n.
    verify_norm(p,k)
    n=np.arange(3,65537,dtype=float)
    w=A(p,n*R)/A(p,R)
    part=(n*n-4)*n**(2*(k-2))*(n*n-1)**2*w**2/(20*pi*pi*spatial(p,k))
    assert .99<sum(part)<1+1e-11
    return part

def row(name,p,m,split=False):
    # The relative gain of split powers gives equal leads at a_star=REFERENCE.
    qrel=REFERENCE*R*profile_scale(p)/(2*(p+1)*profile_scale(p+1)) if split else 1.
    fields=[(3,p,m,1.),(4,p+int(split),m+int(not split),qrel)]
    terms=[]
    for k,j,r,rel in fields:
        exact=temporal(r,k)
        est=temporal(r,k,lambda t:np.full_like(t,REFERENCE))
        assert abs(est/exact-1)<1e-12
        terms.append(rel**2*spatial(j,k)*exact)
    Q=1/sqrt(sum(terms))
    if not split:
        tau=np.linspace(0,2*HALF,257)
        assert abs(Q/normalization(p,m)-1)<1e-14
        assert abs(Q/normalization(p,m,tau,np.full_like(tau,REFERENCE))-1)<1e-12
    costs=np.array(terms)*Q**2
    partial=np.cumsum(sum(cost*spectrum(j,k)
                          for (k,j,r,rel),cost in zip(fields,costs)))
    i=int(np.searchsorted(partial,.99))
    assert partial[i-1]<.99-1e-12<.99+1e-12<partial[i]
    beta=p+m-1.5
    # Leading angular monomial for cross, divided by the common ray factor.
    G=2**(p+1)*pi*profile_scale(p)*factorial(p)*R**(1-p)
    coefficient=Q*G*REFERENCE**(m-3.5)/gamma(beta+1)
    return dict(family=name,p_cross=p,p_plus=fields[1][1],m_cross=m,m_plus=fields[1][2],
                beta=beta,Q_cross=Q,Q_plus=Q*qrel,cross_fraction=costs[0],n99=i+3,
                fraction6144=partial[6144-3],coefficient=coefficient)

def run():
    out=[row('matched',p,m) for p,m in [(12,6),(6,2),(5,1),(4,0)]]
    out.append(row('split',3,0,True))
    return out
