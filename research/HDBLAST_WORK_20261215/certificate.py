"""Bound the signs for a finite cutoff with interval arithmetic. See clock.md."""
from math import factorial
from mpmath import iv

iv.dps=260
F=iv.mpf
pi=iv.pi
r=F(21)/50
v=iv.sqrt(F(2499)/2500)
D=1+r
cut=F(4)
eta=F(1)/10**6
left=2*r-2*iv.sqrt(r*D)
right=2*r+2*iv.sqrt(r*D)
Y=iv.sqrt(r*D)*(2*D/3+v)/pi
Z=iv.sqrt(r*(cut-D))*(D+v+(cut-D)/3)/pi


def mul(a,b):
    c=[F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            c[i+j]+=x*y
    return c


def evaluate(q,order):
    # Coefficients of integral w(t)*cos(q*u*(t-1/2)) dt as a polynomial in u.
    a=[]
    cosine=F(0)
    for j in range(order+1):
        n=2*j
        if n:
            cosine=-n*(F(1)/2**(n-1)+(n-1)*cosine)/(2*pi)**2
        h=F(1)/(2**(n+1)*(n+1))+cosine
        assert h>0
        a.extend([(-1)**j*q**n*h/factorial(n),F(0)])
    eps=(q*right/2)**(2*order+2)/(2*factorial(2*order+2))
    assert eps<F('1e-18')
    # Integrate square times (s+v)(s-1) over u exactly up to interval rounding.
    gap=[F(0),F(1),-1/(4*r)]
    poly=mul(mul(a,a),mul(gap,[1+v,*gap[1:]]))
    integral=sum(c*(right**(i+1)-left**(i+1))/(i+1) for i,c in enumerate(poly))
    error=(right-left)*(D+v)*eps*(1+eps)  # |s-1| <= 1
    born=q*q/(2*pi)*(integral+iv.mpf([-1,1])*error)
    norm=eta*(q/2)**2*(Y+Z)
    assert norm<1
    remainder=2*Y*(q/2)**2*((1-norm)**(-2)-1)
    return born,norm,remainder


if __name__=='__main__':
    for q in (8,16):
        born,norm,err=evaluate(F(q),50)
        if q==8:
            assert F('.14657')<born and born<F('.14658') and err<F('.00077')
            assert born-err>F('.1458')
        else:
            assert F('-.04129')<born and born<F('-.04128') and err<F('.01228')
            assert born+err<F('-.0290')
        assert norm<F('.000101')
        print('dL',q,'Born excess',float(born.mid),'operator bound',float(norm.b),
              'remainder',float(err.b))
