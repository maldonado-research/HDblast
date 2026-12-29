"""Free-occupation sectors at E = N+4. Called during coupled replay."""
from math import sqrt, pi, sin
from functools import lru_cache
import numpy as np
from scipy.special import roots_genlaguerre, eval_genlaguerre, gammaln
from scipy.linalg import expm



@lru_cache(None)
def overlaps(m,k,n,f):
    """Rows are physical radial bras k=0,...,k in the reference radial basis."""
    d=n*n
    from decimal import Decimal as D, localcontext
    with localcontext() as ctx:
        ctx.prec=50
        r=((D(n)/D(f)).sqrt()-(D(f)/D(n)).sqrt())/2
        s=((D(n)/D(f)).sqrt()+(D(f)/D(n)).sqrt())/2
        p=[(1/s**d).sqrt()]
        for i in range(1,m+k):
            p.append(-r/s*((D(i-1)+D(d)/2)/i).sqrt()*p[-1])
        rows=[[float(x) for x in p[:m]]]
        coef=lambda j:2*(D(j)*(D(j-1)+D(d)/2)).sqrt()
        for l in range(1,k+1):
            p=[(s*s*coef(j)*p[j-1]+r*r*coef(j+1)*p[j+1]+s*r*(4*j+d)*p[j])/coef(l)
               for j in range(len(p)-1)]
            rows.append([float(x) for x in p[:m]])
    # Independent normalized radial wavefunctions by generalized Laguerre quadrature.
    t,w=roots_genlaguerre(m+k+2,d/2-1)
    def matrix(dim,freq):
        i=np.arange(dim)[:,None]
        return ((-1.)**i*np.exp((gammaln(i+1)-gammaln(i+d/2))/2)
                *eval_genlaguerre(i,d/2-1,t*2*freq/(n+f)))
    other=((2*sqrt(n*f)/(n+f))**(d/2))*(matrix(k+1,n)*w)@matrix(m,f).T
    np.testing.assert_allclose(rows,other,atol=1e-12,rtol=1e-12)
    return other


def sector(wave,state,key,stage):
    a=wave.basis(state,True).reshape(wave.N,*wave.dims)
    X,Y,Z=[overlaps(m,k,n,rad[3]) for n,(m,k,rad) in
           enumerate(zip(wave.dims,(9,2,1),wave.rad),1)]
    def extract(y,z):
        return (a@Z[z]@Y[y])@X.T
    p=extract(2,0)
    q=extract(0,1)
    for N in range(4,21,2):
        x,y=p[:,N//2-2],q[:,N//2-1]
        f,g=sqrt(6*(N-3)),sqrt(4*(N-2))
        h=f*f+g*g
        pp,qq=[np.vdot(v,v).real for v in (x,y)]
        c=np.vdot(x,y).real
        amp=(f*f*pp+g*g*qq+2*f*g*c)/h
        deph=(f*f*pp+g*g*qq)/h
        assert 0<=amp<=pp+qq+1e-14
        for t in (.005,.05,.15,pi/(2*sqrt(14))):
            U=expm(-1j*t*np.array([[0,f,0],[f,0,g],[0,g,0]]))
            actual=np.linalg.norm(U[1,0]*x+U[1,2]*y)**2
            assert abs(actual-amp*sin(sqrt(h)*t)**2)<1.e-12
        yield dict(run=key,stage=stage,N=N,pp=pp,qq=qq,c=c,omega2=round(h),
                   amp=amp,deph=deph)
