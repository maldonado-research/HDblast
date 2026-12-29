"""Number correlators for a weak resonant exchange between three levels."""
import numpy as np


def correlate(wave,u,key,stage):
    assert wave.M==3
    a=wave.basis(u,True).reshape(wave.N,*wave.dims)

    def count(x,n):
        f=wave.rad[n-1][3]
        m=wave.dims[n-1]
        j=np.arange(m)
        diag=(2*j+n*n/2)*.5*(n/f+f/n)-n*n/2
        side=.5*(n/f-f/n)*np.sqrt((j+1)*(j+n*n/2))
        y=np.moveaxis(x,n,-1)
        b=y*diag
        b[...,:-1]+=side[:-1]*y[...,1:]
        b[...,1:]+=side[:-1]*y[...,:-1]
        return np.moveaxis(b,-1,n),side[-1]*y[...,-1]

    def inner(p,q):
        return np.vdot(p,q).real

    def products(p,q):
        # Index k gives <p|t2^k|q>. Keep the excursion beyond the last pair.
        v,w=count(p,2)
        x,y=count(q,2)
        return np.array([inner(p,q),inner(p,x),inner(v,x)+inner(w,y)])

    b,_=count(a,1)
    c,_=count(a,3)
    minus=products(b,c)/9
    plus=products(a,a)+products(a,b)+products(a,c)/9+minus
    # S_n=sum_i a_{ni}^2 in the reference radial basis.
    u2=a
    for n,m in enumerate(wave.dims,1):
        f=wave.rad[n-1][3]
        j=np.arange(m+1)
        s,r=(np.sqrt(n/f)+np.sqrt(f/n))/2,(np.sqrt(n/f)-np.sqrt(f/n))/2
        lower=np.diag(2*np.sqrt(j[1:]*(j[:-1]+n*n/2)),1)
        pair=s*s*lower+r*r*lower.T+s*r*np.diag(4*j+n*n)
        op=(pair@pair if n==2 else pair.T)[:m,:m]
        u2=np.moveaxis(np.moveaxis(u2,n,-1)@op.T,-1,n)
    cross=np.vdot(a,u2)/12
    from cartesian import calculate
    tag=key.split('_')[1]
    cart=calculate(tag,int(key[4]),stage[0],u)
    assert abs(cross-complex(cart['cross_re'],cart['cross_im']))<1.e-9
    assert abs(.75*(plus[2]-2*plus[1])-cart['forward'])<1e-9
    assert abs(.75*(minus[2]+10*minus[1]+24*minus[0])-cart['reverse'])<1e-9
    return dict(run=key+'_150',stage=stage,
                X=inner(a,b),Y=inner(a,count(a,2)[0])/4,Z=inner(a,c)/9,
                **{name+str(i):x for name,v in [('p',plus),('m',minus)] for i,x in enumerate(v)},**cart)
