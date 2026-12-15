"""Interval bounds for two spectral harmonics. See phase.md."""
from pathlib import Path
import runpy
from mpmath import iv

ROOT = Path(__file__).resolve().parent
prior = runpy.run_path(str(ROOT.parent/'HDBLAST_TIMING_20261215'/'certificate.py'))
F = iv.mpf
a,b,h,r,v,m,q,pm = (prior[k] for k in ('a','b','h','r','v','m','q','pm'))
frequency = F(253)/20
A=F(['28.28','28.33'])
C=F(['1.1644','1.1646'])
rate=F(['6.515','6.530'])


def transforms(order=112):
    """Real and imaginary moments at omega and 2 omega."""
    grid=prior['gauss'](order)
    center=(iv.sqrt(b)+iv.sqrt(a))/2
    radius=(iv.sqrt(b)-iv.sqrt(a))/2
    matrix=[[F(0) for _ in range(4)] for _ in range(4)]
    for t0,wt in grid:
        t=center+radius*t0
        D=1+t*t
        root=iv.sqrt(D)
        polys=prior['polynomials']((t*t-r)/h)
        components=[F(0) for _ in range(4)]
        for z,w in grid:
            s=D*(1-z*z)
            arg=4*iv.sqrt(2*m)*(t-root*z)
            W=iv.sin(arg)/(2*arg*(1-(arg/iv.pi)**2))
            flux=w*(s+v)*W**2
            u=frequency*(s-1)
            x,y=iv.cos(u),iv.sin(u)
            for k,part in enumerate((x,y,x*x-y*y,2*x*y)):
                components[k]+=part*flux
        scale=m*q*q*root*radius*wt/(iv.pi*h)
        for row,f in zip(matrix,components):
            for j,p in enumerate(polys):
                row[j]+=scale*f*p
    # Bound one variable at a time with the other variable real.
    trunc=64*iv.exp(110)/2**(2*order)
    assert trunc < F('1e-11')
    err=prior['neumann']()
    return [[x+pm*(trunc+e) for x,e in zip(row,err)] for row in matrix]


def check(matrix,sign):
    Z=F(16)/15+A*16/105
    x,y,u,w=[(i+A*j+sign*20*(k-C*l))/(Z*rate) for i,j,k,l in matrix]
    # B = (x+iy)^2 (u-iw)
    re=(x*x-y*y)*u+2*x*y*w
    im=2*x*y*u-(x*x-y*y)*w
    alpha=iv.atan2(sign*im,re)
    for label,f in zip(('Re1','Im1','Re2','Im2','|phi1|','|phi2|','signed phase'),
                       [x,y,u,w,iv.sqrt(x*x+y*y),iv.sqrt(u*u+w*w),alpha]):
        print(sign,label,float(f.a),float(f.b))
    assert re>0 and sign*im>0
    assert iv.sqrt(x*x+y*y)>F('.143')
    assert iv.sqrt(u*u+w*w)>F('.027')
    assert F('.20')<alpha<F('.25')



def sampling():
    # Bound deviations of the argument using the two sides of a wedge.
    for label,sd,n,u,w in [
        ('ideal','0',590000,'.0273','.1444'),
        ('normal','.05',2250000,'.0171','.1648'),
        ('symmetric','.05',9300000,'.0086','.1818'),
        ('arbitrary','.015',3200000,'.012','.0669')]:
        u,w = F(u),F(w)
        radius = (F(sd)*frequency)**2/2
        g1,g2 = 1-radius,1-4*radius
        margin=F(2)*u+w
        if label=='normal':
            g1,g2=iv.exp(-radius),iv.exp(-4*radius)
        if label=='arbitrary':
            # A complex number in the disk centered at one with radius
            # r<1 makes an angle no larger than arcsin r.
            assert radius<iv.sin(F('.01801')) and 4*radius<iv.sin(F('.0721'))
            margin+=2*F('.01801')+F('.0721')
        assert margin<F('.20') and g1>0 and g2>0
        e1=F('.143')*g1*iv.sin(u)
        e2=F('.027')*g2*iv.sin(w)
        risk=2*(iv.exp(-n*e1**2/2)+iv.exp(-n*e2**2/2))
        print(label,n,'risk at most',float(risk.b))
        assert risk<F('.05')


if __name__=='__main__':
    sampling()
    result=transforms()
    for tag in (1,-1):
        check(result,tag)
