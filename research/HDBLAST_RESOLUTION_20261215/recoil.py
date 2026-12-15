"""Signed recoil for two equal-yield preparations. See recoil.md."""
from fractions import Fraction as F
from math import comb, sqrt, pi, log, ceil
from pathlib import Path
import argparse
import csv
import numpy as np
from scipy.special import roots_legendre, ndtr
from scipy.optimize import minimize_scalar

# Momentum convention w=p_out/(d*sqrt(2m)).
m=.84
q=8.
v=sqrt(.9996)
r=.42
h=.415
s0,s1=sqrt(r-h),sqrt(r+h)
w0,w1=sqrt(1+r-h),sqrt(1+r+h)
b=q*sqrt(2*m)
prefactor=m*q*q/(pi*h)


def rule(lo,hi,n):
    u,g=roots_legendre(n)
    return lo+(hi-lo)*(.5*(1+u)),.5*(hi-lo)*g


def window(x):
    u=x/(2*pi)
    return .5*np.sinc(u)+.25*(np.sinc(u+1)+np.sinc(u-1))


def design(n):
    """Incident energy first, signed final speed fraction inside. Direct spatial rule."""
    s,weights=rule(s0,s1,n)
    x=(s*s-r)/h
    w=weights*(1-x*x)**2
    z,g=rule(-1,1,n)
    D=1+s**2
    sigma=D[:,None]*(1-z**2)
    wave=b*(s[:,None]-np.sqrt(D)[:,None]*z)
    t0,mu=rule(-.5,.5,32)
    amp=np.cos(wave[:,:,None]*t0)@(mu*np.cos(pi*t0)**2)
    np.testing.assert_allclose(amp,window(wave),atol=2e-15,rtol=2e-13)
    prob=prefactor*np.sqrt(D)[:,None]*g*(sigma+v)*amp**2
    base=prob.sum(axis=1)
    t=(prob*(sigma-1)).sum(axis=1)
    h3=x**3-x/3
    h5=x**5-5*x/33
    A=-(w@t)/(w@(x*x*t))
    C=(w@(base*h3))/(w@(base*h5))
    Z=(1+A/7)*16/15
    H=h3-C*h5
    N=(w@((1+A*x*x)*base))/Z
    shift=(w@(20*H*t))/Z/N
    # Average and signed half-difference of converter moments.
    ps=w*np.vstack((1+A*x*x,20*H))/(Z*N)
    y=ps@(base*s**2)
    first=ps@(prob@z*np.sqrt(D))
    second=ps@(prob@(z*z)*D)
    np.testing.assert_allclose(y-second,[0,shift],atol=2e-13,rtol=0)
    return A,C,N,shift,y,first,second


def f(w,n,A,C):
    """Outer signed final momentum, inner incident speed. Rows are even/odd in label."""
    lo=np.sqrt(np.maximum(w*w-1,r-h))[:,None]
    s,g=rule(lo,s1,n)
    x=(s*s-r)/h
    sig=1+s*s-w[:,None]**2
    Z=(1+A/7)*16/15
    M=prefactor*(sig+v)*window(b*(s-w[:,None]))**2*g*(1-x*x)**2/Z
    return np.vstack(((M*(1+A*x*x)).sum(axis=1),(M*20*(x**3-x/3-C*(x**5-5*x/33))).sum(axis=1)))


# Fixed for the numerical comparison, in signed w.
CUT=1.241
BINS=(-.72,-.54,-.35,1.08,1.15,1.17,1.21,1.23,1.25,1.30,1.32)
NOISE=(0.,.005,.01,.02,.04,.1)


def quadrature(n):
    A,C,N,shift,y,first,second=design(n)
    cuts=sorted(set([0.,.08,.5,.9,.99,w0,1.05,1.1,1.2,w1,CUT]+list(map(abs,BINS))))
    w,g=np.hstack([rule(a,c,n) for a,c in zip(cuts,cuts[1:])])
    pos=f(w,n,A,C)*g/N
    neg=f(-w,n,A,C)*g/N
    w=np.r_[-w[::-1],w]
    law=np.hstack((neg[:,::-1],pos))
    np.testing.assert_allclose(law.sum(1),[1.,0.],atol=1e-12,rtol=0)
    np.testing.assert_allclose(law@w,first,atol=1e-12,rtol=0)
    np.testing.assert_allclose(law@(w*w),second,atol=1e-12,rtol=0)
    assert abs(N-6.52221676)<1e-7 and abs(shift-1.69308e-5)<1e-10
    print('order',n,'A C N/eta shift',A,C,N,shift)
    for label,moment in [('in_y',y),('out_w',first),('out_w^2',second)]:
        print(label,'plus,minus',moment.sum(),moment[0]-moment[1])
    return w,law,(A,C,N)


def channel(w,g,cuts,noise):
    if noise==0:
        return np.vstack([np.bincount(np.searchsorted(cuts,w),weights=k,
                                     minlength=len(cuts)+1) for k in g])
    y=(np.asarray(cuts)[:,None]-w)/noise
    left,right=ndtr(y),ndtr(-y)
    inc=np.where(y[:-1]>0,right[:-1]-right[1:],left[1:]-left[:-1])
    return g@np.vstack((left[0],inc,right[-1])).T


def distance(g):
    # Stable 1-B when the two laws almost coincide.
    u,o=g
    t=o/u
    return u@(t*t/(1+np.sqrt(1-t*t)))


def info(g):
    u,o=g
    assert np.all(u>abs(o))
    np.testing.assert_allclose([u.sum(),o.sum()],[1.,0.],atol=1e-12,rtol=0)
    e=distance(g)
    llr=2*np.arctanh(o/u)
    plus=(u+o)@llr-2*o.sum()
    minus=(o-u)@llr+2*o.sum()
    count=ceil(log(.1)/np.log1p(-e))
    return e,plus,minus,count


def find_cut(coeff):
    # Integrate short uniform cells. Then refine the strongest cut by splitting
    # the quadrature directly at the trial threshold and at both support changes.
    A,C,N=coeff
    cuts=np.linspace(-w1,w1,4097)
    w,g=rule(cuts[:-1,None],cuts[1:,None],6)
    mass=(f(w.ravel(),48,A,C).reshape(2,*w.shape)*g/N).sum(2)
    left=mass.cumsum(1)[:,:-1]
    right=mass[:,::-1].cumsum(1)[:,:0:-1]
    def term(u,o):
        return o*o/(u+np.sqrt((u-o)*(u+o)))
    i=1+np.argmax(term(*left)+term(*right))
    def loss(c):
        edges=sorted([-w1,-w0,w0,w1,c])
        w,g=np.hstack([rule(a,b,64) for a,b in zip(edges,edges[1:])])
        return -distance(channel(w,f(w,64,A,C)*g/N,[c],0.))
    best=minimize_scalar(loss,bounds=(cuts[i-2],cuts[i+2]),method='bounded',
                         options={'xatol':1e-12})
    assert best.success and abs(best.x-CUT)<1e-5
    print('best numerical threshold, distance',best.x,-best.fun)


def binomial_risk(n,p1,p2):
    """Equal-prior minimum risk from a threshold count. Normalize around each mode."""
    # For p1>p2 the + hypothesis wins above this log-likelihood crossing.
    hi,lo=max(p1,p2),min(p1,p2)
    slope=np.log1p((hi-lo)/lo)
    offset=np.log1p((lo-hi)/(1-lo))
    cross=-n*offset/(slope-offset)
    def error(p,is_hi):
        sd=sqrt(n*p*(1-p))
        mode=int((n+1)*p)
        radius=ceil(14*sd+30)
        left=np.arange(mode,max(0,mode-radius),-1,dtype=float)
        right=np.arange(mode,min(n,mode+radius),dtype=float)
        a=np.cumprod((left/(n+1-left))*((1-p)/p))
        b=np.cumprod(((n-right)/(right+1))*(p/(1-p)))
        mass=np.r_[a[::-1],1.,b]
        k=np.arange(len(mass))+mode-len(a)
        return mass[(k<=cross) if is_hi else (k>cross)].sum()/mass.sum()
    return .5*(error(hi,True)+error(lo,False))


def count_estimate(p1,p2,stop):
    a,b=0,stop
    while b-a>1:
        n=(a+b)//2
        if binomial_risk(n,p1,p2)>.05:
            a=n
        else:
            b=n
    assert binomial_risk(b,p1,p2)<=.05<binomial_risk(a,p1,p2)
    return b


def rows(n):
    w,g,coeff=quadrature(n)
    if n==80:
        find_cut(coeff)
    split=len(w)//2
    folded=g[:,split:]+g[:,split-1::-1]
    for name,density in [('signed',g),('magnitude',folded)]:
        yield (name,0.,*info(density),0.,0.,0)
    for name,cuts in [('direction',[0.]),('threshold',[CUT]),('bins',BINS)]:
        last=1.
        for noise in NOISE:
            cells=channel(w,g,cuts,noise)
            stats=info(cells)
            assert stats[0]<last
            last=stats[0]
            p1=p2=k=0
            if len(cuts)==1:
                p1,p2=cells[0,1]+cells[1,1],cells[0,1]-cells[1,1]
                if noise==0.:
                    k=count_estimate(p1,p2,stats[-1])
            yield (name,noise,*stats,p1,p2,k)


def lower_vote(e):
    """Exact, using the A,C and conversion intervals in the timing study."""
    def value(A,C):
        def integral(x):
            # Primitive of (1-x^2)^2 times the plus bracket.
            p=(1,20*(-F(1,3)+5*C/33),A,20,0,-20*C)
            return sum(t*coef*x**(j+k+1)/(j+k+1)
                       for j,t in enumerate(p) for k,coef in [(0,1),(2,-2),(4,1)])
        a,b=F(45,100),F(81,100)
        good=((-F(1),-b-e),(-a+e,-e),(a+e,b-e))
        Z=F(16,15)*(1+A/7)
        return sum(integral(hi)-integral(lo) for lo,hi in good)/Z
    p=min(value(A,C) for A in (F('28.28'),F('28.33'))
          for C in (F('1.1644'),F('1.1646')))
    return p-F(653,10**10)


def control():
    for e,p,n,limit in ((F(0),F('.5358'),529,F('.04951')),
                         (F('.005'),F('.5225'),1351,F('.04895'))):
        assert lower_vote(e)>p
        a,b=p.numerator,p.denominator
        risk=F(sum(comb(n,k)*a**k*(b-a)**(n-k) for k in range(n//2+1)),b**n)
        assert risk<limit<F(1,20)
        print('all shots: error tolerance, vote floor, n, risk bound',
              float(e),float(lower_vote(e)),n,float(risk))

HEADER='readout noise_sd one_minus_B KL_plus KL_minus sufficient p_plus_high p_minus_high binomial_n'.split()


def interval_rule(n):
    """Legendre roots enclosed by disjoint sign brackets and interval arithmetic."""
    from mpmath import mp,iv
    def legendre(x):
        a,b=iv.mpf(0),iv.mpf(1)
        for j in range(1,n+1):
            a,b=b,((2*j-1)*x*b-(j-1)*a)/j
        return b,a
    out=[]
    last=iv.mpf(-1)
    gap=iv.mpf('1e-50')
    for guess in mp.gauss_quadrature(n,'legendre')[0]:
        point=iv.mpf(str(guess))
        lo,hi=point-gap,point+gap
        assert last<lo and hi<1 and legendre(lo)[0]*legendre(hi)[0]<0
        x=iv.mpf([lo.a,hi.b])
        wt=2*(1-x*x)/(n*legendre(x)[1])**2
        assert 0<wt<1
        out.append((x,wt))
        last=hi
    return out


def enclosure():
    """Exact-channel threshold bound using the earlier Neumann certificate."""
    from mpmath import mp,iv
    mp.dps=80
    iv.dps=90
    I=iv.mpf
    grid=interval_rule(64)
    A,C=I(['28.28','28.33']),I(['1.1644','1.1646'])
    norm=I(16)/15*(1+A/7)*I(['6.515','6.530'])
    cut=I('1.241')
    m,h,r=I('.84'),I('.415'),I('.42')
    v=iv.sqrt(I('.9996'))
    a=iv.sqrt(cut**2-1)
    radius=(iv.sqrt(r+h)-a)/2
    common=radius*(m*64)/(iv.pi*h)
    factor=4*iv.sqrt(2*m)
    eps=I('0.00001001')
    delta=eps+eps**2
    e,o,res=I(0),I(0),I(0)
    for t,wt in grid:
        s=a+radius*(1+t)
        x=(s*s-r)/h
        d=1+s*s
        z=(iv.sqrt(d)-cut)/2
        val,err=I(0),I(0)
        for u,wu in grid:
            w=cut+z*(1+u)
            phase=factor*(s-w)
            assert -iv.pi<phase<0
            window=iv.sin(phase)/(2*phase*(1-(phase/iv.pi)**2))
            weight=wu*(d-w*w+v)
            val+=weight*window**2
            err+=weight*delta
        scale=wt*common*z*(1-x*x)**2
        e+=scale*(1+A*x*x)*val
        o+=scale*20*(x**3-x/3-C*(x**5-5*x/33))*val
        res+=scale*(1+A*x*x)*err
    rem=64*iv.exp(50)/2**128
    pm=I([-1,1])
    even=(e+pm*(res+2*rem))/norm
    odd=(o+pm*(res+2*rem))/norm
    assert I('.0039860')<even<I('.0040081')
    assert I('.00007573')<odd<I('.00007677')
    lo=odd**2/(2*even*(1-even))
    assert lo>I('7.18e-7') and (1-lo)**3210000<I('.1')
    assert even+odd>I('.004061') and even-odd<I('.003933')
    for name,num in [('midpoint',even),('half-difference',odd),('distance lower',lo),
                     ('sufficient upper',iv.ln(I('.1'))/iv.ln(1-lo))]:
        print(name,float(num.a),float(num.b))

    # The count rule uses explicit bounds on both probabilities. Worst cases
    # follow by stochastic monotonicity of a binomial count in its probability.
    n=2700000
    for a,plus in ((4061,True),(3933,False)):
        mode=(n+1)*a//10**6
        odds=I(a)/(10**6-a)
        def wrong(k):
            return (k<10791) if plus else (k>=10791)
        total=I(1)
        missed=I(int(wrong(mode)))
        for step in (1,-1):
            p=I(1)
            for j in range(1,1002):
                k=mode+j*step
                ratio=(odds*(n-k+1)/k if step==1 else (k+1)/(odds*(n-k)))
                if j>1000:
                    assert 0<ratio<1
                    missed+=p*ratio/(1-ratio)
                else:
                    p*=ratio
                    total+=p
                    if wrong(k):
                        missed+=p
        assert missed/total<I('.04748' if plus else '.04809')
        print('threshold risk upper',a,float((missed/total).b))


def main(write):
    control()
    enclosure()
    out=Path(__file__).resolve().with_suffix('.csv')
    coarse=list(rows(40))
    fine=list(rows(80))
    assert len(fine)==len(coarse)==20
    if write:
        with out.open('w',newline='') as handle:
            writer=csv.writer(handle,lineterminator='\n')
            writer.writerow(HEADER)
            for name,*vals in fine:
                writer.writerow([name]+[format(val,'.13g') for val in vals])
    with out.open() as handle:
        reader=csv.reader(handle)
        assert next(reader)==HEADER
        saved=list(reader)
    assert len(saved)==len(fine)
    for (name,*x),(key,*y),(label,*z) in zip(fine,coarse,saved):
        assert name==key==label
        for test in [y,list(map(float,z))]:
            np.testing.assert_allclose(test,x,rtol=2e-8,atol=0.)
    print('Checked 20 recoil comparisons and both majority bounds.')

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--write',action='store_true')
    main(parser.parse_args().write)
