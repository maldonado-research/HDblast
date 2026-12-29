"""Timing controls for the joint odd coefficient."""
import cmath
import math


def vacuum():
    return {(10,10):42.,(12,12):36.,(14,14):12.}


def d_envelope(x):
    # Differentiate the even series, including zero.
    value=term=-x/36
    for k in range(1,18):
        term*=-x*x/(8*k*(2*k+9))
        value+=term
    return value


def timing(envelope,raw,center=None):
    """Estimate derivative endpoints with a bound on the third derivative."""
    labels=sorted({w for w,v in raw}|{v for w,v in raw})
    def values(T,derivative):
        phase=0.5 if center is None else 0.
        shift=T/2 if center is None else center
        F={}
        D={}
        for w in labels:
            y=cmath.exp(1j*w*shift)
            F[w]=y*envelope(w*T)
            D[w]=w*(1j*phase*F[w]+y*d_envelope(w*T))
        if derivative:
            return 2*math.fsum((v*F[w].conjugate()*D[j]).real
                               for (w,j),v in raw.items())
        return math.fsum((v*F[w].conjugate()*F[j]).real for (w,j),v in raw.items())
    n=128
    h=.15/n
    def width(w,j):
        if center is None:
            return max(abs(w),abs(j),abs(w-j))
        return .5*(abs(w)+abs(j))
    curvature=sum(abs(v)*width(w,j)**3 for (w,j),v in raw.items())
    pad=curvature*h*h/8
    D=[values(.15+i*h,True) for i in range(n+1)]
    return (values(.15,False),values(.30,False),min(D)-pad,max(D)+pad,pad,
            lambda t:values(t,False))


def cross(fn,a,b):
    assert fn(a)<0<fn(b)
    for _ in range(32):
        mid=(a+b)/2
        if fn(mid)>0:
            b=mid
        else:
            a=mid
    return (a+b)/2


def compare(envelope,raw,at,curves):
    a,b,lo,hi,pad,baseline=timing(envelope,vacuum())
    assert hi<0
    rows=[]
    plot=[]
    for (run,stage),terms in sorted(raw.items()):
        short,long,left,right,err,immediate=timing(envelope,terms)
        first,last,dmin,dmax,err2,fixed=timing(envelope,terms,.15)
        z=curves[run,stage,.15]
        assert abs(short-at(z,0))<1.e-7 and abs(first-at(z,.075))<1.e-7
        assert abs(long-at(curves[run,stage,.30],0))<1.e-7 and abs(last-long)<1.e-7
        assert abs(immediate(.20)-at(curves[run,stage,.20],0))<1.e-7
        assert left>0 and dmax<0
        tc=cross(lambda T:immediate(T)-baseline(T),.15,.30)
        dc=cross(lambda d:at(z,d)-a,0.,.21)
        if 'b1' in run and stage=='pulse':
            assert tc<.192 and dc<.023
        else:
            assert tc>.238 and dc>.048
        for i in range(151):
            T=(150+i)/1000
            plot.append(dict(run=run,stage=stage,T=T,vacuum=baseline(T),
                             onset=immediate(T),midpoint=fixed(T)))
        rows.append(dict(run=run,stage=stage,vac_short=a,vac_long=b,
                         onset_short=short,center_short=first,long=long,
                         onset_dmin=left,onset_dmax=right,onset_pad=err,
                         center_dmin=dmin,center_dmax=dmax,center_pad=err2,
                         vacuum_cross_T=tc,vacuum_cross_d=dc))
    return rows,plot


def filter_curve(raw):
    """Immediate onset at duration .20, unit-integral sin^4 profile."""
    def sinc(x):
        return math.sin(x)/x if x else 1.
    def transfer(w):
        u=.10*w
        H=(sinc(u)+2/3*(sinc(u+math.pi)+sinc(u-math.pi))
           +1/6*(sinc(u+2*math.pi)+sinc(u-2*math.pi)))
        a=H*cmath.exp(1j*u)
        b=sum((8/3)*math.sin(math.pi*(k+.5)/256)**4*cmath.exp(2j*u*(k+.5)/256)
              for k in range(256))/256
        assert abs(a-b)<2.e-11
        return a
    F={w:transfer(w) for w in range(-4,15,2)}
    def calc(terms):
        return math.fsum((v*F[w].conjugate()*F[j]).real for (w,j),v in terms.items())
    base=calc(vacuum())
    rows=[]
    for (run,stage),terms in sorted(raw.items()):
        z=calc(terms)
        rows.append(dict(run=run,stage=stage,T=.20,delay=0.,coefficient=z,
                         vacuum=base,contrast=z-base))
    return rows
