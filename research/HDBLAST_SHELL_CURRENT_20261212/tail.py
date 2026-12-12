"""Ultraviolet energy and current of a prescribed Sauter pulse, see tail.md."""
import json
import os
from pathlib import Path
os.environ['OPENBLAS_NUM_THREADS']='1'
import mpmath as mp
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import roots_legendre

HERE=Path(__file__).resolve().parent


def need(condition,label):
    if not condition:
        raise ArithmeticError(label)


def scales():
    q=mp.mpf('.303')
    L=mp.mpf('50e-6')/mp.mpf('1.973269804e-16')
    E0=mp.sqrt(6)*mp.mpf('2.435e18')/L*mp.sqrt(mp.mpf('2e-25'))
    return q*q/(2*mp.pi**2),mp.mpf('.000511')/mp.sqrt(q*E0)


def pulse(T,r):
    t=mp.tanh(r)
    e=1-t*t
    ep=-2*e*t/T
    return T*t,e,ep,(4*e-6*e**2)/T**2,(4-12*e)*ep/T**2


def exact(T,mu,P,c,r):
    """Bloch vector for the negative-energy incoming spinor at s/T=r."""
    k=P*c
    rho=mp.sqrt(mu**2+P**2*(1-c*c))
    z=(1+mp.tanh(r))/2
    b=k+T*(2*z-1)
    wm=mp.sqrt((k-T)**2+rho**2)
    wp=mp.sqrt((k+T)**2+rho**2)
    diff=mp.j*T*(wm-wp)/2
    l=diff-mp.j*T*T
    m=1+diff+mp.j*T*T
    h=1+mp.j*T*wm
    f=mp.hyp2f1(l,m,h,z)
    df=(l*m/h)*mp.hyp2f1(l+1,m+1,h+1,z)
    upper=rho*f
    lower=(-(1-z)*wm-z*wp-b)*f+mp.j*2*z*(1-z)*df/T
    product=mp.conj(upper)*lower
    denom=abs(upper)**2+abs(lower)**2
    return (2*mp.re(product)/denom,2*mp.im(product)/denom,
            (abs(upper)**2-abs(lower)**2)/denom)


def ray(T,mu,P,c,r):
    k=P*c
    rho=mp.sqrt(mu**2+P**2*(1-c*c))
    a,e,ep,epp,eppp=pulse(T,r)
    b=k+a
    w=mp.sqrt(b*b+rho*rho)
    rx,ry,rz=exact(T,mu,P,c,r)
    energy=w+rho*rx+b*rz
    current=rz+b/w
    return energy,current


def angular(T,P,n,r=mp.mpf('-.5')):
    _,mu=scales()
    P=mp.mpf(P)
    a,e,ep,epp,eppp=pulse(T,r)
    raw_w,raw_j=mp.mpf(0),mp.mpf(0)
    nodes,weights=roots_legendre(n)
    for c,w in zip(nodes,weights):
        ew,j=ray(T,mu,P,mp.mpf(float(c)),r)
        raw_w+=float(w)*ew
        raw_j+=float(w)*j
    # Integrate the fixed reference subtraction analytically in angle.
    g=(mu**2/2+P**2/3)/(mu**2+P**2)**mp.mpf('2.5')
    return P**3*raw_w,P**3*raw_j,P**3*(raw_w-e**2*g/2),P**3*(raw_j-ep*g)


def kappa(P):
    C,mu=scales()
    v=P/mp.sqrt(P*P+mu*mu)
    return C*((mp.asinh(P/mu)-v)/3+v**3/18)


def octaves(T,nt,nc):
    """Integrate in log P. Report mean coefficients per d log P divided by C."""
    C,mu=scales()
    _,e,ep,_,_=pulse(T,mp.mpf('-.5'))
    nodes,weights=roots_legendre(nt)
    out=[]
    for start in (16,32,64,128,256,512):
        totals=[mp.mpf(0)]*4
        for x,g in zip(nodes,weights):
            p=start*mp.exp(mp.log(2)*(1+float(x))/2)
            vals=angular(T,p,nc)
            totals=[prev+float(g)*value/2 for prev,value in zip(totals,vals)]
        delta=(kappa(2*start)-kappa(start))/(C*mp.log(2))
        need(abs(totals[0]-totals[2]-e*e*delta/2)<mp.mpf('1e-11') and
             abs(totals[1]-totals[3]-ep*delta)<mp.mpf('1e-11'),'reference integral')
        out.append([start,*map(float,totals)])
    return out


def spinor_test(T):
    """Direct complex integration from a remote finite start, no special functions."""
    _,mu=scales()
    p=np.array([1.,4.,12.])
    c=np.array([0.,.5,-.75])
    k=p*c
    rho=np.sqrt(float(mu)**2+p*p*(1-c*c))
    si=-15*T
    b=k-T
    hz=b/np.hypot(b,rho)
    y0=np.array([-np.sqrt((1-hz)/2),np.sqrt((1+hz)/2)],dtype=complex).ravel()
    def rhs(s,psi):
        b=k+T*np.tanh(s/T)
        f,g=psi.reshape(2,-1)
        return -1j*np.r_[b*f+rho*g,rho*f-b*g]
    sol=solve_ivp(rhs,(si,.5*T),y0,t_eval=[-.5*T,.5*T],atol=1e-14,
                  rtol=3e-13,method='DOP853')
    need(sol.success,'spinor integration')
    err=0.
    for t,state in zip(sol.t,sol.y.T):
        u,v=state.reshape(2,-1)
        prod=u.conj()*v
        observed=np.array([2*prod.real,2*prod.imag,abs(u)**2-abs(v)**2]).T
        expected=np.array([exact(T,mu,mp.mpf(float(x)),mp.mpf(float(y)),mp.mpf(float(t/T)))
                           for x,y in zip(p,c)],dtype=float)
        err=max(err,float(np.max(abs(observed-expected))))
    need(err<2e-9,'spinor comparison')
    return err


def reset_band(m,nr,nc):
    """Independent moving-frame integration from -1/8 to 1/8 at T=3."""
    _,mu=scales()
    T=3
    x,wx=roots_legendre(nr)
    c,wc=roots_legendre(nc)
    P=np.repeat(np.pi*(4*m+1+x),nc)
    xi=np.tile(c,nr)
    weight=np.pi*np.outer(wx,wc).ravel()
    k=P*xi
    rho=np.sqrt(float(mu)**2+P**2*(1-xi**2))
    # Scaled variables are P^2 x, P^2 y, P^4 (1+z). Start in the instantaneous vacuum.
    def rhs(s,y):
        b=k+T*np.tanh(s/T)
        w2=b**2+rho**2
        d=rho/(np.cosh(s/T)**2*w2)
        w=np.sqrt(w2)
        xx,yy,gg=y.reshape(3,-1)
        return np.r_[2*w*yy+d*(P**2-gg/P**2),-2*w*xx,d*P**2*xx]
    sol=solve_ivp(rhs,(-.125,.125),np.zeros(3*len(P)),method='DOP853',rtol=2e-11,atol=1e-12)
    need(sol.success,'reset integration')
    xx,yy,gg=sol.y[:,-1].reshape(3,-1)
    need(max(abs(2*gg-gg*gg/P**4-xx*xx-yy*yy))<1e-8,'reset norm')
    a,e,ep,_,_=map(float,pulse(T,mp.mpf('.125')/T))
    w=np.hypot(rho,k+a)
    j=((k+a)*gg/P**2+rho*xx)/w
    ct=P**2*ep*rho**2/(4*(P**2+float(mu)**2)**2.5)
    return float(weight@(j-ct))


def odd_ray(T,p):
    c=mp.mpf('.5')
    _,mu=scales()
    a,e,ep,_,_=pulse(T,-c)
    plus=ray(T,mu,mp.mpf(p),c,-c)
    minus=ray(T,mu,mp.mpf(p),-c,-c)
    pred=[-5*c*(1-c*c)*v/8 for v in (a*e*e,2*a*ep+e*e)]
    measured=[mp.mpf(p)**4*(x-y)/2 for x,y in zip(plus,minus)]
    return dict(p=p,scaled_odd=list(map(float,measured)),limit=list(map(float,pred)))


def check():
    data={}
    for T in (3,8):
        with mp.workdps(32):
            coarse=octaves(T,8,12)
        with mp.workdps(45):
            fine=octaves(T,12,20)
            spin_err=spinor_test(T)
            odd=odd_ray(T,4096)
            a,e,ep,epp,eppp=pulse(T,mp.mpf('-.5'))
            limits=[e*e/6,ep/3]
            next_term=[a*a*e*e/6+ep*ep/24-e*epp/12,(a*a*ep+a*e*e)/3-eppp/12]
            residual=[mp.mpf(x)*512**2*8*mp.log(2)/3 for x in fine[-1][-2:]]
        drift=float(np.max(np.abs(np.array(fine)-np.array(coarse))))
        need(drift<1e-10,'quadrature change')
        need(max(abs(x-y) for x,y in zip(fine[-1][1:3],limits))<4e-6,'raw tail')
        need(max(abs(x/y-1) for x,y in zip(residual,next_term))<2e-4,'subtracted tail')
        need(max(abs(x-y) for x,y in zip(odd['scaled_odd'],odd['limit']))<1e-5,'odd part')
        data[str(T)]=dict(raw_limit=list(map(float,limits)),shells=fine,odd=odd,
                          predicted_tail=list(map(float,next_term)),
                          scaled_last_shell=list(map(float,residual)),
                          max_quadrature_change=drift,max_spinor_error=spin_err)
    reset=[]
    limit=float(mp.mpf(8)/3/mp.cosh(mp.mpf(1)/24)**2)
    for m in (8,16,32,64):
        reset.append([m,reset_band(m,12,16)])
    coarse=reset_band(64,8,12)
    need(abs(reset[-1][1]-limit)<1e-7 and abs(coarse-reset[-1][1])<1e-9,'finite-time reset')
    C,mu=scales()
    return dict(C=float(C),mu=float(mu),time_over_T=-.5,smooth=data,
                reset=dict(limit=limit,values=reset,coarse_last=coarse))


def compare(x,y):
    if isinstance(x,dict):
        need(set(x)==set(y),'keys')
        for k in x:
            compare(x[k],y[k])
    elif isinstance(x,list):
        need(len(x)==len(y),'records')
        for a,b in zip(x,y):
            compare(a,b)
    else:
        need(abs(x-y)<1e-10+1e-9*abs(y),'stored values')


if __name__=='__main__':
    doc=check()
    compare(doc,json.loads((HERE/'tail.json').read_text()))
    print(json.dumps(doc,indent=2,sort_keys=True,allow_nan=False))
