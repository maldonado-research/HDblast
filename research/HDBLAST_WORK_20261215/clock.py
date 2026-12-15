"""Scattering of a finite kinetic source. See clock.md for conventions."""
import argparse
import csv
from functools import cache
from math import pi, sqrt
from pathlib import Path
import numpy as np
from scipy.special import roots_legendre
from scipy.optimize import brentq
from scipy.integrate import quad

ROOT = Path(__file__).resolve().parent
SPEED = sqrt(1-4*.01**2)


@cache
def rule(n):
    x,w = roots_legendre(n)
    return (1+x)/2,w/2


def transform(z):
    # Modulus squared of the Hann transform, with no removable poles.
    a = z/(2*pi)
    return (.5*np.sinc(a)+.25*(np.sinc(a-1)+np.sinc(a+1)))**2


def flux(r,q,v,n=20):
    # x/d = u. Resolve at least one integration panel per Fourier cycle.
    span = 2*sqrt(r*(r+1))
    left = -2*r/(r+sqrt(r*(r+1)))
    z,w = rule(n)
    panels = max(1,int(np.ceil(2*span*q/(2*pi))))
    width = 2*span/panels
    u = left+width*(np.arange(panels)[:,None]+z)
    s = 1+u*(1-u/(4*r))
    weight = q**2/(2*pi)*width*w*(s+v)*transform(u*q)
    N = np.sum(weight)
    delta = np.sum(weight*(s-1))
    incident_loss = np.sum(weight*(r-(2*r-u)**2/(4*r)))
    assert abs(delta-incident_loss) < 2e-12*N
    return N,delta


def angular_check(r,q,v):
    # Direct transmitted + reflected waves. Integrate in outgoing speed.
    # Evaluate each transform by quadrature over the profile itself.
    speed_max = sqrt(1+1/r)
    t,w = rule(96)
    amps = w*np.sin(pi*t)**2
    def rate(u):
        s = 1+r-r*u*u
        k = 2*r*q*np.array([1-u,1+u])
        a = np.cos(np.outer(k,t-.5))@amps
        return q**2*r/pi*(s+v)*(a@a)
    N = quad(rate,0,speed_max,epsabs=2e-14,epsrel=3e-12)[0]
    delta = quad(lambda u:r*(1-u*u)*rate(u),0,speed_max,
                 epsabs=2e-14,epsrel=3e-12)[0]
    return N,delta


def polynomial(r,v):
    return 8*r*r+(6+10*v)*r-2-5*v


def critical(v):
    return 2*(2+5*v)/(sqrt((6+10*v)**2+32*(2+5*v))+6+10*v)


def hann_rows():
    rows=[]
    worst=0.
    for v in (0.,SPEED):
        assert abs(polynomial(critical(v),v))<1e-13
        for r in (.1,.3,.42,.5,1.,5.,50.):
            for q in (.01,.1,1.,3.,8.,16.,32.,64.):
                N,D = flux(r,q,v)
                coarse = flux(r,q,v,14)
                np.testing.assert_allclose(coarse,[N,D],rtol=1e-9,atol=2e-13*N)
                if 2*r*q*(1+sqrt(1+1/r)) <= 90:
                    check=angular_check(r,q,v)
                    err=max(abs(check[0]-N),abs(check[1]-D))/N
                    assert err<2e-11
                    worst=max(worst,err)
                assert -1<D/N<r
                rows.append([v,r,q,N,D,D/N,1+(1-v)*D/N])
    root=brentq(lambda q:flux(.42,q,SPEED)[1],.01,64.)
    assert abs(flux(.42,root,SPEED)[1])<1e-10
    print('Hann sign change at dL',root,'independent maximum error / count',worst)
    return rows


def exact(r,v,cut,gamma,b,tuned):
    # Speed coordinates remove the endpoint singularities.
    D=1+r
    vmax=sqrt(D/r)
    umax=sqrt((cut-D)/r)
    def open_rate(t):
        return gamma*r/pi*(D+v-r*t*t)*(t*t/(t*t+b*b) if b else 1.)
    def integrate(fn,lim):
        return quad(fn,0,lim,epsabs=1e-13,epsrel=2e-12)[0]
    Y=integrate(open_rate,vmax)
    off=integrate(lambda t:gamma*r/pi*(D+v+r*t*t)*(t/(t+b) if b else 1.),umax)
    if b:
        off+=integrate(lambda t:open_rate(t)*b/t,vmax)
    mean=integrate(lambda t:r*(1-t*t)*open_rate(t),vmax)/Y
    if not b:
        y0=gamma*sqrt(r*D)*(2*D/3+v)/pi
        z0=gamma*sqrt(r*(cut-D))*(D+v+(cut-D)/3)/pi
        m=polynomial(r,v)/(15*(v+2*D/3))
        np.testing.assert_allclose([Y,off,mean],[y0,z0,m],rtol=2e-12,atol=2e-14)
    U=off if tuned else 0.
    amplitude=1/(1+Y+1j*(U-off))
    prob=2*Y*abs(amplitude)**2
    return U,Y,off,prob,mean,abs(amplitude)**2,abs(amplitude-1)**2


def matching(r,v,cut,gamma,b,U,n=36):
    # Solve the derivative jump equations for all channel amplitudes.
    # g here includes the square root of the spectral quadrature weight.
    D=1+r
    x,w=rule(n)
    speeds=np.sqrt([D/r,(cut-D)/r])[:,None]
    y=speeds*x
    s=D+np.array([[-1],[1]])*r*y**2
    g=np.sqrt(gamma/(2*pi)*(s+v)*w*2*r*y*speeds).ravel()
    diagonal=np.r_[1j-U,1j*y[0]-b,-y[1]-b]
    matrix=np.diag(diagonal)
    matrix[0,1:]=matrix[1:,0]=-g
    rhs=np.zeros(1+2*n,dtype=complex)
    rhs[0]=1j
    a=np.linalg.solve(matrix,rhs)
    weights=2*y[0]*abs(a[1:n+1])**2
    prob=weights.sum()
    transfer=weights@(s[0]-1)/prob
    return prob,transfer,abs(a[0])**2,abs(a[0]-1)**2


def contact_rows():
    rows=[]
    for v in (0.,SPEED):
        for r in (.1,.3,.42,.5,1.):
            for cut in (4.,40.,400.):
                for b in (0.,1.):
                    for tuned in (False,True):
                        gamma=1.
                        result=exact(r,v,cut,gamma,b,tuned)
                        U,Y,Z,prob,mean,T,R=result
                        test=matching(r,v,cut,gamma,b,U,64)
                        np.testing.assert_allclose(test,result[3:],rtol=5e-10,atol=5e-14)
                        assert abs(T+R+prob-1)<2e-12
                        assert 0<prob<=.5+1e-14 and -1<mean<r
                        rows.append([v,r,cut,b,int(tuned),U,Y,Z,prob,mean,T,R])
    for b in (0.,1.):
        r=.5
        Y=exact(r,SPEED,4.,1.,b,False)[1]
        U=exact(r,SPEED,4.,1/Y,b,True)[0]
        prob,mean,*_=matching(r,SPEED,4.,1/Y,b,U)
        assert abs(prob-.5)<1e-12 and (-1 if b else 1)*mean>0
        print('Optimized conversion',prob,'b',b,'signed energy / gap',mean)
    return rows


def verify(name,labels,rows,write):
    path=ROOT/(name+'.csv')
    if write:
        with path.open('w',newline='') as f:
            out=csv.writer(f,lineterminator='\n')
            out.writerow(labels.split())
            out.writerows([[format(v,'.13g') for v in row] for row in rows])
    with path.open() as f:
        it=csv.reader(f)
        assert next(it)==labels.split()
        saved=np.array(list(it),dtype=float)
    np.testing.assert_allclose(saved,rows,rtol=1e-9,atol=1e-13)
    print('Verified',len(rows),name,'rows')


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--write',action='store_true')
    write=parser.parse_args().write
    verify('clock','speed K_gap dL count excess mean_shift ratio',hann_rows(),write)
    verify('contact','speed K_gap cutoff_gap b tuned U Y Z conversion mean_shift T R',
           contact_rows(),write)
