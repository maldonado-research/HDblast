"""Paired echoes from a held mirror and a freely falling mirror in the SUPPLY gap."""
import argparse
import csv
from math import exp, log
from pathlib import Path
from scipy.interpolate import CubicSpline, RectBivariateSpline
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import numpy as np


class Gap:
    """Interpolate the radial metric in null time t=tau(u), depth z=R(t)-r.

    ds² = -B dt² + 2 A dt dz, with A=a/C and B=A(H/C+2Rk).
    B=1 on the wall by the junction condition. No stress data enter the ray solver.
    """
    def __init__(self,path,degree=5):
        with np.load(path) as f:
            d=f['d']
            t=d[:,5]
            R=d[:,0]
            V=R*d[:,1]
            A=f['a']/f['C'][:,None]
            B=A*(f['H']/f['C'][:,None]+2*V[:,None])
            gap=1/f['s']-1/R
            self.cells=int(f['cells'])
            self.depth=A.shape[1]-1
            x=np.arange(self.depth+1)
            np.testing.assert_allclose(1/f['r'][:,::-1],1/R[:,None]+gap[:,None]*x/self.cells,atol=1.e-13,rtol=0.)
        assert np.max(abs(B[:,-1]-1))<1.e-13
        B[:,-1]=1.
        self.times=t[0],t[-1]
        self.t_of_R=CubicSpline(R,t,extrapolate=False)
        self.data=CubicSpline(t,d,extrapolate=False)
        # Use actual grid coordinates, y the inward mesh index from the wall.
        self.wall=CubicSpline(t,np.stack([R,gap,np.log(A[:,-1])],axis=1))
        self.logA=RectBivariateSpline(t,x,np.log(A[:,::-1]/A[:,-1:]),kx=degree,ky=degree)
        self.B=RectBivariateSpline(t,x,B[:,::-1]-1.,kx=degree,ky=degree)

    def metric(self,t,z):
        R,gap,L=self.wall(t)
        Rt,gt,Lt=self.wall(t,1)
        r=R-z
        y=self.cells*z/(r*R*gap)
        assert self.times[0]<=t<=self.times[-1] and -1.e-10<=y<=self.depth
        yz=self.cells/(gap*r*r)
        yt=-y*(gt/gap+Rt*(1/R+1/r))
        A=exp(L+self.logA.ev(t,y))
        B=1+self.B.ev(t,y)
        # Gamma^t_tt=(A_t+B_z/2)/A at fixed z. All other Gamma^t vanish.
        gamma=Lt+self.logA.ev(t,y,dx=1)+yt*self.logA.ev(t,y,dy=1)+yz*self.B.ev(t,y,dy=1)/(2*A)
        assert min(A,B)>0
        return A,B,gamma

    def reference(self,t):
        # Independent Einstein prediction at emission. Bulk stress excludes the wall.
        d=self.data(t)
        R,k,rho,m,rhoq=d[:5]
        P=d[29]
        E=(d[35]+d[36])/2-P
        v2=(rho-rhoq-1.e-4*d[26]/R**4)/.05-(E-P)-64*.0055**2*(1+d[9])
        null=1-3*m/R**4+6*(E-P)
        return null,null+6*(v2-E),-1.125+2*rho+3*d[30]

    def curvature(self,t):
        # R_0n0n = partial_z Gamma^t_tt / A. Differentiate on the gap side.
        delta=1.e-4
        A,_,g=self.metric(t,0.)
        p=[self.metric(t,i*delta)[2]-g for i in range(1,5)]
        return (48*p[0]-36*p[1]+16*p[2]-3*p[3])/(12*delta*A)

    def echoes(self,t0,h,steps=2):
        # Work in elapsed time to avoid subtracting nearby order-one clocks.
        def integrate(fun,x,y):
            sol=solve_ivp(fun,x,y,method='DOP853',dense_output=True,rtol=3.e-13,
                          atol=2.e-15,max_step=(x[1]-x[0])/steps)
            assert sol.success
            return sol.sol
        def shoot(t,z):
            A,B,_=self.metric(t0+t,z[0])
            return [B/(2*A)]
        ray=integrate(shoot,(0.,2.3*h),[0.])
        def normal(l,state):
            t,z,p=state
            A,B,g=self.metric(t0+t,z)
            return p,(1+B*p*p)/(2*A*p),-g*p*p
        def launch(start,length):
            return integrate(normal,(0.,length),[start,0.,1.])(length)
        def held_residual(start):
            t,z,_=launch(start,2*h/3)
            return z-ray(t)[0]
        start=brentq(held_residual,0.,1.3*h,xtol=2.e-16)
        held=launch(start,2*h/3)[0]
        # At rest in the normal frame, the timelike tangent has the same
        # positive t component p as the orthogonal spacelike tangent.
        begin,z,p=launch(0.,h)
        def free(t,state):
            z,p=state
            A,B,g=self.metric(t0+t,z)
            return (B-1/p**2)/(2*A),-g*p
        body=integrate(free,(begin,2.3*h),[z,p])
        fall=brentq(lambda t:body(t)[0]-ray(t)[0],begin,2.3*h,xtol=2.e-16)
        # Returning radial nulls have constant t. Intercept time is receipt time.
        ahat=(2*h-fall)/(2*h*h)
        that=2*ahat**2-9*(fall-4.5*held+4*h)/(8*h**3)
        return fall,held,ahat,that


def run(folder,radii,exponents,degree,steps):
    for tag in ('pilot','mesh'):
        gap=Gap(folder/(tag+'_centered_gap.npz'),degree)
        for R in radii:
            t0=gap.t_of_R(R).item()
            null,scalar,a=gap.reference(t0)
            direct=gap.curvature(t0)
            gamma=gap.metric(t0,0.)[2]
            last=None
            for n in exponents:
                h=2.**(-n)
                F,H,ahat,T=gap.echoes(t0,h,steps)
                ext=None if last is None else T+(T-last[1])*h/(last[0]-h)
                last=h,T
                yield dict(grid=tag,R=R,tau=t0,h=h,F=F,H=H,a_hat=ahat,tide=T,
                           extrapolated=ext,metric_tide=direct,scalar=scalar,
                           ceiling=null,a_metric=gamma,a_junction=a)


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('folder',type=Path,help='directory holding extracted *_centered_gap.npz')
    ap.add_argument('--radii',type=float,nargs='+',default=[4.,4.375,4.75])
    ap.add_argument('--exponents',type=int,nargs='+',default=list(range(5,11)))
    ap.add_argument('--degree',type=int,choices=[3,5],default=5)
    ap.add_argument('--steps',type=int,default=2)
    args=ap.parse_args()
    import sys
    writer=None
    for row in run(**vars(args)):
        if writer is None:
            writer=csv.DictWriter(sys.stdout,fieldnames=list(row),lineterminator='\n')
            writer.writeheader()
        writer.writerow(row)
