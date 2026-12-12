"""Reduced-grid check by a complex Dirac integration with direct external drive."""
from math import cosh,sqrt,tanh
from pathlib import Path
from runpy import run_path
import numpy as np
from scipy.integrate import solve_ivp
import sys,json

ROOT=Path(__file__).resolve().parent
R=run_path(str(ROOT/'release.py'))
T=8
nk,nu=24,6
k,m,wt=R['band'](T,nk,nu,3.,2.)


def spinors(center,width):
    a0,e0=-T*tanh(5),cosh(5)**-2
    h=(a0+k)/np.hypot(m,a0+k)
    initial=np.r_[a0,e0,0.,-np.sqrt((1-h)/2),np.sqrt((1+h)/2)].astype(complex)
    start,end=center-width/2,center+width/2
    segments=[(-5,start,'on'),(end,4,'off')]
    if width:
        segments.insert(1,(start,end,'taper'))
    vec=initial
    checks=[R['evolve'](T,nk,nu,n,center=center,width=width) for n in (256,512)]
    check=checks[0]
    times=[sample['s_over_T'] for sample in check['samples']]
    error=np.zeros(2)
    for left,right,kind in segments:
        def deriv(s,state):
            a,e,work=state[:3].real
            x,y=state[3:].reshape(2,-1)
            b=k+a
            current=np.dot(wt,abs(x)**2-abs(y)**2+b/np.hypot(b,m))
            v=s/T
            if kind=='on': z,dz=v,1.
            elif kind=='off': z,dz=center,0.
            else: z,dz=v-(v-start)**2/(2*width),1-(v-start)/width
            drive=-2*dz*tanh(z)/(T*cosh(z)**2)
            return np.r_[e,drive-current,drive*e,-1j*(b*x+m*y),-1j*(m*x-b*y)]
        sol=solve_ivp(deriv,(T*left,T*right),vec,dense_output=True,
                      method='DOP853',rtol=2e-12,atol=2e-14)
        R['need'](sol.success,'integration')
        vec=sol.y[:,-1]
        for idx,t in enumerate(times):
            if not left<t<=right:continue
            state=sol.sol(T*t)
            a,e,work=state[:3].real
            x,y=state[3:].reshape(2,-1)
            b=k+a
            matter=np.dot(wt,b*(abs(x)**2-abs(y)**2)+2*m*(x.conj()*y).real+np.hypot(b,m))
            for j,ck in enumerate(checks):
                ref=ck['samples'][idx]
                error[j]=max(error[j],abs(a-ref['a']),abs(e-ref['e']),
                             abs(work-ref['drive_work']),abs(matter-ref['matter']))
    R['need'](error[0]<1e-6 and error[1]<1e-7,'solver comparison')
    return error.tolist()


if __name__=='__main__':
    for width in (0.,.25):
        print('Taper width',width,'Maximum absolute differences at 256 and 512',spinors(1.25,width))
