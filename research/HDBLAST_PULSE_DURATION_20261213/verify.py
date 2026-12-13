"""Duration sensitivity at fixed peak, fixed spherical radius 4 and constant mass."""
import ctypes as ct
from pathlib import Path
from math import pi, sin, cos, exp
from scipy.integrate import quad
from scipy.special import roots_legendre
import numpy as np

from scipy.integrate import solve_ivp
from tempfile import TemporaryDirectory
import subprocess
import sys

base=Path(__file__).resolve().parent

def build(folder):
    library = Path(folder)/'pulse.so'
    subprocess.run(['g++','-std=c++17','-O3','-fopenmp','-fPIC','-shared',
                    str(base/'pulse.cpp'),'-o',str(library)],check=True)
    solver=ct.CDLL(str(library)).sweep
    arr=np.ctypeslib.ndpointer(dtype='float64',ndim=1,flags='C_CONTIGUOUS')
    solver.argtypes=(ct.c_int,ct.c_int,ct.c_double,arr,arr,arr)
    solver.restype=ct.c_double
    return solver


m,q=.28611890789888017,.303

def local(t):
    f=abs(.04*pi*cos(pi*t)*sin(pi*t)**3)
    return f*f*exp(-pi*m*m/f) if f else 0

local_rate=q*q/(2*pi**3)*quad(local,0,1,epsabs=1.e-25,epsrel=2.e-13)[0]

def run(solver,T,K,n,l,steps):
    zr,wr=roots_legendre(n)
    zu,wu=roots_legendre(l)
    r,u=np.meshgrid(K*(1+zr)/2,zu)
    wt=(q/pi)**2*np.outer(wu,wr)*r**2*K/2
    f=np.empty(r.size)
    drift=solver(f.size,steps,T,r.ravel(),u.ravel(),f)
    assert 0<=drift<1e-9 and np.all(np.isfinite(f))
    N=wt*f.reshape(wt.shape)
    return [N.sum(),(N*np.hypot(m,r)).sum(),N.sum()/(T*local_rate),drift]



def spot(T,solver,m):
    # Direct original-basis Dirac spinors at nine momenta, including the pole directions.
    k=np.array([-.005*T,-.0025*T,-.0075*T,0.,.2,.27,-.31,1.1,-2.8])
    l=np.array([0.,.03,.05,.01,.025,.17,.2,.003,.02])
    rho=np.hypot(l,m)
    r=np.hypot(k,l)
    z=k/r
    th=.5*np.arctan2(rho,k)
    a,b=np.cos(th),np.sin(th)
    def f(t,xy):
        x,y=xy.reshape(2,-1)
        d=k+.01*T*sin(pi*t/T)**4
        return -1j*np.r_[d*x+rho*y,rho*x-d*y]
    ref=solve_ivp(f,(0,T),np.r_[-b,a].astype(complex),method="DOP853",
                  rtol=2e-11,atol=1e-14,t_eval=[T])
    assert ref.success
    u,v=ref.y[:,-1].reshape(2,-1)
    assert np.max(abs(abs(u)**2+abs(v)**2-1))<1.e-7
    prob=abs(a*u+b*v)**2
    errors=[]
    for steps in (10*T,20*T):
        out=np.empty_like(k)
        assert solver(len(k),steps,T,r,z,out)<1.e-9
        errors.append(np.max(abs(prob-out)))
    print('Duration, largest absolute probability discrepancies',T,*errors)
    assert errors[0]<2e-9 and errors[1]<1e-10


def verify(solver, full):
    durations=[8,16,32,64,96,128,160,192,256]
    table=np.loadtxt(base/'estimates.csv',delimiter=',',skiprows=1)
    assert table.shape==(32,9) and np.isfinite(table).all()
    assert set(table[:,0])==set(durations)
    assert 0<=table[:,8].min()<=table[:,8].max()<1e-10
    assert np.allclose(table[:,5]/(table[:,0]*local_rate),table[:,7],rtol=1e-12,atol=0)
    selected=[]
    for T in durations:
        rows=table[table[:,0]==T]
        assert len(rows)==(4 if T in (8,16,32,64,128) else 3)
        assert set(rows[:3,1])=={4} and (len(rows)==3 or rows[-1,1]==6)
        assert np.allclose(rows[:,5:8],rows[2,5:8],rtol=1.e-6,atol=0)
        selected.append(rows[2])
        spot(T,solver,m)
        for row in (rows if full else rows[:1]):
            args=tuple(map(int,row[:5]))
            assert all(0<a<=5000 for a in args) and tuple(row[:5])==args
            result=run(solver,*args)
            assert np.allclose(row[5:8],result[:3],rtol=2e-7,atol=0), (args,result)
            print('Replayed',args,'count, energy density, ratio',*result[:3],flush=True)
    selected=np.array(selected)
    assert durations[np.argmin(selected[:,5])]==96
    assert durations[np.argmin(selected[:,6])]==64
    assert np.all(np.diff(selected[:,7])<0)
    assert abs(selected[0,5]/1.742898783e-5-1)<2e-8
    assert abs(selected[0,6]/9.374445455e-6-1)<2e-8
    print('Verified nine durations and 81 direct momentum checks.')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    with TemporaryDirectory() as tmp:
        verify(build(tmp),'--full' in sys.argv)
