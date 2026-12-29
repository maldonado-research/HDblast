"""Three-level update to the integrator in HDBLAST_PAIR_20261229."""
from pathlib import Path
import sys
import numpy as np
from scipy.fft import dst
sys.path.append(str(Path(__file__).resolve().parent.parent/'HDBLAST_PAIR_20261229'))
from state import System, radial
from math import pi


class Tower(System):
    def mix(self,u,mat):
        if len(mat)==1:
            return u@mat[0]
        x=u.reshape(self.N,*self.dims)
        if len(mat)==2:
            return (mat[0]@x@mat[1]).reshape(self.shape)
        a,b,c=self.dims
        v=x@mat[2]
        return (mat[0]@(mat[1]@v).reshape(-1,a,b*c)).reshape(self.shape)

    def advance(self,time,kap,center,steps):
        # Split kinetic and potential flows with time as an extended variable.
        a=1/(2-2**(1/3))
        h=time/steps
        dt=h*np.array([a,1-2*a,a])
        grid=np.arange(steps)[:,None]*h+np.cumsum(dt)-dt*.5
        K=kap(grid)
        C=center(grid)
        p=np.exp(-1j*dt[:,None,None]*self.V)
        oper=[]
        for dn in (dt[0]/2,(dt[0]+dt[1])/2):
            op=[]
            for q,v,e,_ in self.rad:
                op.append((v.T*np.exp(-1j*dn*e))@v)
            oper.append((np.exp(-1j*dn*self.t)[:,None],op))

        def kin(u,j):
            phase,mat=oper[j]
            u=dst(phase*dst(u,type=1,norm='ortho',axis=0),type=1,norm='ortho',axis=0)
            return self.mix(u,mat)

        def moment(u):
            w=np.sum(abs(u)**2,axis=1)
            return self.y@w,self.s@w,np.vdot(u,self.H0(u)).real-self.G,w.sum()-1

        u=self.u.astype(complex)
        rows=[moment(u)]
        for k in range(steps):
            u=kin(u,0)
            for j in range(3):
                factor=np.exp(-.5j*dt[j]*K[k,j]*(self.y-C[k,j])**2)
                u*=factor[:,None]*p[j]
                u=kin(u,int(j<2))
            rows.append(moment(u))
        return u,np.array(rows)


class Rebased(Tower):
    """Change only reference oscillator frequencies to reduce pair-basis error."""
    def __init__(self,g,N,L,dims):
        self.g=g
        self.N=N
        self.dims=dims
        self.M=len(dims)
        self.L=L
        self.y=(np.arange(1,N+1)*2/(N+1)-1)*L
        self.t=(pi*np.arange(1,N+1)/(2*L))**2/2
        self.s=self.y**2
        self.pot0=(self.s-1)/2
        self.V=np.zeros(N)
        self.h=0.
        self.rad=[]
        # Wavefunction in pump Y and radial position quadrature.
        for n,m in enumerate(dims,1):
            f=np.sqrt(n*np.sqrt(n*n+9*g*g))
            u,v,e=radial(n,m,f)
            self.rad.append((u,v,e,f))
            w2=n*n+g*g*self.s
            self.V=np.asarray(self.V).reshape(-1,1)+np.zeros(m)
            self.V=self.V.reshape(N,-1,m)+(.5*(w2[:,None]-f*f)*u-.5*n*n*np.sqrt(w2[:,None]))[:,None,:]
            self.V=self.V.reshape(N,-1)
            self.h=(np.asarray(self.h).reshape(-1,1)+e).ravel()
        self.shape=(N,len(self.h))
        self.size=N*len(self.h)
        self.D=self.t[:,None]+self.h
        self.V=self.V+self.pot0[:,None]
