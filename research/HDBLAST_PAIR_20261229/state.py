"""One quantized pump and the invariant pairs of each harmonic multiplet."""
from math import pi
import numpy as np
from scipy.fft import dst
from scipy.linalg import eigh_tridiagonal
from scipy.sparse.linalg import LinearOperator, lobpcg


def radial(n,size,freq):
    k=np.arange(size)
    diag=(2*k+n*n/2)/freq
    off=np.sqrt(k[1:]*(k[:-1]+n*n/2))/freq
    u,v=eigh_tridiagonal(diag,off)
    return u,v,(2*k+n*n/2)*freq


class System:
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
            f=np.sqrt(n*n+.21*g*g)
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

    def basis(self,u,transpose=False):
        # Product of the radial transforms, acting on the last M axes.
        for i,(_,v,_,_) in enumerate(self.rad):
            shape=(-1,self.dims[i],int(np.prod(self.dims[i+1:])))
            a=u.reshape(shape)
            u=(a.transpose(0,2,1)@(v.T if transpose else v)).transpose(0,2,1)
        return u.reshape(self.shape)

    def H0(self,u):
        p=dst(u,type=1,norm='ortho',axis=0)
        return (dst(self.t[:,None]*p,type=1,norm='ortho',axis=0)+self.V*u
                +self.basis(self.h*self.basis(u,True)))

    def ground(self,tol=1e-9):
        def mat(u):
            return self.H0(u.reshape(self.shape)).ravel()
        def pre(u):
            a=dst(u.reshape(self.shape),type=1,norm='ortho',axis=0)
            d=self.basis(self.basis(a,True)/(self.D-self.h[0]+1.5))
            return dst(d,type=1,norm='ortho',axis=0).ravel()
        u=np.zeros(self.shape)
        u[:,0]=np.exp(-self.s*(.5+.04*self.g))
        R=lambda f:LinearOperator((self.size,self.size),matvec=f,dtype=float)
        val,v=lobpcg(R(mat),self.basis(u).reshape(-1,1),M=R(pre),largest=False,
                     tol=tol,maxiter=1800)
        self.G=val[0]
        self.u=v.reshape(self.shape)
        self.resid=np.linalg.norm(self.H0(self.u)-self.G*self.u)
        assert self.resid<1.e-7
        return self

    def observe(self,u):
        weight=np.sum(abs(u)**2,axis=1)
        k=(self.t@(np.sum(abs(dst(u,type=1,norm='ortho',axis=0))**2,axis=1))
           +self.pot0@weight)
        h=(u.conj()*self.H0(u)).sum().real
        free=self.h@np.sum(abs(self.basis(u,True))**2,axis=0)
        for i,(q,v,e,f) in enumerate(self.rad):
            v2=abs(u.reshape(-1,len(q),int(np.prod(self.dims[i+1:]))))**2
            free+=.5*((i+1)**2-f*f)*np.sum(v2,axis=(0,2))@q-.5*(i+1)**3
        rho=u@u.conj().T if self.shape[1]>self.N else u.conj().T@u
        yp=np.arange(self.N+1)*pi/(self.N+1)
        deriv=np.cos(np.outer(np.arange(1,self.N+1),yp[1:]))*np.sqrt(2/(self.N+1))
        du=deriv@(np.sqrt(2*self.t)[:,None]*dst(u,type=1,norm='ortho',axis=0))
        return dict(K=k,chi=h-k,free=free,H=h-self.G,mean=weight@self.y,Y2=weight@self.s,
                    Y4=weight@(self.s**2),Pmean=np.vdot(u,du).imag,
                    overlap=abs(np.vdot(u,self.u))**2,purity=np.sum(abs(rho)**2))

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
            if len(mat)==1:
                return u@mat[0]
            if len(mat)==2:
                return (mat[0]@u.reshape(self.N,*self.dims)@mat[1]).reshape(self.shape)
            raise ValueError('One or two multiplets required')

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
