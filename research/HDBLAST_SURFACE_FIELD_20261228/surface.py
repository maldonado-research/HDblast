"""Inverse radius evolution of the localized field. Based on delay.py and the zero-slope check."""
from math import sqrt, sin, cos
from pathlib import Path
import sys
import numpy as np
from scipy.interpolate import CubicSpline
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'HDBLAST_AUTONOMOUS_SOURCE_20261228'))
from source import integrate, e, Ae, si, g, inertia, G0, cross

if not __debug__:
    raise SystemExit('Use assertions')
cn=2*G0*e**2/63


import source


class ZeroSlope(source.Material):
    def __init__(self):
        super().__init__()
        data=np.loadtxt(Path(source.__file__).with_name('material.csv'),delimiter=',',skiprows=1)
        # Change the initial derivative of the two displacement columns only.
        x=data[:,0]
        d=CubicSpline(x,data[:,2:4],bc_type=((1,np.zeros(2)),'not-a-knot'))
        self.fit.c[:,:,1:3]=d.c
        self.deriv=self.fit.derivative()
        assert max(abs(self.deriv(0)[1:3]))<1.e-18
        np.testing.assert_allclose(self.fit(x),data[:,1:],atol=1.e-14,rtol=0)


columns = ('u s R rho angle speed clock_rate U source_flux tau mass_error source_mass_error '
           'source_energy_error charge_error energy_error chi p q in_energy back_energy work '
           'k k_error m incoming returning trace_error phase volume_error current '
           'a b c d va vb vc vd sa sb sc sd '
           'F E delta rhoq pq transfer min_disk pump returned_pump qwork qbalance').split()


def run(cells,spring,seed,Z=.05,mu=8.,refine=1,end=.42,degree=5,samples=4,
        modes=0,xi=0.,coupling=1.,threshold=.0055,output=None):
    assert samples in (1,2,4) and 0<Z and mu>=0
    assert degree in (4,5) and 0<end<=.52 and cells in (160,320,640)
    assert isinstance(refine,int) and refine>=1
    assert modes>=0 and xi>=0 and coupling>=0 and threshold>0
    assert modes>0 or xi==0
    n=np.arange(1.,modes+1)
    start=35+2*modes
    L=np.array([63.,degree*(degree+2)])
    ell=L[:,None,None]
    gapL=63-L[1]
    law=ZeroSlope()
    x=np.linspace(0.,1.,cells+1)
    dx=1/cells
    def rhs(z,sample=False):
        s,y,chi,pc,theta,Q,alpha,w,R,phase,mb,ms,es,charge,retained,tau=z[:16]
        W=z[16:20].reshape(2,2)
        vwall=z[20:24].reshape(2,2)
        Ein,Eout,work,kint=z[24:28]
        trace=z[28:32].reshape(2,2)
        pump,repay,qwork=z[32:35]
        ratio=z[35:start].view(np.complex128)
        q=z[start:].reshape(2,2,-1)
        u=np.array([cos(alpha),sin(alpha)])
        t=np.array([-u[1],u[0]])
        proj=u@W
        if not 0<=chi<=law.end: raise ValueError(('Clock range exceeded',chi,law.end))
        V,F,Uchi,_=law.force(chi,theta,proj,spring)
        perp=t@W
        V+=.5*spring*(perp@perp)
        elastic=F+spring*proj
        force=u[:,None]*elastic-spring*W
        G=cn*(L@(u*u))/(2*s*s)
        sigma=.5*(pc**2+Q**2/inertia+cn*w*w)+V+G
        p=sigma-2*V-4*G/3
        A=sqrt(1+s*s+y*y)
        b=A-2*s*sigma
        assert b>abs(y) and R>s and pc>0,(b,y,pc,alpha,w,chi)
        inner=(b+y)*q[:,:,0]
        v=force+inner
        J=(v*force).sum()
        P=.5*((force*force+v*v).sum()-L@((W*W).sum(axis=1))/s**2)
        m0=s*s*(1+s*s+y*y-b*b)
        gap=1/s-1/R
        r=1/(1/s-gap*x)
        jac=gap*r*r
        q=q.copy()
        q[:,:,-1]=4*q[:,:,-2]-6*q[:,:,-3]+4*q[:,:,-4]-q[:,:,-5]
        field=W[:,:,None]+integrate(q*jac,dx)
        qq=(q*q).sum(axis=(0,1))
        angular=L@((field*field).sum(axis=1))
        f=np.exp(integrate(2*r*qq*jac,dx))
        a=f/(b+y)
        m=(m0+integrate(2*r*f*((r*r+r**4)*qq+angular)*jac,dx))/f
        H=a*(1+r*r-m/r**2)
        Hr=a*(2*r+2*m/r**3-2*angular/r)
        assert min(H)>0
        term=(1.5*r*H*q-a*ell*field)/np.sqrt(r)
        char=(s**1.5*(2*v-inner)[:,:,None]+integrate(term*jac,dx))/r**1.5
        grad=L@((trace*trace).sum(axis=1))/R**2
        mass=mu**2*(trace*trace).sum()
        kinetic=(vwall*vwall).sum()
        rho=Z*(kinetic+grad+mass)
        pressure=Z*(kinetic-grad/3-mass)
        # Finite conformal sector. The subtraction is part of the Hamiltonian.
        over=max((trace*trace).sum()/threshold**2-1,0.)
        F=coupling**2*over**3
        force_q=6*coupling**2*over*over/threshold**2*trace
        potential=R*R*F
        E=delta=0.
        disk_min=1.
        if modes:
            omega=np.sqrt(n*n+potential)
            shift=potential/(omega+n)
            norm=abs(ratio)**2
            disk=1-norm
            disk_min=disk.min()
            assert disk_min>0
            occupation=abs(shift+(omega+n)*ratio)**2/(4*omega*n*disk)
            E=(n*n*omega)@occupation
            delta=.5*n@(2*(ratio.real+norm)/disk+shift/omega)
        rhoq=xi*E/R**4
        pq=xi*(E-potential*delta)/(3*R**4)
        flux=xi*delta*(force_q*vwall).sum()/(2*R**2)
        rho+=rhoq
        pressure+=pq
        wall=1.125+rho
        k=sqrt(wall**2-1-1/R**2+m[-1]/R**4)
        C=a[-1]*R*(wall+k)
        dR=C*R*k
        S=char[:,:,-1]/C
        normal=vwall-S
        back=vwall+normal
        q[:,:,-1]=back/(R*(wall+k))
        du=.5*(H*q+char)
        inflow=R**3*(S*S).sum()/2
        returned=R**3*(back*back).sum()/2
        jw=-(vwall*normal).sum()
        pw=.5*(kinetic+(normal*normal).sum()-grad)
        qwall=R**3*(trace[:,1]@normal[:,0]-trace[:,0]@normal[:,1])
        qstored=Z*R**3*(trace[:,0]@vwall[:,1]-trace[:,1]@vwall[:,0])
        if sample:
            bulk=integrate(r**3*(field[:,0]*q[:,1]-field[:,1]*q[:,0]).sum(axis=0)*jac,dx)[-1]
            if output is not None and modes:
                output['spectrum']=occupation.copy()
            return [s,R,rho,alpha,w,pc,V,J,tau,m[-1]-mb,m0-ms,sigma*s**3-es,
                    Q*s**3+bulk+qstored,rho*R**3-retained,chi,pressure,qstored,Ein,Eout,work,
                    k,k-kint,m[-1],inflow,returned,np.max(abs(trace-field[:,:,-1])),
                    phase,qstored-charge,qwall,*trace.ravel(),*vwall.ravel(),*S.ravel(),
                    F,E,delta,rhoq,pq,flux,disk_min,pump,repay,qwork,
                    rhoq*R**3+qwork-pump+repay]
        out=np.empty_like(z)
        out[:4]=y,A*((3*b*p/s-P)/sigma-2*sigma)-s,pc,-3*y*pc/s-Uchi
        out[4:6]=Q/inertia,-3*y*Q/s-cross(proj,elastic)
        out[6:8]=w,-3*y*w/s+gapL*u[0]*u[1]/s**2+elastic@perp/cn
        out[8:11]=dR,C/R,-4*C*R**4*(wall*jw+k*pw)
        out[11:13]=-4*s**3*(b*J+y*P),-s**3*J-3*s*s*y*p
        out[13:16]=C*qwall,2*C*R**3*jw-3*pressure*R*R*dR,C
        out[16:20]=v.ravel()
        out[20:24]=C*(-normal/Z-3*k*vwall-(mu**2+L[:,None]/R**2)*trace-xi*delta*force_q/(4*Z*R**2)).ravel()
        out[24:27]=C*inflow,C*returned,3*pressure*R**2*dR
        out[27]=C*(1/R**2-2*m[-1]/R**4-3*wall*(rho+pressure)-2*pw)
        out[28:32]=C*vwall.ravel()
        out[32:35]=C*R**3*max(flux,0.),C*R**3*max(-flux,0.),3*pq*R**2*dR
        if modes:
            out[35:start].view(np.complex128)[:]=(C/R)*1j*(2*n*ratio+potential*(1+ratio)**2/(2*n))
        dq=out[start:].reshape(q.shape)
        dq[:,:,0]=(-3*q[:,:,0]+4*q[:,:,1]-q[:,:,2])/(2*dx)
        dq[:,:,1:-2]=(-2*q[:,:,:-3]-3*q[:,:,1:-2]+6*q[:,:,2:-1]-q[:,:,3:])/(6*dx)
        dq[:,:,-2]=(q[:,:,-1]-q[:,:,-3])/(2*dx)
        dq[:,:,-1]=0
        dq*=(H/(2*r*r)+(1-x)*y/s**2+x*dR/R**2)/gap
        dq+=.5*((Hr+3*H/r)*q-3*du/r-a*ell*field/r**2)
        dq[:,:,-1]=0
        return out

    z=np.zeros(start+4*(cells+1))
    V0=e/(6*(Ae-2*e*si))*si*(g-8*si)-2*G0/3
    initial_g=G0*(1-gapL*sin(seed)**2/63)
    z[0],z[3],z[6],z[8]=e,sqrt(2*(si-V0-initial_g)),seed,2.
    z[10:13]=8.,8.,si*e**3
    z[27]=sqrt(1.125**2-1-.25+8/16)
    history=[]
    for j in range(round(end*1000*samples)+1):
        history.append([j/(1000*samples),*rhs(z,True)])
        if j==round(end*1000*samples):
            break
        # Split each 0.001 proper-time interval. Resolve the stiff interaction
        # before rapid angular motion on the larger seed of material A.
        sub=cells//(40*samples)
        if j>=samples*(180) and abs(seed)>=1.e-10 and spring==0:
            sub=max(sub,40//samples)
        sub*=refine
        dt=.001/(sub*samples)
        for _ in range(sub):
            k1=rhs(z)
            k2=rhs(z+k1*(dt/2))
            k3=rhs(z+k2*(dt/2))
            k4=rhs(z+k3*dt)
            z+=dt*(k1+2*k2+2*k3+k4)/6
    data=np.array(history)
    assert data.shape[1]==len(columns) and np.all(np.isfinite(data))
    return dict(zip(columns,data.T))
