"""Two spherical multiplets with finite angular mixing, both Israel junctions, and wall return."""
from math import sqrt, sin, cos
from pathlib import Path
import sys
import numpy as np
from scipy.interpolate import CubicSpline
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'HDBLAST_AUTONOMOUS_SOURCE_20261228'))
from source import Material, integrate, e, Ae, si, g, inertia, G0, cross

if not __debug__:
    raise SystemExit('Use assertions')
cn=2*G0*e**2/63


def run(cells,spring,eta,seed,end=.52,degree=5,refine=1):
    assert degree in (4,5) and end in (.23,.42,.50,.52) and cells in (160,320,640)
    assert isinstance(refine,int) and refine>=1
    L=np.array([63.,degree*(degree+2)])
    ell=L[:,None,None]
    gapL=63-L[1]
    law=Material()
    x=np.linspace(0.,1.,cells+1)
    dx=1/cells
    def rhs(z,sample=False):
        s,y,chi,pc,theta,Q,alpha,w,R,rho,mb,ms,es,charge,retained,tau=z[:16]
        W=z[16:20].reshape(2,2)
        q=z[20:].reshape(2,2,-1)
        u=np.array([cos(alpha),sin(alpha)])
        t=np.array([-u[1],u[0]])
        proj=u@W
        if not 0<=chi<=law.end: raise ValueError(('Clock range exceeded',chi,law.end))
        V,F,Uchi,_=law.force(chi,theta,proj,spring)
        perp=t@W
        V+=.5*spring*(perp@perp)
        coupling=F+spring*proj
        force=u[:,None]*coupling-spring*W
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
        if eta:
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
        wall=1.125+rho
        k=sqrt(wall**2-1-1/R**2+m[-1]/R**4)
        C=a[-1]*R*(wall+k)
        dR=C*R*k
        S=char[:,:,-1]/C
        if eta:
            q[:,:,-1]=eta*S/(R*(wall+k))
        du=.5*(H*q+char)
        jw=(1-eta*eta)*(S*S).sum()/4
        pw=(1+eta*eta)*(S*S).sum()/4-.5*angular[-1]/R**2
        if sample:
            bulk=integrate(r**3*(field[:,0]*q[:,1]-field[:,1]*q[:,0]).sum(axis=0)*jac,dx)[-1]
            return [s,R,rho,alpha,w,pc,V,J,tau,m[-1]-mb,m0-ms,sigma*s**3-es,
                    Q*s**3+bulk+charge,rho*R**3-retained,chi]
        out=np.empty_like(z)
        out[:4]=y,A*((3*b*p/s-P)/sigma-2*sigma)-s,pc,-3*y*pc/s-Uchi
        out[4:6]=Q/inertia,-3*y*Q/s-cross(proj,coupling)
        out[6:8]=w,-3*y*w/s+gapL*u[0]*u[1]/s**2+coupling@perp/cn
        out[8:11]=dR,C*(2*jw-4*rho*k),-4*C*R**4*(wall*jw+k*pw)
        out[11:13]=-4*s**3*(b*J+y*P),-s**3*J-3*s*s*y*p
        out[13:16]=.5*C*R**3*(1-eta)*(field[:,0,-1]@S[:,1]-field[:,1,-1]@S[:,0]),\
                   2*C*R**3*jw-rho*R*R*dR,C
        out[16:20]=v.ravel()
        dq=out[20:].reshape(q.shape)
        dq[:,:,0]=(-3*q[:,:,0]+4*q[:,:,1]-q[:,:,2])/(2*dx)
        dq[:,:,1:-2]=(-2*q[:,:,:-3]-3*q[:,:,1:-2]+6*q[:,:,2:-1]-q[:,:,3:])/(6*dx)
        dq[:,:,-2]=(q[:,:,-1]-q[:,:,-3])/(2*dx)
        dq[:,:,-1]=0
        dq*=(H/(2*r*r)+(1-x)*y/s**2+x*dR/R**2)/gap
        dq+=.5*((Hr+3*H/r)*q-3*du/r-a*ell*field/r**2)
        dq[:,:,-1]=0
        return out

    z=np.zeros(20+4*(cells+1))
    V0=e/(6*(Ae-2*e*si))*si*(g-8*si)-2*G0/3
    initial_g=G0*(1-gapL*sin(seed)**2/63)
    z[0],z[3],z[6],z[8]=e,sqrt(2*(si-V0-initial_g)),seed,2.
    z[10:13]=8.,8.,si*e**3
    history=[]
    for j in range(round(end*1000)+1):
        history.append([j/1000,*rhs(z,True)])
        if j==round(end*1000):
            break
        # Split each 0.001 proper-time interval. Resolve the stiff interaction
        # before rapid angular motion on the larger seed of material A.
        sub=cells//40
        if j>=(145 if end==.23 else 220 if end==.42 else 360) and abs(seed)>=1.e-10 and spring==0:
            sub=max(sub,40)
        sub*=refine
        dt=.001/sub
        for _ in range(sub):
            k1=rhs(z)
            k2=rhs(z+k1*(dt/2))
            k3=rhs(z+k2*(dt/2))
            k4=rhs(z+k3*dt)
            z+=dt*(k1+2*k2+2*k3+k4)/6
    return np.array(history)


def summary(h):
    assert np.all(np.diff(h[:,2])>0) and h[-1,2]>4.5
    rho=CubicSpline(h[:,2],h[:,3])(4.5)
    return [h[-1,4],np.max(abs(h[:,4])),h[-1,1],float(rho),min(h[:,7]),min(h[:,6]),
            *np.max(abs(h[:,10:15]),axis=0)]


if __name__=='__main__':
    n,k,eta,z,end,degree,refine=map(float,sys.argv[1:])
    h=run(int(n),k,eta,z,end,int(degree),int(refine))
    if end in (.23,.42):
        print('At 0.22, density, angle and angular speed',*h[220,3:6])
        raise SystemExit
    print('angle, peak magnitude, s, rho at 4.5, minimum U and clock speed, residuals',*summary(h))
