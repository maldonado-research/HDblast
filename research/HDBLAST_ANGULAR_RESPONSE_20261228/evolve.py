"""Linear angular channels on the evolving Einstein-scalar background, inverse radius."""
from pathlib import Path
from math import sqrt, hypot
import sys
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'HDBLAST_AUTONOMOUS_SOURCE_20261228'))
from source import Material, integrate, e, Ae, si, g, inertia, G0, cross

if not __debug__:
    raise SystemExit('Enable assertions')
cn = 2*G0*e**2/63


def wedge(u,v):
    """Antisymmetric product between displacement and velocity data, summed over copies."""
    return (u[1:-1:2]*v[2:-1:2]-u[2:-1:2]*v[1:-1:2]).sum(axis=1)


def run(n, spring, eta, degrees=(3,4,5,6), steps=None, end=.52):
    # Row 0 is the background. Then two rows per lower degree, then a rotation.
    law=Material()
    x=np.linspace(0.,1.,n+1)
    dx=1/n
    degree=np.array([7]+[l for l in degrees for _ in range(2)]+[7])
    lam=degree*(degree+2)
    count=len(lam)
    L=lam[:,None,None]
    base=9+len(degrees)
    off=base+4*count
    def unpack(z):
        return z[base:off].reshape(4,count),z[off:].reshape(count,2,n+1)

    def derivative(z, sample=False):
        s,y,chi,pc,theta,Q,R,rho,ray=z[:9]
        data,q=unpack(z)
        alpha,vel=data[:2]
        W=data[2:].T
        V,F,Uchi,w=law.force(chi,theta,W[0],spring)
        G=G0*(e/s)**2
        sigma=.5*(pc*pc+Q*Q/inertia)+V+G
        pressure=sigma-2*V-4*G/3
        A=hypot(hypot(1,s),y)
        b=A-2*s*sigma
        assert b>abs(y) and pc>0 and R>s
        coupling=F+spring*W[0]
        force=alpha[:,None]*coupling-spring*W
        force[0]=F
        inner=(b+y)*q[:,:,0]
        v=force+inner
        P=.5*(F@F+v[0]@v[0]-63*(W[0]@W[0])/s**2)
        gap=1/s-1/R
        r=1/(1/s-gap*x)
        jac=gap*r*r
        if eta:
            q=q.copy()
            q[:,:,-1]=4*q[:,:,-2]-6*q[:,:,-3]+4*q[:,:,-4]-q[:,:,-5]
        field=W[:,:,None]+integrate(q*jac,dx)
        # Only the background contributes to the metric at this order.
        qq=(q[0]*q[0]).sum(axis=0)
        norm=(field[0]*field[0]).sum(axis=0)
        m0=s*s*(1+s*s+y*y-b*b)
        f=np.exp(integrate(2*r*qq*jac,dx))
        a=f/(b+y)
        m=(m0+integrate(2*r*f*((r*r+r**4)*qq+63*norm)*jac,dx))/f
        H=a*(1+r*r-m/r**2)
        Hr=a*(2*r+2*m/r**3-126*norm/r)
        assert min(H)>0
        term=(1.5*r*H*q-a*L*field)/np.sqrt(r)
        char=(s**1.5*(2*v-inner)[:,:,None]+integrate(term*jac,dx))/r**1.5
        wall=1.125+rho
        k=sqrt(wall**2-1-1/R**2+m[-1]/R**4)
        C=a[-1]*R*(wall+k)
        dR=C*R*k
        S=char[:,:,-1]/C
        if eta:
            q[:,:,-1]=eta*S/(R*(wall+k))
        du=.5*(H*q+char)
        if sample:
            bulk=integrate(wedge(field,q)*r**3*jac,dx)[:,-1]
            shell=cn*s**3*(alpha[1:-1:2]*vel[2:-1:2]-alpha[2:-1:2]*vel[1:-1:2])
            defect=(shell+bulk+z[9:base])/(cn*e**3)-1
            return np.r_[ray-s,s,R,alpha[1:],vel[1:],W[1:].ravel(),defect,
                         np.max(np.abs(field[-1]-field[0]))]
        out=np.empty_like(z)
        d,dq=unpack(out)
        dy=A*((3*b*pressure/s-P)/sigma-2*sigma)-s
        out[:9]=y,dy,pc,-3*y*pc/s-Uchi,Q/inertia,-3*y*Q/s-cross(W[0],F),dR,\
            C*((1-eta*eta)*(S[0]@S[0])/2-4*rho*k),-.5*np.interp(ray,r,H)
        out[9:base]=.5*C*R**3*(1-eta)*wedge(field[:,:,-1],S)
        d[0]=vel
        d[1]=-3*y*vel/s+(63-lam)*alpha/s**2+(W-alpha[:,None]*W[0])@coupling/cn
        d[:2,0]=0
        d[2:]=v.T
        dq[:,:,0]=(-3*q[:,:,0]+4*q[:,:,1]-q[:,:,2])/(2*dx)
        dq[:,:,1:-2]=(-2*q[:,:,:-3]-3*q[:,:,1:-2]+6*q[:,:,2:-1]-q[:,:,3:])/(6*dx)
        dq[:,:,-2]=(q[:,:,-1]-q[:,:,-3])/(2*dx)
        dq[:,:,-1]=0.
        dq*=(H/(2*r*r)+(1-x)*y/s**2+x*dR/R**2)/gap
        dq+=.5*((Hr+3*H/r)*q-3*du/r-a*L*field/r**2)
        dq[:,:,-1]=0.
        return out

    z=np.zeros(off+count*2*(n+1))
    V0=e/(6*(Ae-2*e*si))*si*(g-8*si)-2*G0/3
    z[0],z[3],z[6],z[8]=e,sqrt(2*(si-V0-G0)),2.,2.
    data,_=unpack(z)
    data[0,1::2]=1.
    data[1,2::2]=1.
    assert data[0,-1]==1.
    steps=steps or 13*n
    dt=end/steps
    history=[]
    for j in range(steps+1):
        if j%max(1,steps//260)==0 or j==steps:
            history.append(np.r_[j*dt,derivative(z,True)])
        if j==steps:
            break
        k1=derivative(z)
        k2=derivative(z+k1*(dt/2))
        k3=derivative(z+k2*(dt/2))
        k4=derivative(z+k3*dt)
        z+=dt*(k1+2*k2+2*k3+k4)/6
    return np.array(history)


if __name__=='__main__':
    n,spring,eta=map(float,sys.argv[1:4])
    h=run(int(n),spring,eta)
    print(h.shape)
    print(h[[0,50,75,100,150,200,-1],:13])
    print(h[-1,:])
    print('max defect',np.max(np.abs(h[:,-5:]),axis=0))
