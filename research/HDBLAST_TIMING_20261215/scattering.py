"""Check with direct spatial integration and a coupled-channel scattering solver."""
from math import sqrt,pi
import numpy as np
from numpy.polynomial import Polynomial as Poly
from fractions import Fraction as F
from numpy.polynomial.legendre import leggauss

omega=.5
P=sqrt(omega**2-.01**2)
d=omega-P
c=P*d/omega


def transfer(K,cut,eta,L,nch,nsl,mass):
    # Discretize the coupled Schrodinger ODE in spectral speed for pair channels.
    D=K+d
    speed=sqrt(2*K/mass)
    nodes,weights=leggauss(nch)
    vmax=sqrt(2*D/mass)
    umax=sqrt(2*(cut-D)/mass)
    v=(1+nodes)*vmax/2
    u=(1+nodes)*umax/2
    delta=.5*mass*np.r_[-v**2,u**2]  # internal energy minus total channel energy
    dsigma=.5*mass*np.r_[vmax*weights*v,umax*weights*u]
    coupling=np.sqrt(eta/(2*pi)*(delta+D+c)*dsigma)
    modes=mass*np.r_[speed,v,1j*u]
    # derivative on left exterior Y ψ + drive. Transmit right with +i modes.
    Y=np.diag(-1j*modes)
    drive=np.zeros(len(modes),complex)
    drive[0]=2j*mass*speed
    rows=[]
    for i in range(nsl):
        h=np.sin(pi*(i+.5)/nsl)**2
        M=np.diag(np.r_[-K,delta])
        M[0,1:]=M[1:,0]=h*coupling
        eig,basis=np.linalg.eigh(2*mass*M)
        decay=np.sqrt(eig+0j)
        t=np.tanh(decay*(L/(2*nsl)))
        # DtN blocks A=g coth(g Δq), B=g csch(g Δq) on current slab.
        even=decay*t
        odd=np.divide(decay,t,out=np.full_like(decay,2*nsl/L),where=(decay!=0))
        A=(basis*((even+odd)/2))@basis.T
        B=(basis*((odd-even)/2))@basis.T
        back=np.linalg.solve(Y+A,np.column_stack([B,-drive]))
        Y=A-B@back[:,:-1]
        drive=-B@back[:,-1]
        rows.append(back)
    right=np.linalg.solve(np.diag(1j*modes)-Y,drive)
    left=right
    for row in rows[::-1]:
        left=row[:,:-1]@left+row[:,-1]
    transmitted=v/speed*abs(right[1:1+nch])**2
    reflected=v/speed*abs(left[1:1+nch])**2
    probability=transmitted+reflected
    T,R=abs(right[0])**2,abs(left[0]-1)**2
    N=probability.sum()
    return np.array([N,((K-.5*mass*v**2)@probability)/(N*omega),reflected.sum()/N,T,R,T+R+N-1])

def extrapolate(K,cut,eta,L,nch,nsl,mass):
    # Four midpoint meshes with even-order Richardson extrapolation.
    table=[]
    for n in [nsl//8,nsl//4,nsl//2,nsl]:
        table.append(transfer(K,cut,eta,L,nch,n,mass))
        for j in range(1,len(table)):
            table[-1-j]=(4**j*table[-j]-table[-1-j])/(4**j-1)
    return table[0]


eta=1e-8
q=8
m=.84
rho=np.sqrt(.9996)
def moment(k):
    return F(16,(2*k+1)*(2*k+3)*(2*k+5))
assert moment(2)/moment(1)==F(1,3)
assert moment(3)/moment(1)==F(5,33)
def born(Y,k=48):
    u=np.sqrt(2*Y/m)
    vmax=np.sqrt(2*(1+Y)/m)
    z,b=leggauss(k)
    v=vmax[:,None]*(1+z)/2
    db=vmax[:,None]*b/2
    sigma=1+Y[:,None]-m*v**2/2
    window=(b/2)*np.cos(pi*z/2)**2
    def transform(s):
        return np.cos((q*m/2)*(u[:,None]+s*v)[:,:,None]*z)@window
    prob=m*q*q/(2*pi)*(sigma+rho)*db*(transform(+1)**2+transform(-1)**2)/u[:,None]
    return prob.sum(1),(prob*(sigma-1)).sum(1)
def check(nx=80,nch=20,nsl=128,ode=True):
    x,g=leggauss(nx)
    Y=.42+.415*x
    W=g*(1-x*x)**2
    h3=x**3-x/3
    h5=x**5-5*x/33
    if ode:
        rows=np.array([extrapolate(K=k*d,cut=4*d,eta=eta,L=q/d,nch=nch,nsl=nsl,mass=m*d) for k in Y])
        assert abs(rows[:,5]).max()<1e-8
        n=rows[:,0]/eta
        t=n*rows[:,1]*.5/d
    else:
        n,t=born(Y)
    A=-W@t/(W@(x*x*t))
    C=W@(n*h3)/(W@(n*h5))
    H=h3-C*h5
    Z=W@(1+A*x*x)
    slope=W@(t*H)
    X=Poly([0.,1.])
    p=1+A*X**2+20*((X**3-X/3)-C*(X**5-5*X/33))
    roots=p.deriv().roots()
    candidates=np.r_[-1,1,np.real(roots[np.isreal(roots)&(abs(roots)<1)])]
    print('nx,nch,nsl,ode',nx,nch,nsl,ode)
    print('<t>,<x²t>,<nh3>,<nh5>,<th3>,<th5>',W@t,W@(x*x*t),W@(n*h3),W@(n*h5),W@(t*h3),W@(t*h5))
    print('A,C,Z,slope,min p,at',A,C,Z,slope,p(candidates).min(),candidates[np.argmin(p(candidates))])
    assert slope>0 and p(candidates).min()>0
    yields=[]
    for tag in [1,-1]:
        pw=1+A*x*x+tag*20*H
        P=W*pw/Z
        N=P@n
        yields.append(N)
        D=P@t
        assert abs(P.sum()-1)<1e-11 and abs(P@Y-.42)<1e-12
        assert abs(D-tag*20*slope/Z)<1e-12
        da=(-2*x*np.sqrt(pw)+.5*(1-x*x)*tag*p.deriv()(tag*x)/np.sqrt(pw))/np.sqrt(Z)
        sd=np.sqrt(g@(da**2))/.415
        print('tag N/eta Delta/(eta d) ppm meanY varY dSD',tag,N,D,D/N*(1-rho)*1e6,P@Y,P@((Y-.42)**2),sd,flush=True)
    assert abs(yields[0]-yields[1])<1e-12 and abs(N-6.522216)<1.e-5
    assert abs(abs(D/N)*(1-rho)*1.e9-3.3865)<1e-4
    return np.array([A,C,Z,slope,p(candidates).min(),N,D,sd])
if __name__=='__main__':
    born_result=check(144,ode=False)
    a=check(56,16,72)
    b=check(88,22,128)
    print('change with refinement',abs(a-b),flush=True)
    assert np.max(abs(a-b))<2.e-6
    assert np.max(abs(b-born_result))<5.e-5
    assert abs(b[-1]-6.26566)<1.e-5
