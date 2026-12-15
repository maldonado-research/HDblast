"""Local one-mode test of the sweep approximation in the late control."""
import numpy as np
from math import atan2, cos, sin, sqrt, exp, pi

Y = 5.1e-7
TAU = 1.2672
RATE = -np.expm1(-TAU)/TAU
Z = sqrt(2*Y*TAU/pi)
FALL = (3+RATE)*Y/2


def endpoints(s, phase):
    # Incoming and outgoing massless states, then instantaneous states of the
    # rotating Hamiltonian, then include the leading fast periodic correction.
    a = s+phase
    p = .5*exp(-Y*s)
    z = Z*exp(-FALL*s)
    theta = atan2(z/2,p-.5)
    rot = np.diag([np.exp(-.5j*a),np.exp(.5j*a)])
    micro = -z*np.exp(2j*a)/4
    pump = np.array([[1.,micro],[-micro.conjugate(),1.]])/sqrt(1+abs(micro)**2)
    v = np.array([-sin(theta/2),cos(theta/2)])
    bare = np.array([0.,1.]) if s<0 else np.array([1.,0.])
    return np.stack([bare,rot@v,rot@pump@v])


def cell(t,dt,phase):
    # Fourth-order Magnus step. Retain only the first column of each SU(2) matrix.
    h = sqrt(3)*dt/6
    t1,t2 = t-h,t+h
    p1,p2 = .5*np.exp(-Y*t1),.5*np.exp(-Y*t2)
    z1 = Z*np.exp(-FALL*t1)*np.cos(t1+phase)
    z2 = Z*np.exp(-FALL*t2)*np.cos(t2+phase)
    x,y,z = .5*(z1+z2),-h*(p1*z2-p2*z1),.5*(p1+p2)
    w = np.sqrt(x*x+y*y+z*z)
    f = np.sin(w*dt)/w
    return np.cos(w*dt)-1j*z*f, (y-1j*x)*f


def simulate(window,phase,bits):
    end = window/sqrt(Y/2)
    dt = 2*end/2**bits
    a,b = 1.,0.
    size = 2**14
    for i in range(0,2**bits,size):
        u,v = cell((np.arange(size)+i+.5)*dt-end,dt,phase)
        while u.size>1:
            u0,u1,v0,v1 = u[::2],u[1::2],v[::2],v[1::2]
            u,v = u1*u0-v1.conj()*v0,v1*u0+u1.conj()*v0
        a,b = u[0]*a-v[0].conj()*b,v[0]*a+u[0].conj()*b
    U = np.array([[a,-b.conjugate()],[b,a.conjugate()]])
    vi = endpoints(-end,phase)
    vf = endpoints(end,phase)
    return np.abs(np.sum((vi@U.T)*vf.conj(),axis=1))**2,abs(abs(a)**2+abs(b)**2-1)


if __name__=='__main__':
    print('Local spinor probability target',RATE*TAU)
    for t in (8,16):
        for ph in (0.,pi/3):
            coarse, nc = simulate(t,ph,19)
            fine, nf = simulate(t,ph,20)
            difference = np.max(abs(fine-coarse))
            if max(nc,nf)>2e-10 or difference>3.5e-7:
                raise ValueError('spinor refinement')
            if abs(fine[-1]-RATE*TAU)>(7e-5 if t==8 else 7e-6):
                raise ValueError('dressed endpoints')
            print('window, phase, probabilities, step change', t,ph,fine,difference)
