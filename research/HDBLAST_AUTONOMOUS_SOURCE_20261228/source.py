"""Two moving shells and an autonomous coherent source. See compare.py for the forward tests."""
from math import cos, sin, pi, exp, sqrt, hypot
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline

if not __debug__:
    raise SystemExit('Enable assertions')

e = 1.8
Ae = hypot(1, e)
g = 3*Ae/e-e/Ae
si = (Ae-sqrt(Ae**2-8/e**2))/(2*e)
lam = 63
G0 = 3.e-6
inertia = .001
omega = 60.


def cross(x, y):
    return x[0]*y[1]-x[1]*y[0]


def rot(t, v):
    c, s = cos(t), sin(t)
    return np.array([c*v[0]-s*v[1], s*v[0]+c*v[1]])


def target(t):
    t0 = min(t, .1)
    age = t-t0/2-sin(10*pi*t0)/(20*pi)
    sigma = g/(8+(g/si-8)*exp(g*age))
    j0 = sigma*(g-8*sigma)
    return sigma, j0, j0*sin(5*pi*t0)**2


def integrate(y, dx):
    """Local cubic quadrature including the two end intervals."""
    f = np.empty_like(y)
    f[..., 0] = 0
    f[..., 1] = 9*y[..., 0]+19*y[..., 1]-5*y[..., 2]+y[..., 3]
    f[..., 2:-1] = 13*(y[..., 1:-2]+y[..., 2:-1])-(y[..., :-3]+y[..., 3:])
    f[..., -1] = 9*y[..., -1]+19*y[..., -2]-5*y[..., -3]+y[..., -4]
    return np.cumsum(f, axis=-1)*(dx/24)


class Material:
    """Freeze the three functions of clock value, without any lab-time input."""
    def __init__(self):
        table = np.loadtxt(Path(__file__).with_name('material.csv'), delimiter=',',skiprows=1)
        assert table.shape==(523,6)
        # Smooth interpolant across the ramp. No time samples used in the forward law.
        knots = table[:,0]
        assert np.all(np.diff(knots)>0)
        data = table[:,1:]
        self.fit = CubicSpline(knots, data)
        self.deriv = self.fit.derivative()
        self.end = knots[-1]
        # Cubic Bernstein control values bound each interval, including extrema.
        slopes = self.deriv(knots)[:,0]
        assert min(data[:-1,0]+np.diff(knots)*slopes[:-1]/3)>2.8e-5
        assert min(data[1:,0]-np.diff(knots)*slopes[1:]/3)>2.8e-5
        assert min(data[:,0])>2.8e-5

    def force(self, chi, theta, W, spring):
        assert 0 <= chi <= self.end and spring>=0
        row = self.fit(chi)
        diff = self.deriv(chi)
        V, D, B = row[0], row[1:3], row[3:5]
        assert V > 0
        d = rot(-theta,W)-D
        w = (B@d)/V
        f = 1-w+w**4
        df = 4*w**3-1
        potential = V*f+.5*spring*(d@d)
        F = -rot(theta,df*B+spring*d)
        Uchi = (f-w*df)*diff[0]+df*(diff[3:5]@d-B@diff[1:3])-spring*(d@diff[1:3])
        return potential, F, Uchi, w


record = np.dtype([(key,float) for key in
    'time chi pc theta Q s speed sigma V J P R rho tau wallk m0 mR Es Ms Mr K ledger charge w heat expansion'.split()]
    + [(key,float,(2,)) for key in ['W','F','D','B']])


def rhs(t, z, x, law, spring, eta, report=False):
    # The forward problem reads only the state and fixed material constants.
    s, speed, chi, pc, theta, Q, R, rho, tau, mass, influx, work, ke, mes, es, stored = z[:16]
    W = z[16:18]
    q = z[18:].reshape(2,-1)
    dx = 1/(len(x)-1)
    gap = 1/s-1/R
    r = 1/(1/s-gap*x)
    jac = gap*r**2
    assert gap>0 and np.all(q[:,-1]==0)
    if eta:
        q = q.copy()
        q[:,-1] = 4*q[:,-2]-6*q[:,-3]+4*q[:,-4]-q[:,-5]
    psi = W[:,None]+integrate(q*jac,dx)
    qq = (q*q).sum(axis=0)
    norm = (psi*psi).sum(axis=0)
    A = sqrt(1+s*s+speed*speed)
    G = G0*(e/s)**2
    if law is None:
        # Design only. Solve at prescribed current and static radius.
        sigma, J0, J = target(t)
        b = A-2*s*sigma
        L = b*q[:,0]
        u = np.array([cos(omega*t),sin(omega*t)])
        v = u*((L@u+hypot(L@u,2*sqrt(J)))/2)
        F = v-L
        P = J+.5*(L@L-lam*norm[0]/s**2)
        V = s/(6*b)*(J0-P)-2*G/3
        pc = sqrt(2*(sigma-V-G)-Q*Q/inertia)
        dspeed = dpc = w = 0.
    else:
        V,F,Uchi,w = law.force(chi,theta,W,spring)
        sigma = .5*(pc*pc+Q*Q/inertia)+V+G
        b = A-2*s*sigma
        L = (b+speed)*q[:,0]
        v = F+L
        J = F@v
        P = .5*(F@F+v@v-lam*norm[0]/s**2)
        pressure = sigma-2*V-4*G/3
        dspeed = A*((3*b*pressure/s-P)/sigma-2*sigma)-s
        dpc = -3*speed*pc/s-Uchi
    assert b>abs(speed) and pc>0
    pressure = sigma-2*V-4*G/3
    dQ = -3*speed*Q/s-cross(W,F)
    m0 = s**2*(1+s*s+speed*speed-b*b)
    f = np.exp(integrate(2*r*qq*jac,dx))
    a = f/(b+speed)
    m = (m0+integrate(2*r*f*((r*r+r**4)*qq+lam*norm)*jac,dx))/f
    H = a*(1+r*r-m/r**2)
    Hr = a*(2*r+2*m/r**3-2*lam*norm/r)
    assert np.all(H>0)
    term = (1.5*r*H*q-a*lam*psi)/np.sqrt(r)
    du = .5*(H*q+(s**1.5*(2*v-L)[:,None]+integrate(term*jac,dx))/r**1.5)
    wall = 1.125+rho
    k = sqrt(wall*wall-1-1/R**2+m[-1]/R**4)
    C = a[-1]*R*(wall+k)
    dR = C*R*k
    S = (2*du[:,-1]-H[-1]*q[:,-1])/C
    q[:,-1] = eta*S/(R*(wall+k))
    jw = (1-eta**2)*(S@S)/4
    pw = (1+eta**2)*(S@S)/4-.5*lam*norm[-1]/R**2
    if report:
        bulk = integrate(r**3*cross(psi,q)*jac,dx)[-1]
        return (t,chi,pc,theta,Q,s,speed,sigma,V,J,P,R,rho,tau,k,m0,m[-1],
                sigma*s**3-es,m0-mes,m[-1]-mass,k-ke,R**3*rho-influx+work,
                Q*s**3+bulk+stored,w,influx,work,W.copy(),F,rot(-theta,W),rot(-theta,F))
    qx = np.zeros_like(q)
    qx[:,0] = (-3*q[:,0]+4*q[:,1]-q[:,2])/(2*dx)
    qx[:,1:-2] = (-2*q[:,:-3]-3*q[:,1:-2]+6*q[:,2:-1]-q[:,3:])/(6*dx)
    qx[:,-2] = (q[:,-1]-q[:,-3])/(2*dx)
    advection = (H/(2*r*r)+(1-x)*speed/s**2+x*dR/R**2)/gap
    assert min(advection)>0
    dq = advection*qx+.5*((Hr+3*H/r)*q-3*du/r-a*lam*psi/r**2)
    dq[:,-1] = 0.
    ans = np.empty_like(z)
    ans[:6] = speed, dspeed, pc, dpc, Q/inertia, dQ
    ans[6:9] = dR, 2*C*jw-4*rho*C*k, C
    ans[9:12] = -4*C*R**4*(wall*jw+k*pw), 2*C*R**3*jw, rho*R**2*dR
    ans[12] = C*(1/R**2-2*m[-1]/R**4-4*wall*rho-2*pw)
    ans[13] = -4*s**3*(b*J+speed*P)
    ans[14] = -s**3*J-3*s**2*speed*pressure
    ans[15] = C*R**3*cross(psi[:,-1],(1-eta)*S/2)
    ans[16:18] = v
    ans[18:] = dq.ravel()
    return ans


def solve(cells, count, law=None, spring=0., eta=0., stop=.52, velocity=0.):
    x = np.linspace(0,1,cells+1)
    z = np.zeros(18+2*len(x))
    b = Ae-2*e*si
    V0 = e/(6*b)*si*(g-8*si)-2*G0/3
    initial = (hypot(Ae,velocity)-hypot(b,velocity))/(2*e)
    z[:4] = e,velocity,0,sqrt(2*(initial-V0-G0))
    z[6],z[9],z[12],z[13],z[14] = 2.,8.,sqrt(1.125**2-1+.25),8.,initial*e**3
    args = x,law,spring,eta
    dt = stop/count
    out = np.empty(count+1,dtype=record)
    assert abs(eta)<=1 and (law is not None or velocity==0)
    for i in range(count+1):
        t = i*dt
        out[i] = rhs(t,z,*args,report=True)
        if i==count:
            break
        k1 = rhs(t,z,*args)
        k2 = rhs(t+dt/2,z+dt*k1/2,*args)
        k3 = rhs(t+dt/2,z+dt*k2/2,*args)
        k4 = rhs(t+dt,z+dt*k3,*args)
        z += dt*(k1+2*k2+2*k3+k4)/6
    return out
