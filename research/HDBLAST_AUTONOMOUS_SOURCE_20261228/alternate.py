"""Independent radial scheme, evolving surface energy instead of clock momentum."""
from math import sqrt, sin, cos
from pathlib import Path
import sys
import numpy as np
from scipy.interpolate import CubicSpline

sys.path.insert(0,str(Path(__file__).resolve().parent))
from source import Material, e, inertia, lam, G0, si


def primitive(f, dr):
    """Composite trapezoid with the first Euler-Maclaurin correction."""
    out = np.empty_like(f)
    out[..., 0] = 0
    out[..., 1:] = np.cumsum(f[..., 1:]+f[..., :-1], axis=-1)*(dr/2)
    origin = -3*f[..., 0]+4*f[..., 1]-f[..., 2]
    out[..., 1:-1] -= (dr/24)*(f[..., 2:]-f[..., :-2]-origin[..., None])
    out[..., -1] -= (dr/24)*(3*f[..., -1]-4*f[..., -2]+f[..., -3]-origin)
    return out


def evolve(law, cells, spring, eta, end=.52):
    x = np.linspace(0,1,cells+1)
    def rhs(z):
        s, y, chi, theta, totalQ, energy, R, radiation, tau, mr = z[:10]
        W = z[10:12]
        sigma = energy/s**3
        assert 0<=chi<=law.end
        row = law.fit(chi)
        V, B = row[0],row[3:5]
        matrix = np.array([[cos(theta),-sin(theta)],[sin(theta),cos(theta)]])
        delta = W-matrix@row[1:3]
        load = matrix@B
        a1 = load@delta
        U = V-a1+a1**4/V**3+spring*(delta@delta)/2
        F = (1-4*(a1/V)**3)*load-spring*delta
        G = G0*(e/s)**2
        Q = totalQ/s**3
        pc = sqrt(2*(sigma-U-G)-Q**2/inertia)
        pressure = sigma-2*U-4*G/3
        A = sqrt(1+s*s+y*y)
        b = A-2*s*sigma
        m0 = s*s*(A*A-b*b)
        dr = (R-s)/cells
        r = s+(R-s)*x
        p = np.empty((2,cells+1))
        p[:,:-1] = z[12:].reshape(2,cells)
        Ys = (s/e)**1.5*W
        v = F+(b+y)*((e/s)**1.5*p[:,0]-1.5*W/s)
        J = v@F
        P = (F@F+v@v-lam*(W@W)/s**2)/2
        # Temporal junction with separate exterior and interior normal accelerations.
        dy = (4*sigma+6*pressure-(s+m0/s**3+2*s*P)/b+s/A)/(1/b-1/A)
        rho = radiation/R**4
        wall = 1.125+rho
        # Integrate the radial equations and solve the end condition together.
        p[:,-1] = p[:,-2]
        for it in range(12):
            Y = Ys[:,None]+primitive(p,dr)
            fac = (e/r)**1.5
            field = fac*Y
            q = fac*(p-1.5*Y/r)
            norm = (field*field).sum(axis=0)
            a = np.exp(primitive(2*r*(q*q).sum(axis=0),dr))/(b+y)
            corr = primitive((a-1/(b+y))*(2*r+4*r**3)-2*lam*a*r*norm,dr)
            H = (1+r**2-m0/r**2)/(b+y)+corr/r**2
            Hr = a*(2/r+4*r-2*lam*norm/r)-2*H/r
            pot = 1.5*Hr/r+(.75*H+a*lam)/r**2
            measured = R**2*(1+R**2-H[-1]/a[-1])
            k = sqrt(wall**2-1-1/R**2+measured/R**4)
            C = a[-1]*R*(wall+k)
            c0 = 2*(s/e)**1.5*(v+1.5*y*W/s)-(H[0]+2*y)*p[:,0]
            incoming = c0-primitive(pot*Y,dr)[:,-1]
            du = fac[-1]*(incoming+H[-1]*p[:,-1])/2
            qr = q[:,-1]
            S = (2*du-H[-1]*qr)/C
            update = 1.5*Y[:,-1]/R+eta*S/(R*(wall+k)*fac[-1])
            if max(abs(update-p[:,-1])) < 2.e-12:
                break
            p[:,-1] = update
        else:
            raise ArithmeticError('Receiver boundary failed to converge')
        dR = C*R*k
        speed = H/2+(1-x)*y+x*dR
        assert min(H)>0 and min(speed)>0 and dr>0
        dp = np.empty_like(p[:,:-1])
        dp[:,1:-1] = (-2*p[:,:-3]-3*p[:,1:-2]+6*p[:,2:-1]-p[:,3:])/(6*dr)
        dp[:,0] = (-11*p[:,0]+18*p[:,1]-9*p[:,2]+2*p[:,3])/(6*dr)
        dp[:,-1] = (p[:,-1]-p[:,-3])/(2*dr)
        dp *= speed[:-1]
        dp += .5*(Hr[:-1]*p[:,:-1]-pot[:-1]*Y[:,:-1])
        flux = -(du/C+R*k*qr)@(-du/C+R*wall*qr)
        dm = 4*R**3*((H[-1]*qr-du)@du)/a[-1]+2*R**3*(H[-1]/a[-1]*(qr@qr)+lam*norm[-1]/R**2)*dR
        out = np.empty_like(z)
        out[:6] = y, dy, pc, Q/inertia, s**3*(W[1]*F[0]-W[0]*F[1]), -s**3*J-3*s*s*y*pressure
        out[6:10] = dR,2*C*R**4*flux,C,dm
        out[10:12] = v
        out[12:] = dp.ravel()
        return out, (s,J,R,tau,rho,measured-mr,U,pc,Q), .54*dr/max(speed)

    z = np.zeros(12+2*cells)
    z[0],z[5],z[6],z[9] = e,si*e**3,2.,8.
    history = []
    u = 0.
    while True:
        k1, obs, dtmax = rhs(z)
        history.append([u,*obs])
        if u>=end:
            break
        dt = min(dtmax,end-u,.00025)
        k2 = rhs(z+dt/2*k1)[0]
        k3 = rhs(z+dt/2*k2)[0]
        k4 = rhs(z+dt*k3)[0]
        z += dt*(k1+2*k2+2*k3+k4)/6
        u += dt
    return np.array(history).T


def verify(law, cells, spring, eta):
    t,s,J,R,tau,rho,err,U,pc,Q = evolve(law,cells,spring,eta)
    assert R[0]<4.5<R[-1] and min(np.diff(R))>0
    density = float(CubicSpline(R,rho)(4.5))
    print('second grid',cells,spring,eta,len(t),'s, J, R, density at 4.5, min U, max mass error',
          s[-1],J[-1],R[-1],density,min(U),max(abs(err)),flush=True)
    assert min(U)>2.e-5 and max(abs(err))<.001 and min(pc)>.46
    if eta==.05:
        assert (s[-1]-e)*(1 if spring==0 else -1)>2.e-5
    return s[-1],J[-1],R[-1],density


if __name__=='__main__':
    law = Material()
    for spring in (0,200):
        for cells in (160,320):
            for eta in (0.,.05):
                verify(law,cells,spring,eta)
