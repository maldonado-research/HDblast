"""Finite angular motion with both multiplets kept in the metric and shell stress.

The rescaled field has rows for the two copies of degree seven followed by
the two copies of degree five. This extends the previous uniform-radius
scheme and independently applies its energy and radial quadratures.
"""
from math import cos, sin, sqrt
from pathlib import Path
import sys
import numpy as np
from scipy.interpolate import CubicSpline

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'HDBLAST_AUTONOMOUS_SOURCE_20261228'))
from alternate import primitive
from source import Material, e, inertia, lam, G0, si

cn = 2*G0*e**2/lam


def evolve(law, cells, spring, eta, seed, end=.52, cap=.00025, degree=5, switch=.35):
    ell = degree*(degree+2)
    eigen = np.array([lam,lam,ell,ell])[:,None]
    x = np.linspace(0,1,cells+1)

    def rhs(z, sample=False):
        s, y, chi, theta, totalQ, energy, R, radiation, tau, mr = z[:10]
        W, h = z[10:12], z[12:14]
        alpha, momentum, integrated = z[14:17]
        ca, sa = cos(alpha),sin(alpha)
        sigma = energy/s**3
        assert 0 <= chi <= law.end
        row = law.fit(chi)
        V, B = row[0],row[3:5]
        matrix = np.array([[cos(theta),-sin(theta)],[sin(theta),cos(theta)]])
        target = matrix@row[1:3]
        delta = ca*W+sa*h-target
        ortho = ca*h-sa*W
        load = matrix@B
        a1 = load@delta
        U = V-a1+a1**4/V**3+spring*(delta@delta+ortho@ortho)/2
        coupling = (1-4*(a1/V)**3)*load+spring*target
        # Derivative in the unit-vector direction projected on the tangent space.
        da = momentum/(cn*s**3)
        torque = coupling@ortho
        dmom = (lam-ell)*cn*s*ca*sa+s**3*torque
        F = ca*coupling-spring*W
        T = sa*coupling-spring*h
        G = cn*(lam*ca**2+ell*sa**2)/(2*s**2)
        Q = totalQ/s**3
        pc = sqrt(2*(sigma-U-G)-Q**2/inertia-cn*da**2)
        pressure = sigma-2*U-4*G/3
        A = sqrt(1+s*s+y*y)
        b = A-2*s*sigma
        m0 = s*s*(A*A-b*b)
        dr = (R-s)/cells
        r = s+(R-s)*x
        p = np.empty((4,cells+1))
        p[:,:-1] = z[17:].reshape(4,cells)
        Ys = (s/e)**1.5*z[10:14]
        v = (b+y)*((e/s)**1.5*p[:,0]-1.5*z[10:14]/s)
        v[:2] += F
        v[2:] += T
        J = v[:2]@F+v[2:]@T
        P = (F@F+T@T+v@v-(lam*(W@W)+ell*(h@h))/s**2)/2
        dy = (4*sigma+6*pressure-(s+m0/s**3+2*s*P)/b+s/A)/(1/b-1/A)
        rho = radiation/R**4
        wall = 1.125+rho

        # Integrate the radial constraints while iterating the wall condition.
        p[:,-1] = p[:,-2]
        fac = (e/r)**1.5
        for _ in range(12):
            Y = Ys[:,None]+primitive(p,dr)
            field = fac*Y
            q = fac*(p-1.5*Y/r)
            angular = (eigen*field**2).sum(axis=0)
            a = np.exp(primitive(2*r*(q**2).sum(axis=0),dr))/(b+y)
            corr = primitive((a-1/(b+y))*(2*r+4*r**3)-2*a*r*angular,dr)
            H = (1+r**2-m0/r**2)/(b+y)+corr/r**2
            Hr = a*(2/r+4*r-2*angular/r)-2*H/r
            pot = 1.5*Hr/r+(.75*H+a*eigen)/r**2
            measured = R**2*(1+R**2-H[-1]/a[-1])
            k = sqrt(wall**2-1-1/R**2+measured/R**4)
            C = a[-1]*R*(wall+k)
            c0 = 2*(s/e)**1.5*(v+1.5*y*z[10:14]/s)-(H[0]+2*y)*p[:,0]
            incoming = c0-primitive(pot*Y,dr)[:,-1]
            du = fac[-1]*(incoming+H[-1]*p[:,-1])/2
            qr = q[:,-1]
            S = (2*du-H[-1]*qr)/C
            update = 1.5*Y[:,-1]/R+eta*S/(R*(wall+k)*fac[-1])
            if np.max(abs(update-p[:,-1])/(1+abs(update))) < 2.e-12:
                break
            p[:,-1] = update
        else:
            raise ArithmeticError('Receiver boundary failed to converge')
        dR = C*R*k
        speed = H/2+(1-x)*y+x*dR
        assert np.min(H)>0 and np.min(speed)>0 and dr>0
        dp = np.empty_like(p[:,:-1])
        dp[:,1:-1] = (-2*p[:,:-3]-3*p[:,1:-2]+6*p[:,2:-1]-p[:,3:])/(6*dr)
        dp[:,0] = (-11*p[:,0]+18*p[:,1]-9*p[:,2]+2*p[:,3])/(6*dr)
        dp[:,-1] = (p[:,-1]-p[:,-3])/(2*dr)
        dp *= speed[:-1]
        dp += .5*(Hr[:-1]*p[:,:-1]-pot[:,:-1]*Y[:,:-1])
        flux = -(du/C+R*k*qr)@(-du/C+R*wall*qr)
        dm = 4*R**3*((H[-1]*qr-du)@du)/a[-1]+2*R**3*(H[-1]/a[-1]*(qr@qr)+angular[-1]/R**2)*dR

        # Bilinear identity for the radial amplitudes of unequal angular degree.
        base, pert = field[:2],field[2:]
        overlap = primitive(a*r*(base*pert).sum(axis=0),dr)[-1]
        wall_term = (1-eta)*C*R**3/2*(base[:,-1]@S[2:]-pert[:,-1]@S[:2])
        dint = (lam-ell)*(overlap+cn*s*ca*sa)-wall_term
        out = np.empty_like(z)
        torque_q = W[1]*F[0]-W[0]*F[1]+h[1]*T[0]-h[0]*T[1]
        out[:6] = y,dy,pc,Q/inertia,s**3*torque_q,-s**3*J-3*s*s*y*pressure
        out[6:10] = dR,2*C*R**4*flux,C,dm
        out[10:14] = v
        out[14:17] = da,dmom,dint
        out[17:] = dp.ravel()
        if not sample:
            return out
        wr = primitive(r**3*(base*q[2:]-pert*q[:2]).sum(axis=0),dr)[-1]
        defect = wr+momentum-integrated
        radial = np.max(np.sqrt((pert*pert).sum(axis=0)))
        obs = [alpha, da, s, R, rho, defect, wr, momentum, measured-mr, U, pc, radial, a1/V]
        return out, obs, .54*dr/np.max(speed)

    z = np.zeros(17+4*cells)
    z[0],z[5],z[6],z[9],z[14] = e,si*e**3,2.,8.,seed
    history = []
    u = 0.
    while True:
        k1, obs, dtmax = rhs(z, sample=True)
        history.append([u,*obs])
        if u>=end:
            break
        # Reduce the step before the nonlinear transfer begins in the large-seed run.
        dt = min(dtmax,end-u,.00025 if u<switch else cap)
        if u<switch:
            dt = min(dt,switch-u)
        k2 = rhs(z+dt/2*k1)
        k3 = rhs(z+dt/2*k2)
        k4 = rhs(z+dt*k3)
        z += dt*(k1+2*k2+2*k3+k4)/6
        u += dt
    return np.array(history).T


def verify(law, cells, spring, eta, seed, degree=5):
    assert seed in (1.e-12,1.e-8)
    end = .50 if seed==1.e-8 else .52
    cap = .000025 if spring==0 and seed==1.e-8 else .00025
    hist = evolve(law,cells,spring,eta,seed,end=end,cap=cap,degree=degree)
    t,alpha,da,s,R,rho,defect,wr,mom,mass,U,pc,radial,load = hist
    assert R[0]<4.5<R[-1] and np.min(np.diff(R))>0
    density = float(CubicSpline(R,rho)(4.5))
    print('degree',degree,'cells',cells,'spring',spring,'eta',eta,'seed',seed,'end',end,'steps',len(t)-1)
    print('min U, min pc, peak |x|, max mass error, bilinear defect, bulk term, surface term',
          min(U),min(pc),*[np.max(abs(v)).item() for v in (load,mass,defect,wr,mom)])
    print('alpha(end), alpha_dot(end), peak |alpha|, s(end), rho(4.5), R(end)',
          alpha[-1],da[-1],max(abs(alpha)),s[-1],density,R[-1],flush=True)
    assert max(abs(mass))<.001 and min(pc)>0 and min(U)>0
    assert max(abs(defect)) < .01*max(max(abs(wr)),max(abs(mom)))
    if spring==0:
        assert max(abs(alpha))>.1
    else:
        assert max(abs(alpha))<1.1*seed
    return alpha[-1],s[-1],density


if __name__=='__main__':
    law = Material()
    for cells in (160,320):
        for spring in (0,200):
            for seed in (1.e-12,1.e-8):
                for eta in (0.,.05):
                    verify(law,cells,spring,eta,seed)
