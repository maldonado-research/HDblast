"""Uniform-radius solution for finite-angle emission, all-pass memory and delayed heating.

The rescaled field has rows for the two copies of degree seven followed by
the two copies of degree five. This extends the previous uniform-radius
scheme and independently applies its energy and radial quadratures.
"""
from math import cos, sin, sqrt
from pathlib import Path
import sys
import numpy as np
from scipy.interpolate import CubicSpline

if not __debug__:
    raise SystemExit("Enable assertions")

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'HDBLAST_AUTONOMOUS_SOURCE_20261228'))
from alternate import primitive
from source import Material, e, inertia, lam, G0, si

cn = 2*G0*e**2/lam


def run(cells, spring, eta, seed, gamma=0., fraction=0., rate=0., end=.42, degree=5, refine=1, cap=None):
    """History columns as documented in uniform_delay.md. Rates use receiver proper time."""
    assert isinstance(cells,int) and cells>=80 and degree in (4,5) and end>0
    assert 0<=fraction<=1 and abs(eta)<=1 and min(gamma,rate)>=0
    assert isinstance(refine,int) and refine>=1
    law=Material()
    switch=.21
    assert cap is None or callable(cap) or cap>=0
    dt_cap=.000025 if spring==0 and abs(seed)>=1.e-10 else .00025
    a_mem=sqrt(2*gamma)
    ell = degree*(degree+2)
    eigen = np.array([lam,lam,ell,ell])[:,None]
    x = np.linspace(0,1,cells+1)

    def rhs(z, sample=False):
        s, y, chi, theta, totalQ, energy, R, radiation, tau, mr = z[:10]
        W, h = z[10:12], z[12:14]
        alpha, momentum, integrated = z[14:17]
        xlocal = z[17:21]
        delayed, received, returned, work, wallcharge, expansion = z[21:27]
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
        p[:,:-1] = z[27:].reshape(4,cells)
        Ys = (s/e)**1.5*z[10:14]
        v = (b+y)*((e/s)**1.5*p[:,0]-1.5*z[10:14]/s)
        v[:2] += F
        v[2:] += T
        J = v[:2]@F+v[2:]@T
        P = (F@F+T@T+v@v-(lam*(W@W)+ell*(h@h))/s**2)/2
        dy = (4*sigma+6*pressure-(s+m0/s**3+2*s*P)/b+s/A)/(1/b-1/A)
        rho = radiation/R**4
        # Pressureless stores per unit wall area. xlocal is X/R^(3/2) on one face.
        memory = 2*(xlocal@xlocal)
        wall = 1.125+rho+memory+delayed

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
            D = S-2*a_mem*xlocal
            update = 1.5*Y[:,-1]/R+eta*D/(R*(wall+k)*fac[-1])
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
        vel = du/C+R*k*qr
        normal = -du/C+R*wall*qr
        flux = -vel@normal
        pressure_R = (vel@vel+normal@normal-angular[-1]/R**2)/2
        assert np.max(abs(vel+normal-eta*D))<2.e-10
        supply = (1-eta*eta)*(D@D)/2
        release = rate*delayed
        if cap is None:
            limit = float('inf')
        else:
            coefficient = cap(R) if callable(cap) else cap*(1-(2/R)**4)**4
            assert np.isfinite(coefficient) and coefficient>=0
            limit = k*coefficient/R**3
        loss = min(release,limit)
        heat = (1-fraction)*supply+loss
        dm = 4*R**3*((H[-1]*qr-du)@du)/a[-1]+2*R**3*(H[-1]/a[-1]*(qr@qr)+angular[-1]/R**2)*dR

        # Bilinear identity for the radial amplitudes of unequal angular degree.
        base, pert = field[:2],field[2:]
        overlap = primitive(a*r*(base*pert).sum(axis=0),dr)[-1]
        wall_term = -C*R**3*(base[:,-1]@normal[2:]-pert[:,-1]@normal[:2])
        dint = (lam-ell)*(overlap+cn*s*ca*sa)-wall_term
        out = np.empty_like(z)
        torque_q = W[1]*F[0]-W[0]*F[1]+h[1]*T[0]-h[0]*T[1]
        out[:6] = y,dy,pc,Q/inertia,s**3*torque_q,-s**3*J-3*s*s*y*pressure
        out[6:10] = dR,C*R**4*heat,C,dm
        out[10:14] = v
        out[14:17] = da,dmom,dint
        out[17:21] = C*(a_mem*S/2-(gamma+1.5*k)*xlocal)
        out[21] = C*(fraction*supply-loss-3*k*delayed)
        # Cross-check the endpoint using wall comoving derivatives of the actual field.
        ip,op = vel-normal,vel+normal
        out[22:25] = C*R**3*(ip@ip)/2,C*R**3*(op@op)/2,R*R*rho*dR
        out[25] = C*R**3*(field[1::2,-1]@normal[::2]-field[::2,-1]@normal[1::2])
        out[26] = C*(1/R**2-2*measured/R**4-wall*(4*rho+3*(memory+delayed))-2*pressure_R)
        out[27:] = dp.ravel()
        if not sample:
            return out
        wr = primitive(r**3*(base*q[2:]-pert*q[:2]).sum(axis=0),dr)[-1]
        defect = wr+momentum-integrated
        radial = np.max(np.sqrt((pert*pert).sum(axis=0)))
        obs = [alpha, da, s, R, rho, defect, wr, momentum, measured-mr, U, pc, radial, a1/V]
        bulk = primitive(r**3*(field[::2]*q[1::2]-field[1::2]*q[::2]).sum(axis=0),dr)[-1]
        obs.extend([tau,memory*R**3,delayed*R**3,received,returned,work,
                    received-returned-work-R**3*(rho+memory+delayed),
                    totalQ+bulk+wallcharge,wallcharge,k-expansion,k,loss*R**3,float(release>=limit)])
        assert abs(dm+4*C*R**4*(wall*flux+k*pressure_R))<1.e-9
        return out, obs, min(.54*dr/np.max(speed),.1/(C*max(gamma,rate,1)))

    z = np.zeros(27+4*cells)
    z[0],z[5],z[6],z[9],z[14] = e,si*e**3,2.,8.,seed
    z[26]=sqrt(1.125**2-1-1/4+8/16)
    history = []
    u = 0.
    while True:
        k1, obs, dtmax = rhs(z, sample=True)
        history.append([u,*obs])
        if u>=end:
            break
        # Reduce the step before the nonlinear transfer begins in the large-seed run.
        dt = min(end-u, min(dtmax,.00025 if u<switch else dt_cap)/refine)
        if u<switch:
            dt = min(dt,switch-u)
        k2 = rhs(z+dt/2*k1)
        k3 = rhs(z+dt/2*k2)
        k4 = rhs(z+dt*k3)
        z += dt*(k1+2*k2+2*k3+k4)/6
        u += dt
    return np.array(history)



def ratios(history):
    R,rho = history[:,4:6].T
    assert R[0]<3<4<R[-1] and np.min(np.diff(R))>0
    values = CubicSpline(R,rho,extrapolate=False)(np.linspace(3.,4.,5))
    assert min(values)>0
    return values/values[0]


def check(n, gamma=0., fraction=0., rate=0., cap=None):
    results=[]
    for spring,eta,seed in [(0,.00175,3.16e-9),(200,.05,1.e-12)]:
        h=run(n,spring,eta,seed,gamma,fraction,rate,cap=cap)
        q=ratios(h)
        errors=np.max(abs(h[:,[6,9,20,21,23]]),axis=0)
        print('cells, spring, gamma, fraction, rate, cap',n,spring,gamma,fraction,rate,cap)
        ix=np.flatnonzero(np.diff(h[:,26])!=0)
        print('cap active and transition brackets (receiver radius)',h[-1,26],[(float(h[j,4]),float(h[j+1,4])) for j in ix])
        radii=np.linspace(3,4,5)
        print('k at five radii',*CubicSpline(h[:,4],h[:,24],extrapolate=False)(radii))
        print('rho at five radii',*CubicSpline(h[:,4],h[:,5],extrapolate=False)(radii))
        print('minimum cap headroom in 3 to 4',min(rate*h[j,16]-h[j,25] for j in np.where((h[:,4]>=3)&(h[:,4]<=4))[0]))
        print('bilinear, mass, energy, charge, expansion defects',*errors)
        print('endpoint memory, reserve, received, returned, work',*h[-1,15:20])
        print('ratios at 3 through 4',*q,flush=True)
        assert np.isfinite(h).all() and min(h[:,10])>0 and min(h[:,11])>0
        assert np.min(h[:,[5,15,16]])>=-1.e-12
        assert np.all(errors<[2.e-6,1.e-4,1.e-7,2.e-6,1.e-5])
        results.append(q)
    d=100*(results[0]/results[1]-1)
    print('A relative to B in percent',*d,flush=True)
    if gamma==fraction==0:
        assert max(abs(d[[2,4]]))<.001 and .1055<d[3]<.107
    return d


if __name__=='__main__':
    check(160)
