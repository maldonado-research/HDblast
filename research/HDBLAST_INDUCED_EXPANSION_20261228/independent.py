"""Finite differences adapted from HDBLAST_SURFACE_FIELD_20261228/uniform_coupled.py.

Uniform-radius solution for finite-angle emission, canonical wall and oscillator reaction.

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
import source
from source import e, inertia, lam, G0, si

cn = 2*G0*e**2/lam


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


def run(cells, spring, seed, Z=.05, mu=8., end=.42, degree=5, refine=1, high=True,
        modes=128, xi=1.e-4, coupling=1., threshold=.0055, output=None, squeeze=None):
    """Uniform grid with one angular partner. See uniform.md and uniform_coupled.md."""
    assert isinstance(cells,int) and cells>=80 and degree in (4,5) and end>0
    assert Z>0 and mu>=0
    assert isinstance(refine,int) and refine>=1
    assert modes>0 and isinstance(modes,int) and min(xi,coupling)>=0 and threshold>0
    n=np.arange(1.,modes+1)
    start=33+4*modes
    law=ZeroSlope()
    switch=.21
    dt_cap=.000025 if spring==0 and abs(seed)>=1.e-10 and (cells==160 or end>.363) else .00025
    ell = degree*(degree+2)
    eigen = np.array([lam,lam,ell,ell])[:,None]
    x = np.linspace(0,1,cells+1)

    def rhs(z, sample=False):
        s, y, chi, theta, totalQ, energy, R, conformal, tau, mr = z[:10]
        W, h = z[10:12], z[12:14]
        alpha, momentum, integrated = z[14:17]
        M, trace_check = z[17:21], z[21:25]
        received, returned, work, wallcharge, expansion = z[25:30]
        pump, repay, qwork = z[30:33]
        # Free canonical rotation. Q=sqrt(2n) q and P=sqrt(2/n) p.
        X,Y0=z[33:start].view(np.complex128).reshape(2,modes)
        wronskian=-np.imag(X.conj()*Y0)
        assert np.min(wronskian)>0
        co,sn=np.cos(n*conformal),np.sin(n*conformal)
        osc_q=co*X+sn*Y0
        osc_p=co*Y0-sn*X
        mean_square=abs(osc_q)**2/wronskian
        omega2 = mu**2+eigen[:,0]/R**2
        target_vel = M/(Z*R**3)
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
        applied = (1-4*(a1/V)**3)*load+spring*target
        # Derivative in the unit-vector direction projected on the tangent space.
        da = momentum/(cn*s**3)
        torque = applied@ortho
        dmom = (lam-ell)*cn*s*ca*sa+s**3*torque
        F = ca*applied-spring*W
        T = sa*applied-spring*h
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
        p[:,:-1] = z[start:].reshape(4,cells)
        Ys = (s/e)**1.5*z[10:14]
        v = (b+y)*((e/s)**1.5*p[:,0]-1.5*z[10:14]/s)
        v[:2] += F
        v[2:] += T
        J = v[:2]@F+v[2:]@T
        P = (F@F+T@T+v@v-(lam*(W@W)+ell*(h@h))/s**2)/2
        dy = (4*sigma+6*pressure-(s+m0/s**3+2*s*P)/b+s/A)/(1/b-1/A)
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
            trace = field[:,-1]
            rho = Z*(target_vel@target_vel+trace@(omega2*trace))
            over=max(trace@trace/threshold**2-1,0.)
            Fq=coupling**2*over**3
            Vq=R**2*Fq
            freq=np.sqrt(n*n+Vq)
            occupation=abs(freq*osc_q-1j*n*osc_p)**2/(4*freq*n*wronskian)
            E=(n*n*freq)@occupation
            delta_q=.5*(n@(mean_square-n/freq))
            rhoq=xi*E/R**4
            rho+=rhoq
            wall = 1.125+rho
            k = sqrt(wall**2-1-1/R**2+measured/R**4)
            C = a[-1]*R*(wall+k)
            c0 = 2*(s/e)**1.5*(v+1.5*y*z[10:14]/s)-(H[0]+2*y)*p[:,0]
            incoming = c0-primitive(pot*Y,dr)[:,-1]
            du = fac[-1]*(incoming+H[-1]*p[:,-1])/2
            qr = q[:,-1]
            S = (2*du-H[-1]*qr)/C
            update = 1.5*Y[:,-1]/R+(2*target_vel-S)/(R*(wall+k)*fac[-1])
            if np.max(abs(update-p[:,-1])/(1+abs(update))) < 2.e-12:
                break
            p[:,-1] = update
        else:
            raise ArithmeticError('Receiver boundary failed to converge')
        dR = C*R*k
        speed = H/2+(1-x)*y+x*dR
        assert np.min(H)>0 and np.min(speed)>0 and dr>0
        dp = np.empty_like(p[:,:-1])
        if high:
            dp[:,2:-2] = (3*p[:,:-5]-30*p[:,1:-4]-20*p[:,2:-3]+60*p[:,3:-2]
                          -15*p[:,4:-1]+2*p[:,5:])/(60*dr)
            dp[:,0] = (-137*p[:,0]+300*p[:,1]-300*p[:,2]+200*p[:,3]-75*p[:,4]+12*p[:,5])/(60*dr)
            dp[:,1] = (-12*p[:,0]-65*p[:,1]+120*p[:,2]-60*p[:,3]+20*p[:,4]-3*p[:,5])/(60*dr)
            dp[:,-2] = (p[:,-5]-8*p[:,-4]+8*p[:,-2]-p[:,-1])/(12*dr)
            dp[:,-1] = (-p[:,-5]+6*p[:,-4]-18*p[:,-3]+10*p[:,-2]+3*p[:,-1])/(12*dr)
        else:
            dp[:,1:-1] = (-2*p[:,:-3]-3*p[:,1:-2]+6*p[:,2:-1]-p[:,3:])/(6*dr)
            dp[:,0] = (-11*p[:,0]+18*p[:,1]-9*p[:,2]+2*p[:,3])/(6*dr)
            dp[:,-1] = (p[:,-1]-p[:,-3])/(2*dr)
        dp *= speed[:-1]
        dp += .5*(Hr[:-1]*p[:,:-1]-pot[:,:-1]*Y[:,:-1])
        vel = du/C+R*k*qr
        normal = -du/C+R*wall*qr
        flux = -vel@normal
        pressure_R = (vel@vel+normal@normal-angular[-1]/R**2)/2
        assert np.max(abs(vel-target_vel))<2.e-10
        wall_p = Z*(target_vel@target_vel-mu**2*(trace@trace)-angular[-1]/(3*R**2))
        pq=xi*(E-Vq*delta_q)/(3*R**4)
        wall_p+=pq
        reaction=1.5*xi*delta_q*coupling**2*over**2*trace/(R*threshold)**2
        exchange=2*(target_vel@reaction)
        dm = 4*R**3*((H[-1]*qr-du)@du)/a[-1]+2*R**3*(H[-1]/a[-1]*(qr@qr)+angular[-1]/R**2)*dR

        # Bilinear identity for the radial amplitudes of unequal angular degree.
        base, pert = field[:2],field[2:]
        overlap = primitive(a*r*(base*pert).sum(axis=0),dr)[-1]
        wall_term = -C*R**3*(base[:,-1]@normal[2:]-pert[:,-1]@normal[:2])
        dint = (lam-ell)*(overlap+cn*s*ca*sa)-wall_term
        out = np.empty_like(z)
        torque_q = W[1]*F[0]-W[0]*F[1]+h[1]*T[0]-h[0]*T[1]
        out[:6] = y,dy,pc,Q/inertia,s**3*torque_q,-s**3*J-3*s*s*y*pressure
        out[6:10] = dR,C/R,C,dm
        out[10:14] = v
        out[14:17] = da,dmom,dint
        out[17:21] = -C*R**3*(normal+Z*omega2*trace+reaction)
        out[21:25] = C*target_vel
        # Cross-check the endpoint using wall comoving derivatives of the actual field.
        ip,op = vel-normal,vel+normal
        out[25:28] = C*R**3*(ip@ip)/2,C*R**3*(op@op)/2,3*R**2*wall_p*dR
        out[28] = C*R**3*(trace[1::2]@normal[::2]-trace[::2]@normal[1::2])
        out[29] = C*(1/R**2-2*measured/R**4-3*wall*(rho+wall_p)-2*pressure_R)
        out[30:33]=C*R**3*max(exchange,0.),C*R**3*max(-exchange,0.),3*pq*R**2*dR
        kick=C/R*Vq*osc_q/n
        out[33:start].view(np.complex128).reshape(2,modes)[:]=sn*kick,-co*kick
        out[start:] = dp.ravel()
        if not sample:
            return out
        wr = primitive(r**3*(base*q[2:]-pert*q[:2]).sum(axis=0),dr)[-1]
        defect = wr+momentum-integrated
        radial = np.max(np.sqrt((pert*pert).sum(axis=0)))
        obs = [alpha, da, s, R, rho, defect, wr, momentum, measured-mr, U, pc, radial, a1/V]
        bulk = primitive(r**3*(field[::2]*q[1::2]-field[1::2]*q[::2]).sum(axis=0),dr)[-1]
        carried = trace[::2]@M[1::2]-trace[1::2]@M[::2]
        obs.extend([tau,conformal,wall_p,received,returned,work,received-returned-work-R**3*rho,
                    totalQ+bulk+carried,carried,k-expansion,k,carried-wallcharge,
                    np.max(abs(trace-trace_check)),*trace,*target_vel,flux,pressure_R,measured])
        obs.extend([Fq,E,delta_q,rhoq,pq,exchange,np.max(abs(wronskian-1)),pump,repay,qwork,
                    R**3*rhoq+qwork-pump+repay])
        if output is not None:
            output['spectrum']=occupation.copy()
        assert abs(dm+4*C*R**4*(wall*flux+k*pressure_R))<1.e-9
        return out, obs, min(.54*dr/np.max(speed),.1/(C*max(1/Z,sqrt(max(omega2)),freq[-1]/R)))

    z = np.zeros(start+4*cells)
    # z_n(0) = b_n/a_n. This seed enters the oscillator equations and stress together.
    b = np.zeros_like(n) if squeeze is None else squeeze
    assert b.shape==n.shape and np.max(abs(b))<1.
    d=np.sqrt(1-abs(b)**2)
    z[33:start].view(np.complex128).reshape(2,modes)[:]=(1+b)/d,-1j*(1-b)/d
    initial=(n**3@(abs(b)/d)**2)*xi
    z[0],z[5],z[6],z[9],z[14] = e,si*e**3,2.,8.,seed
    # Seed both cumulative input ledgers with the initial free energy.
    # These offsets only enter the energy defects, not the force or flux.
    z[29]=sqrt((1.125+initial/16)**2-1-1/4+8/16)
    z[25]=z[30]=initial/2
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
        pair=z[33:start].view(np.complex128).reshape(2,modes)
        norm=-np.imag(pair[0].conj()*pair[1])
        assert np.max(abs(norm-1.))<1.e-6
        if output is not None:
            output['max_norm_correction']=max(output.get('max_norm_correction',0.),np.max(abs(norm-1.)))
        pair/=np.sqrt(norm)
        u += dt
    return np.array(history)


# Direction labels specify a squeeze of the complete harmonic multiplet.
fields = ['k','rho','m','tau','E','u','acceleration_defect','mass_defect',
          'matter_defect','charge_defect','quantum_defect']
columns = [24,5,37,14,39,0,23,9,20,21,48]
sources = {'A':(0.,3.16e-9),'B':(200.,1.e-12)}


def endpoint(history, radius=3.75):
    assert np.isfinite(history).all()
    assert np.all(np.diff(history[:,4])>0) and history[0,4]<radius<history[-1,4]
    assert np.all(history[history[:,4]>radius-.01,38]==0)
    errors = np.max(np.abs(history[:,[9,20,21,23,26,48]]),axis=0)
    assert np.all(errors < [5.e-5,5.e-7,5.e-7,5.e-7,1.e-6,2.e-8]),errors
    # A fractional last step can be too short for well-conditioned global splines.
    j=np.searchsorted(history[:,4],radius)
    samples=history[j-6:j+6]
    assert len(samples)==12 and np.min(np.diff(samples[:,4]))>1.e-6
    return CubicSpline(samples[:,4],samples[:,columns])(radius)


def compare(src,case,cells,eps,simulator=None):
    n=np.arange(1.,129.)
    d={'re':n==10,'im':1j*(n==10),'band':n<=64}[case]
    pair=[]
    for sign in (1,-1):
        if simulator is None:
            h=run(cells,*sources[src],end=.363,squeeze=(sign*eps/n)*d)
        else:
            h=simulator(src,case,cells,eps,sign)
        pair.append(endpoint(h))
    out=np.array(pair)
    derivatives=(out[0]-out[1])/(2*eps)
    k,rho,m=out.mean(axis=0)[:3]
    dk,density,mass=derivatives[:3]
    residual=dk-((1.125+rho)*density+mass/(2*3.75**4))/k
    assert abs(residual)<3.e-10,residual
    return dict(source=src,case=case,cells=cells,epsilon=eps,mean_k=k,
                junction_error=residual,**dict(zip(fields,derivatives)))


def scenarios():
    for cells,eps in [(160,1.e-4),(320,1.e-4)]:
        for case in ('re','band','im'):
            for src in 'BA':
                yield src,case,cells,eps
    for case in ('re','band','im'):
        yield 'B',case,320,5.e-5
    yield 'B','band',640,1.e-4


def main():
    import csv
    assert sys.argv[1:] in ([],['--full'])
    with Path(__file__).with_name('independent.csv').open() as f:
        records=list(csv.DictReader(f))
    for cfg,expected in zip(scenarios(),records,strict=True):
        if '--full' not in sys.argv and cfg!=('B','re',160,1.e-4):
            continue
        print('Comparing',*cfg,flush=True)
        row=compare(*cfg)
        assert row.keys()==expected.keys()
        for key,value in row.items():
            if isinstance(value,str):
                assert value==expected[key]
            else:
                assert np.isclose(value,float(expected[key]),rtol=1.e-5,atol=1.e-10),(key,value,expected[key])
    print('Uniform-radius finite differences passed')


if __name__=='__main__':
    main()
