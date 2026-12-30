"""Self-gravitating launcher, adapted from HDBLAST_PAIR_20261229/wall.py."""
from pathlib import Path
import sys
import numpy as np
import jax
jax.config.update("jax_enable_x64", True)
import jax.numpy as j
from jax import lax

base = Path(__file__).resolve().parent
sys.path.insert(0, str(base.parent / 'HDBLAST_SURFACE_FIELD_20261228'))
from surface import ZeroSlope, Ae, e, g, si, inertia, G0, cn

if not __debug__:
    raise SystemExit('Keep assertions enabled')

fields = ('R','k','rho','m','rhoq','tau','kdef','mdef','workdef','X','time','H','A',
          'Wtrace','Wr','inward','outward','pdv','properdef','hdef','mean','Y2','E','s','p','v','D','loaddef','j','normalstress','pressure','weight','flux','work','chi','inc2','ret2','Ltrace','torque')
xi = 1.e-4
Z = .05
cut = .0055
mu = 8.
L = j.array([63., 35.])
data = ZeroSlope()
knots = j.asarray(data.fit.x)
coeff = j.asarray(data.fit.c)


def material(chi, theta, a, spring):
    i = j.clip(j.searchsorted(knots,chi,side='right')-1,0,len(knots)-2)
    t = chi-knots[i]
    c3,c2,c1,c0 = coeff[:,i,:]
    row = ((c3*t+c2)*t+c1)*t+c0
    deriv = (3*c3*t+2*c2)*t+c1
    v,d,b = row[0],row[1:3],row[3:5]
    sn,cs = j.sin(theta),j.cos(theta)
    rot = j.array([[cs,-sn],[sn,cs]])
    diff = rot.T@a-d
    w = (b@diff)/v
    f,df = 1-w+w**4, 4*w**3-1
    u = v*f+.5*spring*(diff@diff)
    force = -rot@(df*b+spring*diff)
    slope = ((f-w*df)*deriv[0]+df*(deriv[3:5]@diff-b@deriv[1:3])
             -spring*(diff@deriv[1:3]))
    return u,force,slope


def initial(cells, seed):
    E0=0.
    V0 = e/(6*(Ae-2*e*si))*si*(g-8*si)-2*G0/3
    U0 = G0*(1-28*j.sin(seed)**2/63)
    k0 = j.sqrt((1.125+xi*E0/16)**2-1-.25+8/16)
    front = j.array([e,0.,0.,j.sqrt(2*(si-V0-U0)),0.,0.,seed,0.,
                     2.,0.,8.,k0,xi*E0/2])
    return j.concatenate([front,j.zeros(12),j.zeros(11),j.zeros(4*(cells+1))])


def build(cells=320):
    assert cells in (160,320,640)
    x = j.linspace(0.,1.,cells+1)
    dx = 1/cells
    ell = L[:,None,None]

    def integ(a):
        lo = 9*a[...,:1]+19*a[...,1:2]-5*a[...,2:3]+a[...,3:4]
        core = 13*(a[...,1:-2]+a[...,2:-1])-a[...,:-3]-a[...,3:]
        hi = 9*a[...,-1:]+19*a[...,-2:-1]-5*a[...,-3:-2]+a[...,-4:-3]
        return j.cumsum(j.concatenate([lo*0,lo,core,hi],axis=-1),axis=-1)*(dx/24)

    def rhs(z,spring,threshold,offset,table,step,params):
        s,y,chi,pc,theta,Q,alpha,w,R,tau,mb,kint,store = z[:13]
        W,vwall,trace = z[13:25].reshape(3,2,2)
        time,wt,wr,win,wout,pdv = z[25:31]
        clock, Pbar, loaded, flux, work = z[31:36]
        q = z[36:].reshape(2,2,-1)
        # Cubic interpolation of moments on the preceding quantum trajectory.
        t0 = j.minimum(time/step,table.shape[0]-1.)
        u0 = j.clip(j.floor(t0).astype(j.int32)-1,0,table.shape[0]-4)
        t0 = t0-u0
        coeffs = j.array([-(t0-1)*(t0-2)*(t0-3),3*t0*(t0-2)*(t0-3),
                           -3*t0*(t0-1)*(t0-3),t0*(t0-1)*(t0-2)])/6
        pump,Y2,E = coeffs @ lax.dynamic_slice_in_dim(table,u0,4)
        u = j.array([j.cos(alpha),j.sin(alpha)])
        t = j.array([-u[1],u[0]])
        proj,perp = u@W,t@W
        V,F,slope = material(chi,theta,proj,spring)
        V = V+.5*spring*(perp@perp)
        elastic = F+spring*proj
        force = u[:,None]*elastic-spring*W
        G = cn*(L@(u*u))/(2*s*s)
        sigma = .5*(pc**2+Q**2/inertia+cn*w*w)+V+G
        p = sigma-2*V-4*G/3
        A = j.sqrt(1+s*s+y*y)
        b = A-2*s*sigma
        inner = (b+y)*q[:,:,0]
        v = force+inner
        P = .5*((force*force+v*v).sum()-L@((W*W).sum(axis=1))/s**2)
        m0 = s*s*(1+s*s+y*y-b*b)
        gap = 1/s-1/R
        r = 1/(1/s-gap*x)
        jac = gap*r*r
        edge = 4*q[:,:,-2]-6*q[:,:,-3]+4*q[:,:,-4]-q[:,:,-5]
        q = j.concatenate([q[:,:,:-1],edge[:,:,None]],axis=2)
        field = W[:,:,None]+integ(q*jac)
        qq = (q*q).sum(axis=(0,1))
        angular = L@((field*field).sum(axis=1))
        f = j.exp(integ(2*r*qq*jac))
        a = f/(b+y)
        m = (m0+integ(2*r*f*((r*r+r**4)*qq+angular)*jac))/f
        H = a*(1+r*r-m/r**2)
        Hr = a*(2*r+2*m/r**3-2*angular/r)
        term = (1.5*r*H*q-a*ell*field)/j.sqrt(r)
        char = (s**1.5*(2*v-inner)[:,:,None]+integ(term*jac))/r**1.5
        grad = L@((trace*trace).sum(axis=1))/R**2
        norm = (trace*trace).sum()
        kinetic = (vwall*vwall).sum()
        excess = j.maximum(norm/threshold**2-1,0.)
        scale,first,width,active,seedv=params
        I=norm/cut**2
        pos=j.clip((clock-first)/width,0.,1.)
        h=1-pos
        weight=h**3*(1+3*pos+6*pos**2)
        ws=-30*pos**2*h**2/width
        vclock=j.cbrt(Pbar+weight*I**3)
        D=scale*vclock**4
        kap=4*scale/3
        loadforce=kap*weight*vclock*(6*I**2/cut**2)*trace
        drive = active*excess**3
        d2 = Y2-2*R*offset*pump+(R*offset)**2
        cost = .5*R**2*drive*d2
        partial = R*drive*(Y2-3*R*offset*pump+2*(R*offset)**2)
        forceq = active*6*excess**2/threshold**2*trace
        energy = E+cost
        rhoq = xi*energy/R**4
        pq = xi*(energy-R*partial)/(3*R**4)
        rho = Z*(kinetic+grad+mu**2*norm)+rhoq+xi*D/R**4
        pressure = Z*(kinetic-grad/3-mu**2*norm)+pq+xi*D/(3*R**4)
        wall = 1.125+rho
        k = j.sqrt(wall**2-1-1/R**2+m[-1]/R**4)
        C = a[-1]*R*(wall+k)
        dR = C*R*k
        S = char[:,:,-1]/C
        normal = vwall-S
        q = j.concatenate([q[:,:,:-1],((vwall+normal)/(R*(wall+k)))[:,:,None]],axis=2)
        du = .5*(H*q+char)
        jw = -(vwall*normal).sum()
        pw = .5*(kinetic+(normal*normal).sum()-grad)
        front = j.array([y,A*((3*b*p/s-P)/sigma-2*sigma)-s,pc,-3*y*pc/s-slope,
                         Q/inertia,-3*y*Q/s-(proj[0]*elastic[1]-proj[1]*elastic[0]),
                         w,-3*y*w/s+28*u[0]*u[1]/s**2+elastic@perp/cn,dR,C,
                         -4*C*R**4*(wall*jw+k*pw),
                         C*(1/R**2-2*m[-1]/R**4-3*wall*(rho+pressure)-2*pw),
                         2*C*R**3*jw-3*pressure*R**2*dR])
        acc = C*(-normal/Z-3*k*vwall-(mu**2+L[:,None]/R**2)*trace
                 -xi*d2*forceq/(4*Z*R**2)-xi*loadforce/(2*Z*R**4))
        trace_work = .5*R**2*d2*C*(forceq*vwall).sum()
        extra = j.array([C/R,trace_work,partial*dR,j.maximum(trace_work,0.)/R,
                         j.maximum(-trace_work,0.)/R,(R*partial-energy)*dR/R**2,
                         C*vclock/R,-C*ws*vclock*I**3/R,
                         C*(loadforce*vwall).sum(),2*C*R**3*jw,-3*pressure*R**2*dR])
        qx = j.concatenate([(-3*q[:,:,:1]+4*q[:,:,1:2]-q[:,:,2:3])/(2*dx),
                     (-2*q[:,:,:-3]-3*q[:,:,1:-2]+6*q[:,:,2:-1]-q[:,:,3:])/(6*dx),
                     (q[:,:,-1:]-q[:,:,-3:-2])/(2*dx),q[:,:,:1]*0],axis=2)
        dq = qx*(H/(2*r*r)+(1-x)*y/s**2+x*dR/R**2)/gap
        dq = dq+.5*((Hr+3*H/r)*q-3*du/r-a*ell*field/r**2)
        dz = j.concatenate([front,v.ravel(),acc.ravel(),(C*vwall).ravel(),extra,
                            dq.at[:,:,-1].set(0.).ravel()])
        obs = j.array([R,k,rho,m[-1],rhoq,tau,k-kint,m[-1]-mb,rho*R**3-store,
                       norm/threshold**2-1,time,energy,cost,wt,wr,win,wout,pdv,
                       energy/R-win+wout-pdv,energy-wt-wr,pump,Y2,E,
                       clock,Pbar,vclock,D,D-scale*seedv**4-loaded,jw,pw,pressure,
                       weight,flux,work,chi,
                       (S*S).sum(),((2*vwall-S)**2).sum(),
                       2*Z*R**3/xi*(trace[:,0]*vwall[:,1]-trace[:,1]*vwall[:,0]).sum(),
                       (trace[:,0]*(S[:,1]-vwall[:,1])-trace[:,1]*(S[:,0]-vwall[:,0])).sum()])
        safe = j.min(j.array([b-j.abs(y),gap,pc,H.min(),Y2-pump**2,chi,
                              data.end-chi,k,Pbar+weight*I**3]))
        return dz,obs,safe

    # Return diagnostics at accepted steps and safety minima over all stages.
    def advance(z,dt,spring,threshold,offset,table,step,params):
        k1,row,a = rhs(z,spring,threshold,offset,table,step,params)
        k2,_,b = rhs(z+dt*k1/2,spring,threshold,offset,table,step,params)
        k3,_,c = rhs(z+dt*k2/2,spring,threshold,offset,table,step,params)
        k4,_,d = rhs(z+dt*k3,spring,threshold,offset,table,step,params)
        new = z+dt/6*(k1+2*k2+2*k3+k4)
        return new,(row,j.min(j.array([a,b,c,d])))

    def simulate(spring,seed,dt,offset,table,step,params):
        threshold=cut
        z = initial(cells,seed)
        seedv=params[4]
        D0=params[0]*seedv**4
        z=z.at[32].set(seedv**3).at[12].set(xi*D0/2)
        z=z.at[11].set(j.sqrt((1.125+xi*D0/16)**2-1-.25+8/16))
        body = jax.checkpoint(lambda y,h: advance(y,h,spring,threshold,offset,table,step,params))
        final,(rows,safety) = lax.scan(body,z,dt)
        _,last,ok=rhs(final,spring,threshold,offset,table,step,params)
        table=j.concatenate([rows,last[None,:]],axis=0)
        stats = j.array([safety.min(),ok,j.diff(table[:,0]).min()])
        return table,stats

    return simulate


def inputs(src,cells,refine=1,end=400):
    assert src in ('A','B') and refine>=1 and end>180
    spring,seed = (0.,3.16e-9) if src=='A' else (200.,1.e-12)
    a = cells//40*refine
    b = max(40*refine,a) if src=='A' else a
    dt = np.concatenate([np.full(180*a,.001/a),np.full((end-180)*b,.001/b)])
    return spring,seed,j.asarray(dt)
