"""Adapted from HDBLAST_ACTIVATION_20261228/history.py. Coupled conformal pump."""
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

fields = ('R','k','rho','m','rhoq','tau','kdef','mdef','workdef','X','E','vX','vR','clock',
          'x','p','time','H','A','delta','current','edef','hdef','Wtrace','Wr','Jplus','Jminus',
          'inward','outward','pdv','properdef')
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


def initial(xy, cells, spring, seed):
    n = j.arange(1.,xy.shape[1]+1)
    ratio = xy[:2]/n
    N = xy[2] if xy.shape[0]==3 else j.zeros_like(n)
    mod2 = j.sum(ratio**2,axis=0)
    # Number-diagonal input gravitates already at launch.
    E0 = j.sum(n**3*((1+2*N)*mod2/(1-mod2)+N))
    V0 = e/(6*(Ae-2*e*si))*si*(g-8*si)-2*G0/3
    U0 = G0*(1-28*j.sin(seed)**2/63)
    k0 = j.sqrt((1.125+xi*E0/16)**2-1-.25+8/16)
    front = j.array([e,0.,0.,j.sqrt(2*(si-V0-U0)),0.,0.,seed,0.,
                     2.,0.,8.,k0,xi*E0/2])
    return j.concatenate([front,j.zeros(12),ratio.ravel(),N,j.zeros(11),j.zeros(4*(cells+1))])


def build(cells=320,modes=512):
    assert cells in (160,320,640) and modes>0
    x = j.linspace(0.,1.,cells+1)
    dx = 1/cells
    n = j.arange(1.,modes+1)
    U = 25+3*modes
    ell = L[:,None,None]

    def integ(a):
        lo = 9*a[...,:1]+19*a[...,1:2]-5*a[...,2:3]+a[...,3:4]
        core = 13*(a[...,1:-2]+a[...,2:-1])-a[...,:-3]-a[...,3:]
        hi = 9*a[...,-1:]+19*a[...,-2:-1]-5*a[...,-3:-2]+a[...,-4:-3]
        return j.cumsum(j.concatenate([lo*0,lo,core,hi],axis=-1),axis=-1)*(dx/24)

    def rhs(z,spring,threshold,offset,gp,fixed):
        s,y,chi,pc,theta,Q,alpha,w,R,tau,mb,kint,store = z[:13]
        W,vwall,trace = z[13:25].reshape(3,2,2)
        xr,yi,N = z[25:U].reshape(3,modes)
        pump,mom,time,wt,wr,jp,jm,net,win,wout,pdv = z[U:U+11]
        q = z[U+11:].reshape(2,2,-1)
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
        drive = excess**3
        T = j.where(fixed>0.,fixed,R)
        d = pump-T*offset
        cost = .5*T**2*drive*d*d
        partial = j.where(fixed>0.,0.,R*drive*d*(pump-2*R*offset))
        potential = gp**2*pump**2
        forceq = 6*excess**2/threshold**2*trace
        omega = j.sqrt(n*n+potential)
        shift = potential/(omega+n)
        sq = xr**2+yi**2
        disk = 1-sq
        occupation = ((shift+(omega+n)*xr)**2+((omega+n)*yi)**2)/(4*omega*n*disk)
        E = (n*n*omega)@((1+2*N)*occupation+N)
        delta = .5*n@(2*(xr+sq)/disk+shift/omega)+n@(N*(1+2*(xr+sq)/disk))
        energy = .5*(pump**2+mom**2)+cost+E
        current = gp**2*pump*mom*delta
        rhoq = xi*energy/R**4
        pq = xi*(energy-R*partial)/(3*R**4)
        rho = Z*(kinetic+grad+mu**2*norm)+rhoq
        pressure = Z*(kinetic-grad/3-mu**2*norm)+pq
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
                 -xi*T**2*d*d*forceq/(4*Z*R**4))
        flow = C/R*current
        trace_work = .5*T**2*d**2*C*(forceq*vwall).sum()
        extra = j.array([C/R*mom,-C/R*(pump+T**2*drive*d+gp**2*pump*delta),C/R,
                         trace_work,partial*dR,
                         j.maximum(flow,0.),j.maximum(-flow,0.),flow,
                         j.maximum(trace_work,0.)/R,j.maximum(-trace_work,0.)/R,
                         (R*partial-energy)*dR/R**2])
        wave = C/R*j.stack([-2*n*yi-potential*(1+xr)*yi/n,
                            2*n*xr+potential*((1+xr)**2-yi**2)/(2*n)])
        qx = j.concatenate([(-3*q[:,:,:1]+4*q[:,:,1:2]-q[:,:,2:3])/(2*dx),
                     (-2*q[:,:,:-3]-3*q[:,:,1:-2]+6*q[:,:,2:-1]-q[:,:,3:])/(6*dx),
                     (q[:,:,-1:]-q[:,:,-3:-2])/(2*dx),q[:,:,:1]*0],axis=2)
        dq = qx*(H/(2*r*r)+(1-x)*y/s**2+x*dR/R**2)/gap
        dq = dq+.5*((Hr+3*H/r)*q-3*du/r-a*ell*field/r**2)
        dz = j.concatenate([front,v.ravel(),acc.ravel(),(C*vwall).ravel(),wave.ravel(),j.zeros_like(n),extra,
                            dq.at[:,:,-1].set(0.).ravel()])
        obs = j.array([R,k,rho,m[-1],rhoq,tau,k-kint,m[-1]-mb,rho*R**3-store,
                       norm/threshold**2-1,E,2*C*(trace*vwall).sum()/threshold**2,dR,C,
                       pump,mom,time,energy,cost,delta,current,E-net,energy-wt-wr,
                       wt,wr,jp,jm,win,wout,pdv,energy/R-win+wout-pdv])
        obs = j.concatenate([obs,xr,yi])
        safe = j.min(j.array([b-j.abs(y),gap,pc,H.min(),disk.min(),chi,
                              data.end-chi,k]))
        return dz,obs,safe

    # Return diagnostics at accepted steps and safety minima over all stages.
    def advance(z,dt,spring,threshold,offset,gp,fixed):
        k1,row,a = rhs(z,spring,threshold,offset,gp,fixed)
        k2,_,b = rhs(z+dt*k1/2,spring,threshold,offset,gp,fixed)
        k3,_,c = rhs(z+dt*k2/2,spring,threshold,offset,gp,fixed)
        k4,_,d = rhs(z+dt*k3,spring,threshold,offset,gp,fixed)
        new = z+dt/6*(k1+2*k2+2*k3+k4)
        return new,(row,j.min(j.array([a,b,c,d])))

    def simulate(xy,spring,seed,dt,threshold,offset,gp,fixed=0.):
        z = initial(xy,cells,spring,seed)
        body = jax.checkpoint(lambda y,h: advance(y,h,spring,threshold,offset,gp,fixed))
        final,(table,safety) = lax.scan(body,z,dt)
        _,last,ok=rhs(final,spring,threshold,offset,gp,fixed)
        table=j.concatenate([table,last[None,:]],axis=0)
        stats = j.array([safety.min(),ok,j.diff(table[:,0]).min()])
        return table,stats

    return simulate


def inputs(src,cells,modes,refine=1,end=400):
    assert src in ('A','B') and refine>=1 and end>180
    spring,seed = (0.,3.16e-9) if src=='A' else (200.,1.e-12)
    a = cells//40*refine
    b = max(40*refine,a) if src=='A' else a
    dt = np.concatenate([np.full(180*a,.001/a),np.full((end-180)*b,.001/b)])
    return j.zeros((2,modes)),spring,seed,j.asarray(dt)
