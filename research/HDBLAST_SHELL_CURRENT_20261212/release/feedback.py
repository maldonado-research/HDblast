"""Classical electric pulse coupled to a finite vacuum spin band. See feedback.md."""
from math import cosh, pi, sqrt, tanh
import json
from pathlib import Path
import sys

import os
os.environ['OPENBLAS_NUM_THREADS'] = '1'
import numpy as np
from scipy.special import roots_legendre

Q = .303
E0 = sqrt(6)*2.435e18/(50e-6/1.973269804e-16)*sqrt(2e-25)
OMEGA = sqrt(Q*E0)
MU = .000511/OMEGA
C = Q**2/(2*pi**2)
A1 = 1/(2-2**(1/3))
A2 = 1-2*A1
OBSERVE = (-2,-1,0,1,2,3)
HERE = Path(__file__).resolve().parent


def need(ok, message):
    if not ok:
        raise ArithmeticError(message)


def band(T,nk,nu,extra,umax):
    """Gauss-Legendre in canonical k and transverse u. Two spins per mode."""
    k,wk = roots_legendre(nk)
    u,wu = roots_legendre(nu)
    u = .5*umax*(u+1)
    K = T+extra
    weight = C*np.outer(K*wk, .5*umax*u*wu)
    rho = np.broadcast_to(np.sqrt(MU**2+u**2),(nk,nu))
    return np.repeat(K*k,nu),rho.ravel(),weight.ravel()


def geometry(k,rho,a):
    b = k+a
    w = np.sqrt(b*b+rho*rho)
    return w,rho/w,b/w


def evolve(T,nk,nu,per_T,extra=3.,umax=2.,start=5,live=True):
    """Composition of analytic drift and fixed-a spin rotation with current impulse."""
    k,rho,wt = band(T,nk,nu,extra,umax)
    a = -T*tanh(start)
    prev_a0 = a
    ei = prev_e0 = cosh(start)**-2
    _,hx,hz = geometry(k,rho,a)
    sx,sy,sz = -hx,np.zeros_like(k),-hz
    p = work = supplied = conduction = polarization = 0.
    norm = budget = max_current_error = 0.
    initial_energy = .5*ei*ei
    out = []
    first_zero = None
    diagnostic = []
    e = ei

    def drift(s1,dt):
        # p=e-e_ext. Integrate da/ds and the work of the external drive exactly.
        nonlocal a,prev_a0,prev_e0,work
        a0 = T*tanh(s1/T)
        e0 = cosh(s1/T)**-2
        a += p*dt + a0-prev_a0
        work += (p+.5*(e0+prev_e0))*(e0-prev_e0)
        prev_a0,prev_e0=a0,e0

    def rotate(h):
        nonlocal sx,sy,sz,p,supplied,conduction,polarization
        w,hx,hz = geometry(k,rho,a)
        z = hx*sx+hz*sz
        x = hx*sz-hz*sx
        theta = (2*h)*w
        c,s = np.cos(theta),np.sin(theta)
        # Integrated conduction (parallel to the Hamiltonian) and polarization.
        ic = h*np.sum(wt*hz*(1+z))
        ip = np.sum(wt*hx*(s*x+(1-c)*sy)/(2*w))
        conduction += ic
        polarization += ip
        if live:
            p -= ic+ip
        else:
            # Extra work of the compensating supply maintaining the given field.
            supplied += prev_e0*(ic+ip)
        x,sy = c*x+s*sy,c*sy-s*x
        sx,sz = hx*z-hz*x,hz*z+hx*x

    dt = T/per_T
    for step in range(-start*per_T,OBSERVE[-1]*per_T):
        s = dt*step
        # Adjacent drifts combine by the exact drift flow property.
        drift(s+.5*A1*dt,.5*A1*dt)
        rotate(A1*dt)
        drift(s+.5*dt,.5*(A1+A2)*dt)
        rotate(A2*dt)
        drift(s+(1-.5*A1)*dt,.5*(A1+A2)*dt)
        rotate(A1*dt)
        drift((step+1)*dt,.5*A1*dt)
        w,hx,hz = geometry(k,rho,a)
        z = hx*sx+hz*sz
        f = .5*(1+z)
        matter = np.sum(2*wt*w*f)
        old_e,e = e,prev_e0+p
        if first_zero is None and old_e>0>=e:
            first_zero=(step+old_e/(old_e-e))/per_T
        if live and (step+1)%(per_T//8)==0 and step+1>=-3*per_T:
            diagnostic.append([(step+1)/per_T,float(e),float(matter)])
        delta = .5*e*e+matter-initial_energy-work-supplied
        budget = max(budget,abs(delta))
        need(np.isfinite(delta),'invalid budget')
        norm = max(norm,np.max(abs(sx*sx+sy*sy+sz*sz-1)))
        if (step+1)%per_T==0 and (step+1)//per_T in OBSERVE:
            current = np.sum(wt*(sz+hz))
            jc = np.sum(wt*2*hz*f)
            jp = np.sum(wt*hx*(hx*sz-hz*sx))
            max_current_error=max(max_current_error,abs(current-jc-jp))
            out.append(dict(s_over_T=(step+1)//per_T,a=a,e=e,e_ext=prev_e0,
                            matter=matter,pair_count_scaled=np.sum(wt*f),
                            peak_occupation=max(f),drive_work=work,extra_work=supplied,
                            residual=delta,impulse_c=conduction,impulse_p=polarization,
                            current=current,jc=jc,jp=jp))
    need(np.isfinite([budget,norm,matter,e,current]).all(),'nonfinite trajectory')
    return dict(T=T,nk=nk,nu=nu,per_T=per_T,extra=extra,umax=umax,start=start,live=live,
                max_residual=budget,max_norm_error=norm,max_current_error=max_current_error,
                first_zero_over_T=first_zero,samples=out,trace=diagnostic)


def cases(T):
    nk,nu = (224,24) if T==3 else (576,28)
    return {
        'main':dict(nk=nk,nu=nu,per_T=256),
        'prescribed':dict(nk=nk,nu=nu,per_T=256,live=False),
        'half_steps':dict(nk=nk,nu=nu,per_T=128),
        'coarser_band_grid':dict(nk=nk*3//4,nu=nu*3//4,per_T=256),
        'earlier_start':dict(nk=nk,nu=nu,per_T=256,start=6),
        'narrower_band':dict(nk=nk,nu=nu,per_T=256,extra=1.5,umax=1.5),
        'wider_band':dict(nk=nk*5//4,nu=nu+6,per_T=256,extra=5.,umax=3.)}


def compute():
    runs={}
    for T in (3,8):
        rows={}
        for name,kw in cases(T).items():
            row=evolve(T,**kw)
            if name!='main':
                row.pop('trace')
            rows[name]=row
            print(T,name,row['first_zero_over_T'],row['samples'][-1]['e'],
                  row['max_residual'],flush=True)
        runs[str(T)]=rows
    return runs


def spinor_check():
    """Second representation and integrator on a reduced quadrature, same band."""
    from scipy.integrate import solve_ivp
    T,nk,nu = 3,16,6
    k,rho,wt = band(T,nk,nu,3.,2.)
    a0,e0 = -T*tanh(5),cosh(5)**-2
    b0=k+a0
    z0=b0/np.hypot(rho,b0)
    zero=np.zeros_like(k)
    # Real and imaginary parts of a normalized negative-energy eigenspinor.
    y0=np.r_[a0,e0,0.,-np.sqrt((1-z0)/2),zero,np.sqrt((1+z0)/2),zero]

    def rhs(s,state):
        a,e=state[:2]
        x,y,z,v=state[3:].reshape(4,-1)
        b=k+a
        sigmaz=x*x+y*y-z*z-v*v
        current=np.dot(wt,sigmaz+b/np.hypot(b,rho))
        source=-2*tanh(s/T)/(T*cosh(s/T)**2)
        return np.r_[e,source-current,source*e,
                     b*y+rho*v,-b*x-rho*z,rho*y-b*v,-rho*x+b*z]

    sol=solve_ivp(rhs,(-5*T,3*T),y0,t_eval=T*np.array(OBSERVE),
                  method='DOP853',atol=2e-14,rtol=2e-12)
    need(sol.success and len(sol.t)==len(OBSERVE),'spinor ODE')
    check=evolve(T,nk,nu,256)
    max_diff=0.
    for state,row in zip(sol.y.T,check['samples']):
        a,e,work=state[:3]
        x,y,z,v=state[3:].reshape(4,-1)
        b=k+a
        matter=np.dot(wt,b*(x*x+y*y-z*z-v*v)+2*rho*(x*z+y*v)+np.hypot(b,rho))
        max_diff=max(max_diff,abs(a-row['a']),abs(e-row['e']),
                     abs(matter-row['matter']),abs(work-row['drive_work']))
    need(max_diff<1e-7,'spinor comparison')
    return float(max_diff)


def check(runs):
    report={}
    need(set(runs)=={'3','8'},'expected two pulse widths')
    for key,group in runs.items():
        T=int(key)
        need(set(group)==set(cases(T)),'variant list')
        base=group['main']
        tests={}
        for name,r in group.items():
            need(all(r[k]==v for k,v in cases(T)[name].items()) and r['T']==T,'settings')
            need(r['max_residual']<2e-7 and r['max_norm_error']<5e-11 and
                 r['max_current_error']<1e-14,'work, spin or current check')
            need(tuple(z['s_over_T'] for z in r['samples'])==OBSERVE,'report times')
            for z in r['samples']:
                need(z['matter']>=0 and 0<=z['peak_occupation']<=1+1e-10,'mode energies')
                if r['live']:
                    err=z['e']-z['e_ext']+z['impulse_c']+z['impulse_p']
                    need(abs(err)<1e-12 and z['extra_work']==0,'integrated Maxwell law')
                else:
                    need(abs(z['e']-z['e_ext'])<1e-13 and
                         abs(z['matter']-z['extra_work'])<1e-7,'external compensation')
            if name=='prescribed':
                need(r['first_zero_over_T'] is None,'control field')
                continue
            need(1<r['first_zero_over_T']<3 and r['samples'][-1]['e']<0,'field reversal')
            if name=='main':
                continue
            tests[name]={k:max(abs(z[k]-b[k]) for z,b in zip(r['samples'],base['samples']))
                         for k in ('e','matter','current')}
            tests[name]['zero_shift']=abs(r['first_zero_over_T']-base['first_zero_over_T'])
        need(tests['half_steps']['e']<1e-6 and tests['coarser_band_grid']['e']<1e-7
             and tests['earlier_start']['e']<1e-7,'field stability')
        live,held=base['samples'][-1],group['prescribed']['samples'][-1]
        need(live['matter']<held['matter'] and live['matter']<base['samples'][-2]['matter'],
             'late-time kinetic accounting')
        report[key]=dict(changes=tests,held_minus_live_matter=held['matter']-live['matter'],
                         final_field=live['e'],first_zero_over_T=base['first_zero_over_T'])
    return dict(uid='finite-band-sauter-01',charge=Q,E0_GeV2=E0,Omega_GeV=OMEGA,mu=MU,
                spinor_error=spinor_check(),summary=report,runs=runs)


def compare(x,y):
    if isinstance(x,dict):
        need(set(x)==set(y),'result keys')
        for k in x:
            compare(x[k],y[k])
    elif isinstance(x,list):
        need(len(x)==len(y),'result length')
        for a,b in zip(x,y):
            compare(a,b)
    elif isinstance(x,float):
        need(abs(x-y)<5e-10+2e-7*abs(y),'numerical replay')
    else:
        need(x==y,'label mismatch')


if __name__=='__main__':
    need(sys.argv[1:] in ([],['--check-stored']),'usage: feedback.py [--check-stored]')
    ref=json.loads((HERE/'feedback.json').read_text())
    rows=ref['runs'] if sys.argv[1:] else compute()
    doc=check(rows)
    compare(doc,ref)
    print(json.dumps(doc['summary'],indent=2,sort_keys=True))
    print('All finite-band checks passed.')
