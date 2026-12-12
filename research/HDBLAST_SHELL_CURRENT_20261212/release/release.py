"""Finite charged modes with autonomous evolution after the source stops."""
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
OBSERVE = (-2,-1,0,1,2,3,4)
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


def evolve(T,nk,nu,per_T,extra=3.,umax=2.,start=5,live=True,center=1.25,width=0.,end_at=4):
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

    release=center+width/2
    ramp=center-width/2
    release_step=round(release*per_T)
    need(release_step==release*per_T and ramp*per_T==round(ramp*per_T),'boundary')
    nodes,weights=roots_legendre(8)
    zeroes=[]
    max_abs_a=0.
    autonomous=0.
    free_source=0.
    first=None
    lowest=None

    def ramp_value(x):
        z=x-(x-ramp)**2/(2*width)
        return 1/np.cosh(z)**2

    def drift(s1,dt):
        # p=e-e_ext. Integrate da/ds and the work of the external drive exactly.
        nonlocal a,prev_a0,prev_e0,work
        # Each stage, including the negative substep, stays within one macro step.
        if step < round(ramp*per_T):
            a0 = T*tanh(s1/T)
            e0 = cosh(s1/T)**-2
        elif step < release_step:
            x=s1/T
            e0=ramp_value(x)
            a0=prev_a0+(.5*dt)*np.dot(weights,ramp_value(x+(.5*dt/T)*(nodes-1)))
        else:
            e0=cosh(center)**-2
            a0=prev_a0+dt*e0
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
    for step in range(-start*per_T,end_at*per_T):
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
        max_abs_a=max(max_abs_a,abs(a))
        if old_e*e<0 or (e==0 and old_e!=0):
            zeroes.append((step+old_e/(old_e-e))/per_T)
        if first_zero is None and old_e>0>=e:
            first_zero=(step+old_e/(old_e-e))/per_T
        if live and (step+1)%(per_T//8)==0 and step+1>=-3*per_T:
            diagnostic.append([(step+1)/per_T,float(e),float(matter)])
        delta = .5*e*e+matter-initial_energy-work-supplied
        budget = max(budget,abs(delta))
        need(np.isfinite(delta),'invalid budget')
        norm = max(norm,np.max(abs(sx*sx+sy*sy+sz*sz-1)))
        if step+1==release_step:
            snapshot=dict(time=release,a=a,e=e,work=work,matter=matter,total=.5*e*e+matter,
                          current=np.dot(wt,sz+hz))
            lowest=(float(e),release)
        elif step+1>release_step:
            autonomous=max(autonomous,abs(.5*e*e+matter-snapshot['total']))
            free_source=max(free_source,abs(work-snapshot['work']))
            lowest=min(lowest,(float(e),(step+1)/per_T))
            if first is None and old_e>0>=e:
                first=dict(matter=matter,time=(step+1)/per_T,current=np.dot(wt,sz+hz),a=a)
        if (step+1)%per_T==0 and (step+1)//per_T in (*OBSERVE,5,6):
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
                first_zero_over_T=first_zero,samples=out,trace=diagnostic,
                off=snapshot,zeroes=zeroes,first_bracket_end=first,lowest=lowest,
                max_abs_a=max_abs_a,free_budget=autonomous,work_after_off=free_source,width=width)


def variants():
    for center,width in [(1.25,0.),(1.25,.25),(1.125,0.),(1.375,0.)]:
        for tag,nk,nu,steps,extra,umax in [
            ('main',576,28,256,3.,2.),
            ('half',576,28,128,3.,2.),
            ('finer',720,36,256,3.,2.),
            ('wider',832,40,256,5.,3.)]:
            if center!=1.25 and tag!='main': continue
            name=f'{center}-{width}-{tag}'
            yield name,dict(T=8,nk=nk,nu=nu,per_T=steps,extra=extra,umax=umax,
                            center=center,width=width)


def case(pair):
    name,kw=pair
    row=evolve(**kw)
    need(row['max_residual']<3e-7 and row['max_norm_error']<1e-11,'energy or norm')
    need(row['free_budget']<1e-7 and row['work_after_off']<1e-12,'drive isolation')
    if name.endswith('-main'):
        ref=json.loads((HERE/'feedback.json').read_text())['runs']['8']['main']['trace']
        t=kw['center']-kw['width']/2
        prefix=[r for r in ref if r[0]<=t]
        np.testing.assert_allclose(row['trace'][:len(prefix)],prefix,rtol=0,atol=1e-10)
    print(name,row['off']['e'],row['zeroes'],row['lowest'],row['free_budget'],
          row['work_after_off'],row['max_abs_a'],flush=True)
    return name,row


def compare(a,b):
    if isinstance(a,dict):
        need(a.keys()==b.keys(),'keys')
        for k in a:compare(a[k],b[k])
    elif isinstance(a,(tuple,list)):
        need(len(a)==len(b),'size')
        for x,y in zip(a,b):compare(x,y)
    elif isinstance(a,float):
        need(abs(a-b)<5e-10+2e-7*abs(b),'measurement')
    else:
        need(a==b,'label')


if __name__=='__main__':
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(2) as pool:
        rows=dict(pool.map(case,variants()))
    report=HERE/'release.json'
    if sys.argv[1:]==['--save']:
        report.write_text(json.dumps(rows,allow_nan=False,indent=2)+'\n')
    elif not sys.argv[1:]:
        compare(rows,json.loads(report.read_text()))
        print('All comparisons passed')
    else:
        raise SystemExit('Usage: release.py [--save]')
