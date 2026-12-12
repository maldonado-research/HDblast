"""Cutoff and current comparison for the released T=8 electric pulse."""
from pathlib import Path
from tempfile import TemporaryDirectory
from math import pi, sqrt, asinh
from functools import lru_cache
from io import StringIO
import subprocess
import json
import sys
import numpy as np
from scipy.special import roots_legendre, betainc, betaincc

HERE=Path(__file__).resolve().parent
Q=.303
L=50.e-6/1.973269804e-16
E0=sqrt(6)*2.435e18/L*sqrt(2.e-25)
OMEGA=sqrt(Q*E0)
MU=.000511/OMEGA
C=Q**2/(2*pi**2)
T=8
W=[.784513610477560,.235573213359357,-1.177679984178871]
STAGES=np.array(W+[1-2*sum(W)]+W[::-1])
OFF=1.375


def need(test,label):
    if not test:raise ArithmeticError(label)


def kappa(radius):
    v=radius/np.hypot(radius,MU)
    return C*((asinh(radius/MU)-v)/3+v**3/18)


@lru_cache(None)
def unit(n):
    x,w=roots_legendre(n)
    return (x+1)/2,w/2


def band(radius,order):
    """Nested Cartesian slices of the canonical sphere with extra nodes near the axis."""
    pieces=[]
    ends=[0.,2.,4.,6.,8.,9.5]
    while ends[-1]<radius: ends.append(min(radius,ends[-1]*1.7))
    for i,(lo,hi) in enumerate(zip(ends,ends[1:])):
        x,w=unit(order if i<5 else max(order//2,12))
        k=lo+x*(hi-lo)
        kk=np.r_[-k,k][:,None]
        weight=np.tile(w*(hi-lo),2)[:,None]
        top=np.sqrt(radius**2-kk**2)
        # Split each slice at smooth fractions of the upper transverse momentum.
        edge=2.5*top/np.hypot(top,2.5)
        for bot,end,n in [(0,edge,order*2//3),(edge,top,order//2)]:
            v,d=unit(n)
            u=bot+(end-bot)*v
            m=np.hypot(MU,u)
            wt=C*weight*d*(end-bot)*u
            pieces.append(np.column_stack((np.broadcast_to(kk,m.shape).ravel(),m.ravel(),wt.ravel())))
    return np.vstack(pieces)


def profile(x,driver):
    """Field whose time derivative acts as the external source."""
    start=betainc(6,6,np.clip((x+7)/2,0,1))
    if driver=='continue': z=x
    elif driver in ('release','free'):
        z=x-2*np.clip(x-1.125,0,.25)**2
        z=np.where(x>=OFF,1.25,z)
    elif driver=='smooth':
        u=np.clip(4*(x-1.125),0,1)
        # Integral from 0 to u of 1-I_v(5,5) by integration by parts.
        g=u*betaincc(5,5,u)+.5*betainc(6,5,u)
        z=np.where(x<=1.125,x,1.125+.25*g)
    else:raise ValueError(driver)
    return start/np.cosh(z)**2


@lru_cache(None)
def schedule(steps,driver):
    x=np.arange(-7*steps,6*steps)/steps
    # All substeps remain in their enclosing step, including the backwards ones.
    edges=np.r_[0,np.cumsum(STAGES)-STAGES/2,1.]
    need(min(edges)==0 and max(edges)==1,"split range")
    dt=np.diff(edges)/steps
    points=x[:,None]+edges[None,:-1]/steps
    u,w=unit(8)
    vals=profile(points[:,:,None]+dt[None,:,None]*u,driver)
    area=T*dt*np.sum(vals*w,axis=-1)
    a0=-np.sum(area[:7*steps])
    command=np.empty((len(x),8,4))
    command[:,:,0]=T*dt
    command[:,:,1]=profile(x[:,None]+edges[None,1:]/steps,driver)
    command[:,:,2]=area
    command[:,:,3]=np.r_[STAGES,0.]*T/steps
    return x+1/steps,command,a0


def compile_model(path):
    subprocess.run(['g++','-std=c++17','-O3','-fno-math-errno','-ffp-contract=off',
                    str(HERE/'current.cpp'),'-o',str(path)],check=True)


def solve(exe,radius,matched=True,steps=512,order=36,driver='release',shift=0.,exact=False):
    need(steps%8==0,'joins')
    x,cmd,a0=schedule(steps,driver)
    modes=band(radius,order)
    k,m,wt=modes.T
    discrete=np.sum(wt*m**2/(4*(k*k+m*m)**2.5))
    ct=kappa(radius) if matched else 0.
    if driver=='free':
        wt[:]=0
        ct=0
    k-=shift
    data=StringIO()
    print(len(modes),len(x),int(exact),a0+shift,1-ct,file=data)
    np.savetxt(data,modes,fmt='%.17g')
    np.savetxt(data,cmd.reshape(-1,4),fmt='%.17g')
    proc=subprocess.run([str(exe)],input=data.getvalue(),text=True,stdout=subprocess.PIPE,check=True)
    a,e,r,norm,work,j=np.loadtxt(StringIO(proc.stdout)).T
    a-=shift
    rphys=r-.5*ct*e*e
    residual=.5*e*e+rphys-work
    need(np.all(np.isfinite([a,e,r,norm,work,j])),'finite states')
    hits=np.flatnonzero((x[1:]>0)&(e[1:]<=0)&(e[:-1]>0))
    zeros=[float(x[i]+e[i]/(e[i]-e[i+1])/steps) for i in hits]
    idx=np.flatnonzero(x>=OFF)
    last=idx[0]
    t=np.arange(7*steps-1,len(x),steps//8)
    return dict(radius=radius,matched=matched,driver=driver,shift=shift,exact=exact,
                steps=steps,order=order,nodes=len(modes),ct=float(ct),
                counterterm_error=float(abs(discrete-kappa(radius))),
                budget=float(np.max(abs(residual))),norm=float(np.max(norm)),
                work_change=float(np.max(abs(work[idx]-work[last]))),
                zeros=zeros,e_off=float(e[last]),e6=float(e[-1]),r6=float(rphys[-1]),
                work=float(work[-1]),a6=float(a[-1]),j6=float(j[-1]),
                trace=np.column_stack((x[t],e[t],rphys[t],work[t],a[t],j[t])).tolist())


def cases():
    runs={}
    for r,n in [(12,256),(16,320),(24,384),(32,512)]:
        for use in (True,False):
            runs[('matched' if use else 'bare')+str(r)]=(r,use,n,48)
    runs.update(
        free=(12,False,256,32,'free'),
        continued=(16,True,320,48,'continue'),
        smooth=(16,True,320,48,'smooth'),
        shifted=(12,True,256,48,'release',5.25),
        trig=(12,True,256,48,'release',0.,True),
        fine12=(12,True,256,64),
        coarse32=(32,True,256,32),
        grid32=(32,True,512,32),
        fine32=(32,True,512,64),
        dense32=(32,True,512,80),
        time32=(32,True,768,48))
    return runs


GROUPS=dict(bands=list(cases())[:8],
            controls=['free','continued','smooth','shifted','trig','fine12'],
            grids=['coarse32','grid32','fine32','time32'],dense=['dense32'])


def compare(name,x,y):
    need(x.keys()==y.keys(),name)
    for k,a in x.items():
        if k in {'norm','counterterm_error','budget'}:continue
        if k in {'zeros','trace'} or isinstance(a,float):
            need(np.shape(a)==np.shape(y[k]),(name,k))
            np.testing.assert_allclose(a,y[k],rtol=1e-9,atol=2e-9,err_msg=name+'/'+k)
        else:need(a==y[k],(name,k))
    need(x['counterterm_error']<4e-11 and x['norm']<3e-11,name)
    need(x['budget']<(4e-6 if name=='coarse32' else 7e-8),name)
    need(abs(x['budget']-y['budget'])<2e-10,name)
    if name!='continued':need(x['work_change']<1e-13,name)
    if name=='free':
        need(x['zeros']==[] and abs(x['e6']-1/np.cosh(1.25)**2)<1e-13,name)
    else:
        need(len(x['zeros'])==1 and x['e_off']>0>x['e6'],name)


def analyse(data):
    for key in ['zeros','e6','work','r6']:
        def difference(model):
            x,y=[np.ravel(data[model+str(r)][key])[0] for r in [12,32]]
            return abs(x-y)
        before,after=difference('bare'),difference('matched')
        print(key,before,after,before/after)
        need(before>9*after>0,key)
    for name in ['shifted','trig','fine12','dense32','fine32','time32']:
        ref=data['matched'+str(data[name]['radius'])]
        change=np.max(abs(np.array(data[name]['trace'])-ref['trace']),axis=0)
        print(name,'max absolute trace changes',change)
        need(change[1]<(2e-10 if name in ['shifted','trig'] else 1.5e-6),name)


if __name__=='__main__':
    recorded=json.loads((HERE/'current.json').read_text())
    suite=cases()
    need(recorded.keys()==suite.keys() and sorted(sum(GROUPS.values(),[]))==sorted(suite),'cases')
    selection=sys.argv[1:] or list(GROUPS)
    with TemporaryDirectory() as d:
        exe=Path(d)/'solver'
        compile_model(exe)
        for group in selection:
            for name in GROUPS[group]:
                result=solve(exe,*suite[name])
                compare(name,result,recorded[name])
                recorded[name]=result
                print('Reproduced',name,flush=True)
    analyse(recorded)
