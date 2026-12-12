"""Finite Dirac patch fed by stored HDblast n=3 crossings. See patch.md."""
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory
from math import sqrt,pi,isfinite,isclose
from fractions import Fraction as F
import json
import os
import subprocess
import sys

import numpy as np
from scipy.interpolate import CubicHermiteSpline
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import roots_legendre

HERE=Path(__file__).resolve().parent
L=50e-6/1.973269804e-16
RSTAR=1e-25
E0=sqrt(6)*2.435e18/L*sqrt(2*RSTAR)
OMEGA=sqrt(.303*E0)
RATE=L*OMEGA
MU=.000511/OMEGA
C=.303**2/(4*pi*pi)
BAND=(32,45,2,1152,18)
CONFIGS={
    'main':BAND,
    'no_current':(32,45,2,0,0),
    'time':(48,45,2,1152,18),
    'grid':(32,45,2,2304,24),
    'narrow':(32,38,1.5,1152,18),
    'wide':(32,55,3,1600,24),
    'no_scalar':BAND
}
COLUMNS=('s','electric','potential','W','D','current','current_work',
         'scalar_work','trace_work','number_scaled','residual')
REPORT=('energy','dirac','spin','junction','fluid','max_abs_potential')
END=('a','H','phi','u','gap_mass','direct_du_over_eps','direct_dH_over_eps',
     'direct_dgap_over_eps','conduction_impulse','polarization_impulse')


def require(ok,label):
    if not ok:
        raise ArithmeticError(label)


def cross(archive,pulse,steps):
    # Repeat the Cloud 6 threshold extraction, retaining the incident knots,
    # previously drained energy and transported mass for the next interval.
    model=run_path(str(archive/'study/drain.py'))
    wall,wave=model['W'],model['Damped'](320,60)
    data=wall['launch'](steps,pulse,wave)['table']
    res=np.sum(data[:,10:14]**2,axis=1)/(2*data[:,2]**4)
    k=int(np.flatnonzero(res>=RSTAR)[0])
    require(k>1 and max(res[:k])<RSTAR and np.all(np.diff(data[:,0])>0),'upcrossing')
    t0,t1=data[k-1:k+1,0]
    z0,z1=data[k-1:k+1,2:]
    j0,j1=data[k-1:k+1,1]
    rhs=wall['rhs']
    fn=CubicHermiteSpline([0.,t1-t0],[z0,z1],[rhs(z0,j0,wave),rhs(z1,j1,wave)])
    def residual(dt):
        state=fn(dt)
        return state[8:12]@state[8:12]/(2*RSTAR*state[0]**4)-1
    off=brentq(residual,0,t1-t0,xtol=1e-21)
    z=fn(off)
    require(abs(residual(off))<2.e-13,'crossing precision')
    return dict(pulse=pulse,steps=steps,B=wave.B,t=t0+off,
                span=[-RATE*off,RATE*(t1-t0-off)],incident=[j0,j1],
                a=z[0],H=z[1],phi=z[2],u=z[3],gap_mass=z[4],X=z[8:10].tolist(),
                Y=z[10:12].tolist(),Z=z[12])


def initial(meta):
    a,h,phi,u,mg=(meta[k] for k in ('a','H','phi','u','gap_mass'))
    x,y=np.asarray(meta['X']),np.asarray(meta['Y'])
    d=sqrt(2*RSTAR)*a*a
    x,y=x/d,y/d
    yn=float(np.linalg.norm(y))
    net=x@y/yn
    perp=(y[0]*x[1]-y[1]*x[0])/yn
    e=.01272*(phi/.0012)**2*(3-2*phi/.0012)+.5*u*u
    m=a**4*(h*h+1/a**2-e*(2+e))
    require(abs(m-mg)<1e-5 and meta['span'][0]<0<65<meta['span'][1],'launch box')
    require(abs(x@x+y@y-1)<2e-13 and np.linalg.norm(x)<.000142,'initial wave')
    return dict(projected_mass=m,mass_correction=m-mg,x=[float(net),float(perp)],
                y=[yn,0.],prior_pool=meta['Z']/d**2,
                no_current_slope=((meta['B']*u-3/a)*net-2*h*yn)/RATE,
                old_slope=((meta['B']*u-3/a)*net-(2*h+320000/a)*yn)/RATE)


def band(K,U,nk,nl):
    if not nk:
        return np.empty((0,3))
    k,w=roots_legendre(nk)
    l,v=roots_legendre(nl)
    l=(l+1)*U/2
    w=C*K*U*.5*np.outer(w,l*v)
    return np.column_stack((np.repeat(K*k,nl),np.tile(l,nk),w.ravel()))


def solve(path,meta,config,stop=64,drive=True):
    per,K,U,nk,nl=config
    init=initial(meta)
    cells=band(K,U,nk,nl)
    inp=[RATE,MU,meta['B'] if drive else 0.,*meta['span'],*meta['incident'],
         meta['a'],init['prior_pool'],meta['a'],meta['H'],meta['phi'],meta['u'],
         init['projected_mass'],*init['x'],*init['y'],per,stop,len(cells)]
    txt=' '.join(map(str,inp))+'\n'
    txt+='\n'.join(' '.join(map(str,row)) for row in cells)+'\n'
    out=subprocess.run([path],input=txt,capture_output=True,text=True,check=True).stdout
    result={'zero':[], 'states':[]}
    for line in out.splitlines():
        key,*data=line.split()
        x=list(map(float,data))
        require(all(map(isfinite,x)),'finite output')
        if key=='state':
            result['states'].append(dict(zip(COLUMNS,x,strict=True)))
        elif key=='zero':
            result['zero'].append(x[0])
        else:
            result[key]=dict(zip(REPORT if key=='errors' else END,x,strict=True))
    require(len(result['states'])==stop+1,'trajectory length')
    return result


def bound():
    # Analytic bounds use the decimal input box, with W+D initially 1/2.
    lo,hi,h,N,B,U=map(F,('4.69','4.71','.02','452000000','5202000000','.1'))
    x0,cap,y=map(F,('.000142','.511','1.012'))
    m=4*F('.287')*F('.303')**2/(4*F('3.14159')**2)*55*9
    require(2*cap<y*y and m<F('1.322'),'energy and trace')
    x=x0+64*3*y/(N*lo)
    work=64*B*U*x*y/N
    trace=64*hi/lo*h*m/N
    require(x<F('.0001421') and work<F('.01060') and trace<F('4e-9') and
            F('.5')+work+trace<cap,'energy bound')
    require(RATE>float(N) and MU<.287,'physical units')
    return dict(max_x=float(x),scalar_work_upper=float(work),trace_upper=float(trace),
                energy_strict_upper=float(cap))


def compute(inputs,binary):
    runs={}
    for key,meta in inputs.items():
        meta['initial']=initial(meta)
        cases=['main','no_current'] if meta['steps']==16384 else ['main']
        if key=='0-16384':
            cases=list(CONFIGS)
        rows={}
        for name in cases:
            print(key,name,flush=True)
            row=solve(binary,meta,CONFIGS[name],drive=name!='no_scalar')
            print(row['zero'],row['errors'],flush=True)
            rows[name]=row
        runs[key]=rows
    return dict(inputs=inputs,runs=runs,configurations={k:list(v) for k,v in CONFIGS.items()},
                bound=bound(),E0=E0,Omega=OMEGA,rate=RATE,mu=MU)


def direct(binary,m):
    # Tiny independent complex-spinor check of signs, factors and the feedback.
    test=(64,4.,1.5,16,6)
    k,l,w=np.repeat(band(*test[1:]),2,axis=0).T
    mass=MU*np.tile([-1.,1.],len(w)//2)
    omega=np.sqrt(k*k+l*l+mass*mass)
    x0=-(l-1j*mass)/np.sqrt(2*omega*(omega+k))
    y0=np.sqrt((1+k/omega)*.5)
    d=initial(m)
    start=np.r_[m['a'],m['H'],m['phi'],m['u'],d['projected_mass'],
                *d['x'],*d['y'],0.,x0,y0]
    def observables(state):
        a,H,phi,u,g,x1,x2,y1,y2,A=state[:10].real
        x,y=state[10:].reshape(2,-1)
        alpha=a/m['a']
        b=k+A
        off=l-1j*alpha*mass
        om=np.sqrt(b*b+abs(off)**2)
        dx=b*x+off*y
        dy=off.conj()*x-b*y
        D=w@(om+(x.conj()*dx+y.conj()*dy).real)
        M=(w*mass)@(2*(x.conj()*y).imag+alpha*mass/om)
        J=w@(abs(x)**2-abs(y)**2+b/om)
        return D,M,J,-1j*dx/alpha,-1j*dy/alpha
    def rhs(s,state):
        a,H,phi,u,g,x1,x2,y1,y2,A=state[:10].real
        alpha=a/m['a']
        D,M,J,dx,dy=observables(state)
        r=2*RSTAR*(D+(x1*x1+x2*x2+y1*y1+y2*y2)/2+d['prior_pool'])/alpha**4
        tr=2*RSTAR*M/alpha**3
        t=phi/.0012
        e=.01272*t*t*(3-2*t)+.5*u*u+r
        j=np.interp(s,m['span'],m['incident'])
        b=95*((1e6*phi)**2+.01)**(-.1)/(1+(1e6*phi/69)**2)
        F,R=j*j,(j-b*u)**2
        Fg=2*RSTAR*m['B']*(x1*y1+x2*y2)/alpha**4
        dyn=np.array([a*H,1/a**2-2*g/a**4-(1+e)*(3*u*u+4*r-tr)-F-R,u,
                      2*b*j-(b*b+3*H)*u-6*.01272*t*(1-t)/.0012-Fg,
                      -2*a**4*((1+e+H)*F-(1+e-H)*R),3*y1/a,3*y2/a,
                      (m['B']*u-3/a)*x1,(m['B']*u-3/a)*x2,0.])/RATE
        dyn[7]-=J/alpha
        dyn[9]=y1/alpha
        return np.r_[dyn,dx,dy]
    sol=solve_ivp(rhs,(0.,2.),start,method='DOP853',rtol=2e-12,
                  atol=2e-14,t_eval=[0.,1.,2.])
    require(sol.success,'independent Dirac integration')
    short=solve(binary,m,test,stop=2)
    err=0.
    for z,row in zip(sol.y.T,short['states'],strict=True):
        D,_,J,*_=observables(z)
        err=max(err,abs(z[7].real*(m['a']/z[0].real)**2-row['electric']),
                abs(z[9].real-row['potential']),abs(D-row['D']),abs(J-row['current']))
    require(err<1e-7,'small spinor comparison')
    return float(err)


def check(doc,binary):
    summary={}
    for key,runs in doc['runs'].items():
        main=runs['main']
        for name,row in runs.items():
            errors=row['errors']
            require(errors['energy']<1e-7 and errors['dirac']<1e-7 and
                    errors['spin']<2e-11 and errors['junction']<1e-9 and
                    errors['fluid']<1e-9,'balances')
            states=row['states']
            require(len(states)==65 and all(z['s']==i and z['W']>=0 and z['D']>-1e-11
                    and z['W']+z['D']<.511 for i,z in enumerate(states)),'energy range')
            if name=='no_current':
                require(not row['zero'] and states[-1]['electric']>1.01,'current control')
            else:
                require(len(row['zero'])==1 and 51<row['zero'][0]<52 and
                        states[-1]['electric']<-.3 and
                        states[52]['D']>states[64]['D']+.04,'electric response')
                require(errors['max_abs_potential']<CONFIGS[name][1],'band edge')
            if name=='no_scalar':
                require(states[-1]['scalar_work']==0.,'scalar control')
        peak,finish=main['states'][52],main['states'][64]
        summary[key]=dict(zero=main['zero'][0],electric_64=finish['electric'],
                          matter_52=peak['D'],matter_64=finish['D'],
                          scalar_at_52=peak['scalar_work'],
                          scalar_fraction=peak['scalar_work']/peak['D'],
                          returned_fraction=1-finish['D']/peak['D'])
    def diff(a,b):
        return max(abs(z['electric']-y['electric']) for z,y in zip(a['states'],b['states']))
    variants=doc['runs']['0-16384']
    summary['electric_changes']={name:diff(variants['main'],variants[name])
                                  for name in ('time','grid','narrow','wide')}
    summary['launch_change']=max(diff(doc['runs'][f'{p}-16384']['main'],
                                      doc['runs'][f'{p}-8192']['main']) for p in (0,1))
    require(summary['launch_change']<1e-8 and summary['electric_changes']['time']<1e-6
            and summary['electric_changes']['grid']<1e-5,'refinement')
    summary['spinor_check']=direct(binary,doc['inputs']['0-16384'])
    return summary


def compare(a,b,path='root'):
    if isinstance(a,dict):
        require(a.keys()==b.keys(),path)
        for k in a:
            compare(a[k],b[k],path+'/'+k)
    elif isinstance(a,list):
        require(len(a)==len(b),path)
        for i,item in enumerate(a):
            compare(item,b[i],path+'/'+str(i))
    else:
        if '/inputs/' in path:
            tol=1e-10 if path.endswith('/mass_correction') else 1e-32
            if '/initial/x/' in path:
                tol=1e-18
            require(isclose(a,b,rel_tol=5e-7,abs_tol=tol),path)
        else:
            require(isclose(a,b,rel_tol=1e-7,abs_tol=3e-9),path)


def build(tmp):
    binary=Path(tmp)/'patch_run'
    subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-O3',
                    HERE/'patch_core.cpp','-o',binary],check=True)
    return binary


if __name__=='__main__':
    if len(sys.argv)>2:
        raise SystemExit('usage: patch.py [prepared-cloud-5-root]')
    ref=json.loads((HERE/'patch.json').read_text())
    if len(sys.argv)==2:
        archive=Path(sys.argv[1]).resolve()
        inputs={f'{p}-{n}':cross(archive,p,n) for n in (16384,8192) for p in (0,1)}
    else:
        inputs={name:dict(row) for name,row in ref['inputs'].items()}
    with TemporaryDirectory() as tmp:
        binary=build(tmp)
        actual=compute(inputs,binary)
        actual['summary']=check(actual,binary)
    compare(actual,ref)
    print(json.dumps(actual['summary'],indent=2,allow_nan=False))
    print('Verified patch runs.')
