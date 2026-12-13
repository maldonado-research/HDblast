"""Spatial quadrature, measured trajectories and independent reproducibility tests."""
import json,subprocess,sys
from pathlib import Path
from io import StringIO
from tempfile import TemporaryDirectory
import numpy as np
from scipy.special import roots_laguerre,roots_legendre
from scipy.interpolate import CubicSpline

ROOT=Path(__file__).resolve().parent
DOC=json.loads((ROOT/'base/base/input.json').read_text())
LABELS='s t a H phi u mass x3 y3 x12 y12 R3 R12 impulse flux W3 W12 D trace pairs creation work massWork K3 K12 J3 J12 energy alpha Jsq residual rejectedImpulse source negativeWork'.split()
CHECKS='balance matter projection pythagoras junction shell impulse mode3 mode12 midpoint iterations'.split()


def build(exe):
    subprocess.run(['g++','-std=c++17','-O3','-ffp-contract=off','-fno-math-errno',
                    ROOT/'waves.cpp','-o',exe],check=True)


def grid(kind,n,m):
    if kind=='cells':return np.array([[.5,1,0,1,0],[.5,-1,0,1,0]])
    x,w=roots_legendre(n)
    nodes=[]
    for t,r in zip((x+1)/2,w/2):
        b=np.sqrt(11)*t**5
        for l in range(m):
            p=np.pi*(l+.5)/m
            if kind=='pure':
                v=[0.,0.]
            elif kind in ('same','apart'):
                a=np.sqrt(2*(t if kind=='same' else 1-t))
                v=[a*np.cos(p),a*np.sin(p)]
            elif kind in ('higher','gradient'):
                g=np.sqrt(13/11)
                c=b*g*(12*t-11)
                d=12*g*2*b*np.sqrt(t*(1-t))*np.sin(p/2)
                v=[12*c/np.sqrt(168),d/np.sqrt(168)] if kind=='higher' else [2*c/np.sqrt(28),-d/np.sqrt(28)]
            else:raise ValueError(kind)
            nodes.append([r/m,*v,b,0.])
    table=np.array(nodes)
    basis=table[:,1:].reshape(-1,2,2)
    gram=np.einsum('r,rij,rkj->ik',table[:,0],basis,basis)
    if not np.allclose(gram,np.diag([float(kind!='pure'),1]),atol=1e-13,rtol=0):
        raise ArithmeticError(gram)
    return table


def solve(exe,pulse=0,kind='same',f=.001,step=96,n=16,m=6,order=0,angles=2,
          source=16384,stop=745008,cut=1e-35):
    entry=DOC['inputs'][f'{pulse}-{source}']
    c=entry['crossings']['contact']
    inc=np.array(entry['incident'])
    a=np.sqrt((1-f)*1e-35) if kind in ('same','apart','cells') else 0.
    b=np.sqrt(f*1e-35)
    cells=grid(kind,n,m)
    trans=[[0.,1.,0.]]
    if order:
        z,w=roots_laguerre(order)
        trans=[[zi,wi/angles,np.cos(np.pi*(l+.5)/angles)]
               for zi,wi in zip(z,w) for l in range(angles)]
    buf=StringIO()
    mode={'higher':14,'gradient':0}.get(kind,3)
    print(DOC['rate'],entry['B'],DOC['mu'],c['a'],step,cut,stop,mode,file=buf)
    print(c['a'],c['H'],c['phi'],c['u'],c['mass'],a,0,b,0,file=buf)
    print(len(inc),len(trans),len(cells),file=buf)
    for ary in [inc,np.array(trans),cells]:
        np.savetxt(buf,ary,fmt='%.17g')
    p=subprocess.run([exe],input=buf.getvalue(),capture_output=True,text=True)
    if p.returncode:raise RuntimeError(p.stderr)
    arr=np.loadtxt(StringIO(p.stdout))
    if not np.all(np.isfinite(arr)) or arr.shape[1]!=len(LABELS):
        raise ArithmeticError('finite rows')
    stats=dict(zip(CHECKS,map(float,p.stderr.split()),strict=True))
    return arr,stats


def cases():
    jobs={}
    for i in range(2):
        for kind in ['same','apart']:
            def add(key,**opts):
                jobs[key+kind+str(i)]=dict(pulse=i,kind=kind,**opts)
            add('')
            add('main',step=48,n=24,m=8)
            add('time',step=24,n=16,m=6)
            add('mid',step=48,n=16,m=6)
            add('space',step=96,n=32,m=12)
            add('width',step=96,n=16,m=6,order=1)
            add('trans',step=96,n=16,m=6,order=2,angles=4,stop=558000)
            add('input',step=96,n=16,m=6,source=8192,cut=1e-42)
        for key,f in [('small',.001),('full',1)]:
            jobs[key+str(i)]=dict(pulse=i,kind='pure',n=24,m=1,f=f,step=24,stop=498000)
            jobs['wide'+key+str(i)]=dict(pulse=i,kind='pure',n=24,m=1,f=f,step=24,
                order=6,angles=1,stop=484008 if f<1 else 440000)
        for kind in ['higher','gradient']:
            for key,n,m,h in [('coarse',16,6,96),('main',24,8,48),('fine',32,12,24)]:
                jobs[key+kind+str(i)]=dict(pulse=i,kind=kind,n=n,m=m,step=h,stop=493008)
        jobs['cells'+str(i)]=dict(pulse=i,kind='cells',step=24,order=6,angles=1,cut=1e-38)
    return jobs


def group(key,opts):
    kind=opts['kind']
    if kind in ['pure','cells']:return 'controls'
    if kind in ['gradient','higher']:return kind
    if key.startswith('time'):return 'time'+key[-1]
    if key.startswith('main') or key.startswith('mid'):return 'primary'+key[-1]
    return 'variation'+key[-1]


def need(ok,x):
    if not ok:raise ArithmeticError(x)


def analyze(tag,opts,a,err):
    d=dict(zip(LABELS,a.T))
    need(max(err[k] for k in CHECKS[:-1])<2e-9 and err['iterations']<21,'balance '+tag)
    need(np.max(d['H'])<0 and np.all(d['u'][d['s']>=300000]>.118),'shell')
    s=d['s']
    curve=CubicSpline(s,a)
    y=d['y12']
    b=d['y3']
    k=d['K3']
    energy=DOC['epsilon']*(d['D']+d['W3']+d['W12'])/d['alpha']**4
    need(max(energy)<1e-24,'density')
    def state(t):
        return dict(zip(LABELS,map(float,curve(t))))
    t_peak=CubicSpline(s,y).derivative().roots(extrapolate=False)
    t_peak=t_peak[t_peak>s[np.argmax(y>.001)]]
    pp=float(t_peak[0])
    dp=float(t_peak[1])
    peak=state(pp)
    dip=state(dp)
    arr=np.vstack([curve(pp),a[(s>pp)&(s<dp)],curve(dp)])
    window=dict(zip(LABELS,arr.T))
    g=window['u']*window['alpha']*DOC['inputs'][tag[-1]+'-16384']['B']/DOC['rate']
    between=dict(ming=float(min(g)),maxg=float(max(g)),minalpha=float(min(window['alpha'])),
                 maxalpha=float(max(window['alpha'])))
    if opts['kind']=='pure':
        # Exact spatial supremum for this normalized profile.
        fit=CubicSpline(s,np.sqrt(11)*y/d['alpha']**2)
        pt=fit.derivative().roots(extrapolate=False)
        between['maxLocal']=float(max(fit(pt[pt<=dp])))
        need(np.min(y[(s>48)&(s<dp)])>=0,'short wave sign')
    ts=[470400,525600,650936.388 if tag[-1]=='0' else 687314.184,705360]
    selected={str(round(t)):state(t) for t in ts if t<s[-1]}
    i=np.argmin(k)
    values=dict(options=opts,peak=peak,dip=dip,between=between,end=state(s[-1]),checks=err,
                checkpoints=selected,minWork=float(k[i]),minAt=int(s[i]),
                maxDensity=float(max(energy)),maxFirst=float(max(abs(b))),
                crossRate=float(np.max(abs(b[:-1]*y[1:]-y[:-1]*b[1:])/np.diff(s))),
                peakResidual=peak['residual']/peak['Jsq'])
    if opts['kind'] in ('same','apart'):
        need(peak['Jsq']>0,'generated current')
        if opts['kind']=='same':
            roots=CubicSpline(s,b).roots(extrapolate=False)
            zero=float(min(roots[roots>4e5]))
            values['longZero']=zero
            # Currents are centered on the preceding step.
            need(np.all(y[(s>=400000)&(s<=525600)]>0),"short sign")
            values['currentAtZero']=float(CubicSpline(.5*(s[1:]+s[:-1]),d['J3'][1:])(zero))
            need(values['currentAtZero']>0 and selected['470400']['K3']<0,'same test')
        else:
            need(selected['470400']['K3']>0,'apart test')
        if tag.startswith('main'):
            idx=np.flatnonzero(s==525600)[0]
            z=d['alpha'][:idx+1]
            values['weighted']=float(z[-1]*k[idx]-np.trapezoid(k[:idx+1],z))
            birth=np.flatnonzero(d['pairs']>0)[0]
            values['firstBirthMid']=float(.5*(s[birth]+s[birth-1]))
            need(min(y[birth-1:idx+1])>0 and s[birth]<450000,'short sign since first birth')
            files=np.load(ROOT/'paths.npz')
            columns=files['labels']
            samples=np.column_stack([d[q] for q in columns])
            pick=np.unique(np.r_[np.arange(0,len(s),5),len(s)-1])
            need(np.allclose(samples[pick],files[tag],atol=3e-11,rtol=1e-7),'paths '+tag)
    return values


def compare(x,y,key):
    if isinstance(y,dict):
        need(x.keys()==y.keys(),key)
        for k in y:compare(x[k],y[k],key+'/'+k)
    elif isinstance(y,float):
        tol=1e-18+2e-6*abs(y)
        if '/checks/' in key or key.endswith('/massWork'):tol=2e-9
        if key.endswith('/s') or key.endswith('/longZero'):tol=.003
        if key.endswith('/source'):tol=1e-16
        need(abs(x-y)<=tol,(key,x,y))
    else:need(x==y,key)


if __name__=='__main__':
    reference=json.loads((ROOT/'results.json').read_text())
    jobs=cases()
    need(set(jobs)==set(reference),'all trajectories')
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/'sphere'
        build(exe)
        selected=[k for k,o in jobs.items() if not sys.argv[1:] or group(k,o) in sys.argv[1:]]
        need(len(selected),'case selection')
        for key in selected:
            actual=analyze(key,jobs[key],*solve(exe,**jobs[key]))
            compare(actual,reference[key],key)
            print('Verified',key,flush=True)
