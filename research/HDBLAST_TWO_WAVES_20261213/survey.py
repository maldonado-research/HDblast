"""Two modes with a common source and the local current projected by its work."""
import json
from pathlib import Path
import numpy as np
from scipy.special import roots_laguerre,roots_legendre
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
import subprocess,sys
from tempfile import TemporaryDirectory
from io import StringIO

ROOT=Path(__file__).resolve().parent
DOC=json.loads((ROOT/'base/base/input.json').read_text())
RATE=DOC['rate']
EPS=DOC['epsilon']
LABELS='s t a H phi u mass x3 y3 x12 y12 R3 R12 impulse flux W3 W12 D PL PT trace pairs creation work massWork K3 K12 J3 J12 birth3 birth12 slope3 slope12 energy alpha du'.split()
CHECKS='balance matter projection stress junction shell impulse modal3 modal12 iteration'.split()


def build(exe):
    subprocess.run(['g++','-std=c++17','-O3','-ffp-contract=off','-fno-math-errno',
                    ROOT/'waves.cpp','-o',exe],check=True)


def solve(exe,pulse=0,f=.001,zeta=1.,step=24.,order=6,n=16384,stop=740000.,
          cut=1e-38,kind='mixed',points=0):
    entry=DOC['inputs'][f'{pulse}-{n}']
    c=entry['crossings']['contact']
    inc=np.array(entry['incident'])
    x3=np.sqrt((1-f)*1e-35)
    x12=np.sqrt(f*1e-35)
    beyond={'neutral':1,'continue':40,'empty':-40}.get(kind,0)
    if kind in ['mixed','continue','empty']:cells=[[.5,1.,zeta],[.5,1.,-zeta]]
    elif kind in ['neutral','long']: cells=[[1.,1.,0.]]
    elif kind=='off':cells=[[1.,0.,0.]]
    elif kind in ['pure','profile']:
        x3=0.
        if kind=='pure':cells=[[1.,0.,1.]]
        else:
            t,r=roots_legendre(points)
            cells=np.column_stack([r/2,np.zeros(points),np.sqrt(11)*((t+1)/2)**5])
    else:raise ValueError(kind)
    cells=np.array(cells)
    buf=StringIO()
    print(RATE,entry['B'],DOC['mu'],c['a'],step,cut,stop,int(beyond),file=buf)
    print(c['a'],c['H'],c['phi'],c['u'],c['mass'],x3,0,x12,0,file=buf)
    print(len(inc),order,len(cells),file=buf)
    for ary in [inc,np.array(roots_laguerre(order)).T,cells]:
        np.savetxt(buf,ary,fmt='%.17g')
    p=subprocess.run([exe],input=buf.getvalue(),capture_output=True,text=True)
    if p.returncode:raise RuntimeError(p.stderr)
    arr=np.loadtxt(StringIO(p.stdout))
    if not np.all(np.isfinite(arr)) or arr.shape[1]!=len(LABELS)+4*len(cells):
        raise ArithmeticError('finite rows')
    tags=CHECKS+[f'{k}{i}' for i in range(len(cells)) for k in ['first','rev','nodes']]
    stats=dict(zip(tags,map(float,p.stderr.split()),strict=True))
    return arr,stats,cells


def cases():
    jobs={}
    for i in range(2):
        def add(key,**opts):
            jobs[key+str(i)]=dict(pulse=i,**opts)
        for key,h in [('mix',24),('fine',12),('coarse',48)]:
            add(key,step=h,stop=770000)
        add('neu',kind='neutral',step=24,stop=770000)
        add('nf',kind='neutral',step=12,stop=770000)
        add('off',kind='off',step=24,stop=770000)
        add('long',kind='long',f=0,step=12,stop=770000)
        add('full',kind='pure',f=1,step=12,stop=450000)
        add('reduced',kind='pure',step=12,stop=490000)
        add('launch',n=8192,step=24,stop=770000)
        add('order',step=24,order=10,cut=1e-43,stop=770000)
        for n in (8,16,24):
            add('shape'+str(n),kind='profile',points=n,step=24,f=1,stop=440000)
        for j,z in enumerate([.1,.3]):
            add('weak'+str(j),zeta=z,step=24,stop=530000)
        for j,f in enumerate([1.e-6,.5]):
            add('split'+str(j),f=f,step=24,stop=530000)
        for key,kind,h in [('cross','continue',24),('forget','empty',24),('crfine','continue',12)]:
            add(key,kind=kind,step=h,stop=745008.)
    return jobs


GROUPS={
    'mix':['mix','coarse','launch'],
    'step':['fine'],
    'transverse':['order'],
    'control':['neu','nf','off','long'],
    'single':['full','reduced','shape8','shape16','shape24'],
    'sensitivity':['weak0','weak1','split0','split1'],
    'later':['cross','forget'],
    'later0':['crfine0'],'later1':['crfine1']
}


def need(condition,reason):
    if not condition:
        raise ArithmeticError(reason)


def analyze(tag,opts,arr,stats,cells):
    kind=opts.get('kind','mixed')
    label=tag[:-1]
    data=dict(zip(LABELS,arr.T))
    s=data['s']
    alpha=data['alpha']
    y=arr[:,[8,10]]
    power=EPS*(data['W3']+data['W12']+data['D'])/alpha**4
    need(np.all(np.diff(s)>0) and np.max(data['H'])<0,'contracting branch')
    need(all(stats[k]<3e-10 for k in CHECKS),'balance '+tag)
    need(np.all(data['D']+2e-13>=data['PL']),'pressure')
    need(np.all(data['PL']-data['PT']+2e-13>=data['D']-1.5*data['creation']),'stress')
    def point(t):
        i=np.searchsorted(s,t)
        sl=slice(max(0,i-4),i+4)
        row=CubicSpline(s[sl],arr[sl,:len(LABELS)])(t)
        d=dict(zip(LABELS,map(float,row)))
        d['r12']=EPS*d['W12']/d['alpha']**4
        d['density']=d['r12']+EPS*(d['W3']+d['D'])/d['alpha']**4
        d['crest']=d['phi']/.0012
        return d
    changes=[]
    # For a single smooth harmonic report its exact spatial supremum.
    projections=cells[:,1:] if kind!='profile' else np.array([[0.,np.sqrt(11.)]])
    series=[]
    for r,h in enumerate(projections):
        field=y@h/alpha**2
        if not field.any():continue
        fit=CubicSpline(s,field)
        active=np.where(abs(field)>=.001)[0]
        need(len(active)>0,tag+' no field')
        start=s[active[0]]
        zeros=fit.roots(extrapolate=False)
        zeros=[float(z) for z in zeros if z>=start]
        changes.extend(zeros)
        verts=fit.derivative().roots(extrapolate=False)
        extrema=[]
        for t in verts[verts>=start]:
            F=float(fit(t))
            top=F*fit(t,2)<0
            extrema.append(dict(s=float(t),electric=F,peak=bool(top)))
        series.append(dict(zeros=zeros,extrema=extrema,maxE=float(abs(field).max())))
    if data['u'][-1]<=0:
        end=brentq(CubicSpline(s,data['u']),s[-2],s[-1])
        event='turn'
    elif changes and min(changes)>=s[-2]:
        end=min(changes)
        event='zero'
    else:
        need(s[-1]==opts['stop'],tag+' incomplete')
        end=s[-1]
        event='limit'
    last=point(end)
    ans=dict(options=opts,event=event,end=last,local=series,checks=stats,maxDensity=float(power.max()))
    if series:
        first=series[0]['extrema']
        for key,val in zip(['peak','dip'],first):
            d=point(val['s'])
            d['electric']=val['electric']
            ans[key]={k:d[k] for k in 's electric u y3 y12 alpha D pairs W3 W12'.split()}
    if label in ('mix','coarse','fine','order','launch'):
        need(event=='zero' and len(series[1]['zeros'])==1 and not series[0]['zeros'],'first local zero')
        need(last['K3']<0<last['K12'] and last['work']>0,'work signs')
        need(max(v['maxE'] for v in series)<.04601,'local bound')
        for i,sign in enumerate([1,-1]):
            amp=y@projections[i]
            j=arr[:,len(LABELS)+4*i+2:len(LABELS)+4*i+4].sum(axis=1)
            ok=(s>=stats['first'+str(i)]) & (s<end)
            need(np.all(amp[ok]*sign>0) and np.all(sign*j[ok]>=0),'local work')
        roots=CubicSpline(s,data['y3']).roots(extrapolate=False)
        z=max(r for r in roots if r<end and r>400000 and
              np.interp(r+1,s,data['y3'])<0)
        d=point(z)
        lo=np.searchsorted(s,z)-1
        current=data['J3']+data['birth3']
        need(current[lo:lo+2].min()>0,'odd response test')
        ans['odd']=dict(s=float(z),y12=d['y12'],J3=d['J3']+d['birth3'],
                        left=float(current[lo]),right=float(current[lo+1]))
        ans['fraction']=-last['K3']/last['W3']
    if kind in ('continue','empty'):
        need(event=='limit' and changes and end>742136,'extension')
        ans['deadline']=point(735996.)
        ref=json.loads((ROOT/'neutral.json').read_text())['main'+tag[-1]][7]['end']
        ans['atTurn']=point(ref['s'])
    if label in ('fine','nf','crfine','full','shape24'):
        times=np.arange(0,end,1200.)
        if label=='nf':
            times=np.unique(np.r_[times,np.arange(710000,end,150.)])
        times=np.r_[times,end]
        names='s u phi y3 y12 K3 R3 W3 D alpha'.split()
        out=np.array([arr[:,LABELS.index(k)] for k in names]+[power]).T
        ans['curves']=dict(keys=names+['density'],values=CubicSpline(s,out)(times).tolist())
    return ans


def compare(a,b,path):
    if isinstance(b,dict):
        need(a.keys()==b.keys(),path)
        for key in b:compare(a[key],b[key],path+'/'+key)
    elif isinstance(b,list):
        if path.endswith('/values'):
            need(np.allclose(a,b,atol=3e-9,rtol=3e-5),path)
        else:
            need(len(a)==len(b),path)
            for x,y in zip(a,b):compare(x,y,path)
    elif isinstance(b,float):
        tol=3e-6*abs(b)+2e-12
        if '/checks/' in path:tol=3e-10
        if path.endswith('/s'):tol=.025
        if path.endswith('/y12') and 'long' in path:tol=1e-15
        need(abs(a-b)<=tol,f'{path} {a} vs {b}')
    else:need(a==b,path)


if __name__=='__main__':
    jobs=cases()
    reference=json.loads((ROOT/'results.json').read_text())
    selected=[p+str(i) for g,v in GROUPS.items() if not sys.argv[1:] or g in sys.argv[1:]
              for p in v for i in (range(2) if g not in ('later0','later1') else [''])]
    need(selected and set(jobs)==set(reference),'cases')
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/'waves'
        build(exe)
        for key in selected:
            actual=analyze(key,jobs[key],*solve(exe,**jobs[key]))
            compare(actual,reference[key],key)
            print('Passed',key,flush=True)
