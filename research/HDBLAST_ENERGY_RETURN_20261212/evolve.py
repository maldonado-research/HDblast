"""Continue the two incoming populations through the first negative lobe."""
from pathlib import Path
from io import StringIO
from tempfile import TemporaryDirectory
from math import pi
import json
import subprocess
import sys
import numpy as np
from scipy.special import roots_laguerre

ROOT=Path(__file__).resolve().parent
DOC=json.loads((ROOT/'base/input.json').read_text())
LABELS='s t a H phi u x y x2 y2 potential wave D pairs J Jbirth PL PT mass_trace creation acceleration roll compression du_over_eps drive electric slope oldD oldJ'.split()
CHECKS='energy particle junction stress iteration steps nodes first_kept'.split()
def col(arr,name):
    return arr[:,LABELS.index(name)]

def compile_cpp(exe):
    subprocess.run(['g++','-std=c++17','-O3','-ffp-contract=off','-fno-math-errno',
                    ROOT/'return.cpp','-o',exe],check=True)

def run(exe,pulse,step=12,rule=2,order=6,n=16384,start=None,cut=1e-38):
    if start is None:
        births=np.load(ROOT/f'birth{pulse}.npy')
        initial=json.loads((ROOT/f'zero{pulse}.json').read_text())
    else:
        births,initial=start
    c=initial
    a,H,phi,u,x=[c[k] for k in ['a','H','phi','u','x']]
    v=phi/.0012
    e=.01272*v*v*(3-2*v)+.5*u*u+2e-25*(.5*x*x+c['D'])/c['alpha']**4
    mass=a**4*(H**2+a**-2-e*(2+e))
    inc=np.array(DOC['inputs'][f'{pulse}-{n}']['incident'])
    buf=StringIO()
    print(c['rate'],c['B'],c['mu'],.303**2/(2*pi**3),c['a0'],0.,c['t'],step,cut,240000,file=buf)
    print(a,H,phi,u,mass,x,0,0,0,file=buf)
    print(len(inc),order,file=buf)
    np.savetxt(buf,inc,fmt='%.17g')
    np.savetxt(buf,np.array(roots_laguerre(order)).T,fmt='%.17g')
    print(rule,c['potential'],len(births),file=buf)
    np.savetxt(buf,births,fmt='%.17g')
    p=subprocess.run([exe],input=buf.getvalue(),capture_output=True,text=True)
    if p.returncode:raise RuntimeError(p.stderr)
    stats=dict(zip(CHECKS,map(float,p.stderr.split()),strict=True))
    arr=np.loadtxt(StringIO(p.stdout))
    if not np.isfinite(arr).all() or arr.shape[1]!=len(LABELS):raise ArithmeticError('finite rows')
    return arr,stats


def cases():
    return {f'{key}{i}':dict(pulse=i,**args) for i in (0,1) for key,args in [
        ('primary',{}),('dilute',dict(rule=1)),('old',dict(rule=0)),
        ('coarse',dict(step=24)),('fine',dict(step=6)),('nodes',dict(order=12)),
        ('earlier',dict(cut=1e-60)),('joint',dict(step=6,rebuild=True)),
        ('launch',dict(n=8192,rebuild=True))]}


def analyze(arr,c,opts):
    from scipy.interpolate import CubicHermiteSpline,CubicSpline
    from scipy.optimize import brentq
    z=arr[0]
    D0=z[LABELS.index('D')]
    def field(k):return col(arr,k)
    s=field('s')
    total=field('J')+field('Jbirth')
    e=field('electric')
    de=field('slope')
    potential=field('potential')
    interp=CubicSpline(s,arr)
    electric=CubicHermiteSpline(s,e,de)
    def state(t):
        row=dict(zip(LABELS,interp(t).tolist(),strict=True))
        row['electric']=float(electric(t))
        row['slope']=float(electric(t,1))
        row['current']=row['J']+row['Jbirth']
        row['returned']=-(row['creation']+row['acceleration'])/D0
        row['scalar']=-row['roll']/D0
        row['stored']=(row['wave']-field('wave')[0])/D0
        row['residual']=row['D']/D0
        row['anisotropy']=(row['PL']-row['PT'])/row['D']
        return row
    def hit(values,f):
        idx=np.where((values[:-1]>0)&(values[1:]<=0))[0]
        if len(idx)!=1: raise ValueError(('unexpected events',idx))
        j=int(idx[0])
        return brentq(f,s[j],s[j+1])
    lo=hit(-de,electric.derivative())
    best=hit(total,CubicSpline(s,total))
    end=hit(-e,electric)
    old=hit(field('oldJ'),CubicSpline(s,field('oldJ')))
    if not 0<lo<best<=old+1.e-5<end:raise ArithmeticError('event order')
    ret=-(field('creation')+field('acceleration'))/D0
    half=hit(.5-ret,CubicSpline(s,.5-ret))
    alpha=field('a')/DOC['inputs'][f"{opts['pulse']}-16384"]['crossings']['contact']['a']
    delta=-np.diff(potential)
    # Include the full final bracketing step in the conservative mesh checks.
    c.update(min_u=float(min(field('u'))),max_u=float(max(field('u'))),
             maxH=float(max(abs(field('H')))),min_alpha=float(min(alpha)),
             maxabs_y=float(max(abs(field('y')))),max_jump=float(max(delta)),
             travel=float(potential[0]-min(potential)),
             gap=float(min((field('PL')-field('PT'))/field('D'))))
    if not (max(c[k] for k in ('energy','stress','particle','iteration'))<1e-13
            and c['junction']<1e-11 and c['min_u']>.151 and c['max_u']<.156
            and c['maxH']<.02 and c['min_alpha']>.999 and np.all(np.diff(alpha)<0)
            and c['max_jump']<.8 and (opts.get('rule',2)==0 or c['travel']<800) and c['gap']>.99990):
        raise ArithmeticError(('budget or domain',c))
    if opts.get('rule',2)!=0 and c['maxabs_y']>=.029:raise ArithmeticError('reverse field')
    result=dict(options=opts,checks=c)
    for name,t in [('start',0),('half',half),('trough',lo),('current_zero',best),('old_zero',old),('end',end)]:
        r=state(t)
        if abs(r['returned']-r['scalar']-r['stored'])>1e-11:raise ArithmeticError('returned work')
        if abs(1-r['returned']+r['compression']/D0-r['residual'])>1e-11:raise ArithmeticError('partition')
        result[name]=r
    if not .84<result['current_zero']['returned']<.89 or not .77<result['end']['returned']<.82:
        raise ArithmeticError('energy return')
    result['samples']=[state(t) for t in np.arange(0,end,500.)]
    return result


def compute(exe,options):
    params=options.copy()
    if params.pop('rebuild',False):
        import os
        sys.path.insert(0,str(ROOT))
        import extract
        with TemporaryDirectory() as tmp:
            d=Path(tmp)
            last=Path.cwd()
            try:
                os.chdir(d)
                extract.compile_to(d)
                start=extract.extract(d,params['pulse'],step=params.get('step',12),n=params.get('n',16384))
            finally:
                os.chdir(last)
        params.update(start=start[:2])
    return analyze(*run(exe,**params),options)


def compare(a,b,key='result'):
    if isinstance(a,dict):
        if a.keys()!=b.keys():raise ValueError(key)
        for k in a:compare(a[k],b[k],key+'/'+k)
    elif isinstance(a,list):
        if len(a)!=len(b):raise ValueError(key)
        for i,(x,y) in enumerate(zip(a,b)): compare(x,y,f'{key}/{i}')
    elif abs(a-b)>1e-11+abs(b)*1e-6:raise ArithmeticError((key,a,b))


GROUPS={
    'baseline':['primary','dilute','old'],
    'step':['coarse','fine','earlier'],
    'nodes':['nodes','launch'],
    'joint':['joint']
}

if __name__=='__main__':
    group=sys.argv[1]
    data={} if '--write' in sys.argv else json.loads((ROOT/'results.json').read_text())
    opts=cases()
    if set(opts)!={f'{name}{i}' for g in GROUPS.values() for name in g for i in (0,1)}:
        raise ValueError('coverage')
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/'run'
        compile_cpp(exe)
        for i in (0,1):
            for prefix in GROUPS[group]:
                k=prefix+str(i)
                a=compute(exe,opts[k])
                if '--write' in sys.argv:data[k]=a
                else:compare(a,data[k],k)
                print(k,a['trough']['electric'],a['current_zero']['returned'],
                      a['end']['returned'],a['end']['s'],flush=True)
    if '--write' in sys.argv:
        (ROOT/(group+'.json')).write_text(json.dumps(data,separators=(',',':'))+'\n')
