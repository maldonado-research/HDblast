"""Recompute the projected shell, collisionless cohorts and work checks."""
import json
from math import pi,sqrt
from pathlib import Path
from tempfile import TemporaryDirectory
from io import StringIO
import subprocess,sys
import numpy as np
from scipy.special import roots_laguerre
from scipy.interpolate import CubicHermiteSpline
from scipy.optimize import brentq
ROOT=Path(__file__).resolve().parent
DOC=json.loads((ROOT/'input.json').read_text())
LABELS='s t a H phi u x y x2 y2 potential wave D pairs J Jbirth PL PT mass_trace creation acceleration roll compression du_over_eps drive electric slope'.split()
CHECKS='energy particle junction stress iteration slope_above_01 max_orthogonal_y steps nodes first_kept'.split()
Q=.303
RATE=DOC['rate']
MU=DOC['mu']


def require(ok,msg):
    if not ok:raise ArithmeticError(msg)


def compile_cpp(exe):
    subprocess.run(['g++','-std=c++17','-O3','-ffp-contract=off','-fno-math-errno',
                    ROOT/'model.cpp','-o',exe],check=True)


def run(exe,pulse=0,n=16384,init='magnetic',step=16,order=6,mass=1.,source=1.,cut=1e-38,constant=0.):
    entry=DOC['inputs'][f'{pulse}-{n}']
    c=entry['crossings'][init if init.isnumeric() else 'contact']
    a0,z0,t0=c['a'],c['prior_pool'],c['t']
    x,y=c['x'][0],c['y'][0]
    x2,y2=c['x'][1],c['y'][1]
    if init=='magnetic':
        x=sqrt(1e-35);y=x2=y2=0.
    if init=='split':
        x,y,x2,y2=-x2,y2,x,y
    if constant:a0=4.7
    inc=np.array(entry['incident'])
    end=RATE*(inc[-1,0]-t0)
    if constant:end=2.8e6
    buf=StringIO()
    print(RATE,entry['B'],MU*mass,source*Q**2/(2*pi**3),a0,z0,t0,constant,step,cut,end,file=buf)
    print(a0,c['H'] if not constant else 0,c['phi'],c['u'],c['mass'],x,y,x2,y2,file=buf)
    print(len(inc),order,file=buf)
    np.savetxt(buf,inc,fmt='%.17g')
    np.savetxt(buf,np.array(roots_laguerre(order)).T,fmt='%.17g')
    p=subprocess.run([exe],input=buf.getvalue(),capture_output=True,text=True)
    if p.returncode:raise RuntimeError(p.stderr)
    stats=dict(zip(CHECKS,map(float,p.stderr.split()),strict=True))
    arr=np.loadtxt(StringIO(p.stdout))
    require(np.isfinite(arr).all() and arr.shape[1]==len(LABELS),'finite rows')
    return arr,stats


def row(arr):
    return dict(zip(LABELS,arr.tolist(),strict=True))


def stats(arr,checks,options):
    s,e,d=arr[:,0],arr[:,-2],arr[:,-1]
    def hermite(i,turn):
        z=s[i:i+2]
        h=CubicHermiteSpline(z,e[i:i+2],d[i:i+2])
        root=brentq(h.derivative() if turn else h,*z)
        out=arr[i]+(root-z[0])/(z[1]-z[0])*(arr[i+1]-arr[i])
        out[-2]=h(root);out[-1]=h(root,1)
        return row(out)
    peak=None
    if options.get('source')==0:
        kind='control'
        last=row(arr[-1])
    else:
        k=np.flatnonzero((d[:-1]>0)&(d[1:]<=0)&(e[1:]>.0001))
        require(len(k)==1,'first peak')
        peak=hermite(k[0],True)
        if e[-1]<=0:
            last=hermite(len(s)-2,False)
            kind='zero'
        elif d[-1]>=0 and d[-2]<0:
            last=hermite(len(s)-2,True)
            kind='minimum'
        else:raise ArithmeticError('no event')
    def values(col,at):
        return [float(np.interp(at,col,f)) for f in arr.T]
    # Common times relative to the first peak, and a locator on the rising side.
    samples=[]
    scale=peak['s'] if peak else s[-1]
    for ds in range(-90000,180001,1000):
        t=scale+ds
        if 0<=t<=last['s']:
            samples.append([ds,*values(s,t)])
    cross={}
    for level in [.001,.01,.02,.03,.04,.05,.1]:
        k=np.flatnonzero(e>=level)
        if len(k):
            i=k[0]
            t=np.interp(level,e[i-1:i+1],s[i-1:i+1])
            cross[str(level)]=float(np.interp(t,s,arr[:,1]))
    fixed=[]
    if options.get('constant'):
        pot=arr[:,10]
        for A in (400,800,1200,1600,2000,2300):
            if A<=pot[-1]:fixed.append(values(pot,A))
    return dict(options=options,kind=kind,peak=peak,end=last,checks=checks,
                times=cross,samples=samples,fixed=fixed)


def cases():
    tests={}
    for pulse in (0,1):
        for n in (8192,16384):
            tests[f'fresh{pulse}-{n}']=dict(pulse=pulse,n=n,step=12)
        for start in ['split','37','35','33','31']:
            tests[f'{start}-{pulse}']=dict(pulse=pulse,init=start,step=16)
        tests[f'noCurrent{pulse}']=dict(pulse=pulse,source=0.,step=12)
    static=(DOC['inputs']['0-16384']['B']*.156-3/4.7)/RATE
    tests.update(coarse=dict(step=24), fine=dict(step=6), transverse=dict(step=12,order=12),
                 keepSmall=dict(step=12,cut=1e-65), halfRate=dict(step=16,source=.5),
                 twiceRate=dict(step=16,source=2.), light=dict(step=16,mass=.5),
                 heavy=dict(step=16,mass=1.5), fixed=dict(step=12,constant=static),
                 fixedFine=dict(step=6,constant=static), test=dict(step=12,constant=.5),
                 testFine=dict(step=6,constant=.5), delayedFine=dict(init='33',step=8))
    return tests


def check(key,new,record):
    # Test dynamics independently of comparison with archived values.
    c=new['checks']
    require(c['energy']<3e-14 and c['particle']<3e-14 and c['stress']<3e-14
            and c['junction']<1.e-11 and c['iteration']<1.e-14,key+' invariants')
    end,peak=new['end'],new['peak']
    # The pressure bound holds for each cohort and for positive mixtures.
    for state in [end,peak,*[dict(zip(LABELS,r[1:],strict=True)) for r in new['samples']]]:
        if state is None:continue
        gap=state['D']-state['PL']
        require(-3e-14<=gap<=state['creation']+3e-14,key+' transverse energy')
        require(state['PL']-state['PT']>=state['D']-1.5*state['creation']-3e-14,
                key+' pressure difference')
    if key.startswith('noCurrent'):
        require(end['D']==0 and end['electric']>.1 and peak is None,key)
    else:
        require(0<peak['electric']<.1 and peak['t']<end['t'] and end['D']>0,key)
        require(end['creation']>0 and end['acceleration']>end['creation'],key)
        if key.startswith(('test','fixed')):
            require(new['kind']=='minimum' and end['electric']>5e-5,key)
        else:
            require(new['kind']=='zero' and end['slope']<0 and abs(end['electric'])<1e-12,key)
    for label in ('kind','options'):
        require(new[label]==record[label],key+'/'+label)
    for label in ('times','peak','end'):
        x,y=new[label],record[label]
        if x is None:
            require(y is None,key+'/'+label)
            continue
        require(x.keys()==y.keys(),key+'/'+label)
        for k in x:
            if not np.isclose(x[k],y[k],rtol=3e-7,atol=5e-12):
                raise ArithmeticError((key,label,k,x[k],y[k]))
    for label in ('fixed','samples'):
        np.testing.assert_allclose(new[label],record[label],rtol=3e-7,atol=5e-12,
                                   err_msg=key+'/'+label)
    for k in ['max_orthogonal_y','slope_above_01','steps','nodes','first_kept']:
        require(np.isclose(c[k],record['checks'][k],rtol=1e-6,atol=1e-16),key+'/'+k)


def crosscheck(data):
    for k in ('fresh0-16384','fresh1-16384'):
        r=data[k]
        p,y=r['peak'],r['end']
        require(.03188<p['electric']<.03191 and y['PL']/y['D']>.99999,k)
        require(y['PT']/y['D']<2e-8 and .00044<y['creation']/y['D']<.00046,k)
        require(data['noCurrent'+k[5]]['times']['0.1']<.0016,k)
    for key in ('fresh0-16384','transverse','keepSmall'):
        z=data[key]
        require(abs(z['peak']['electric']-data['fine']['peak']['electric'])<4e-9,key)
    checkrow=data['testFine']
    other=json.loads((ROOT/'validate.json').read_text())[-1]
    for rowname,tag in [('peak','peak'),('end','min')]:
        r=checkrow[rowname]
        require(abs(r['electric']-other[tag+'_y'])<1.e-9,tag+' field')
        require(abs(r['potential']-other[tag+'_A'])<.003,tag+' potential')
    for entry in checkrow['fixed']:
        r=dict(zip(LABELS,entry))
        base=next(x for x in other['rows'] if x['A']==r['potential'])
        for k,name,delta in [('y','y',2e-9),('J','J',3e-11),('Jbirth','birth',1e-15),
                             ('D','matter',3e-11)]:
            require(abs(base[name]-r[k])<delta,(name,r['potential']))
    print('Compared both methods and refinement cases.')


GROUPS={
    'shell':list(cases())[:16],
    'changes':['coarse','fine','transverse','keepSmall','halfRate','twiceRate','light',
               'heavy','delayedFine'],
    'constant':['fixed','fixedFine','test'],
    'integral':['testFine'],
}


if __name__=='__main__':
    archive=json.loads((ROOT/'runs.json').read_text())
    tests=cases()
    data=archive['runs']
    require(archive['labels']==LABELS and tests.keys()==data.keys(),'archive')
    require(sorted(sum(GROUPS.values(),[]))==sorted(tests),'coverage')
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/'kinetic'
        compile_cpp(exe)
        for group in sys.argv[1:] or GROUPS:
            for name in GROUPS[group]:
                fresh=stats(*run(exe,**tests[name]),tests[name])
                check(name,fresh,data[name])
                data[name]=fresh
                print('Reproduced',name,flush=True)
    crosscheck(data)
