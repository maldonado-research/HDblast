"""Solve and check the response equations in response.md."""
import json,sys,io
import subprocess
from tempfile import TemporaryDirectory
import numpy as np
from pathlib import Path
from scipy.interpolate import CubicSpline
from scipy.special import roots_legendre,roots_laguerre

ROOT=Path(__file__).resolve().parent
DOC=json.loads((ROOT/'base/base/input.json').read_text())
KEY='s a H m phi u A y B0 w0 B1 w1 K0 K1 R0 R1 T0 T1 KS RS U0 U1 E0 E1 D0 D1 J L0 j0 L1 j1 G0 G1'.split()
CASES={
    'nominal': (24,32,65,0,0),
    'coarse': (48,24,56,0,0),
    'fine': (12,32,80,0,0),
    'ring':(24,24,65,4,0),
    'ringcheck':(48,32,65,8,0),
    'fixed': (24,32,65,0,1),
    'parallel':(24,32,65,0,2),
}


def solve(exe,p,tag):
    h,ng,cut,rings,variant=CASES[tag]
    e=DOC['inputs'][f'{p}-16384']
    c=e['crossings']['contact']
    buf=io.StringIO()
    print(DOC['rate'],DOC['mu'],e['B'],h,cut,variant,file=buf)
    print(*[c[k] for k in ('a','H','mass','phi','u')],len(e['incident']),ng*max(1,rings),file=buf)
    np.savetxt(buf,np.array(e['incident']))
    d,w=roots_legendre(ng)
    l,u=roots_laguerre(rings) if rings else ([0.],[1.])
    for t,wt in zip(l,u):
        np.savetxt(buf,np.c_[(d+1)/2,w*wt/2,np.full(ng,t)])
    r=subprocess.run([exe],input=buf.getvalue(),capture_output=True,text=True,check=True)
    arr=np.loadtxt(io.StringIO(r.stdout))
    return arr


def need(flag, message):
    if not flag:
        raise ArithmeticError(message)


def summarize(arr,p,tag):
    need(np.isfinite(arr).all(), 'finite solution')
    r=dict(zip(KEY,arr.T,strict=True))
    s=r['s']
    need(s[0]==384000 and s[-1]==550032 and np.all(r['y']>0) and
         np.all(r['H']<0) and np.all(np.diff(r['A'])>0),'domain')
    a0=DOC['inputs'][f'{p}-16384']['crossings']['contact']['a']
    e=r['y']/(r['a']/a0)**2
    base=CubicSpline(s,e)
    v=base.derivative().roots(extrapolate=False)
    top,dip=map(float,v[:2])
    need(top<dip and base(top)>base(dip)>0,'positive short wave dip')
    out=dict(peak=[top,float(base(top))],dip=[dip,float(base(dip))])
    through=s<=525600
    max_ratio=np.max(abs(arr[through,9:12:2])/r['y'][through,None])
    need(max_ratio<.011,'reference long amplitude')
    out['max_ratio']=float(max_ratio)
    z=CubicSpline(s,r['w0']).roots(extrapolate=False)
    if tag!='fixed':
        t=float(z[0])
        j=float(CubicSpline(s,r['L0']+r['j0'])(t))
        need(j>0,'memory current')
        out['first_zero']=[t,j]
    else:
        need(len(z)==0,'fixed rate sign')
    for t in [470400,525600]:
        k=int(np.searchsorted(s,t))
        need(s[k]==t,'sample time')
        snap={key:float(r[key][k]) for key in
              'y w0 w1 K0 K1 U0 U1 D0 D1 E0 E1 T0 T1'.split()}
        need(snap['K1']>0,'disjoint work')
        if tag=='fixed':
            need(snap['K0']>0,'fixed rate')
        else:
            need(snap['K0']<0,'coincident work')
        if tag not in ('fixed','parallel'):
            need(snap['D0']<0<snap['E0']<-snap['D0'] and snap['T0']>0,
                 'negative weighted work from birth modulation')
        out[str(t)]=snap
    for k,q,w,h,n in [('K0','R0','w0','B0',3),('K1','R1','w1','B1',3),
                      ('KS','RS','y','A',12)]:
        b0=1e-19 if n==12 else np.sqrt(.999e-35)
        X=b0+n*r[h]/(a0*DOC['rate'])
        energy=(X*X+r[w]**2)*.5
        residual=energy+r[k]-r[q]-.5*b0*b0
        ref=energy+abs(r[k])+abs(r[q])
        need(np.max(abs(residual)/ref)<3e-8,'mode work')
    return out


def compare(a,b):
    need(a.keys()==b.keys(),'case keys')
    for key,val in b.items():
        if isinstance(val,dict):
            compare(a[key],val)
        else:
            # Very small split terms can be cancellation dominated.
            need(np.allclose(a[key],val,rtol=2e-6,atol=2e-19),key)


def validate(results):
    for pulse,r in results.items():
        for t in ['470400','525600']:
            for k in ['K0','K1']:
                v=r['nominal'][t][k]
                for name in ['coarse','fine']:
                    need(abs(r[name][t][k]/v-1)<1.4e-5,'cold refinement')
                a,b=r['ring'][t][k],r['ringcheck'][t][k]
                need(abs(a/b-1)<1.4e-5 and abs(a/v-1)<.00011,'ring comparison')
            print('Pulse',pulse,'s',t,'work, coincident then disjoint',
                  r['nominal'][t]['K0'],r['nominal'][t]['K1'],flush=True)


def compute():
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/'response'
        subprocess.run(['g++','-std=c++17','-O3','-ffp-contract=off','-fno-math-errno',
                        ROOT/'response.cpp','-o',exe],check=True)
        data={}
        for p in [0,1]:
            cases=data[str(p)]={}
            for tag in CASES:
                cases[tag]=summarize(solve(exe,p,tag),p,tag)
                print('Verified response',p,tag,flush=True)
        return data


if __name__=='__main__':
    results=compute()
    validate(results)
    target=ROOT/'response.json'
    if sys.argv[1:]==['--write']:
        target.write_text(json.dumps(results,indent=1,allow_nan=False)+'\n')
    else:
        compare(results,json.loads(target.read_text()))
