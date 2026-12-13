"""Local work without transport on prescribed field histories."""
from pathlib import Path
from tempfile import TemporaryDirectory
from io import StringIO
import json,subprocess,sys
import numpy as np
from scipy.special import roots_legendre

ROOT=Path(__file__).resolve().parent
TAGS=['mainsame0','mainsame1','mainapart0','mainapart1']


def read(tag):
    end=705360. if tag=='mainsame0' else 745008.
    with np.load(ROOT/'paths.npz') as z:
        d=dict(zip(z['labels'],z[tag].T))
    a=np.column_stack([d[k] for k in ['s','y3','y12','alpha']])
    a=a[a[:,0]<=end]
    if not (a[-1,0]==end and a[0,0]==0 and np.all(np.diff(a[:,0])>0)
            and a[:,3].min()>.999 and a[:,3].max()<=1
            and max(abs(a[:,1]))<.03 and max(abs(a[:,2]))<.02):
        raise ArithmeticError(tag)
    return a


def legendre(n):
    x,w=roots_legendre(n)
    return (1+x)/2,w/2


def run(exe,tag,n,m,sub=1,l=2,midpoint=False):
    path=read(tag)
    t,a=legendre(n)
    u,b=legendre(m) if not midpoint else ((np.arange(m)+.5)/m,np.ones(m)/m)
    r=np.repeat(np.sqrt(2*(t if 'same' in tag else 1-t)),m)
    z=np.repeat(np.sqrt(11)*t**5,m)
    psi=np.tile(np.pi*u,n)
    cells=np.column_stack([np.outer(a,b).ravel(),r,z*np.cos(psi),z*np.sin(psi)])
    buf=StringIO()
    print(len(path),l,len(cells),sub,file=buf)
    for arr in path,np.array(legendre(l)).T,cells:np.savetxt(buf,arr,fmt='%.17g')
    p=subprocess.run([exe],input=buf.getvalue(),capture_output=True,text=True,check=True)
    birth,work,N,D=map(float,p.stdout.split())
    return dict(K3=birth+work,birth=birth,conduction=work,members=N,D=D)


def build(exe):
    subprocess.run(['g++','-std=c++17','-O3','-ffp-contract=off','-fno-math-errno',
                    ROOT/'local.cpp','-o',exe],check=True)


RULES={
    'low':(16,6), 'mid':(24,8), 'high':(32,12),
    'half':(16,6,2), 'uniform':(24,8,1,2,True)
}


def check(values):
    for tag in TAGS:
        solve={name:q[tag] for name,q in values.items()}
        baseline=solve['high']['K3']
        if ('same' in tag)!=(baseline<0):
            raise ArithmeticError(tag)
        ratios={name:v['K3']/baseline-1 for name,v in solve.items()}
        if max(abs(x) for x in ratios.values())>1e-3:
            raise ArithmeticError((tag,ratios))
        print(tag,baseline,ratios,flush=True)


if __name__=='__main__':
    records=ROOT/'local.json'
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/'cohort'
        build(exe)
        values={}
        for name,rule in RULES.items():
            values[name]={k:run(exe,k,*rule) for k in TAGS}
            print('Evaluated',name,flush=True)
    check(values)
    if sys.argv[1:]==['--write']:
        records.write_text(json.dumps(values,indent=2,allow_nan=False)+'\n')
    expected=json.loads(records.read_text())
    for name in values:
        for k,row in values[name].items():
            for key,v in row.items():
                if not np.isclose(v,expected[name][k][key],rtol=2e-9,atol=1e-16):
                    raise ArithmeticError((name,k,key,v))
