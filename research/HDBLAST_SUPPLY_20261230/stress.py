"""Componentwise distance to positive particle stress at the receiver. No fit to cosmological data."""
import csv, math, sys
from pathlib import Path
from collections import defaultdict

root=Path(__file__).resolve().parent
names=[g+'_'+c for g in ('pilot','mesh') for c in ('disabled','centered','offset')]
fields='run R rho rhoq reserve excess incoming returned j normal'.split()

def extract(folder):
    import numpy as np
    for name in names:
        with np.load(folder/(name+'.npz')) as f:
            d=f['d']
        assert d.shape[1]>=39 and np.all(np.diff(d[:,0])>0)
        for z in d[(4<=d[:,0])&(d[:,0]<=4.75)]:
            yield dict(zip(fields,[name,*z[[0,2,4,26,9,35,36,28,29]]]))

def cone(E,P,j,t):
    """Construct two cones of null velocities. Tangential directions are averaged on S²."""
    assert E>0 and 0<P<=E and t>=0 and P*E>=j*j
    c=math.sqrt(P/E)
    f=(E+j/c)/2
    b=E-f
    assert min(f,b)>=0
    got=(f+b,(f+b)*c*c,(f-b)*c,(f+b)*(1-c*c)/3)
    assert all(abs(a-b)<2e-13*E for a,b in zip(got,(E,P,j,t)))

def point(row):
    R,rho,rhoq,reserve,x,inc,ret,j,P=[float(row[k]) for k in fields[1:]]
    assert 4<=R<=4.75 and min(inc,ret,rho)>0
    K=(inc+ret)/4
    E=2*K-P
    angular=E-P
    v2=(rho-rhoq-1e-4*reserve/R**4)/.05-angular-64*.0055**2*(1+x)
    n2=2*K-v2
    assert min(angular,v2,n2)>0 and j*j<=v2*n2
    assert abs(j-(inc-ret)/4)<1e-12*E
    t=(v2-n2)/2-angular/6
    # Match the normal block exactly, then solve the full minimax problem.
    cone(E,P,j,angular/3)
    delta=(P+3*t-E)/5
    assert delta>0
    cone(E+delta,P-delta,j,t-delta)
    return R,delta/E,(t-angular/3)/E

def audit(rows):
    by=defaultdict(list)
    for r in rows:
        by[r['run']].append(point(r))
    assert list(by)==names
    for k,v in by.items():
        R,dist,locked=zip(*v)
        assert R[0]<4.002 and R[-1]>4.748
        assert all(0<b-a<.002 for a,b in zip(R,R[1:]))
        assert .37<min(dist)<max(dist)<.43 and min(locked)>.61
        print(k,len(R),round(min(dist),7),round(max(dist),7))
    assert sum(map(len,by.values()))==5732
    print('All local normal matches and sharp full-stress distances checked.')

if __name__=='__main__':
    if not __debug__ or len(sys.argv)>3 or (len(sys.argv)==3 and sys.argv[2]!='--write'):
        raise SystemExit('python3 -IB stress.py [CACHE [--write]]')
    path=root/'stress.csv'
    if len(sys.argv)>1:
        raw=list(extract(Path(sys.argv[1])))
        audit(raw)
        if len(sys.argv)==3:
            with path.open('w',newline='') as f:
                w=csv.DictWriter(f,fieldnames=fields,lineterminator='\n')
                w.writeheader()
                w.writerows(raw)
    with path.open() as f:
        saved=list(csv.DictReader(f))
    audit(saved)
    if len(sys.argv)>1:
        for a,b in zip(raw,saved,strict=True):
            assert a['run']==b['run']
            assert all(abs(float(a[k])-float(b[k]))<1e-9 for k in fields[1:])
