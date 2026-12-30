"""Compile the inward-ray calculation and record convergence, fits and balances."""
from pathlib import Path
import csv
import math
import subprocess
import sys
import tempfile

root=Path(__file__).resolve().parent

def read(path):
    with path.open() as f:
        return [{k:float(v) for k,v in row.items()} for row in csv.DictReader(f)]

def solve(exe,par,n,last=False):
    file=exe.parent/'case.csv'
    with file.open('w') as f:
        subprocess.run([exe,root/'launch.csv',str(par[0]),str(par[1]),str(n),*map(str,par[2:])],stdout=f,check=True)
    if last:
        with file.open() as f:
            names=next(f).strip().split(",")
            for line in f:
                pass
            return dict(zip(names,map(float,line.split(",")),strict=True))
    d=read(file)
    assert len(d)==n+1
    return d


def linear(matrix,rhs):
    a=[list(row)+[b] for row,b in zip(matrix,rhs)]
    size=len(rhs)
    for i in range(size):
        j=max(range(i,size),key=lambda j:abs(a[j][i]))
        a[i],a[j]=a[j],a[i]
        assert abs(a[i][i])>1e-6
        a[i]=[x/a[i][i] for x in a[i]]
        for j in range(size):
            if j!=i:
                a[j]=[x-a[j][i]*y for x,y in zip(a[j],a[i])]
    return [row[-1] for row in a]


def fit(exe):
    with (root/'waves.csv').open() as f:
        wave=next(r for r in csv.DictReader(f) if r['run']=='fine_disabled')
    def residual(p):
        d=solve(exe,p,2064,True)
        return [d[k]-float(wave[k]) for k in ['R','y','energy']]
    p=[.89,.83,.96]
    delta=1e-5
    for _ in range(3):
        b=residual(p)
        columns=[]
        for j in range(3):
            q=p.copy()
            q[j]+=delta
            columns.append([(x-y)/delta for x,y in zip(residual(q),b)])
        dp=linear(zip(*columns),b)
        p=[x-y for x,y in zip(p,dp)]
        assert all(0<x<1 for x in p)
    assert max(map(abs,residual(p)))<1e-10
    return p


def audit(rows,par):
    f,mu,end=par[:3]
    start,width=par[4:] if len(par)>3 else (.06,.08)
    t0=rows[0]['Sigma']*rows[0]['s']**3
    err=[0.]*12
    minD=1e8
    tagged=[]
    for d in rows:
        a=mu+(end-mu)*min(1,max(0,(d['u']-start)/width))
        inc=d['out']/d['R']**3/d['C']**2
        defects=[d['ms']-d['mInner'],d['m']-d['mOuter'],d['k']-d['kCheck'],
                 d['Sigma']*d['s']**3+d['fresh']+d['sourceWork']-t0,
                 d['rho']*d['R']**3-d['energy']+d['wallWork'],
                 d['freshQ']-d['storedQ']-d['chargeGap'],
                 d['emittedN']-d['receivedN']-d['inGap'],d['rayError'],
                 d['P']-(1+a*f)*inc,d['j']-(1-f)*inc,
                 d['impulse']-d['fresh']-d['hit']-d['hitNormal'],
                 d['energy']-2*(d['incident']-d['returned'])]
        err=[max(t,abs(q)) for t,q in zip(err,defects,strict=True)]
        assert all(map(math.isfinite,d.values()))
        assert min(d[k] for k in ['spacing','b','ms','Sigma','k','C'])>0
        assert d['back']>=0 and d['P']>=abs(d['j']) and d['Ps']>=0
        minD=min(minD,d['spacing'])
        if d['v']>=0:
            assert d['dv']>0 and d['es']>0 and 0<d['speed']<=1
            if tagged:
                assert d['v']>tagged[-1]['v']
            tagged.append(d)
    if not tagged:
        return [-1.,minD,*err,-1.,0.,0.,0.,0.,0.]
    d=tagged[0]
    first=d['u']-d['v']/d['dv']
    assert first<=d['u'] and d['u']-first<=1.01*rows[1]['u']
    assert tagged[-1]['v']<start or mu==end
    def clock(a,b):
        total=0.
        for d,e in zip(tagged[a:b],tagged[a+1:b+1]):
            total+=.5*((e['u']-d['u'])*(d['es']/d['R0']+e['es']/e['R0'])
                     -(e['v']-d['v'])*(d['C0']/d['R0']+e['C0']/e['R0']))
        return total,tagged[b]['theta']-tagged[a]['theta']
    mid=len(tagged)//2
    first_pair=clock(0,mid)
    second_pair=clock(mid,len(tagged)-1)
    angleerr=max(abs(x-math.sqrt(1-mu*mu)*y) for x,y in (first_pair,second_pair))
    return [first,minD,*err,tagged[-1]['v'],angleerr,*first_pair,*second_pair]

def save(dest,fields,rows):
    with dest.open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(fields.split())
        for row in rows:
            w.writerow([format(x,'.15g') if isinstance(x,float) else x for x in row])


def main(dest,extra=False):
    labels='s y Sigma R tau rho k ms m energy wallWork sourceWork fresh incident returned hit storedQ freshQ chargeGap impulse loadR hitNormal'.split()
    table,paths=[],[]
    with tempfile.TemporaryDirectory() as tmp:
        exe=Path(tmp)/'cone'
        subprocess.run(['c++','-O3','-std=c++17','-Wall','-Wextra','-pedantic',
                        str(root/'cone.cpp'),'-o',exe],check=True)
        par=fit(exe)
        print('calibration',par,flush=True)
        for n in ([2064,4128,8256,16512] if extra else [2064,4128,8256]):
            for p in [(0.,1.,1.),*((.5,m,m) for m in (1.,.95,.9,.8,.7,.6,.5)),par]:
                if n>=8256 and p!=par and p[1] not in (1.,.9,.8,.5):
                    continue
                rows=solve(exe,p,n)
                d=rows[-1]
                first,*checks=audit(rows,p)
                assert len(checks)==19
                print(n,p[0],p[1],d['R'],d['y'],d['energy'],first,max(checks[1:13]),flush=True)
                table.append((n,*p,first,*(d[k] for k in labels),*checks))
                if n==4128:
                    for r in rows[::16]:
                        paths.append((*p,*(r[k] for k in 'u s y R tau rho k m energy loadR back hit'.split()),first))
    save(dest/'runs.csv','steps f mu end first '+' '.join(labels)+
         ' minD inner outer kerr source wall charge packets action Pcheck jcheck thrust split last angleerr diff1 sweep1 diff2 sweep2',table)
    save(dest/'paths.csv','f mu end u s y R tau rho k m energy loadR back hit first',paths)

if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    if sys.argv[1:]==['--check']:
        with tempfile.TemporaryDirectory() as dest:
            main(Path(dest))
            for name in ('runs.csv','paths.csv'):
                v=read(root/name)
                w=read(Path(dest)/name)
                assert len(v)==len(w) and v[0].keys()==w[0].keys()
                peak=max(abs(r[k]-t[k]) for r,t in zip(v,w) for k in r)
                print(name,'largest absolute difference',peak)
                assert peak<5.e-9
    else:
        main(Path(sys.argv[1]),'--extra' in sys.argv)
