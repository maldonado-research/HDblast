"""Rebuild the multi-direction controls. Use --check or supply an output directory."""
from concurrent.futures import ThreadPoolExecutor
import csv
import math
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
TWIN = dict(B=.9, T92=.92, lower=.9379, upper=.938, T94=.94, T96=.96, T98=.98, A=1.)
CONFIG = "case input steps f share mu0 mu1 coupling wallW shift"
END = "s y Sigma R tau rho k C ms m energy wallWork sourceWork fresh incident returned hit hit0 hit1 storedQ freshQ chargeGap impulse loadR hitNormal badMass pi v0 v1"
ERR = "inner outer kerr source wall charge packets action pressure flux thrust split momentum predicted lag"
SUMMARY = CONFIG+" first0 first1 "+END+" mass minD "+ERR+" C02 tau02 share2 mu2 first2 hit2"
PATH = "case u s y R tau C k m energy storedQ hit hit0 hit1 back0 back1 Ps out"

def cases(n, extra):
    for name,t in TWIN.items():
        if extra and name.startswith('T'):
            continue
        l = (t-.875)/(t*1.25-1)
        yield (name,'launch',n,.5,(t-.875)/(t-l),l,t,1,1/3,0)
    yield ('C','launch',n,.5,77/10020,.1,493/755,1,1/3,0,1025/1572,1)
    yield ('D','launch',n,.5,35/766,.25,139/173,1,1/3,0,67/136,1)
    if not extra:
        for grid in ('pilot','mesh','fine'):
            for drive in ('disabled','centered','offset'):
                if grid=='fine' and drive=='disabled':
                    continue
                src = grid+'_'+drive
                for tag,a,l,t in [('A',.25,.5,1),('B',1/28,.2,.9)]:
                    yield (tag+'_'+src,src,n,.5,a,l,t,1,1/3,0)
    for name,h in [('full',1),('omitted',0)]:
        yield (name,'launch',n,.5,.5,.5,1,h,1/3,0)
    if not extra:
        yield ('swapped','launch',n,.5,.75,1,.5,1,1/3,0)
        yield ('split','launch',n,.5,.375,.9,.9,1,1/3,0)
    for name,src in [('transfer','launch'),('centered','fine_centered'),('offset','fine_offset')]:
        yield (name,src,n,.88991622610887,1,.828813396057541,.978080391132149,1,.880407916097822,1)

def run(exe,par):
    name,src,n,f,share,l,t,h,w,shift = par[:10]
    third,radial = par[10:] if len(par)==12 else (0,0)
    raw = subprocess.check_output([exe,ROOT/(src+'.csv'),*map(str,par[2:])],text=True)
    rows = [{k:float(v) for k,v in r.items()} for r in csv.DictReader(raw.splitlines())]
    assert len(rows)==n+1
    t0 = rows[0]['Sigma']*rows[0]['s']**3
    first = [-1.,-1.,-1.]
    err = [0.]*len(ERR.split())
    path = []
    for i,d in enumerate(rows):
        assert all(map(math.isfinite,d.values())) and abs(d['u']-.516*i/n)<1e-14
        assert min(d[k] for k in ('spacing','C','k','Sigma','ms'))>0
        assert d['rate']>=0 and d['P']>=abs(d['j']) and d['Ps']>=0
        a = share-shift*min(1,max(0,(d['u']-.05)/.045))
        inc = d['out']/d['R']**3/d['C']**2
        defects = (d['ms']-d['mInner'],d['m']-d['mOuter'],d['k']-d['kCheck'],
                   d['Sigma']*d['s']**3+d['fresh']+d['sourceWork']-t0,
                   d['rho']*d['R']**3-d['energy']+d['wallWork'],
                   d['freshQ']-d['storedQ']-d['chargeGap'],
                   d['emittedN']-d['receivedN']-d['inGap'],d['action'],
                   d['P']-(1+f*(a*l+(1-a-third)*t+third*radial))*inc,d['j']-(1-f)*inc,
                   d['impulse']-d['fresh']-d['hit']-d['hitNormal'],
                   d['energy']-2*(d['incident']-d['returned']),d['pi']-d['piCheck'],
                   d['m']-d['mOuter']-(1-h)*d['badMass'],d['lag'])
        err = [max(q,abs(x)) for q,x in zip(err,defects,strict=True)]
        for j in range(3 if third else 2):
            v = d['v'+str(j)]
            if v<0:
                assert first[j]<0 and d['back'+str(j)]==0
            else:
                dv = d['dv'+str(j)]
                assert dv>0 and i and rows[i-1]['v'+str(j)]<v<d['u']
                if first[j]<0:
                    first[j] = d['u']-v/dv
                    assert 0<=d['u']-first[j]<=1.01*.516/n
        if n==4128 and i%16==0 and '_' not in name:
            path.append([name]+[d[k] for k in PATH.split()[1:]])
    summary = [*par[:10],*first[:2],*[d[k] for k in END.split()],d['m']-d['mOuter'],
               min(r['spacing'] for r in rows),*err,rows[400*n//1032]['C'],rows[400*n//1032]['tau'],
               third,radial,first[2],d['hit']-d['hit0']-d['hit1'] if third else 0]
    return summary,path

def save(path,header,data):
    with path.open('w',newline='') as fp:
        writer = csv.writer(fp,lineterminator='\n')
        writer.writerow(header.split())
        for row in data:
            writer.writerow([format(x,'.15g') if isinstance(x,float) else x for x in row])

def main(arg,extra):
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp)/'cross'
        subprocess.run(['c++','-O3','-std=c++17','-Wall','-Wextra',ROOT/'cross.cpp','-o',exe],check=True)
        dest = Path(tmp) if arg=='--check' else Path(arg)
        steps = [8256] if extra else [1032,2064,4128]
        pars = [p for n in steps for p in cases(n,extra)]
        with ThreadPoolExecutor(max_workers=3) as pool:
            data = list(pool.map(lambda par:run(exe,par),pars))
        files = ['extra.csv' if extra else 'runs.csv']
        save(dest/files[0],SUMMARY,[s for s,_ in data])
        if not extra:
            files.append('paths.csv')
            save(dest/'paths.csv',PATH,[row for _,path in data for row in path])
        if arg=='--check':
            for file in files:
                with (dest/file).open() as new,(ROOT/file).open() as old:
                    for i,(a,b) in enumerate(zip(csv.reader(new),csv.reader(old),strict=True)):
                        for j,(x,y) in enumerate(zip(a,b,strict=True)):
                            assert x==y or (i and j and math.isclose(float(x),float(y),rel_tol=1e-7,abs_tol=2e-10)),(file,i,j,x,y)
        print(len(data),'runs verified' if arg=='--check' else 'runs written',files)

if __name__=='__main__':
    if not __debug__ or len(sys.argv) not in (2,3) or (len(sys.argv)==3 and sys.argv[2]!='--extra'):
        raise SystemExit('python3 -IB run.py [--check | directory] [--extra]')
    main(sys.argv[1],len(sys.argv)==3)
