"""Exploratory comparison of two reflection amplitudes. Check the published scores or use --write to replace them."""
import csv, sys
from pathlib import Path
from tempfile import TemporaryDirectory
from itertools import product
import math
import numpy as np
here=Path(__file__).resolve().parent
study=here.parent/'HDBLAST_FRONT_DETECTION_20261214'
if not __debug__:
    raise SystemExit("Leave assertions enabled.")
sys.path.insert(0,str(study))
import profiles as w, sensors as s, spectral as sp, design

def observe(X,Q):
    data=np.stack([s.readings(w,X[i,j])*Q[i] for i,j in product([0,1],repeat=2)])
    # Four input alternatives for gains. The last feature uses the within-pulse clock ratio alone.
    norms=np.linalg.norm(data,axis=1)
    return {'absolute':data.ravel(),'common':s.unit(data.ravel()),
            'per_launch':np.concatenate([s.unit(x.ravel()) for x in np.split(data,2)])/np.sqrt(2),
            'per_snapshot':(data/norms[:,None]).ravel()/2,
            'clock_ratio':np.log(norms[1::2]/norms[::2])}

def direct(w,step,line,case,R,p,m,M):
    grid=w.grid(line,case,R,M)
    return np.stack([np.linalg.norm(w.snapshots(step,grid,M,p,m,i),axis=-1) for i in (0,1)])

def radius(axis,X):
    # For two unit training vectors the ideal plane passes through zero.
    # A positive gain for the second launch multiplies the second half.
    first,second=[x@y for x,y in zip(np.split(axis,2),np.split(X,2))]
    if first*second>=0:
        return "unbounded"
    root=-first/second
    assert math.isclose(first, -second*root,rel_tol=1e-13)
    return abs(math.log(root))

def calculation(step,other,line):
    for p,m in w.FAMILIES:
        data={}
        for case,R in product(('0-16384','1-16384'),(-.3,.3,-.125,.125)):
            Q=s.scale(design,w.grid(line,case,R,1920),1920,p,m)
            for M in ((960,1920) if abs(R)==.3 else (1920,)):
                data[case,R,'d'+str(M)]=observe(direct(w,step,line,case,R,p,m,M),Q)
            for M in (1280,1920):
                grid=w.grid(line,case,R,M)
                X=np.stack([sp.angular(w,other,grid,M,p,m,i) for i in (0,1)],axis=1)
                for j,cut in enumerate(sp.CUTS):
                    data[case,R,'s'+str(M)+'_'+str(cut)]=observe(X[j],Q)
            print('checked',case,R,p,flush=True)
        # Train exclusively on one history at M=960. Test on other input history at the other grids.
        for case,test in [('0-16384','1-16384'),('1-16384','0-16384')]:
            for kind in data[case,-.3,'d960']:
                a,b=(data[case,R,'d960'][kind] for R in (-.3,.3))
                axis=s.unit(b-a)
                ref=(a+b)*.5
                half=np.linalg.norm(b-a)/2
                for strength,grid in product((.3,.125),('d1920', *('s'+str(M)+'_'+str(k) for M in (1280,1920) for k in sp.CUTS))):
                    lo,hi=[data[test,R,grid][kind] for R in (-strength,strength)]
                    if kind=='common':
                        assert abs(axis@ref)<1e-10
                        ref=np.zeros_like(ref)
                    u=axis@(ref-lo)
                    v=axis@(hi-ref)
                    gain="NA"
                    if kind=='common' and min(u,v)>0:
                        bounds=[r for r in (radius(axis,lo),radius(axis,hi)) if r!="unbounded"]
                        gain=min(bounds) if bounds else "unbounded"
                    yield dict(p=p,m=m,strength=strength,log_gain=gain,train=case,test=test,grid=grid,kind=kind,minus_margin=u,plus_margin=v,
                               train_half=half,relative_worst=min(u,v)/half,both=int(min(u,v)>0))

def run(write=False):
    with TemporaryDirectory() as tmp:
        line=w.p.bg.read_line()
        rows=[]
        for row in calculation(w.p.build(tmp),w.p.waves.build(tmp),line):
            rows.append(row)
    path=here/'gain.csv'
    if write:
        with path.open('w') as f:
            out=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
            out.writeheader()
            out.writerows(rows)
    with path.open() as f:
        stored=list(csv.DictReader(f))
    assert len(rows)==len(stored)==280
    for i,(old,new) in enumerate(zip(stored,rows)):
        assert old.keys()==new.keys()
        for key,val in new.items():
            if isinstance(val,(str,int)):
                assert old[key]==str(val),(i,key)
            else:
                assert math.isclose(float(old[key]),val,rel_tol=2e-5,abs_tol=1e-10),(i,key,val,old[key])
    for strength in (.3,.125):
        for k in sorted(set(r['kind'] for r in rows)):
            for g in ('d','s'):
                rr=[r for r in rows if r['kind']==k and r['grid'].startswith(g) and r['strength']==strength]
                print(strength,k,g,len(rr),sum(r['both'] for r in rr),min(r['relative_worst'] for r in rr))
    selected=[r for r in rows if r['kind']=='common' and r['strength']==.3]
    assert len(selected)==28 and all(r['both']==1 for r in selected)
    radius_min=min(r['log_gain'] for r in selected if r['log_gain']!='unbounded')
    assert radius_min > -math.log(.975)
    print('Common gain, stronger pair, minimum absolute log gain to a tie',radius_min)
    print("All reflection comparisons checked.")

if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    run(parser.parse_args().write)
