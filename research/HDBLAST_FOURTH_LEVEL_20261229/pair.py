"""Enclose the unmeasured detector for every allowed delay, and compare measurements."""
from collections import defaultdict
from pathlib import Path
from math import sqrt
from cmath import exp
import sys,csv
root=Path(__file__).resolve().parent


def read(name):
    with (root/(name+'.csv')).open() as f:
        yield from csv.DictReader(f)


def compute():
    start={(r['run'],r['stage']):(float(r['p020']),float(r['top'])) for r in csv.DictReader((root.parent/'HDBLAST_UNMEASURED_20261229'/'speed.csv').open()) if r['M']=='3'}
    key=lambda r:(int(r['cut']),float(r['T']),float(r['area']))
    err={key(r):float(r['leakage'])+float(r['defect']) for r in read('four_error')}
    groups=defaultdict(list)
    joint={}
    for r in read('four_modes'):
        k=(r['run'],r['stage'],*key(r))
        if not groups[k]:
            joint[k]=float(r['joint'])
        assert len(groups[k])==int(r['h'])
        groups[k].append(complex(float(r['re']),float(r['im'])))
    for k,z in groups.items():
        run,stage,cut,T,area=k
        p,lam=start[run,stage]
        assert len(z)==cut//2+1 and abs(z[0].imag)<1.e-14
        def evaluate(d):
            return z[0].real+2*sum((w*exp(-2j*h*d)).real for h,w in enumerate(z) if h)
        step=(.36-T)/256
        vals=[evaluate(i*step) for i in range(257)]
        rem=step**2/8*2*sum(4*h*h*abs(w) for h,w in enumerate(z))
        delta=sqrt(lam)*err[cut,T,area]
        lo=lambda v:max(0,sqrt(max(0,v))-delta)**2
        hi=lambda v:min(lam,(sqrt(v)+delta)**2)
        yield dict(run=run,stage=stage,cut=cut,T=T,area=area,start=p,joint=joint[k],
                   energy=z[0].real,p0=vals[0],lo0=lo(vals[0]),hi0=hi(vals[0]),
                   min_grid=min(vals),max_grid=max(vals),rem=rem,low=lo(min(vals)-rem),
                   high=hi(max(vals)+rem),lo_joint=lo(joint[k]),hi_joint=hi(joint[k]))


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Keep assertions enabled')
    rows=list(compute())
    path=root/'pair.csv'
    if '--write' in sys.argv:
        with path.open('w') as f:
            wr=csv.DictWriter(f,rows[0],lineterminator='\n')
            wr.writeheader()
            wr.writerows(rows)
    for r,s in zip(rows,read('pair'),strict=True):
        for k,v in r.items():
            assert str(v)==s[k] or abs(v-float(s[k]))<1.e-11
    assert len(rows)==432
    print(len(rows),'delay envelopes reproduced')
