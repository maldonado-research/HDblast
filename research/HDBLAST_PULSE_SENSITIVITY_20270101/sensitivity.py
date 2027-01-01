"""Change the source coefficient and test both length limits. See README.md."""
import sys
from pathlib import Path
from math import sqrt, log
from concurrent.futures import ProcessPoolExecutor
import os
import csv

for var in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS'):
    os.environ[var]='1'
root=Path(__file__).resolve().parent
base=root.parent/'HDBLAST_JOINT_20270101'
sys.path.insert(0,str(base))
import scan
from drive import source

def sample(item):
    d,q,second=item
    def scaled(w,m,z,x,check):
        a,b,l=source(w,m,z,x,check)
        return a,b*q,l*sqrt(q)
    scan.source=scaled
    try:
        r=scan.run(d,12,scan.rates(not second),second)
    finally:
        scan.source=source
    return dict(q=q,**r,all_five=int(scan.passes(r)))

if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled')
    with (base/'scan.csv').open() as file:
        original={float(row['d']):row for row in csv.DictReader(file) if float(row['gamma'])==12}
    inputs=[(d,q,False) for d in (.035,.036) for q in (.99,.999,.9999,1.,1.0001,1.001,1.01)]
    # Check both sides of the four transitions suggested by finite differences.
    brackets={.035:(.99914,.99916,1.00005,1.00006),.036:(.99967,.99968,1.00057,1.00058)}
    inputs.extend((d,q,False) for d,values in brackets.items() for q in values)
    inputs.sort()
    other=[(.035,1.001,True),(.036,.999,True),(.035,1.0001,True),(.036,1.0001,True)]

    with ProcessPoolExecutor(max_workers=3) as pool:
        futures=[pool.submit(sample,i) for i in inputs+other]
        rows=[f.result() for f in futures[:len(inputs)]]
        for r in rows:
            if r['q']==1.:
                scan.compare(original[r['d']],r)
            print(r['d'],r['q'],r['gain'],r['K'],r['chi'],r['all_five'],flush=True)
        for f in futures[len(inputs):]:
            result=f.result()
            scan.compare(result,next(r for r in rows if r['q']==result['q'] and r['d']==result['d']))
    for d,(a,b,c,e) in brackets.items():
        sub={r['q']:r for r in rows if r['d']==d}
        assert sub[a]['K']>.001>sub[b]['K']
        assert sub[c]['chi']<1<sub[e]['chi']
        assert [sub[q]['all_five'] for q in (a,b,c,e)]==[0,1,1,0]
        slope=log(sub[1.0001]['chi']/sub[.9999]['chi'])/.0002
        print('Filter time, centered slope',d,slope)
    path=root/'sensitivity.csv'
    if '--write' in sys.argv:
        with path.open('x',newline='') as stream:
            writer=csv.DictWriter(stream,fieldnames=list(rows[0]),lineterminator='\n')
            writer.writeheader()
            writer.writerows(rows)
    with path.open(newline='') as stream:
        for expected,actual in zip(csv.DictReader(stream),rows,strict=True):
            scan.compare(expected,actual)
    print('Two reference and four second-solver comparisons passed')
