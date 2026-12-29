"""Run all or selected quantum launches, including matched release controls."""
import argparse
import csv
from pathlib import Path

root=Path(__file__).resolve().parent
cases={f'B10b{b}_{tag}':(0,150) for tag in
       ('one','five','thin','three','thick','deep','long','refine','adapt','large','full')
       for b in (0,1)}
for key in list(cases):
    if key.split('_')[1] in ('one','five'):
        cases[key]=(0,150,400)
    if key.split('_')[1] in ('three','adapt'):
        cases[key]=(0,50,150,400)
for key in ('B10b1_mesh','B10b1_time','B0b1_three'):
    cases[key]=(0,150)
cases['B3b1_three']=(0,150,400)
tables=['results','pulses','passes','schmidt','release','moments','correlations','sectors']


def run(key):
    from exchange import correlate
    from finite import sector
    from emit import one
    from switch import release
    prefix,tag=key.split('_')
    g,b=map(int,prefix[1:].split('b'))
    wave,state,out=one('B',g,b,tag)
    summary=[]
    moments=[]
    correlations=[]
    sectors=[]
    for t in cases[key]:
        for stage,u in [('ground',wave.u),('pulse',state)]:
            s,q,last=release(wave,u,key,stage,t,1000 if tag=='time' else 500)
            summary.append(s)
            moments.extend(q)
            if t==150 and g==10 and tag in ('three','adapt','large','full'):
                correlations.append(correlate(wave,last,key,stage))
                if b or stage=='pulse':
                    sectors.extend(sector(wave,last,key,stage))
    return *out,summary,moments,correlations,sectors


def compare(name,rows,labels):
    import numpy as np
    allowed=set(labels)
    if name in ('release','moments','correlations'):
        allowed={f'{label}_{t}' for label in labels for t in cases[label]}
    with (root/(name+'.csv')).open() as f:
        old=[r for r in csv.DictReader(f) if r['run'] in allowed]
    if not rows:
        assert not old
        return
    cols=[k for k,v in rows[0].items() if not isinstance(v,str)]
    for a,b in zip(rows,old,strict=True):
        assert a.keys()==b.keys()
        assert all(a[k]==b[k] for k in a.keys()-set(cols))
    def arr(r):
        return np.array([[float(v[k]) for k in cols] for v in r])
    np.testing.assert_allclose(arr(rows),arr(old),atol=1.e-7,rtol=1.e-5)
    print(name,len(rows),'matched')


if __name__=='__main__':
    from emit import save
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('labels',nargs='*')
    p.add_argument('--write',action='store_true')
    args=p.parse_args()
    if args.write and args.labels:
        p.error('Regeneration requires all cases')
    assert set(args.labels)<=cases.keys()
    labels=[k for k in cases if not args.labels or k in args.labels]
    data=[[] for name in tables]
    for key in labels:
        for part,rows in zip(data,run(key),strict=True):
            part.extend(rows)
    for name,rows in zip(tables,data):
        if args.write:
            save(root/(name+'.csv'),rows)
        compare(name,rows,labels)
