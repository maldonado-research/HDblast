"""Reproduce finite angular stress tests. See README.md for the conventions."""
import argparse
import csv
import importlib.util
from pathlib import Path
from tempfile import TemporaryDirectory
from math import pi
import numpy as np

HERE=Path(__file__).resolve().parent
if not __debug__:
    raise SystemExit('Run with assertions enabled.')

def load(name):
    spec=importlib.util.spec_from_file_location(name,HERE/(name+'.py'))
    module=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module

wave=load('waves')
bg=load('background')
resolution=load('resolution')
STEPS=(640,1280,2560)
LIMIT=1024

def compare(rows,name,write):
    path=HERE/name
    if write:
        with path.open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
            w.writeheader()
            w.writerows(rows)
    with path.open() as f:
        raw=list(csv.DictReader(f))
    assert len(raw)==len(rows)
    for old,row in zip(raw,rows):
        assert old.keys()==row.keys()
        for k,v in row.items():
            if isinstance(v,(int,str)):
                assert old[k]==str(v)
            else:
                assert np.isclose(float(old[k]),v,rtol=1e-6,atol=2e-10),(name,k,v,old[k])

def experiment(line,step,case,R,factors):
    # Fix sample clocks across all grids to separate time stepping from angular truncation.
    pos=np.linspace(0,wave.LENGTH,2*STEPS[-1]+1)
    states=bg.background(line,case,R,pos)
    results={}
    for n in STEPS:
        stride=STEPS[-1]//n
        fields=wave.evolve(step,tuple(v[::stride] for v in states),LIMIT)
        for degree in [2,64,128,256,512,1024]:
            for window in ['sharp','smooth']:
                series=wave.traces(fields,factors,degree,window)[::n//STEPS[0]]
                if degree==2:
                    assert np.allclose(series[-1,1,0]*series[-1,0,1]/(series[-1,1,1]*series[-1,0,0]),
                                       np.tan(2/47)/np.tan(10/47),rtol=1e-12,atol=0)
                results.setdefault((degree,window),[]).append(series)
    rows=[]
    for (degree,window),samples in results.items():
        for j,stop in enumerate((STEPS[0]//5,STEPS[0])):
            traces=np.stack(samples)[:,:stop+1,j,:]
            errors=np.linalg.norm(np.diff(traces,axis=0),axis=2).max(axis=1)
            v=traces[-1]
            size=np.linalg.norm(v,axis=1)
            assert np.min(size[1:])>0
            rows.append(dict(case=case,R=R,degree=degree,window=window,receiver=('near','far')[j],
                 half_peak=size[:stop//2+1].max()/size.max(),
                 half_over_end=size[stop//2]/size[-1],plus_over_cross_end=v[-1,0]/v[-1,1],
                 change=errors[-1]/size.max(),refinement=errors[0]/errors[-1]))
    return rows,results

def run(write):
    resolution.check(write)
    line=bg.read_line()
    factors=wave.projectors(LIMIT)
    wave.scalar_check(factors)
    slopes=load("slopes").run(line,bg.background)
    compare(slopes,"slopes.csv",write)
    rows=[]
    curves=[]
    with TemporaryDirectory() as tmp:
        step=wave.build(tmp)
        wave.control(step)
        for case in ['0-16384','1-16384']:
            for R in [-.3,.3]:
                part,hist=experiment(line,step,case,R,factors)
                print(case,R,'largest time-grid change',max(r['change'] for r in part),
                      'convergence factors',min(r['refinement'] for r in part),max(r['refinement'] for r in part),flush=True)
                rows+=part
                if case=='0-16384' and R==-.3:
                    for j,stop in enumerate((128,640)):
                        for degree in [256,512,1024]:
                            for window in ['sharp','smooth']:
                                v=hist[degree,window][-1][:stop+1,j,:]
                                scale=np.max(np.linalg.norm(v,axis=1))
                                for i,(a,b) in enumerate(v[::stop//128]):
                                    curves.append(dict(receiver=('near','far')[j],degree=degree,
                                        window=window,fraction=i/128,plus=a/scale,cross=b/scale))
    assert len(rows)==96
    assert all(3.9<r['refinement']<4.1 and r['change']<.0041 for r in rows)
    for r in rows:
        if r['degree']==1024:
            bounds={('far','sharp'):(.9999,1.0001),('near','sharp'):(.326,.327),
                    ('far','smooth'):(.000237,.000239),('near','smooth'):(.0579,.058)}
            lo,hi=bounds[r['receiver'],r['window']]
            assert lo<r['half_peak']<hi
    compare(rows,'scan.csv',write)
    compare(curves,'profiles.csv',write)
    print('Replayed 96 finite angular comparisons and 12 sampled traces.')

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    run(parser.parse_args().write)
