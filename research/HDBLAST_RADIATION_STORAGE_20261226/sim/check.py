"""Verify budgets, shifted exposures, signed changes, and two transport methods."""
import csv
from math import isfinite
from pathlib import Path
import sys

here = Path(__file__).resolve().parent
sys.path.insert(0,str(here))
from propagate import batch, base, columns, names, output
from collect import cases

refined = [(.00016,3,1200,12,112,k) for k in (0,4,5)]
intervals = tuple(j/100 for j in range(-100,26))
normal = (.0001,.00016)
diagnostics = (.00028,.00032)


def read(path):
    with path.open() as f:
        return [{k:float(v) for k,v in r.items()} for r in csv.DictReader(f)]


def checked(filename,expected):
    rows = read(here/filename)
    assert len(rows)==len(expected)*126
    data = {}
    for i,r in enumerate(rows):
        assert list(r)==columns and all(map(isfinite,r.values()))
        assert tuple(r[k] for k in columns[:6])==expected[i//126]
        assert r['shift']==intervals[i%126]
        assert r['flux']>0 and r['input']>r['work']>0
        assert abs(r['input']-r['work']-r['stored'])<1e-12
        assert 0<r['slow']<=r['fast']<.70
        data[r['time'],r['mode'],r['shift']]=r
    assert len(data)==len(rows)
    return data


def gain(data,t,k,x=0,col='flux'):
    return data[t,k,x][col]/data[t,0,x][col]-1


def verify(data):
    # First reproduce the earlier results with both delays set to zero.
    old = {int(r['delay']):r for r in read(base/'results.csv') if r['beta']==.125
           and (r['delta']==0 or r['delay'] in (2,3) and r['tau']==.005
                or r['delay'] in (4,5) and r['tau']==0)}
    assert set(old)==set(names)
    delta = max(abs(data[0,k,x]['flux']/old[k][col]-1)
                for k in names for x,col in ((-1,'early'),(0,'late')))
    print('Discrepancy from previous exposures',delta)
    assert delta<4e-9
    for t in (0,*normal):
        for a,b in ((2,3),(4,5)):
            observed = [x for x in intervals if gain(data,t,a,x)*gain(data,t,b,x)<0]
            assert observed==([0] if a==4 else list(intervals[49 if t==0 else 50:]))
            print('Residence, pair, opposite signs, first and last shift',t,names[a],len(observed),observed[0],observed[-1])
        for k in (2,3,4,5):
            change = gain(data,t,k)
            assert (change>0)==(k in (2,5)) and gain(data,t,k,0,'input')<0
            print('Residence and history, percent changes in late flux, input and work',
                  t,names[k],*[100*gain(data,t,k,0,col) for col in ('flux','input','work')])
    for t in diagnostics:
        print('Outside pressure budget, short B, late percent',t,100*gain(data,t,5))
    assert gain(data,.00028,5)>1.7e-5 and gain(data,.00032,5)<-4e-5

    grid = here.parent/'retarded'
    fixed = [r for r in read(grid/'grid.csv') if r['times']==1800]
    shifted = [r for r in read(grid/'scan.csv') if r['times']==1800]
    assert len(fixed)==14 and len(shifted)==252
    errors = []
    for r in fixed:
        t,k=r['residence'],r['mode']
        u,v=data[t,k,-1],data[t,k,0]
        errors.extend(abs(x/y-1) for x,y in zip(
            (u['flux'],v['flux'],v['stored']*v['z']**3,v['input'],v['work'],v['stored'],v['z']),
            (r['early'],r['late'],r['density'],r['heat'],r['work'],r['heat']-r['work'],r['z']),strict=True))
    contrasts=[]
    for r in shifted:
        for k in (2,3,4,5):
            x=gain(data,r['residence'],k,r['shift'])
            y=r[names[k]]
            assert x*y>0
            contrasts.append(abs(x-y))
    print('Two solvers, worst fractional difference at original stops',max(errors))
    print('Two solvers, max absolute difference in 1008 shifted contrasts',max(contrasts))
    assert max(errors)<2e-6 and max(contrasts)<5e-6


def replay(data,run_cases):
    error=0.
    for row in batch(run_cases):
        r=data[row[0],row[5],row[6]]
        error=max(error,*(abs(v/r[k]-1) for k,v in zip(columns[7:],row[7:],strict=True)))
    print('Repeat cases and largest fractional discrepancy',len(run_cases),error)
    assert error<3e-8


if __name__=='__main__':
    if not __debug__ or sys.argv[1:] not in ([],['--full'],['--refine'],['--build-fine']):
        raise SystemExit('Run with assertions, optionally --full, --refine or --build-fine')
    if '--build-fine' in sys.argv:
        output('refined.csv',batch(refined))
        raise SystemExit()
    data = checked('observations.csv',cases)
    verify(data)
    refined_data = checked('refined.csv',refined)
    changes = [abs(gain(data,t,k,x)-gain(refined_data,t,k,x)) for t,k,x in refined_data]
    print('Refinement on shorter pair, largest absolute change',max(changes))
    assert max(changes)<5e-6
    if '--full' in sys.argv:
        replay(data,cases)
    if '--refine' in sys.argv:
        replay(refined_data,refined)
