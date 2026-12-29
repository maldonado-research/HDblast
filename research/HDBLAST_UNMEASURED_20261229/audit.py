"""Cross-table checks of the smooth gate claims. Standard library only."""
from collections import defaultdict
from pathlib import Path
import csv,math,sys
root=Path(__file__).resolve().parent
if not __debug__:
    raise SystemExit('Keep assertions enabled')


def read(name):
    with (root/(name+'.csv')).open() as f:
        for row in csv.DictReader(f):
            yield {key:(v if key in ('run','stage') else float(v)) for key,v in row.items()}


def gate(r):
    return r['cut'],r['T'],r['area']


def launch(r):
    return r['run'],r['stage']


keys={(f'B10b{b}_{tag}',stage) for b,stage in [(0,'pulse'),(1,'pulse'),(1,'ground')]
      for tag in ('three','adapt','large','full')}
gates={(c,t,a) for c in (24,32,40) for t in (.15,.30) for a in (.005,.015,.03)}
err={gate(r):r for r in read('residual')}
assert set(err)==gates
amps=defaultdict(dict)
for r in read('amplitude'):
    k=gate(r)
    t=r['x'],r['b'],r['c']
    assert t not in amps[k]
    amps[k][t]=complex(r['re'],r['im'])
grids=defaultdict(list)
for k,r in err.items():
    cut,T,area=k
    ts={(2*i,2*j,2*m) for i in range(21) for j in range(11) for m in range(7)
        if 2*i+4*j+6*m<=cut}
    assert set(amps[k])==ts and sum(abs(x)**2 for x in amps[k].values())<1+1.e-11
    assert r['normerr']<1.e-11 and r['defect']<2.e-12
    if cut==24:
        assert 0<=r['dopdiff']<5.e-13
    grids[T,area].append(k)
for keys3 in grids.values():
    for k,j in zip(sorted(keys3),sorted(keys3)[1:]):
        assert err[j]['leakage']<err[k]['leakage']
        diff=math.sqrt(sum(abs(v-amps[k].get(t,0))**2 for t,v in amps[j].items()))
        assert diff<=err[k]['leakage']+err[j]['leakage']
rows=list(read('paths'))
assert len(rows)==216 and {(launch(r),gate(r)) for r in rows}=={(i,j) for i in keys for j in gates}
selected=[r for r in rows if r['cut']==40]
for r in selected:
    assert r['rem']<1.e-6 and r['low']<=r['lo0']<=r['p0']<=r['hi0']<=r['high']
    if r['area']==.005:
        if r['T']==.15:
            assert r['hi0']<r['lo_joint'] and r['hi0']<r['start']
        else:
            assert r['lo0']>r['hi_joint'] and r['hi_joint']<r['start']
            if launch(r)==('B10b1_three','pulse'):
                assert r['hi0']<r['start']
            else:
                assert r['lo0']>r['start']
floor=min(r['low'] for r in selected)
assert floor>.01337 and floor/(1+1024/19683)>.0127
print('Minimum over 72 envelopes',floor,'thermal distance floor',floor/(1+1024/19683))
work=list(read('funding'))
assert len(work)==72 and {(launch(r),r['T'],r['area']) for r in work}=={
    (launch(r),r['T'],r['area']) for r in selected}
assert min(r['margin'] for r in work)>477 and max(r['draw'] for r in work)<104
print('Measurement contrasts, propagation diagnostics and budget checks passed')
