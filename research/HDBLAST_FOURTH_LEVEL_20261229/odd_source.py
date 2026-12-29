"""Create compact Gram matrices with radial, rank-changing maps. No field-energy cut."""
import csv
from itertools import product
import math
from pathlib import Path
import sys

import numpy as np

here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'HDBLAST_UNMEASURED_20261229'))
from kick_source import Tower,Rebased,grids,tags


def transfer(d,l,r,k):
    """Row k maps the input radial index k+r to output index k, tensor rank l."""
    a=math.prod(k+t for t in range(1,r+1))
    b=math.prod(k+d/2+t for t in range(r,l))
    den=math.prod(d/2+t for t in range(l))
    return math.comb(l,r)*np.sqrt(math.factorial(l)*a*b/den)


def branch(amplitudes,order):
    n=amplitudes.shape[1:]
    rows=[]
    shifts=[]
    for shift in product(*(range(l+1) for l in order)):
        amp=np.zeros_like(amplitudes)
        dest=(slice(None),)+tuple(slice(0,size-r) for size,r in zip(n,shift))
        src=(slice(None),)+tuple(slice(r,None) for r in shift)
        amp[dest]=amplitudes[src]
        for level,(l,r,size) in enumerate(zip(order,shift,n),1):
            if l==0:
                continue
            shape=[1]*4
            shape[level]=size
            amp*=np.asarray(transfer(level**2,l,r,np.arange(size))).reshape(shape)
        rows.append(amp.ravel())
        shifts.append(''.join(map(str,shift)))
    u=np.stack(rows)
    gram=u.conjugate()@u.T
    assert min(np.linalg.eigvalsh(gram))>-1.e-10
    for j,s in enumerate(shifts):
        for k,t in enumerate(shifts[j:],j):
            z=gram[j,k]
            yield dict(left=s,right=t,real=z.real,imag=z.imag)


def calculate(cache,selected):
    for tag in selected:
        wave=(Tower if tag=='three' else Rebased)(10,*grids[tag])
        freqs={f'f{i}':r[3] for i,r in enumerate(wave.rad,1)}
        for b,stage in ((0,'pulse'),(1,'pulse'),(1,'ground')):
            run=f'B10b{b}_{tag}'
            path=cache/(run+('p' if stage=='pulse' else 'z')+'final.npy')
            a=wave.basis(np.load(path),True).reshape(wave.N,*wave.dims)
            assert abs(np.linalg.norm(a)-1)<1.e-9
            a/=np.linalg.norm(a)
            for channel in ('1234','2224','2334','2444'):
                order=tuple(channel.count(str(n)) for n in (1,2,3))
                for row in branch(a,order):
                    yield dict(run=run,stage=stage,channel=channel,**freqs,**row)
            print(run,stage,flush=True)


if __name__=='__main__':
    if not __debug__ or len(sys.argv)<2:
        raise SystemExit('python3 -IB odd_source.py CACHE [three adapt large full] [--write]')
    selected=[tag for tag in tags if tag in sys.argv[2:]] or list(tags)
    data=list(calculate(Path(sys.argv[1]),selected))
    path=here/'odd_gram.csv'
    if '--write' in sys.argv:
        assert selected==list(tags)
        with path.open('w',newline='') as stream:
            table=csv.DictWriter(stream,data[0].keys(),lineterminator='\n')
            table.writeheader()
            table.writerows(data)
    with path.open() as stream:
        saved=[r for r in csv.DictReader(stream) if r['run'].split('_')[-1] in selected]
    for row,ref in zip(data,saved,strict=True):
        for k,v in row.items():
            if isinstance(v,str):
                assert ref[k]==v
            else:
                assert math.isclose(float(ref[k]),v,abs_tol=1.e-7,rel_tol=1.e-7)
    print(len(data),'Gram entries matched')
