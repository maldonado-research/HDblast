"""Fold the four-level detector against the earlier three-level launch."""
import csv,sys
import numpy as np
from pathlib import Path
from collections import defaultdict
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root))
from four import table
sys.path.insert(0,str(root.parent/'HDBLAST_UNMEASURED_20261229'))
from receive import inputs


def amplitudes():
    groups=defaultdict(list)
    for r in csv.DictReader((root/'four_amplitude.csv').open()):
        key=int(r['cut']),float(r['T']),float(r['area'])
        t=tuple(int(r[k]) for k in ('x','b','c'))
        groups[key].append((t,complex(float(r['re']),float(r['im']))))
    return groups


def compute(cache):
    groups=amplitudes()
    for run,stage,v in inputs(cache):
        for (cut,T,area),pairs in groups.items():
            by_e=np.zeros((cut//2+1,len(v[0,0,0])),complex)
            by_en=defaultdict(lambda:np.zeros(by_e.shape[1],complex))
            direct=np.zeros_like(by_e[0])
            for t,y in pairs:
                x,b,c=t
                e=x+2*b+3*c
                w=v[t]*y.conjugate()
                by_e[e//2]+=w
                by_en[e,sum(t)]+=w
                direct+=w*np.exp(-.111j*e)
            joint=sum(np.vdot(w,w).real for w in by_en.values())
            gram=by_e.conj()@by_e.T
            z=np.array([np.trace(gram,h) for h in range(len(gram))])
            assert abs(z[0].imag)<1.e-12
            assert abs(z[0].real+2*(z[1:]@np.exp(-.222j*np.arange(1,len(z)))).real
                       -np.vdot(direct,direct))<1.e-12
            for h,r in enumerate(z):
                yield dict(run=run,stage=stage,cut=cut,T=T,area=area,h=h,
                           re=r.real,im=r.imag,joint=joint if h==0 else 0)


if __name__=='__main__':
    if not __debug__ or len(sys.argv)<2:
        raise SystemExit('python3 -IB fold.py CACHE [--write]')
    table('four_modes',list(compute(Path(sys.argv[1]))))
