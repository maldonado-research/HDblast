"""Check a third radius and the state of the interaction with the prior NumPy solver."""
from pathlib import Path
import sys,csv
import numpy as np
from scipy.interpolate import CubicSpline
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base.parent/'HDBLAST_SURFACE_FIELD_20261228'))
from surface import run


def test():
    with (base/'matches.csv').open() as f:
        roots=[float(r['factor']) for r in csv.DictReader(f)]
    for src,params in [('B',(200,1.e-12)),('A',(0,3.16e-9))]:
        for r in [1.,*roots]:
            z=run(320,*params,modes=512,xi=1.e-4,threshold=.0055*r,end=.4)
            R=z['R']
            assert R[0]<3.5<4.<R[-1] and np.min(np.diff(R))>0
            def val(name,x=3.75):
                return float(CubicSpline(R,z[name])(x))
            out=dict(source=src,factor=r,shape=100*(val('k',4.)/val('k',3.5)-1),
                     k375=val('k'),m375=val('m'),rhoq375=val('rhoq'),
                     last_active=R[z['F']>0][-1],F_end=z['F'][-1],
                     max_mass_defect=max(abs(z['mass_error'])),max_work_defect=max(abs(z['energy_error'])))
            print(out,flush=True)
            yield out


if __name__=='__main__':
    rows=list(test())
    path=base/'holdout.csv'
    if '--write' in sys.argv:
        with path.open('w',newline='') as f:
            w=csv.DictWriter(f,rows[0].keys(),lineterminator='\n')
            w.writeheader()
            w.writerows(rows)
    with path.open() as f:
        for a,b in zip(rows,csv.DictReader(f),strict=True):
            for k in a:
                if k=='source':
                    assert a[k]==b[k]
                else:
                    assert np.isclose(a[k],float(b[k]),atol=1.e-9,rtol=1.e-6)
    print('Six direct histories checked')
