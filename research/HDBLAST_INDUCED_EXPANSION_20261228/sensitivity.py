"""Perturb the prepared sources, interaction threshold and readout radii."""
from pathlib import Path
import csv
import sys
import numpy as np
import jax
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root))
from variation import build,inputs,cut

def run(cells=320,modes=512):
    eps=1.e-4
    radii=tuple(r*(1+a*eps) for r in (3.5,4.) for a in (-1,0,1))
    fn=jax.jit(build(cells,modes,radii))
    for src in 'BA':
        xy,spring,seed,dt=inputs(src,cells,modes)
        for angle,threshold in [(1.,1.),(.9,1.),(1.1,1.),(1.,.99),(1.,1.01),
                                (1.,.95),(1.,1.05),(1.,.9),(1.,1.1)]:
            out,stats=fn(xy,spring,angle*seed,dt,cut*threshold)
            a,b,c,d=stats
            y=np.array(out)
            assert a>=0 and b>0 and c<min(radii)<max(radii)<d and np.isfinite(y).all()
            k=y[:,0]
            yield dict(source=src,seed_factor=angle,threshold_factor=threshold,
                       early=k[1],late=k[4],shape=100*(k[4]/k[1]-1),
                       slope35=np.log(k[2]/k[0])/(2*eps),
                       slope4=np.log(k[5]/k[3])/(2*eps),
                       k_defect=max(abs(y[:,5])))


if __name__=='__main__':
    write='--write' in sys.argv
    path=root/'sensitivity.csv'
    records=[]
    for row in run():
        print(row,flush=True)
        records.append(row)
    if write:
        with path.open('w',newline='') as f:
            w=csv.DictWriter(f,records[0].keys(),lineterminator='\n')
            w.writeheader()
            w.writerows(records)
    with path.open() as f:
        for x,y in zip(records,csv.DictReader(f),strict=True):
            for key in x:
                if key=='source':
                    assert x[key]==y[key]
                else:
                    assert np.isclose(x[key],float(y[key]),rtol=1.e-6,atol=1.e-9)
    print('Compared',len(records),'histories')
