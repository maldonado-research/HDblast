"""Recompute the previous mean-field law through the same harmonic levels."""
from pathlib import Path
import csv,sys
import numpy as np
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent/'HDBLAST_PUMP_20261229'))
from engine import jax,build,inputs,cut
from launch import interpolate


def run():
    rows=[]
    for M in (1,2):
        sol=jax.jit(build(320,M))
        z=inputs('B',320,M)
        for b,g in [(1.,1.),(1.,3.),(1.,6.),(1.,10.),(0.,10.),(1.,0.)]:
            hist,safe=map(np.asarray,sol(*z,cut,b,g,0.))
            assert min(safe)>-1.e-12 and safe[-1]>0
            a=interpolate(hist,4.)
            assert a[9]<0 and max(abs(hist[:,22]))<2.e-7
            rows.append(dict(g=int(g),b=int(b),M=M,H=a[17],chi=a[10],K=a[17]-a[10],
                             mean=a[14],k4=a[1],eta=a[16],Wtrace=a[23],Wr=a[24],
                             inward=a[27],outward=a[28],pdv=a[29]))
            print(M,b,g,a[17],a[10],flush=True)
    return rows


if __name__=='__main__':
    rows=run()
    if '--write' in sys.argv:
        with (root/'mean.csv').open('w',newline='') as f:
            out=csv.DictWriter(f,rows[0],lineterminator='\n')
            out.writeheader()
            out.writerows(rows)
    with (root/'mean.csv').open() as f:
        for r,t in zip(rows,csv.DictReader(f),strict=True):
            for k,v in r.items():
                np.testing.assert_allclose(v,float(t[k]),atol=1e-9,rtol=1e-7)
    print('Matched classical pumps verified',len(rows))
