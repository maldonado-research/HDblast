"""Compute the coupled vacuum histories on the reference and control grids."""
from pathlib import Path
import sys,csv
import numpy as np
import jax
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root))
from history import build,inputs,cut,fields

with (root.parent/'HDBLAST_INDUCED_EXPANSION_20261228'/'matches.csv').open() as f:
    low,high=[float(r['factor']) for r in csv.DictReader(f)]
cases={'nominal':1.,'lower':low,'middle':.91,'upper':high}
def name(s,r,c,m):
    return f'{s}_{r}_{c}_{m}'

def simulate(c,m,src,folder):
    folder.mkdir(exist_ok=True,parents=True)
    solver=jax.jit(build(c,m))
    for s in src:
        args=inputs(s,c,m)
        for label,r in cases.items():
            if s=='A' and label!='nominal':
                continue
            y,ok=solver(*args,cut*r)
            y=np.asarray(y)
            assert min(ok)>=0 and np.diff(y[:,0]).min()>0 and np.isfinite(y).all()
            key=name(s,label,c,m)
            np.savez(folder/(key+'.npz'),y=y,dt=np.array(args[-1]))
            X=y[:,9]
            idx=np.flatnonzero(np.diff((X>0).astype(int)))
            peaks=np.flatnonzero(np.diff(np.sign(np.diff(X)))!=0)+1
            print(key,'crossings',y[idx,0].round(6),'peaks',list(zip(y[peaks,0].round(4).tolist(),X[peaks].round(5).tolist())),'end',y[-1,[0,10]],flush=True)

if __name__=='__main__':
    c,m,src,folder=sys.argv[1:]
    simulate(int(c),int(m),src,Path(folder))
