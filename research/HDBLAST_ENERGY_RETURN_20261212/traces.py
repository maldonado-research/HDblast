"""Join the two halves at the electric zero and preserve absolute particle time."""
from pathlib import Path
import os
import sys
import json
from tempfile import TemporaryDirectory
import numpy as np

ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT))
import extract
import evolve

def join(first,zero,last):
    s=zero['s']
    mask=(first[:,10]>620)&(first[:,0]<s-1)
    a=first[mask][:,[0,10,2,7]]
    b=last[:-1][:,[0,10,2,7]]
    b[:,0]+=s
    both=np.vstack([a,b])
    both[:,2]/=zero['a0']
    if not np.all(np.diff(both[:,0])>0):raise ValueError('time order')
    return both

if __name__=='__main__':
    with TemporaryDirectory() as tmp:
        d=Path(tmp)
        extract.compile_to(d)
        evolve.compile_cpp(d/'reverse')
        os.chdir(d)
        for step in (12,6):
            for i in (0,1):
                births,c,first=extract.extract(d,i,step=step)
                last,checks=evolve.run(d/'reverse',i,step=step,start=(births,c))
                joined=join(first,c,last)
                tag='trace'+str(i)+('fine' if step==6 else '')
                fname=ROOT/(tag+'.npy')
                if '--write' in sys.argv:
                    np.save(fname,joined)
                np.testing.assert_allclose(joined,np.load(fname),rtol=3e-7,atol=5e-12)
                print('Verified',tag,joined.shape,joined[0],joined[-1],flush=True)
