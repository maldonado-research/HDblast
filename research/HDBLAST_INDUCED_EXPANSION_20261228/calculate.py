"""Compute gradients in column order and store portable decimal tables."""
from pathlib import Path
import sys, csv, time
import numpy as np
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base))
from variation import fields, prepare, inputs, checked
radii=(2.25,2.5,2.75,3.,3.25,3.5,3.75,4.)
central=radii.index(3.75)


def calculate(src,cells,modes,refine,items,root):
    backward,_=prepare(cells,modes,radii)
    args=inputs(src,cells,modes,refine)
    dest=root/f'{src}_{cells}_{modes}_{refine}'
    dest.mkdir(exist_ok=True,parents=True)
    for name in items:
        now=time.time()
        weights=np.zeros((len(radii),len(fields)))
        if name.startswith('k_'):
            ix,j=int(name[2:]),0
        else:
            ix,j=central,fields.index(name)
        weights[ix,j]=1
        y,g=checked(backward(*args,weights),radii)
        with (dest/'mean.csv').open('w') as f:
            np.savetxt(f,np.column_stack((radii,y)),delimiter=',',header='R,'+','.join(fields),comments='')
        with (dest/(name+'.csv')).open('w') as f:
            np.savetxt(f,g.T,delimiter=',',header='gx,gy',comments='')
        print(dest.name,name,y[ix,j],np.linalg.norm(g)/np.sqrt(2),*g[:,9],g[0,:64].sum(),
              round(time.time()-now,1),flush=True)


if __name__=='__main__':
    src,cells,modes,refine,*keys=sys.argv[1:]
    calculate(src,int(cells),int(modes),int(refine),keys,Path('scratch'))
