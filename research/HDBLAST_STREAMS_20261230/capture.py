"""Record emitter and receiver diagnostics without modifying the SUPPLY trajectory."""
import csv
from hashlib import sha256
from pathlib import Path
import sys
import numpy as np

extra = ('s0','y','Sigma','pe','b','J','P','L','back','C','aR','Bcharge','Qs','f2')
names = ('R','k','rho','m','tau','j','normalstress','pressure','flux','work','inc2','ret2','torque')
def build(path):
    src = path.read_bytes()
    assert sha256(src).hexdigest()=='37d24308e7c8e498f5cb9ab2379f43124703f0488521b7bab2b02495f98269a3'
    code = src.decode().replace('cells in (160,320,640)','cells in (160,320,640,1280)')
    tag='return dz,obs,safe'
    assert code.count(tag)==1
    code=code.replace(tag,'''Lf = .25*s**3*((2*v-inner)**2).sum()
        Lb = .25*s**3*(inner**2).sum()
        charge = (W[:,0]*force[:,1]-W[:,1]*force[:,0]).sum()
        add = j.array([s,y,sigma,p,b,(v*force).sum(),P,Lf,Lb,C,a[-1],charge,Q,(force**2).sum()])
        return dz,j.concatenate([obs,add]),safe''')
    module = {'__file__':str(path)}
    exec(compile(code,str(path),'exec'),module)
    return module


def record(mod, cache, dest, grid, cases):
    n = dict(pilot=320,mesh=640,fine=1280)[grid]
    solve = mod['jax'].jit(mod['build'](n))
    for case in cases:
        run=grid+'_'+case
        with np.load(cache/(run+'.npz')) as z:
            d,tab=z['d'],z['tab']
        with (cache/(run+'_passes.csv')).open() as f:
            passes=list(csv.DictReader(f))
        step=(.465 if len(passes)==1 else float(passes[-2]['eta']))/(len(tab)-1)
        params=np.array([5.,.026,.03,float(case!='disabled'),0.])
        data,safe=map(np.asarray,solve(*mod['inputs']('B',n,end=516),float(case=='offset'),tab,step,params))
        assert np.isfinite(data).all() and min(safe)>=-1e-12 and safe[-1]>0
        delta=abs(data[:,:39]-d).max()
        assert delta<1e-9 and len(data)==516*(n//40)+1
        out=data[:,[mod['fields'].index(k) for k in names]+list(range(39,data.shape[1]))]
        times=np.arange(len(data))*(.04/n)
        head=','.join(('u',)+names+extra)
        assert len(head.split(','))==out.shape[1]+1
        np.savetxt(dest/(run+'.csv'),np.column_stack((times,out)),delimiter=',',header=head,comments='',fmt='%.17g')
        print(run,len(data),delta,flush=True)


if __name__=='__main__':
    if not __debug__ or len(sys.argv)<6:
        raise SystemExit('python3 -B capture.py SUPPLY_FOLDER CACHE OUT GRID CASE [CASE ...]')
    _,supply,cache,dest,grid,*cases=sys.argv
    Path(dest).mkdir(exist_ok=True)
    mod=build(Path(supply).resolve()/'bulk.py')
    record(mod,Path(cache),Path(dest),grid,cases)
