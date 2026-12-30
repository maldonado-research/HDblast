"""Recover radius-four field moments from the previous release cache."""
from pathlib import Path
import sys,csv
import numpy as np
from scipy.fft import dst
here=Path(__file__).resolve().parent
source=here.parent/'HDBLAST_ACTIVE_20261230'
sys.path.insert(0,str(source))
from launch import Four,Shifted,grids

def undo(wave,a,count):
    # Invert each fourth-order step of switch.py in reverse order.
    u=wave.basis(a)
    n2=np.arange(1,5)**2
    y2=wave.s[:,None]
    Q=sum(q.reshape([len(q) if i==j else 1 for j in range(4)])
          for i,(q,*_) in enumerate(wave.rad)).ravel()
    V=wave.pot0[:,None]-.5*sum(q.reshape([len(q) if i==j else 1 for j in range(4)])*(f*f-n2[i])
                               for i,(q,_,_,f) in enumerate(wave.rad)).ravel()
    alpha=1/(2-2**(1/3))
    dt=.15/count*np.array([alpha,1-2*alpha,alpha])
    op=[]
    for h in (dt[0]/2,(dt[0]+dt[1])/2):
        op.append((np.exp(1j*h*wave.t)[:,None],
                   [(v.T*np.exp(1j*h*e))@v for q,v,e,f in wave.rad]))
    def reverse_drift(u,j):
        phase,m=op[j]
        a=dst(phase*dst(u,type=1,norm='ortho',axis=0),type=1,norm='ortho',axis=0)
        return wave.mix(a,m)
    for k in reversed(range(count)):
        u=reverse_drift(u,0)
        for j in (2,1,0):
            t=k*.15/count+sum(dt[:j])+dt[j]/2
            z=100*np.cos(np.pi*t/.30)**4*y2
            W=V+.5*(z*Q-(np.sqrt(n2+z)@n2)[:,None])
            u*=np.exp(1j*dt[j]*W)
            u=reverse_drift(u,int(j>0))
    return u,float(abs(u.ravel())**2 @ np.tile(Q,wave.N))

def recover(row,folder):
    name=row['run']
    tag=name.split('_')[0]
    _,N,L,dims,_,count=grids[tag]
    wave=(Shifted if tag=='shift' else Four)(10,N,L,dims)
    wave.G=float(row['ground'])
    a=np.load(folder/(name+'.npy'))
    assert a.shape==(N,*dims)
    u,Q=undo(wave,a,count)
    assert abs(np.linalg.norm(u)**2-1)<1.e-8
    wave.u=u  # Unused placeholder for ground overlap in observe().
    v=wave.observe(u)
    for k,j in [('K','pump4'),('chi','chi4'),('H','H')]:
        assert abs(v[k]-float(row[j]))<1.e-8, (k,v[k],row[j])
    return dict(run=name,N=N,Q=f'{Q:.8f}')

if __name__=='__main__':
    if not __debug__ or len(sys.argv)!=2:
        raise SystemExit('python3 -B radii.py CACHE > recovered.csv')
    writer=csv.DictWriter(sys.stdout,lineterminator="\n",fieldnames=['run','N','Q'])
    writer.writeheader()
    with (source/'states.csv').open() as f:
        for row in csv.DictReader(f):
            writer.writerow(recover(row,Path(sys.argv[1])))
            sys.stdout.flush()
