"""Reconstruct scalar work on the original Cloud 5 trajectories up to a common target."""
from pathlib import Path
from runpy import run_path
import sys
import json
import numpy as np

ROOT=Path(__file__).resolve().parent
GOAL=7.5e-8


def audit(drain,n,pulse,rate):
    waves=drain['W']
    w=drain['Damped'](rate,60)
    traj=waves['launch'](n,pulse,w)['table']
    density=w.densities(traj[:,10:-3],traj[:,2])
    hits=np.flatnonzero(density>=GOAL)
    if len(hits):
        i=hits[0]
        def target(z):return w.rate(z[0],z[3],z[8:-3])[0]-GOAL
        t,z=waves['interpolate'](traj,i,target,w)
        traj=np.vstack([traj[:i],np.r_[t,0,z]])
    t,j,a,H,phi,u,mass,work,_,eta=traj[:,:10].T
    X,Y=traj[:,10:12],traj[:,12:14]
    A=a*u
    norm=lambda v:np.linalg.norm(v,axis=1)
    I=(X-X[0])/3
    D=I@X[0]+1.5*norm(I)**2
    signed=norm(I).max()
    path=np.trapezoid(norm(Y),eta)
    variation=np.abs(np.diff(A)).sum()+abs(A[-1])
    estimate=w.B*(A[-1]*D[-1]-np.trapezoid(D,A))
    integral=(np.diff(eta)[:,None]*(Y[1:]+Y[:-1])/2).sum(axis=0)
    data=dict(n=n,rate=rate*1000,pulse=pulse,hit=bool(len(hits)),t=t[-1],eta=eta[-1],
              a_min=min(a),a_max=max(a),H_max=max(H),A0=A[0],A_max=max(abs(A)),
              total_variation_plus_end=variation,signed_max=signed,length=path,
              peak_rms=max(norm(Y)/a**2)/np.sqrt(2e-25),
              density=w.rate(a[-1],u[-1],traj[-1,10:-3])[0],work=work[-1],
              reconstructed=estimate,work_relative_error=abs(estimate/work[-1]-1),
              primitive_relative_error=np.linalg.norm(integral-I[-1])/signed)
    print(data,flush=True)
    return data


def run():
    model=run_path(str(ROOT/'base/base/study/drain.py'))
    return [audit(model,n,pulse,r) for r in [290,320] for pulse in [0,1] for n in [8192,16384]]


if __name__=='__main__':
    results=run()
    stored=json.loads((ROOT/'history.json').read_text())
    for row,prev in zip(results,stored,strict=True):
        if row.keys()!=prev.keys():raise ValueError('columns')
        for k in row:
            if k in ['primitive_relative_error','work_relative_error']:
                if not 0<=row[k]<3e-6:raise ValueError(k)
            elif not np.isclose(row[k],prev[k],rtol=5e-6,atol=1e-16):
                raise ValueError((k,row[k],prev[k]))
        if (row['A0']!=0 or row['A_max']>.75 or row['total_variation_plus_end']>1.5
            or row['H_max']>=0 or not 4.69<=row['a_min']<=row['a_max']<=4.71
            or row['t']>.011 or row['hit']!=(row['rate']==290000)):
            raise ArithmeticError(row)
        if row['hit']!=(row['peak_rms']>4.106e6 and row['signed_max']>7.87435e-8):
            raise ArithmeticError('comparison')
    print('Reproduced eight path comparisons.')
