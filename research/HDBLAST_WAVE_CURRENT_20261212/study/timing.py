"""A separate, assumed handoff at variable delays after a measured cut."""
from pathlib import Path
from runpy import run_path
import json
import sys
import numpy as np
from scipy.integrate import solve_ivp

HERE=Path(__file__).resolve().parent
D=run_path(str(HERE/'drain.py'))
W=D['W']


def experiment(mix,n):
    w=D['Damped'](290,60)
    pulse=W['launch'](n,mix,w)
    if pulse['steps']!=n or pulse['power']!=0 or pulse['status']!='closed':
        raise ArithmeticError('Unfinished launch')
    t=pulse['table'][-1,0]
    y=pulse['table'][-1,2:].copy()
    cut=W['state'](t,y,w)
    y[4]+=cut['junction']
    if abs(cut['junction'])>4e-5: raise ArithmeticError('Projection too large')
    def zero(s,z): return z[3]
    zero.terminal=True
    zero.direction=-1
    atol=np.full_like(y,2e-16)
    atol[8:-3]=1e-35
    sol=solve_ivp(lambda s,z:W['rhs'](z,0,w),(0,.05),y,atol=atol,rtol=8e-13,
                  max_step=5e-6,method='DOP853',events=zero,dense_output=True)
    if (not sol.success or sol.status!=1 or max(sol.y[2])>=W['CREST'] or
            max(sol.y[1])>=0 or sol.t[-1]<.0031): raise ArithmeticError('Guard failure')
    def sample(delay,fine=False):
        z=sol.sol(delay)
        part=W['state'](t+delay,z,w)
        if not (part['u']>0 and part['r']>=part['required'] and
                abs(part['junction'])<1e-10 and abs(part['r']*part['a']**4-
                w.initial-part['transfer'])<1e-10):
            raise ArithmeticError('Invalid conversion')
        out=D['thermal'](part,fine=fine)
        if not out['valid_bias']: raise ArithmeticError('Invalid bias')
        return dict(delay=delay,cut_to_switch=part,thermal=out,crest='crest' in out['events'])
    grid=[sample(k*.0005) for k in range(7)]+[sample(.99*sol.t[-1])]
    lo,hi=next((x,z) for x,z in zip(grid,grid[1:]) if x['crest'] and not z['crest'])
    trail=[]
    for i in range(10):
        middle=sample((lo['delay']+hi['delay'])/2)
        trail.append(middle)
        if middle['crest']: lo=middle
        else: hi=middle
    tight=[sample(x['delay'],True) for x in (lo,hi)]
    if [r['crest'] for r in tight]!=[True,False]:
        raise ArithmeticError('Tight solver disagrees')
    return dict(mix=mix,n=n,cut=cut,reversal_delay=sol.t[-1],grid=grid,
                bisection=trail,final_pair=tight)


if __name__=='__main__':
    mix,n=map(int,sys.argv[1:3])
    out=experiment(mix,n)
    (Path(sys.argv[3])/f'timing-{mix}-{n}.json').write_text(
        json.dumps(out,indent=2,allow_nan=False)+'\n')
    print(mix,n,[(x['delay'],x['thermal']['screen']) for x in out['final_pair']],flush=True)
