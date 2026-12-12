"""Exploratory passive current. All dissipation is stored, no heat law during arrival."""
import json
import math
from pathlib import Path
from runpy import run_path
import sys
import numpy as np

HERE=Path(__file__).resolve().parent
W=run_path(str(HERE/'waves.py'))
RATES=(160,200,220,240,250,260,270,280,290,300,310,320,340,360,400)


class Damped(W['Wave']):
    def __init__(self,rate,exponent):
        super().__init__(seed=10.**(-exponent))
        self.nu=rate*1000

    def start(self,a):
        return np.r_[super().start(a),0.]

    def rate(self,a,u,v):
        rad,force,dv=super().rate(a,u,v[:-1])
        y=v[self.d:-1]
        dv[self.d:]-=(self.nu/a)*y
        return rad+v[-1]/a**4,force,np.append(dv,(self.nu/a)*(y@y))

    def spectrum(self,a,v):
        return np.append(super().spectrum(a,v[:-1]),v[-1]/a**4)

    def densities(self,v,a):
        return super().densities(v[:,:-1],a)+v[:,-1]/a**4

    def audit(self,traj,result):
        drain=traj[:,-4]
        if min(drain)<-1e-62 or min(np.diff(drain))<-1e-40:
            raise ArithmeticError("Nonmonotone passive account")
        result['nu']=self.nu
        result['min_drain']=min(drain)


def thermal(cut,keep_mu=False,fine=False):
    # Invert only the archived code's initial change of variables. At the first
    # post-cut point this gives exactly the measured speed and the whole pool.
    u,r=cut['u'],cut['r']
    squared=u*u+2*r
    delta=2*r/squared
    dummy=dict(cut,r=0.,x=0.,u=math.sqrt(squared))
    if abs(dummy['u']*math.sqrt(1-delta)-u)>5e-15:
        raise ArithmeticError("Speed mismatch")
    row=W['P']['evolve'](dummy,delta,1000,keep_mu=keep_mu,fine=fine)
    if abs(row['cut_r']/r-1)>1e-12: raise ArithmeticError("Pool mismatch")
    row['equivalent_delta']=row.pop('delta')
    row['valid_bias']=bool(row['max_bias']<=.1)
    return row


def run(rate,exponent,mix,n):
    w=Damped(rate,exponent)
    row=W['run'](n,mix,'drain',w=w)
    c=row['stop']
    row['joint']=bool(row['arrival']=='cut' and c['spectrum'][-1]>=row['target']
                      and row['outcome']=='crest')
    row['thermal']=None
    if row['arrival']=='cut' and c['r']>=c['required']:
        row['thermal']=thermal(c)
        if n==16384:
            row['thermal_fine']=thermal(c,fine=True)
            row['thermal_project']=thermal(c,keep_mu=True)
    return row


if __name__=='__main__':
    rate,exponent,mix,n=map(int,sys.argv[1:5])
    dest=Path(sys.argv[5])
    row=run(rate,exponent,mix,n)
    (dest/f'drain-{rate}-{exponent}-{mix}-{n}.json').write_text(
        json.dumps(row,indent=2,allow_nan=False)+'\n')
    th=row['thermal'] or {}
    print(rate,exponent,mix,n,row['arrival'],row['stop']['spectrum'],row['outcome'],
          row['joint'],th.get('outcome'),th.get('screen'),max(row['pulse']['diag'].values()),flush=True)
