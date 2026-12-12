"""Coupled HDblast long-wave test. The archived model is patched only in a temp dir."""
from pathlib import Path
import json
import math
import runpy
import subprocess
from tempfile import TemporaryDirectory
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicHermiteSpline
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
BASE = ROOT/'base/research'
PRIOR = BASE/'HDBLAST_GAUGE_HEATING_20261212'
SWITCH = BASE/'HDBLAST_AUTONOMOUS_SWITCH_20261212/switch.py'
V = runpy.run_path(str(PRIOR/'vacuum.py'))
P = runpy.run_path(str(PRIOR/'plasma.py'))
cold = json.loads((PRIOR/'results.json').read_text())['runs']
CREST = .0012
CASES = {'primary':{}, '34':dict(high=4), '3456':dict(high=6),
         'small':dict(seed=1e-70), 'large':dict(seed=1e-50),
         'magnetic':dict(phase='M'), 'electric':dict(phase='E'),
         **{'K'+str(k):dict(K=k) for k in (10,100,650,10000)},
         'uncoupled':dict(K=0), 'empty':dict(seed=0), 'opposite':dict(sign=-1)}


class Wave:
    """Each n has two columns, independent orthogonal initial conditions."""
    def __init__(self, K=1000, seed=1e-60, high=3, phase='both', sign=1):
        self.K, self.seed, self.phase, self.sign = K, seed, phase, sign
        self.B = sign * V['bound'](K)['coupling'] if K else 0.
        self.n = np.repeat(np.arange(3,high+1,dtype=float),2)
        self.d = len(self.n)

    def start(self,a):
        self.a0 = a
        self.initial = self.seed*a**4
        s = math.sqrt(2*self.initial/self.d)
        x, y = {'both':(s,s),'M':(s*math.sqrt(2),0),'E':(0,s*math.sqrt(2))}[self.phase]
        self.x0 = np.tile([x,0.],self.d//2)
        return np.r_[self.x0,np.tile([0.,y],self.d//2)]

    def rate(self,a,u,v):
        x, y = v[:self.d], v[self.d:]
        der = np.empty_like(v)
        der[:self.d] = self.n*y/a
        der[self.d:] = (self.B*u-self.n/a)*x
        return .5*(v@v)/a**4, self.B*(x@y)/a**4, der

    def momentum(self,v):
        x = v[:self.d]
        return .5*self.B*((x*x-self.x0*self.x0)@(1/self.n))

    def spectrum(self,a,v):
        return (v.reshape(2,-1,2)**2).sum(axis=(0,2))*.5/a**4

    def densities(self,v,a):
        return .5*np.sum(v**2,axis=1)/a**4

    def minimum(self,u):
        # Required density for the reference small-bias test IF equilibrated.
        return (math.sqrt(P['D']*self.K/(P['KAPPA']*P['C']))*abs(u)/.1)**4


def launch(n,mix,w):
    exp,_ = runpy.run_path(str(SWITCH))['inputs']()
    with TemporaryDirectory() as tmp:
        dest=Path(tmp)/'arrival.py'
        subprocess.run(['patch','-s','-F0','-o',str(dest),str(SWITCH)],cwd=tmp,
                       input=(HERE/'feedback.patch').read_bytes(),check=True)
        march=runpy.run_path(str(dest))['march']
    result=march(exp.source(mix),exp.p,exp.port,n,-1,exp.gap,trace=True,wave=w)
    if result['gap']<=0 or result['control']<=0 or not np.isfinite(result['table']).all():
        raise ValueError('Invalid gap, control or trace')
    return result


def rhs(y, j, w):
    # Common proper-time equations for interpolating events and continuing the climb.
    a,H,phi,u,mu,I,J,eta = y[:8]
    rad, drag, dxy = w.rate(a,u,y[8:-3])
    _, slope, e, p, _, b2 = P['matter'](phi,u,rad)
    b = math.sqrt(b2)
    F, L = j*j,(j-b*u)**2
    external = 2*b*j-b2*u-slope
    return np.r_[a*H, a**-2-2*mu/a**4-(1+e)*(3*u*u+4*rad)-F-L, u,
                 external-3*H*u-drag, -2*a**4*((1+e+H)*F-(1+e-H)*L),
                 a**4*u*drag, a**3*external, 1/a, dxy, a**3*F,a**3*L,-3*H*a**3*p]


def interpolate(table, idx, func, w):
    pts=table[idx-1:idx+1]
    t=pts[:,0]
    spline=CubicHermiteSpline(t,pts[:,2:],[rhs(row[2:],row[1],w) for row in pts])
    time=brentq(lambda s: func(spline(s)),*t,xtol=1e-16)
    return time,spline(time)


def state(t,y,w):
    a,H,phi,u,mu,I,J,eta=y[:8]
    v=y[8:-3]
    r,drag,_=w.rate(a,u,v)
    e=P['matter'](phi,u,r)[2]
    return dict(t=t,a=a,H=H,phi=phi,u=u,mu=mu,eta=eta,r=r,required=w.minimum(u),
                spectrum=w.spectrum(a,v).tolist(),incident=y[-3],returned=y[-2],
                e=e,transfer=I,external_impulse=J,force=drag,
                junction=a**4*(H*H+a**-2-e*(2+e))-mu)


def post(t,y,w):
    def crest(t,y): return y[2]-CREST
    def reverse(t,y): return y[3]
    def turn(t,y): return y[1]
    def lock(t,y): return y[0]**2-2*y[4]
    gates=[crest,reverse,turn,lock]
    for fn in gates:
        fn.terminal=True
        fn.direction=1 if fn in (crest,turn) else -1
    y=y.copy()
    correction=state(t,y,w)['junction']
    y[4]+=correction
    atol=np.full_like(y,2e-16)
    atol[8:-3]=1e-55
    sol=solve_ivp(lambda t,y:rhs(y,0,w),(t,t+.05),y,method='DOP853',max_step=1e-5,
                  rtol=2e-12,atol=atol,events=gates)
    if not sol.success or not np.isfinite(sol.y).all(): raise ArithmeticError(sol.message)
    hit=next((f.__name__ for f,ts in zip(gates,sol.t_events) if len(ts)),'timeout')
    checks=dict(junction=0.,wave=0.,impulse=0.,energy=0.)
    for z in sol.y.T:
        a,H,phi,u,mu,I,J,eta=z[:8]
        v=z[8:-3]
        rad=w.rate(a,u,v)[0]
        e=P['matter'](phi,u,rad)[2]
        checks['junction']=max(checks['junction'],abs(a**4*(H**2+a**-2-e*(2+e))-mu))
        checks['wave']=max(checks['wave'],abs(a**4*rad-w.initial-I))
        checks['impulse']=max(checks['impulse'],abs(a**3*u+w.momentum(v)-J))
        checks['energy']=max(checks['energy'],abs(a**3*e-z[-3]+z[-2]-z[-1]-w.initial/w.a0))
    return hit,state(sol.t[-1],sol.y[:,-1],w),correction,checks


def run(n,mix,name,save=None,w=None,launcher=launch):
    if w is None: w=Wave(**CASES[name])
    target=.5e-4*cold[f'16384-{mix}-main']['cut']['u']**2
    pulse=launcher(n,mix,w)
    table=pulse.pop('table')
    y=table[-1,2:]
    t=table[-1,0]
    tag='cut'
    for kind,func in [('reverse',lambda z:z[3]),('crest',lambda z:CREST-z[2]),
                      ('turn',lambda z:-z[1])]:
        if func(y)<=0:
            tag=kind
            t,y=interpolate(table,len(table)-1,func,w)
            break
    if tag=='cut' and (pulse['status']!='closed' or pulse['power']>1e-18 or pulse['steps']!=n):
        raise ValueError('Not a closed cut')
    stop=state(t,y,w)
    traj=np.vstack((table[:-1],np.r_[t,table[-1,1],y]))
    a=traj[:,2]
    v=traj[:,10:-3]
    r=w.densities(v,a)
    A=a*traj[:,5]
    gain=r-w.initial/a**4
    indices=np.flatnonzero(gain>=target)
    gate=None
    if len(indices):
        i=indices[0]
        def test(z): return w.rate(z[0],z[3],z[8:-3])[0]-w.initial/z[0]**4-target
        gate=state(*interpolate(traj,i,test,w),w)
    result=dict(name=name,mix=mix,n=n,B=w.B,K=w.K,seed=w.seed,phase=w.phase,
                target=target,gate=gate,arrival=tag,stop=stop,pulse=pulse,
                peak_gain=max(gain),peak_au=max(abs(A)),variation=abs(A[-1])+sum(abs(np.diff(A))),
                outcome=tag,end=stop)
    if hasattr(w,"audit"): w.audit(traj,result)
    if tag=='cut':
        hit,end,shift,checks=post(t,y,w)
        result.update(outcome=hit,end=end,mu_shift=shift,post_checks=checks)
    if save is not None:
        if gate is None or tag!='reverse': raise ValueError('Unexpected primary outcome')
        np.savez_compressed(save/f'drive_{mix}.npz',t=table[:,0],j=table[:,1],a0=a[0],
                            H0=table[0,3],mu0=pulse['mu0'],t_gate=gate['t'],t_stop=t,
                            phi_stop=stop['phi'],r_stop=stop['r'],H_stop=stop['H'],
                            phi=traj[:,4],u=traj[:,5],r=r,a=a,trace_t=traj[:,0],H=traj[:,3])
    return result


def execute(args):
    name,m,n,path=args
    path=Path(path)
    m,n=int(m),int(n)
    out=run(n,m,name,path if name=='primary' and n==16384 else None)
    (path/f'{name}-{m}-{n}.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print(name,m,n,out['arrival'],out['outcome'],out['end']['t'],out['end']['phi'],
          out['peak_gain'],out['pulse']['diag'],flush=True)


if __name__=='__main__':
    execute(sys.argv[1:])
