"""Two finite response timescales (wave drive and material memory), no bath switch."""
from concurrent.futures import ProcessPoolExecutor
import json
from math import exp, sqrt
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory
import subprocess
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import hyp1f1

HERE = Path(__file__).resolve().parent
drain = run_path(str(HERE/'drain.py'))
W = drain['W']
Wave = W['Wave']
JOBS = [(nu,q,mix,n) for n in (4096,8192) for q in (.1,1.,5.)
        for nu in (290000,320000) for mix in (0,1)]


def need(test,label):
    if not test:
        raise ArithmeticError(label)


def update(eta,y,p0,history,tau,gain):
    """Integrate tau p' + p = gain y over the last step with polynomial y."""
    h = eta-history[-1][9]
    need(h>0,'nonpositive conformal step')
    ratio = h/tau
    nodes = [1.]
    values = [y]
    for row in reversed(history[-3:]):
        nodes.append((row[9]-history[-1][9])/h)
        values.append(row[12:14])
    # Moments of x^j against ratio*exp[-ratio*(1-x)] on [0,1].
    js = np.arange(len(nodes))
    moments = ratio*hyp1f1(1,js+2,-ratio)/(js+1)
    weights = np.linalg.solve(np.power(nodes,js[:,None]),moments)
    return exp(-ratio)*p0+gain*(weights@np.asarray(values))


class Response(Wave):
    def __init__(self,nu,q):
        super().__init__()
        self.nu, self.q = nu,q
        self.tau, self.gain = q/nu,sqrt(q)
        need(self.d==2 and self.n[0]==3,'single primary harmonic only')

    def start(self,a):
        # The last three variables are the two normalized currents and dissipation.
        return np.r_[super().start(a),0.,0.,0.]

    def refresh(self,guess,history):
        if history:
            guess[35:37] = update(guess[30],guess[33:35],history[-1][14:16],
                                 history,self.tau,self.gain)

    def rate(self,a,u,v):
        rad,force,dv = super().rate(a,u,v[:4])
        y,p,d = v[2:4],v[4:6],v[6]
        pp = p@p
        dv[2:4] -= (self.nu/(self.gain*a))*p
        dp = (self.gain*y-p)/(self.tau*a)
        return rad+(.5*pp+d)/a**4,force,np.concatenate((dv,dp,[pp/(self.tau*a)]))

    def spectrum(self,a,v):
        return np.array([.5*(v[:4]@v[:4]),.5*(v[4:6]@v[4:6]),v[6]])/a**4

    def densities(self,v,a):
        return (.5*np.sum(v[:,:6]**2,axis=1)+v[:,6])/a**4

    def audit(self,traj,result):
        d = traj[:,-4]
        need(min(d)>=-1e-62 and min(np.diff(d))>=-1e-40,'drain decreases')
        result['max_step_over_tau'] = float(max(np.diff(traj[:,9]))/self.tau)


def launch(n,mix,w):
    """Reuse the launch patch with one extra hook at every current evaluation."""
    switch = W['SWITCH']
    expmt,_ = run_path(str(switch))['inputs']()
    with TemporaryDirectory() as tmp:
        dest=Path(tmp)/'arrival.py'
        subprocess.run(['patch','-s','-F0','-o',str(dest),str(switch)],cwd=tmp,
                       input=(HERE/'feedback.patch').read_bytes(),check=True)
        code = dest.read_text()
        target = '            rad, drag, dxy = wave.rate(a, u, guess[31:])'
        need(code.count(target)==1,'launch interface')
        dest.write_text(code.replace(target,'            wave.refresh(guess, wall_states)\n'+target))
        march = run_path(str(dest))['march']
    row = march(expmt.source(mix),expmt.p,expmt.port,n,-1,expmt.gap,trace=True,wave=w)
    need(row['gap']>0 and row['control']>0 and np.isfinite(row['table']).all(),'invalid launch')
    return row


def case(job):
    nu,q,mix,n = job
    w = Response(nu,q)
    row = W['run'](n,mix,'response',w=w,launcher=launch)
    end,stop = row['end'],row['stop']
    for point in (end,stop):
        need(min(point['spectrum'])>=0 and abs(sum(point['spectrum'])-point['r'])<1e-15,
             'invalid split')
        need(abs(point['a']**4*point['r']-w.initial-point['transfer'])<1e-4,
             'wave work')
    ledgers = {**row['pulse']['diag']}
    for k,v in row.get('post_checks',{}).items():
        ledgers[k]=max(ledgers[k],v)
    need(row['outcome'] in ('crest','reverse') and end['H']<0,'unclassified climb')
    selected = {k:row[k] for k in ('mix','n','target','arrival','outcome','max_step_over_tau')}
    def point(z):
        return {k:z[k] for k in ('t','phi','u','a','H','spectrum','incident','returned','transfer')}
    obs = dict(nu=nu,q=q,**selected,stop=point(stop),end=point(end),
               ledgers=ledgers,radial=row['pulse']['radial'],
               cut_target=bool(row['arrival']=='cut' and stop['spectrum'][2]>=row['target']))
    print(job,obs['arrival'],obs['outcome'],end['t'],obs['cut_target'],max(ledgers.values()),flush=True)
    return obs


def frozen_test():
    """Compare constant-drive exact growing solutions against both rate functions."""
    A,n,nu = .6,3,320000
    rhs = n*(Wave().B*A-n)
    s0 = 2*rhs/(sqrt(nu**2+4*rhs)+nu)
    rates = []
    errors = []
    for q in (0.,1e-7,.1,1.,5.):
        tau = q/nu
        s = brentq(lambda x: x*x+nu*x/(1+tau*x)-rhs,0,sqrt(rhs))
        rates.append(s)
        if q==1e-7:
            need(abs(s/s0-1)<2e-8,'vanishing memory limit')
            continue
        if q:
            w = Response(nu,q)
            p = sqrt(q)*s/n/(1+tau*s)
            v = np.array([1.,0.,s/n,0.,p,0.,0.])
            power = p*p/tau
        else:
            w = drain['Damped'](nu//1000,60)
            v = np.array([1.,0.,s/n,0.,0.])
            power = nu*(s/n)**2
            need(abs(s/s0-1)<1e-14,'instantaneous exponent')
        sol=solve_ivp(lambda t,z:w.rate(1.,A,z)[2],(0,1/s),v,method='DOP853',
                      rtol=2e-12,atol=1e-15)
        expected = exp(1.)*v
        expected[-1] = power*np.expm1(2.)/(2*s)
        err = np.max(abs(sol.y[:,-1]-expected)/np.maximum(abs(expected),1.))
        need(sol.success and err<1e-9,'growing solution')
        errors.append(float(err))
    need(all(np.diff(rates)>0),'growth monotonicity')
    # Independent quadrature for the exact current step with a cubic test input.
    nodes,weights = np.polynomial.legendre.leggauss(48)
    x=(nodes+1)/2
    def signal(z):
        return np.array([2-z+z**3,1+z*z-4*z**3])
    history = []
    for eta in (-2.4,-1.1,0.):
        row = np.zeros(16)
        row[9], row[12:14] = eta,signal(eta)
        history.append(row)
    p0 = np.array([.7,-.3])
    errors_q=[]
    for r in (.01,.2,1.,4.):
        updated = update(1.,signal(1.),p0,history,1/r,.8)
        exact = exp(-r)*p0+.8*signal(x)@(r/2*weights*np.exp(-r*(1-x)))
        errors_q.append(float(max(abs(updated-exact))))
    need(max(errors_q)<1e-12,'cubic convolution')
    return dict(growth_q=[0.,1e-7,.1,1.,5.],growth_rates=rates,
                max_exact_error=max(errors),max_convolution_error=max(errors_q))


def summarize(rows):
    need([(r['nu'],r['q'],r['mix'],r['n']) for r in rows]==JOBS,'job list')
    dt,ds=0.,0.
    for old,new in zip(rows[:12],rows[12:]):
        for key in ('arrival','outcome','cut_target'):
            need(old[key]==new[key],'outcome drift')
        for key in ('stop','end'):
            dt=max(dt,abs(old[key]['t']-new[key]['t']))
            ds=max(ds,abs(old[key]['spectrum'][2]/new[key]['spectrum'][2]-1))
    residual = max(max(row['ledgers'].values()) for row in rows)
    radial = max(row['radial'] for row in rows)
    need(dt<2e-5 and ds<.005 and max(residual,radial)<1e-4,'resolution or ledger')
    fine = rows[12:]
    cuts = [r for r in fine if r['arrival']=='cut']
    return dict(cases=len(fine),cuts=len(cuts),cut_target_count=sum(r['cut_target'] for r in cuts),
                crests=sum(r['outcome']=='crest' for r in fine),
                joint=sum(r['outcome']=='crest' and r['cut_target'] for r in fine),
                max_ledger=residual,max_radial=radial,max_time_change=dt,
                max_relative_reservoir_change=ds)


def compare(x,y):
    if isinstance(x,dict):
        need(x.keys()==y.keys(),'dictionary keys')
        for k in x:
            compare(x[k],y[k])
    elif isinstance(x,list):
        need(len(x)==len(y),'row count')
        for a,b in zip(x,y):
            compare(a,b)
    elif isinstance(x,float):
        need(np.isclose(x,y,atol=1e-11,rtol=3e-5),'numerical replay')
    else:
        need(x==y,'stored label')


if __name__=='__main__':
    tests = frozen_test()
    archive = json.loads((HERE/'response.json').read_text())
    need(sys.argv[1:] in ([],['all']),'usage: response.py [all]')
    if sys.argv[1:]:
        with ProcessPoolExecutor(max_workers=2) as pool:
            rows=list(pool.map(case,JOBS))
    else:
        rows=archive['runs']
    report=dict(frozen=tests,summary=summarize(rows),runs=rows)
    compare(report,archive)
    print(json.dumps(report['summary'],indent=2,sort_keys=True))
