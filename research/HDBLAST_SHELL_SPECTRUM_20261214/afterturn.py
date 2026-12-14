"""Enclose complete expansion episodes. Cross-check bounces with an independent integrator."""
from fractions import Fraction
from importlib.util import module_from_spec, spec_from_file_location
from math import ceil, exp, floor, isfinite
from pathlib import Path
import struct
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar

HERE=Path(__file__).resolve().parent
MASS=.08


def archive():
    spec=spec_from_file_location('background',HERE.parent/'HDBLAST_ANGULAR_RESOLUTION_20261214'/'background.py')
    bg=module_from_spec(spec)
    spec.loader.exec_module(bg)
    assert bg.MASS==MASS
    return bg.read_line()


def enclose(binary,record,reflection,ref):
    points=record['incident']
    a,H,phi,u=record['first_state'][:4]
    assert phi==u==0 and len(points)>1 and all(p[0]<q[0] for p,q in zip(points,points[1:]))
    seq=[a,H]+[v for pair in points for v in pair]
    args=[len(points)-1,reflection,ref]
    result=subprocess.run([str(binary),*map(str,args)],stdout=subprocess.PIPE,check=True,
                          input=struct.pack(f'={len(seq)}d',*seq))
    bounds={}
    for name,pair in zip(('up','down','peak','growth','checkpoint'),result.stdout.splitlines(),strict=True):
        lo,hi=map(float,pair.split())
        assert 0<=lo<=hi and isfinite(hi)
        # The 17-digit binary64 round-trip happens before outward decimal rounding.
        scale=10**8 if name in ('peak','growth') else 10**5
        bounds[name+'_min']=floor(Fraction(lo)*scale)/scale
        bounds[name+'_max']=ceil(Fraction(hi)*scale)/scale
    if reflection==-300:
        assert 5<bounds['up_min'] and bounds['up_max']<bounds['down_min']
        assert bounds['down_max']<bounds['checkpoint_min']
        assert 0<bounds['peak_min']<=bounds['peak_max']<.0034
        assert 0<bounds['growth_min']<=bounds['growth_max']<.0024
    else:
        assert all(v==0 for k,v in bounds.items() if not k.startswith('checkpoint'))
    return bounds


def reference(line,case,R,fine):
    # Unlike the old line.track(), evolve both sides of the bounce.
    pre,drive=line.pulse(case,fine)
    cutoff=pre[7,-1]
    y=pre[:,-1].copy()
    y[7]=0.
    grids=(pre[7],np.linspace(cutoff,.05,2001 if fine else 1001),
           np.linspace(.05,2.,4001 if fine else 2001))
    steps=(cutoff/192,.0002,.02)
    old=[None]*3
    turns=[]
    peak=0.
    total=0.
    delay_power=[None]*3
    past=0.
    for k in range(13):
        waves=[]
        powers=[]
        for i,(nodes,step) in enumerate(zip(grids,steps)):
            if k==0 and i==0:
                states=pre
            else:
                def rate(x,st):
                    alpha=exp(st[0])
                    q=line.rhs(st,MASS,back=R*float(old[i](x)) if k else 0.)
                    return [v*alpha for v in q[:7]]+[alpha,q[-1]*alpha]

                def crossing(x,st):
                    return st[1]

                sol=solve_ivp(rate,(nodes[0],nodes[-1]),y,method='DOP853',
                              dense_output=True,events=crossing,rtol=2e-12 if fine else 2e-10,
                              atol=2e-15 if fine else 2e-13,max_step=step/(2 if fine else 1))
                assert sol.success
                y=sol.y[:,-1]
                states=sol.sol(nodes)
                turns.extend(sol.y_events[0])
                vel=line.a0*np.exp(states[0])*states[1]
                j=int(np.argmax(vel))
                if vel[j]>0 and 0<j<len(nodes)-1:
                    def cost(x):
                        n,H=sol.sol(x)[:2]
                        return -line.a0*exp(n)*H
                    opt=minimize_scalar(cost,bounds=(nodes[j-1],nodes[j+1]),method='bounded',
                                        options={'xatol':1e-12})
                    assert opt.success
                    peak=max(peak,-opt.fun)
                peak=max(peak,float(vel[j]))
            fn,primitive,res,low,_=line.record(nodes,states,MASS,drive if not k and not i else 0.,
                                                old[i],R if k else 0.)
            assert res<2e-10 and low>=0
            waves.append(fn)
            power=primitive(nodes)
            powers.append(power)
            cumulative=power+total
            assert max(abs(cumulative-states[8]))<1e-8
            total+=power[-1]
            if k:
                # The old channel interval contributes a delayed cumulative integral.
                delayed=past+sum(q[-1] for q in delay_power[:i])+delay_power[i]
                cumulative-=R**2*delayed
            assert max(abs(np.exp(4*states[0])*states[4]-cumulative))<1e-8
            if len(turns)==2:
                assert y[1]<0
                up,down=turns
                energy=line.potential(up[2],MASS)[0]+up[3]**2/2+up[4]
                assert abs(up[6]-energy)<2e-10
                return dict(up=float(up[7]+line.inputs[case]['incident'][-1][0]),
                            down=float(down[7]+line.inputs[case]['incident'][-1][0]),
                            peak=float(peak),growth=float(down[0]-up[0]),a_bounce=line.a0*exp(up[0]),
                            mass_bounce=float(up[5]),e_bounce=float(energy))
        if k:
            past+=sum(q[-1] for q in delay_power)
        old=waves
        delay_power=powers
    raise AssertionError('Missing positive episode')


def run():
    if not __debug__:
        raise SystemExit('Keep assertions enabled.')
    line=archive()
    rows=[]
    with TemporaryDirectory() as tmp:
        binary=Path(tmp)/'afterturn'
        subprocess.run(['g++','-std=c++17','-O3','-ffp-contract=off','-fno-fast-math',
                        '-Wall','-Wextra',str(HERE/'afterturn.cpp'),'-o',str(binary)],check=True)
        for reflection in (-300,300,-125,125):
            R=reflection/1000.
            for case in ('0-16384','1-16384'):
                for ref in (1,2):
                    bounds=enclose(binary,line.inputs[case],reflection,ref)
                    if reflection==-300:
                        values=reference(line,case,R,ref==2)
                        for k in ['up','down','peak','growth']:
                            assert bounds[k+'_min']<=values[k]<=bounds[k+'_max']
                        if ref==2:
                            assert max(abs(values[k]-prev[k]) for k in values)<1e-5
                        prev=values
                        outcome='recollapse'
                    else:
                        values=dict(up=0.,down=0.,peak=0.,growth=0.,a_bounce=0.,mass_bounce=0.,e_bounce=0.)
                        outcome='contraction'
                    rows.append(dict(case=case,R=R,refinement=ref,outcome=outcome,**bounds,**values))
                print('Checked evolution',case,R,flush=True)
    return rows
