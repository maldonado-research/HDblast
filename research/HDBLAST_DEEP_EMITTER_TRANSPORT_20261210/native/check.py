"""Replay two archived source shapes and check the causal and energy bounds."""
import argparse
import json
from math import cos, pi, sin, sqrt
from pathlib import Path
import runpy

import numpy as np
from scipy.integrate import quad
from scipy.linalg import expm
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
run_profile = runpy.run_path(str(HERE.parent/'finite/check.py'))['run_profile']
PARENT = 'HDBLAST_GRAVITATING_PREPARATION_20261204'
EARLY = 'HDBLAST_PULSE_TRIGGERED_RELEASE_20261204/early/results.json'
HOLDOUT = 'HDBLAST_EMITTER_INTERFERENCE_20261203/runs/holdout.json'
HANDOFF = 'HDBLAST_EMPTY_MODE_PREPARATION_20261204/handoff-results.json'


def read(path):
    return json.loads(path.read_bytes())


def timing(parent, early):
    r = parent['separate_emitter']
    mass, a0, rlim, energy = (r[k] for k in ('gap_mass','wall_radius','maximum_untrapped_radius_full_energy','energy_per_tube'))
    hrad = r['horizon_radius']
    def metric(x):
        return 1+x*x-mass/x**2
    def optical_gap(x):
        return quad(lambda y:1/metric(y), x, a0,epsabs=5e-14)[0]
    def wall_cut(t):
        # a²=4−τ², and d(T−r*)/dτ=1/(a+da/dτ).
        return quad(lambda u:sqrt(a0*a0-u*u)/(a0*a0-u*u-u),0.,t,epsabs=5e-14)[0]
    def arrival(x):
        return brentq(lambda t:wall_cut(t)-optical_gap(x),0.,.9999*sqrt(a0*a0-hrad*hrad),xtol=1e-15)
    front=arrival(rlim)
    rows={}
    for name,old in sorted(early['early_starts'].items()):
        for op,stage in sorted(old['operators'].items()):
            event=stage['local_sheet']
            t=event['time']
            foot=brentq(lambda x:optical_gap(x)-wall_cut(t),rlim,a0,xtol=1e-15)
            cap=mass/(2*(sqrt(1+foot**2)+sqrt(metric(foot))))
            rows[f'{name}_{op}']=dict(old_wall_event=t,old_incident_fluence=event['received_gross_fluence'],
                                     minimum_launch_radius_for_deadline=foot,maximum_energy_at_deadline=cap,
                                     max_gravitating_conversion=cap/energy,deep_front_to_old_event=front/t)
            if not (0<t<front and cap<energy and foot>rlim):
                raise ArithmeticError('Early deadline or junction incompatibility changed')
    return dict(front=front, radius_at_front=sqrt(a0*a0-front*front),
                old_radius_first_light=arrival(r['radius']),deadlines=rows)


def bound(parent, front):
    r = parent['separate_emitter']
    u0, radius, mass = (r[k] for k in ('energy_per_tube','maximum_untrapped_radius_full_energy','gap_mass'))
    a=front['radius_at_front']
    bw=a-front['front']/a
    bs=sqrt(1+radius**2-mass/radius**2)
    z0=bs/bw
    m=mass-2*u0*bs
    h=sqrt((sqrt(1+4*m)-1)/2)
    def attraction(t):
        return t+m/t**3
    c_pressure=3*a*u0*z0/h**4
    c_source=2*u0*z0/h**3
    slope=1-3*m/radius**4
    difference=attraction(radius)-attraction(a)
    if not (m>0 and 0<h<radius<a and max(c_pressure,c_source)<1 and slope<0 and difference>0):
        raise ValueError('Analytic comparison premises failed')
    return dict(front_g=z0,source_B0=bs,mass_lower_bound=m,horizon_lower_bound=h,
                pressure_coefficient=c_pressure,source_coefficient=c_source,
                attraction_margin=difference,attraction_derivative_at_source=slope,
                full_budget_deposition_supremum=u0*z0,half_budget_deposition_supremum=.75*u0*z0,
                maximum_linear_radiation_share=2*a*u0*z0/(2*a*u0*z0+m))


class Source:
    """A prescribed dust luminosity with the fixed proper-time shape of the isolated emitter."""
    def __init__(self,energy,angle,omega,couplings,fraction):
        self.energy=energy
        self.fraction=fraction
        self.g=np.array(couplings)
        frequencies=np.diag([omega,4*omega])
        self.matrix=np.block([[np.zeros((2,2)),frequencies],
                              [-frequencies,-.5*np.outer(self.g,self.g)]])
        y0=np.array([cos(angle),sin(angle),0.,0.])
        if not np.allclose(self.matrix+self.matrix.T,-np.outer(np.r_[0.,0.,self.g],np.r_[0.,0.,self.g]),rtol=0,atol=1e-11):
            raise AssertionError('Loss normalization is inconsistent')
        self.y0=y0
        self.lam,basis=np.linalg.eig(self.matrix)
        self.coefficients=basis*np.linalg.solve(basis,y0)[None,:]
        if max(self.lam.real)>=0: raise ValueError('Undamped donor mode')
    def state(self,s):
        return (self.coefficients@np.exp(self.lam*s)).real
    def __call__(self,s):
        y=self.state(s)
        loss=self.energy*self.fraction*float(self.g@y[2:])**2
        return self.energy*((1-self.fraction)+self.fraction*float(y@y)),loss


def calculate(research):
    parent=read(research/PARENT/'constraints/results.json')
    core=read(research/PARENT/'core/results.json')
    reference=read(research/HANDOFF)
    u0=reference['retained_energy_unit']
    omega=core['omega_high1']
    duration=2*2*pi/omega
    front=timing(parent,read(research/EARLY))
    bounds=bound(parent,front)
    rows=[r for r in read(research/HOLDOUT)['rows'] if r['grid']=='oct_mesh' and r['status']=='upper_radius_limit']
    if sorted(r['case'] for r in rows)!=['center','half_positive'] or any(r['U0']!=u0 for r in rows):
        raise ValueError('Expected both archived eightfold preparations in the same energy units')
    cases={}
    for row in rows:
        for f in (.01,.5,.9):
            light=Source(u0,row['angle_radians'],omega,reference['high_native_couplings'],f)
            for s in np.linspace(0,duration,17):
                expected=expm(light.matrix*s)@light.y0
                if np.max(np.abs(expected-light.state(s)))>2e-12:
                    raise ArithmeticError('The two oscillator reconstructions differ')
            record=run_profile(parent,duration,light,samples=1024,include_trace=True)
            fine=run_profile(parent,duration,light,samples=256,tight=True)
            if record['status']!='pulse_complete' or fine['status']!=record['status']:
                raise ArithmeticError('Native-shape timelike transport left the tested exterior')
            trajectory=record.pop('trace')
            err=max(abs(fine['end'][k]-record['end'][k]) for k in fine['end'])
            if err>2e-8: raise ValueError('Unresolved finite-flux endpoint')
            emitted=record['end']['source_energy_emitted_per_copy']
            fluence=quad(lambda t:light(t)[1],0,duration,epsabs=5e-13,epsrel=5e-13)[0]
            if abs(emitted-fluence)>1e-12: raise ArithmeticError('Native source energy ledger failed')
            actual=emitted/u0
            deposit=record['end']['wall_absorbed_energy']
            c=record['end']['wall_radiation_constant']
            mu=record['end']['mu']
            share=2*c/(2*c+mu)
            if share>bounds['maximum_linear_radiation_share']:
                raise ArithmeticError('Radiation share exceeded the exterior bound')
            cap=u0*bounds['front_g']*actual*(2-actual)
            margin=min(bounds['front_g']*(1-q['emitted_fraction'])-q['redshift'] for q in trajectory)
            if deposit>cap+2e-9 or margin < -2e-9: raise ArithmeticError('Analytic bound exceeded')
            # Proper-time quantiles in the emitted and received local-energy measures.
            sed=np.array([q['source_tau'] for q in trajectory])
            red=np.array([q['receiver_tau'] for q in trajectory])
            timed={}
            for quantile in (.1,.5,.9):
                timed[str(quantile)]=dict(
                    emission_proper_time=float(np.interp(quantile*actual,[q['emitted_fraction'] for q in trajectory],sed)),
                    reception_proper_time=float(np.interp(quantile*deposit,[q['received'] for q in trajectory],red)))
            extension=None
            if f==.9:
                extra=run_profile(parent,2*duration,light)
                extension=dict(status=extra['status'],source_tau=extra['source_tau'],
                               wall_tau=extra['end']['tau'],wall_absorbed_energy=extra['end']['wall_absorbed_energy'])
            cases[f"{row['case']}_{f:g}"]=dict(fraction=f,angle=row['angle_radians'],four_period_extension=extension,
                emitter_energy_emitted=emitted,wall_absorbed_energy=deposit,total_emitted_both_faces=2*emitted,
                transfer_efficiency=deposit/(2*emitted),linear_radiation_share=share,finite_pulse_cap=cap,endpoint=record['end'],
                proper_time_quantiles=timed,frequency_ratio_at_tail=record['redshift_last'],
                endpoint_refinement_error=err,source_energy_closure=abs(emitted-fluence),
                trace=trajectory[::16] if f==.5 and row['case']=='center' else [])
    return dict(timing=front,bound=bounds,source_duration=duration,source_omega=omega,source_energy=u0,cases=cases)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--research',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    args=p.parse_args()
    result=calculate(args.research)
    args.output.parent.mkdir(exist_ok=True,parents=True)
    args.output.write_text(json.dumps(result,indent=2,sort_keys=True,allow_nan=False)+'\n')
