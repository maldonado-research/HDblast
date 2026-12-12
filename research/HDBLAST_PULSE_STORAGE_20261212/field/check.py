"""Integrate the gravitating two-oscillator launch and a cold matter coupled scalar."""
import argparse
from dataclasses import dataclass, asdict, replace
from math import log, sqrt, sinh, asinh, exp
from pathlib import Path
import runpy
import json

import numpy as np
from scipy.integrate import solve_ivp


@dataclass(frozen=True)
class Parameters:
    height: float = .01272
    width: float = .0012
    shoulder: float = .00003
    coupling: float = 5500.
    damping: float = 1.
    decay: float = .5
    m2: float = .0025
    momentum: float = 0.
    direct: float = 0.

    def speed_squared(self,a,phi):
        if not self.momentum:
            return 0.
        x=min(1.,max(0.,(phi-self.width)/self.shoulder))
        excursion=min(phi,self.width)+self.shoulder*(x-x**3+.5*x**4)
        mass=exp(-self.coupling*excursion)
        momentum=4.7*self.momentum/a
        return momentum**2/(mass**2+momentum**2)

    @property
    def minimum(self):
        return self.width + .5*self.shoulder + sqrt(2*self.height/self.m2)

    def potential(self, phi):
        """Return V, V' and the logarithmic derivative -d log(m_cold)/d phi."""
        if phi <= self.width:
            x = phi/self.width
            return (self.height*x*x*(3-2*x), 6*self.height*x*(1-x)/self.width, self.coupling)
        if phi < self.width + self.shoulder:
            x = (phi-self.width)/self.shoulder
            weight = x*x*(3-2*x)
            length = sqrt(2*self.height/self.m2)-self.shoulder*x**3*(1-x/2)
            return .5*self.m2*length**2, -self.m2*length*weight, self.coupling*(1-weight)
        delta = phi-self.minimum
        return .5*self.m2*delta**2, self.m2*delta, 0.


def prepare(research, name):
    prior = research / 'HDBLAST_DEEP_EMITTER_TRANSPORT_20261210'
    source = runpy.run_path(str(prior/'native/check.py'))['Source']
    arrival = runpy.run_path(str(prior/'finite/check.py'))['launch_cut']
    inputs = json.loads((research/'HDBLAST_EMPTY_MODE_PREPARATION_20261204/handoff-results.json').read_bytes())
    rows = json.loads((research/'HDBLAST_EMITTER_INTERFERENCE_20261203/runs/holdout.json').read_bytes())['rows']
    omega = json.loads((research/'HDBLAST_GRAVITATING_PREPARATION_20261204/core/results.json').read_bytes())['omega_high1']
    row, = [r for r in rows if r['case']==name and r['grid']=='oct_mesh' and r['status']=='upper_radius_limit']
    energy = row['U0']
    assert energy == inputs['retained_energy_unit']
    wave = source(energy,row['angle_radians'],omega,inputs['high_native_couplings'],.5)
    a0 = 4.7
    radius = .999*a0
    gap_mass = a0**2
    beta0 = gap_mass/(4*energy)+energy/radius**2
    rapidity = asinh(sqrt(beta0**2-1-radius**2)/sqrt(1+radius**2))
    return wave, 4*np.pi/omega, radius, rapidity, arrival(radius,a0,gap_mass), gap_mass


def material(params, y, mass, flux):
    a,h,phi,u,b,r = y[:6]
    V, slope, coupling = params.potential(phi)
    density = V+.5*u*u+b+r
    speed2 = params.speed_squared(a,phi)
    force = coupling*(1-speed2)*b
    return [a*h, a**-2-2*mass/a**4-(1+density)*(3*u*u+(3+speed2)*b+4*r)-flux, u,
            force-slope-(3*h+params.damping)*u,
            (1-params.direct)*flux-((3+speed2)*h+params.decay)*b-force*u,
            params.direct*flux+params.damping*u*u+params.decay*b-4*h*r]


def pulse(launch, params, fine=False):
    source,duration,r0,alpha0,front,mu0 = launch
    energy = source(0.)[0]
    y0 = [front['a'],front['H'],0.,0.,0.,0.,r0,alpha0,front['tau'],mu0,0.]

    def donor(s,y):
        a,h,phi,u,b,r,R,alpha = y[:8]
        rest,power = source(s)
        v = sqrt(1+R*R)*sinh(alpha+log(rest/energy))
        beta = sqrt(1+R*R+v*v)
        mass = 4*rest*(beta-rest/R**2)
        bs = beta+v-2*rest/R**2
        e = params.potential(phi)[0]+u*u/2+b+r
        g = bs/(a*(1+e+h))
        return rest,power,v,beta,mass,bs,g,e

    def rhs(s,y):
        a,R = y[0],y[6]
        rest,power,v,beta,mass,bs,g,_ = donor(s,y)
        rates = np.array(material(params,y,mass,2*power*g*g/a**3))/g
        return [*rates,v,-R*beta/(1+R*R)-2*rest/R**3,1/g,-4*power*bs,2*power*g]

    sol = solve_ivp(rhs,(0,duration),y0,method='DOP853',rtol=5e-13 if fine else 1e-11,
                    atol=1e-15 if fine else 1e-14,max_step=duration/(400 if fine else 200),dense_output=True)
    if not sol.success:
        raise ArithmeticError(sol.message)
    grid = np.linspace(0.,duration,801)
    states = sol.sol(grid)
    a,h,phi,u,b,r,R,alpha,tau,ledger,deposited = states
    rest,power,v,beta,mass,bs,g,e = np.array([donor(t,y) for t,y in zip(grid,states.T)]).T
    check = max(max(abs(ledger-mass)),max(abs(a**4*(h*h+a**-2-e*(2+e))-mass)))
    if check>2e-8 or min(a-R)<=0 or min(bs)<=0 or min(1+R**2-mass/R**2)<=0 or min(g)<=0:
        raise ArithmeticError("Finite pulse geometry failed")
    return dict(mu=mass[-1],source_radius=R[-1],source_speed=v[-1],min_gap=min(a-R),
                first_light=front['tau'],tail=tau[-1],deposited=deposited[-1],
                mass_residual=check,max_phi_during_pulse=max(phi)), sol.y[:6,-1]


def record(y, p, mass, t):
    a,h,phi,u,b,r = y[:6]
    V = p.potential(phi)[0]
    e = V+u*u/2+b+r
    return dict(t=float(t),a=a,H=h,phi=phi,u=u,B=b,r=r,V=V,e=e,potential_share=V/e,
                radiation_share=r/e, constraint=h*h+a**-2-mass/a**4-e*(2+e))


def enter(y0, params, mass, fine=False):
    def rhs(t,y): return material(params,y,mass,0.)
    def crest(t,y): return y[2]-params.width
    def coast(t,y): return y[2]-params.width-params.shoulder
    def reverse(t,y): return y[3]
    reverse.direction = -1
    coast.terminal = reverse.terminal = True
    sol=solve_ivp(rhs,(0,.3),y0,method="DOP853",rtol=5e-13 if fine else 2e-11,
                  atol=1e-15 if fine else 1e-14,events=(crest,coast,reverse),dense_output=True,
                  max_step=.0001 if fine else .00025)
    if not sol.success: raise ArithmeticError(sol.message)
    result={"exit":record(sol.y[:,-1],params,mass,sol.t[-1])}
    if len(sol.t_events[0]):
        result["crest"]=record(sol.y_events[0][0],params,mass,sol.t_events[0][0])
    result["entered"]=bool(len(sol.t_events[1]))
    return result, sol.y[:,-1]


def initial_coast(y0,t0,p,mass,fine=False):
    def rhs(t,y): return material(p,y,mass,0.)
    def bounce(t,y): return y[1]
    bounce.direction=1
    def stop(t,y): return y[0]-4.1
    stop.terminal=True
    def maximum(t,y): return y[1]
    maximum.direction=-1
    maximum.terminal=True
    sol=solve_ivp(rhs,(t0,25.),y0,method="DOP853",rtol=3e-13 if fine else 2e-12,
                  atol=1e-15 if fine else 1e-14,events=(bounce,stop,maximum),
                  dense_output=True,max_step=.05 if fine else .1)
    if not sol.success: raise ArithmeticError(sol.message)
    rec = dict(last=record(sol.y[:,-1],p,mass,sol.t[-1]))
    for event,times,states in zip(("bounce","cut","maximum"),sol.t_events,sol.y_events):
        if len(times): rec[event]=record(states[0],p,mass,times[0])
    return rec, sol


def expand(y0,p,mass,fine=False):
    """After τ=25 solve on the positive Friedmann root with log scale factor."""
    a0,_,phi0,u0,b0,r0 = y0
    initial_distance = p.minimum-phi0
    def decode(t,y):
        N, log_distance, z, log_rad = y
        a = a0*exp(N)
        distance = exp(log_distance)
        u = z*distance
        b = b0*exp(-3*N-p.decay*(t-25.))
        if p.momentum:
            # For fixed comoving momentum the particle energy changes even after the mass gate closes.
            b *= sqrt((1-p.speed_squared(a0,phi0))/(1-p.speed_squared(a,p.minimum)))
        r = exp(log_rad)
        e = b+r+.5*(z*z+p.m2)*distance**2
        h = sqrt(e*(2+e)+mass/a**4-1/a**2)
        return a,h,distance,u,b,r
    def rhs(t,y):
        _,h,distance,u,b,r = decode(t,y)
        z = y[2]
        return h, -z, p.m2+z*(z-3*h-p.damping), (p.decay*b+p.damping*u*u)/r-4*h
    def equal(t,y):
        _,h,distance,u,b,r = decode(t,y)
        return r-(b+.5*(u*u+p.m2*distance**2))
    def acceleration(t,y):
        a,h,distance,u,b,r = decode(t,y)
        e = b+r+.5*(u*u+p.m2*distance**2)
        return e*(2+e)-mass/a**4-(1+e)*(3*u*u+(3+p.speed_squared(a,p.minimum))*b+4*r)
    acceleration.direction = -1
    sol=solve_ivp(rhs,(25.,5000.),[0.,log(initial_distance),u0/initial_distance,log(r0)],method='DOP853',
                  events=(equal,acceleration),dense_output=True,rtol=5e-13 if fine else 3e-11,atol=1e-15 if fine else 1e-13,
                  max_step=1. if fine else 4.)
    if not sol.success or any(len(ev)!=1 for ev in sol.t_events): raise ArithmeticError('Late expansion check failed')

    def at(t):
        a,h,distance,u,b,r = decode(t,sol.sol(t))
        row=record([a,h,p.minimum-distance,u,b,r],p,mass,t)
        row['distance']=distance
        row['friedmann_ratio']=h*h/(2*r)
        return row
    return at(5000.),at(sol.t_events[0][0]),at(sol.t_events[1][0]),at


def model(launch,p,*,fine=False,full=False):
    pulse_info,y=pulse(launch,p,fine)
    mu=pulse_info['mu']
    row=dict(parameters=asdict(p),pulse=pulse_info,tail=record(y,p,mu,0.))
    if pulse_info['max_phi_during_pulse']>=p.width or y[3]<=0:
        raise ArithmeticError("Expected an ascending sub-barrier end of the pulse")
    passage,Y=enter(y,p,mu,fine)
    row.update(passage)
    if not passage["entered"]:
        row["status"]="first_ascent_failed"
        return row
    initial,sol=initial_coast(Y,passage["exit"]["t"],p,mu,fine)
    row.update(initial)
    if "cut" in initial or "maximum" in initial:
        row["status"]="contracting_at_cut" if "cut" in initial else "early_maximum"
        return row
    if "bounce" not in row: raise ArithmeticError('No bounce or cut')
    row["status"]="expanding_at_25"
    if full:
        late,equal,deceleration,at=expand(sol.y[:,-1],p,mu,fine)
        row.update(late=late,radiation_equality=equal,acceleration_end=deceleration,
                   log_growth_to_deceleration=log(deceleration["a"]/row["bounce"]["a"]))
        if not fine:
            times=np.geomspace(sol.t[0],25,96)
            row["trace"]=[record(sol.sol(t),p,mu,t) for t in times]+[at(t) for t in np.geomspace(26,5000,122)]
    return row


def calculate(research):
    p=Parameters()
    cases={}
    for name in ("center","half_positive"):
        launch=prepare(research,name)
        row=model(launch,p,full=True)
        refined=model(launch,p,full=True,fine=True)
        times=["crest","exit","bounce","radiation_equality","late"]
        error=max(abs(row[k][key]-refined[k][key])/max(1.,abs(refined[k][key]))
                  for k in times for key in ("a","H","t","e","radiation_share"))
        if error>1e-6: raise ArithmeticError("Step refinement failed")
        row["refinement"]=error
        cases[name]=row
    launch=prepare(research,"center")
    controls={}
    for height in (.01255,.0126,.01265,.0127,.01275,.0128,.01285,.0129,.0131):
        controls[str(height)] = model(launch,replace(p,height=height))
    return dict(cases=cases,height_scan=controls)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--research",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    args.output.write_text(json.dumps(calculate(args.research),indent=2,sort_keys=True,allow_nan=False)+"\n")
