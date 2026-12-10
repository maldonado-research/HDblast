"""Keep the archived oscillator preparations and solve for the required source boost."""
import argparse
import json
from math import asinh, log, pi, sinh, sqrt
from pathlib import Path
import runpy

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq


def load(path):
    return json.loads(path.read_bytes())


def pulse(research, radius, name, periods=2, q=.02, tighter=False, decay_rate=0.):
    prior = research / "HDBLAST_DEEP_EMITTER_TRANSPORT_20261210"
    source_model = runpy.run_path(str(prior / "native/check.py"))["Source"]
    launch_cut = runpy.run_path(str(prior / "finite/check.py"))["launch_cut"]
    handoff = load(research / "HDBLAST_EMPTY_MODE_PREPARATION_20261204/handoff-results.json")
    holdout = load(research / "HDBLAST_EMITTER_INTERFERENCE_20261203/runs/holdout.json")
    omega = load(research / "HDBLAST_GRAVITATING_PREPARATION_20261204/core/results.json")["omega_high1"]
    cases = [r for r in holdout["rows"] if r["case"] == name and r["grid"] == "oct_mesh" and r["status"] == "upper_radius_limit"]
    row, = cases
    initial_energy = row["U0"]
    assert initial_energy == handoff["retained_energy_unit"]
    source = source_model(initial_energy, row["angle_radians"], omega, handoff["high_native_couplings"], .5)
    duration = periods*2*pi/omega
    r0 = .999*radius
    gap = radius**2
    beta0 = gap/(4*initial_energy) + initial_energy/r0**2
    v0 = sqrt(beta0**2 - 1 - r0**2)
    alpha0 = asinh(v0/sqrt(1+r0**2))
    front = launch_cut(r0, radius, gap)

    def geometry(t, y):
        r, rapidity_variable, a, h, vacuum, rad, *_ = y
        rest, power = source(t)
        # Subtract log(E/E0) from the inner-frame rapidity to integrate the recoil term exactly.
        v = sqrt(1+r*r)*sinh(rapidity_variable+log(rest/initial_energy))
        beta = sqrt(1+r*r+v*v)
        mass = 4*rest*(beta-rest/r**2)
        bs = beta-2*rest/r**2+v
        g = bs/(a*(1+vacuum+rad+h))
        flux = 2*power*g*g/a**3
        return rest, power, v, beta, mass, bs, g, flux

    def rhs(t, y):
        r, z, a, h, vacuum, rad, tau, deposited, mass_ledger = y
        rest, power, v, beta, mass, bs, g, flux = geometry(t,y)
        return [v, -r*beta/(1+r*r)-2*rest/r**3, a*h/g,
                (1/a**2-2*mass/a**4-4*(1+vacuum+rad)*rad-flux)/g,
                ((1-q)*flux-decay_rate*vacuum)/g, (-4*h*rad+q*flux+decay_rate*vacuum)/g, 1/g, 2*power*g, -4*power*bs]

    initial = [r0, alpha0, front["a"], front["H"], 0., 0., front["tau"], 0., gap]
    sol = solve_ivp(rhs,(0.,duration),initial,method="DOP853",rtol=3e-13 if tighter else 1e-11,
                    atol=2e-14 if tighter else 2e-13,dense_output=True,max_step=duration/(160 if tighter else 80))
    if not sol.success:
        raise ArithmeticError(sol.message)
    grid = np.linspace(0.,duration,641)
    y = sol.sol(grid)
    r, _, a, h, vacuum, rad, tau, deposit, ledger = y
    rest, power, v, beta, mass, bs, g, flux = np.array([geometry(t,s) for t,s in zip(grid,y.T)]).T
    mu_wall = a**4*(h*h+a**-2-(vacuum+rad)*(2+vacuum+rad))
    errors = dict(mass_flux=float(max(abs(ledger-mass))), wall_mass=float(max(abs(mass-mu_wall))))
    if max(errors.values()) > 2e-8:
        raise ArithmeticError(errors)
    if min(a-r)<=0 or min(1+r*r-mass/r**2)<=0 or min(1+a*a-mass/a**2)<=0 or min(bs)<=0:
        raise ArithmeticError("An assumed exterior condition failed during emission")
    end = dict(a=a[-1], H=h[-1], vacuum=vacuum[-1], radiation=rad[-1], mu=mass[-1], donor_r=r[-1],
               donor_v=v[-1], tau=tau[-1], combined_deposited=deposit[-1], combined_emitted=2*(initial_energy-rest[-1]))
    deadlines = load(prior / "native/results.json")["timing"]["deadlines"]
    prior_deadline = min(d["old_wall_event"] for d in deadlines.values())
    cutoff = brentq(lambda t: sol.sol(t)[6]-prior_deadline,0.,duration)
    return dict(a0=radius, r0=r0, mu0=gap, v0=v0, static_local_launch_speed=v0/sqrt(1+r0*r0-gap/r0**2+v0*v0),
                initial_energy=initial_energy, source_fraction=.5, ordinary_fraction=q, periods=periods,
                first_arrival=front["tau"], end=end, errors=errors, min_gap=float(min(a-r)),
                earlier_benchmark_time=prior_deadline, absorbed_by_earlier_time=sol.sol(cutoff)[7],
                emitted_integral_error=abs(2*quad(lambda t:source(t)[1],0,duration)[0]-end["combined_emitted"]))


def coast(end):
    a,h,V,r,mu = [end[k] for k in ("a","H","vacuum","radiation","mu")]
    X = a*a
    C = r*a**4
    K,L = V*(2+V),mu+2*(1+V)*C
    def G(x): return K*x+L/x+C*C/x**3-1
    def derivative(x): return K-L/x**2-3*C*C/x**4
    if abs(G(X)-(a*h)**2)>1e-9: raise ArithmeticError("Postpulse constraint mismatch")
    if K==0:
        return dict(bounces=False, reason="pure_radiation")
    xm = sqrt((L+sqrt(L*L+12*K*C*C))/(2*K))
    if xm>=X or G(xm)>=0:
        return dict(bounces=False, reason="no_outer_root", minimum=G(xm))
    xb=brentq(G,xm,X,xtol=1e-13)
    ab=sqrt(xb)
    # x=xb+u² cancels the integrable turning-point singularity.
    def integrand(u):
        x=xb+u*u
        divided=K-L/(x*xb)-C*C*(x*x+x*xb+xb*xb)/(x*xb)**3
        return 1/sqrt(x*divided)
    dt=quad(integrand,0,sqrt(X-xb),epsabs=3e-12)[0]
    # For the common exterior, compare the two proper radial speeds at a candidate first contact.
    # Dust continues to accelerate inward. On the receiving outer branch G'(x)>0 through the turn.
    if not (end["donor_v"]<a*h<0 and derivative(xb)>0):
        raise ArithmeticError("Simple source-separation certificate unavailable")
    return dict(bounces=True, minimum=G(xm), bounce_radius=ab, bounce_time=end["tau"]+dt,
                slope_H_at_bounce=derivative(xb), radiation_at_bounce=C/xb**2,
                exterior_lapse_at_bounce=1+xb-mu/xb, donor_speed_margin=a*h-end["donor_v"])


def calculate(research):
    runs={}
    for name in ("center","half_positive"):
        row=pulse(research,4.7,name)
        fine=pulse(research,4.7,name,tighter=True)
        extended=pulse(research,4.7,name,periods=4)
        event=coast(row["end"])
        if not event["bounces"]: raise ArithmeticError("Registered case failed")
        refin=max(abs(row["end"][k]-fine["end"][k]) for k in row["end"])
        end_error=abs(coast(extended["end"])["bounce_time"]-event["bounce_time"])
        if refin>1e-8 or end_error>1e-7: raise ArithmeticError("Unresolved benchmark")
        runs[name]=dict(pulse=row, coast=event, refinement=refin, later_cut_bounce_time_difference=end_error)
    controls={}
    for a,q in [(4.5,.02),(4.6,.02),(4.7,.05),(4.7,.06),(4.7,1.)]:
        row=pulse(research,a,"center",q=q)
        controls[f"a{a:g}_radiation{q:g}"]=dict(pulse=row,coast=coast(row["end"]))
    return dict(cases=runs,controls=controls)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--research",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    args.output.write_text(json.dumps(calculate(args.research),indent=2,sort_keys=True,allow_nan=False)+"\n")
