"""Reconstruct the neutral birth state and independently integrate its postbirth continuation."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import expit


def prepare(h):
    """Infer the conserved initial neutral rest content from the first open-channel sample."""
    R = h["R"]
    if (h["D"][0] != 0 or np.any(h["K"] != 2.54)
            or np.any(h["phi"] < .5295) or np.min(np.diff(h["phi"])) <= 0):
        raise ValueError("Input is outside the post-release rising scalar branch")
    use = (R > 1.) & (h["target"] > 0.)
    r = R[use]
    if not r.size:
        raise ValueError("No open-channel sample in supplied history")
    rate = 40*r*(1-1/r**2)**1.5
    factor = float(h["action"])/float(h["daughter_mass_L"])**4
    # The archived target was formed before angular blocking was applied.
    neutral = h["target"][use]*h["a"][use]**3*((r-1)*(r+1))*6/(np.pi**2*factor*rate)
    total = h["D"][use]+neutral
    y0 = float(total[0])
    if np.max(np.abs(total/y0-1)) > 2e-10:
        raise ValueError("Neutral rest content inferred at different knots disagrees")
    first = lambda k: float(h[k][0])
    field = .5*first("K")*(first("X")**2+first("B")**2)
    scalar_kinetic = first("e") - field - first("R")*y0 / first("a")**3
    if scalar_kinetic <= 0:
        raise ValueError("Nonpositive scalar kinetic energy at first formation")
    return dict(phi=first("phi"), pi=float(np.sqrt(2*scalar_kinetic)), Y=y0,
                action_over_m4=factor, charge_to_mass=float(h["charge_to_mass"]))


def mass(phi):
    phi = np.asarray(phi, dtype=float)
    x = (phi-.53)/.003+.5
    interior = (x>0.) & (x<1.)
    mid = np.where(interior,x,.5)
    one = 1/(1-mid)
    two = 1/mid
    z = one-two
    opening = np.where(interior, expit(z), np.asarray(x>=1.,dtype=float))
    derivative = np.where(interior, expit(z)*expit(-z)*(one**2+two**2), 0.)
    return .95+.1*opening, (.1/.003)*derivative


def angle_fraction(c, d, cap):
    # Piecewise linear in polar cosine. Integrate between clipping and zero crossings.
    if cap <= 0 or abs(c) >= abs(d)+cap:
        return 1.
    if abs(d) >= abs(c)+cap:
        return 1.-cap/(2*abs(d))
    if d == 0:
        return min(1.,abs(c)/cap)
    cuts = np.sort(np.clip([-1.,(c-cap)/d,c/d,(c+cap)/d,1.], -1.,1.))
    vals = np.minimum(1.,np.abs(c-d*cuts)/cap)
    return float(.5*np.trapezoid(vals,cuts))


def evolve(h, t, a, H, Ez):
    """Reference evolution for arbitrary supplied radius, H and physical axial electric field."""
    t, a, H, Ez = [np.asarray(v,dtype=float) for v in (t,a,H,Ez)]
    ini = prepare(h)
    if (t.ndim != 1 or len(t)<2 or np.any(np.diff(t)<=0) or any(x.shape!=t.shape for x in (a,H,Ez))
            or np.any(a<=0) or not np.isclose(t[0],h["t"][0],atol=2e-13,rtol=0)):
        raise ValueError("Expected matched parent onset and finite increasing time")
    def sample(now, y):
        phi, pi, loss = y
        r, dr = mass(phi)
        ar, hr, xr = (np.interp(now,t,v) for v in (a,H,Ez))
        Y = ini["Y"]*np.exp(loss)
        width = 40*r*np.maximum(0.,1-1/r**2)**1.5
        momentum = np.sqrt(np.maximum(0.,(r-1)*(r+1)))
        inv = np.divide(1.,momentum,out=np.zeros_like(momentum),where=momentum>0)
        c = hr*momentum+r*dr*pi*inv
        d = ini["charge_to_mass"]*xr
        cap = (np.pi**2/6)*ini["action_over_m4"]*width*Y/ar**3*inv**2
        return r,dr,ar,hr,Y,width,c,d,cap
    def derivative(now,y):
        _,dr,ar,hr,Y,width,c,d,cap = sample(now,y)
        return y[1], -3*hr*y[1]-dr*Y/ar**3, -width*angle_fraction(c,d,cap)
    integrated = solve_ivp(derivative,(t[0],t[-1]),[ini["phi"],ini["pi"],0.],t_eval=t,
                           method="DOP853",rtol=1e-11,atol=[2e-14,2e-14,1e-14],max_step=.0008)
    if not integrated.success:
        raise ValueError(integrated.message)
    phi, pi, log_y = integrated.y
    if np.any(phi<.5295):
        raise ValueError("Proposed geometry carries the driver off its potential and coupling plateau")
    r,_,_,_,Y,_,c,d,cap = sample(t,integrated.y)
    pressure = .5*pi**2
    return dict(t=t,a=a,H=H,phi=phi,pi=pi,Y=Y,D=-ini["Y"]*np.expm1(log_y),
                R=r,c=c,d=d,target=cap,neutral_energy=pressure+r*Y/a**3,neutral_pressure=pressure)


def angular_probes():
    import io
    import subprocess
    import tempfile
    from scipy.integrate import quad

    here = Path(__file__).resolve().parent
    source_rows = []
    for phi in (.5298, .530001, .5305, .532):
        for electric in (0., -1e-7, 2e-6, -.2):
            for probability in (.003, .3, .997):
                source_rows.append([phi,.2,.1,10.,.5,electric,4068.590770656338,1e7,probability])
    rows = np.asarray(source_rows)
    stream = io.StringIO()
    np.savetxt(stream,rows,fmt="%.17g")
    with tempfile.TemporaryDirectory(prefix="hdblast-neutral-") as folder:
        exe = Path(folder)/"probe"
        subprocess.run(["g++","-std=c++17","-O3","-ffp-contract=off",str(here/"check.cpp"),"-o",exe],check=True)
        stdout = subprocess.run([exe],input=stream.getvalue(),text=True,check=True,capture_output=True).stdout
    result = np.loadtxt(io.StringIO(stdout))
    max_accept_error = max_cdf_error = max_neutral_balance = 0.
    for inp,output in zip(rows,result):
        phi,pi,Y,a,H,_,_,_,quantile = inp
        R,dpi,dY,energy,pressure,c,d,cap,accept,direction = output
        r, slope = mass(phi)
        if not np.isclose(R,r,rtol=2e-14):
            raise ValueError("Mass step functions disagree")
        # Check the differentiated total neutral energy plus pressure work and birth energy.
        derivative = pi*dpi + (slope*pi*Y + R*dY -3*H*R*Y)/a**3
        max_neutral_balance = max(max_neutral_balance,abs(derivative+3*H*(energy+pressure)-R*dY/a**3))
        def integral(lo,hi):
            cut = [] if d==0. else sorted(v for v in ((c-cap)/d,c/d,(c+cap)/d) if lo<v<hi)
            weight = lambda u: 1. if cap<=0 else min(1.,abs(c-d*u)/cap)
            return quad(weight,lo,hi,points=cut,epsabs=2e-13,epsrel=2e-13)[0]
        full = integral(-1.,1.)
        max_accept_error = max(max_accept_error,abs(.5*full-accept))
        if full > 0:
            max_cdf_error = max(max_cdf_error,abs(integral(-1.,direction)/full-quantile))
    if max(max_cdf_error,max_accept_error,max_neutral_balance)>2e-11:
        raise ValueError("Neutral source, sampled angular quantile, or acceptance failed")
    return dict(probes=len(rows), maximum_angular_acceptance_error=max_accept_error,
                maximum_polar_CDF_error=max_cdf_error, maximum_local_energy_balance_error=max_neutral_balance)


def verify_history(h):
    t = h["t"]
    ini = prepare(h)
    # Independent differentiation of phi on the first three fluid steps.
    t0 = t[0]
    shift = t[:3]-t0
    reconstructed = np.polynomial.polynomial.polyfit(shift,h["phi"][:3]-h["phi"][0],2)[1]
    s = evolve(h,t,h["a"],h["H"],h["X"])
    final = 7.05-6.251625052306012
    if not 0 < final < t[-1]-t0:
        raise ValueError("History missed the comparison age")
    at_end = lambda v: float(np.interp(t0+final,t,v))
    rel_birth_error = np.max(abs(s["D"]-h["D"]))/at_end(h["D"])
    phi_error = float(np.max(abs(s["phi"]-h["phi"])))
    if rel_birth_error>3e-6 or phi_error>1e-7 or abs(reconstructed/ini["pi"]-1)>2e-7:
        raise ValueError(("Neutral history differs",rel_birth_error,phi_error,reconstructed,ini))
    return dict(initial=ini, tested_age=final,
                positive_initial_velocity_relative_error=abs(reconstructed/ini["pi"]-1),
                native_final_D=at_end(h["D"]), independent_final_D=at_end(s["D"]),
                final_D_relative_error=at_end(s["D"])/at_end(h["D"])-1.,
                maximum_D_error_over_matched_end_D=float(rel_birth_error),
                max_abs_phi_error=phi_error, max_abs_mass_ratio_error=float(np.max(abs(s["R"]-h["R"]))),
                max_relative_conserved_neutral_rest_error=float(np.max(abs(s["D"]+s["Y"]-ini["Y"]))/ini["Y"]),
                parent_trial_minus_accepted_over_accepted=at_end(h["tried_rest"]-h["D"])/at_end(h["D"]),
                endpoint_neutral_energy=at_end(s["neutral_energy"]),endpoint_neutral_pressure=at_end(s["neutral_pressure"]))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--histories",type=Path,required=True)
    ap.add_argument("--output",type=Path,required=True)
    args = ap.parse_args()
    result = {"angular_tests":angular_probes(),"runs":{}}
    for amplitude in ("a1000","a1001"):
        for mesh in ("native","double","quad"):
            key = amplitude+"_"+mesh
            with np.load(args.histories / (key+".npz"),allow_pickle=False) as raw:
                result["runs"][key] = verify_history(dict(raw))
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(result,sort_keys=True,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
