"""Post-emission wall dynamics and a donor trapping bound for pure inward null flux."""
import argparse
import json
from math import acos, atanh, exp, log, sqrt
from pathlib import Path

from scipy.integrate import solve_ivp

A, D, WIDTH, M2 = .01272, .0012, .00003, .0025
MINIMUM = D + WIDTH/2 + sqrt(2*A/M2)


def potential(phi):
    if phi < D:
        x = phi/D
        return A*x*x*(3-2*x), 6*A*x*(1-x)/D
    if phi < D+WIDTH:
        x = (phi-D)/WIDTH
        d = sqrt(2*A/M2) - WIDTH*x**3*(1-.5*x)
        return .5*M2*d*d, -M2*d*x*x*(3-2*x)
    return .5*M2*(MINIMUM-phi)**2, M2*(phi-MINIMUM)


def matter(phi, u, r):
    x = 1.e6*phi
    b = 95*(x*x+.1**2)**(-.1)/(1+(x/69)**2)
    V, slope = potential(phi)
    return V, slope, V+u*u/2+r, u*u/2-V+r/3, (b*u)**2, b*b


def trapping(inputs, tail, turn):
    """Use the donor at its final emission and the wall at the arrival of that ray."""
    R, v, E = (inputs[k] for k in ("R", "v", "E"))
    beta_i = sqrt(1+R*R+v*v)
    mass = 4*E*(beta_i-E/R**2)
    if not (0 < mass <= tail['mu'] and 0 < E and beta_i-2*E/R**2 > -v > 0):
        raise ArithmeticError("The donor must be falling inward in a regular exterior")
    horizon = sqrt((sqrt(1+4*mass)-1)/2)
    c = sqrt(v*v+R*R)
    clock_limit = (atanh(R/c)-atanh(horizon/c))/(2*c)

    proper_limit = acos(horizon/c)-acos(R/c)

    cap = tail["density"]*(tail["a"]/turn["a"])**6
    speed = sqrt(tail["a"]**2*cap*(2+cap) + turn["mu"]/turn["a"]**2 - 1)
    time_lower = turn["elapsed"]/(tail["a"]*(1+cap+speed/turn["a"]))
    radial_cap = turn["mu_over_a4"]+2*(1+turn["density"])*turn["density"]
    if not (speed < -v and clock_limit < time_lower <= turn["advanced"] and radial_cap < 1):
        raise ArithmeticError("Separation, trapping or exterior test unresolved")
    energy_limit = E + (turn["mu"]-mass)/(-8*v)
    upper_horizon = sqrt((sqrt(1+4*turn["mu"])-1)/2)
    return dict(proper_limit=proper_limit, horizon_radius_cap=upper_horizon,
                donor_energy_cap=energy_limit, donor_speed=-v, donor_mass=mass, initial_horizon=horizon,
                clock_limit=clock_limit, speed_cap=speed, turn_clock_lower=time_lower,
                contraction_density_cap=cap, expanding_mu_over_a4_cap=radial_cap)


def late_budget(eq, end):
    """Bound (mu/a^4)/r using the two comoving source terms after equality."""
    e, m = eq["density"], eq["mu_over_a4"]
    hcap = sqrt(e*(2+e)+m+2*(1+e)*e)
    weight = (eq["a"]/end["a"])**4*(eq["r"]/end["r"])
    inherited = weight*m/eq["r"]
    lo = 2*(1-hcap)*matter(MINIMUM,1.,0.)[-1]
    hi = 2*(1+e)*matter(eq["phi"],1.,0.)[-1]
    lower = inherited+(1-weight)*lo
    upper = inherited+(1-weight)*hi
    ratio = end["mu_over_a4"]/end["r"]
    if not (0 < weight < 1 and 0 < lower < ratio < upper):
        raise ArithmeticError("Late mass and radiation budget")
    return dict(equality_weight=weight, H_cap=hcap,
                lower=lower, ratio=ratio, upper=upper)


def evolve(inputs, fine, project_h=False):
    a0, H0, phi0, u0, r0, mu0 = (inputs[k] for k in ("a","H","phi","u","r","mu"))
    if not (a0 > 0 and H0 < 0 and 0 < phi0 < D and u0 > 0 and r0 > 0 and mu0 > 0):
        raise ArithmeticError("Check the incoming terminal state")
    e0 = matter(phi0,u0,r0)[2]
    mass_adjustment = a0**4*(H0*H0+1/a0**2-e0*(2+e0))-mu0
    if abs(mass_adjustment)>1e-5:
        raise ArithmeticError("Tail constraint outside tolerance")
    if project_h:
        H0 = -sqrt(mu0/a0**4+e0*(2+e0)-1/a0**2)
    else:
        mu0 += mass_adjustment
    initial = [log(a0), H0, phi0, u0, log(r0), log(mu0), 0., 0., 0., 0., 0.]
    # The last four integrals are used only through elapsed time 25.
    def unpack(z):
        n, H, phi, u, logr, logmu = z[:6]
        a, r, m = exp(n), exp(logr), exp(logmu-4*n)
        V, slope, e, p, L, b2 = matter(phi,u,r)
        acc = e*(2+e)-m-(1+e)*(3*u*u+4*r)-L
        return a, r, m, V, slope, e, p, L, b2, acc

    def rhs(t,z):
        a,r,m,V,slope,e,p,L,b2,acc = unpack(z)
        H, u = z[1], z[3]
        zm = 1+e-H
        rates = [H, acc-H*H, u, -slope-(1+3*H+b2)*u, u*u/r-4*H, 2*zm*L/m, 1/(a*zm)]
        if len(z)>7:
            rates.extend([a**3*L, 3*a**3*H*p, 2*a**4*zm*L, a**3*u*u])
        return rates

    def snapshot(t,z):
        a,r,m,V,slope,e,p,L,b2,acc = unpack(z)
        mu, H = exp(z[5]), z[1]
        row = dict(elapsed=t, a=a, H=H, phi=z[2], u=z[3], r=r, mu=mu,
                   mu_over_a4=m, V=V, density=e, radiation_share=r/e, L=L,
                   acceleration=acc, advanced=z[6], friedmann_ratio=H*H/(2*r))
        if len(z)>7:
            row.update(returned=z[7], pressure_work=z[8], mass_gain=z[9], damping=z[10])
        return row

    def crest(t,z): return z[2]-D
    def gate(t,z): return z[2]-D-WIDTH
    def reverse(t,z): return z[3]
    def bounce(t,z): return z[1]
    def maximum(t,z): return z[1]
    def exterior(t,z): return 1+exp(-2*z[0])-exp(z[5]-4*z[0])
    def deceleration(t,z): return unpack(z)[-1]
    def equality(t,z): return 2*exp(z[4])-unpack(z)[5]
    for stop in (crest, gate, reverse, bounce, maximum, exterior):
        stop.terminal = True
        stop.direction = -1 if stop in (reverse, maximum, exterior) else 1
    deceleration.direction = -1
    equality.direction = 1
    opts = dict(method="DOP853", rtol=1.5e-13 if fine else 3e-12, atol=2e-16 if fine else 3e-15)
    rows = dict(tail=snapshot(0.,initial))
    histories = []
    def advance(t,z,until,step,targets):
        sol = solve_ivp(rhs,(t,until),z,max_step=step/(2 if fine else 1),
                        events=(*targets,exterior),**opts)
        if not sol.success or len(sol.t_events[-1]):
            raise ArithmeticError("Evolution failed or wall became trapped")
        histories.append(sol)
        for event,times,points in zip(targets,sol.t_events,sol.y_events):
            if len(times)>1:
                raise ArithmeticError("Found repeated events")
            if len(times):
                rows[event.__name__] = snapshot(times[0],points[0])
        return sol.t[-1],sol.y[:,-1]

    t,z = advance(0.,initial,.1,.0002,(crest,reverse))
    if 'reverse' in rows:
        if rows["reverse"]["phi"] >= D:
            raise ArithmeticError("Check reversal")
        rows["status"] = "first_ascent_failed"
    else:
        if "crest" not in rows:
            raise ArithmeticError("Unresolved ascent")
        t,z = advance(t,z,.2,.00006,(gate,reverse))
        if "gate" not in rows:
            raise ArithmeticError("Shoulder not cleared")
        t,z = advance(t,z,25.,.08,(bounce,reverse))
        if "bounce" not in rows or rows["bounce"]["acceleration"] <= 0:
            raise ArithmeticError("Turn not resolved")
        t,z = advance(t,z,25.,.1,(maximum,reverse))
        if t!=25. or z[1]<=0 or z[2]<=D+WIDTH:
            raise ArithmeticError("Check expanding solution")
        rows["finish"] = snapshot(t,z)
        rows["horizon"] = trapping(inputs,rows["tail"],rows["bounce"])
        t,z = advance(t,z[:7],5000.,2.,(maximum,reverse,deceleration,equality))
        if (t!=5000. or not 25.<rows["deceleration"]["elapsed"]<rows["equality"]["elapsed"]<t
                or z[1]<=0 or not D+WIDTH<z[2]<MINIMUM):
            raise ArithmeticError("Late evolution failed")
        rows["late"] = snapshot(t,z)
        rows["late_budget"] = late_budget(rows["equality"],rows["late"])
        rows["status"] = "expanding_at_5000"

    min_lapse = min_radius = float('inf')
    cmax = scaled = mass = energy = 0.
    for sol in histories:
        for z in sol.y.T:
            a,r,m,V,slope,e,p,L,b2,acc = unpack(z)
            lhs = z[1]**2+1/a**2
            residual = abs(lhs-e*(2+e)-m)
            cmax = max(cmax,residual)
            scaled = max(scaled,residual/lhs)
            min_lapse = min(min_lapse,1+1/a**2-m)
            min_radius = min(min_radius,a)
            if min(e,r,m,V) <= 0 or L<0 or z[2] >= MINIMUM or z[3] < -1e-14:
                raise ArithmeticError("Invalid matter or exterior")
            if len(z)>7:
                energy = max(energy,abs(a**3*e+z[7]+z[8]-a0**3*e0))
                mass = max(mass,abs(exp(z[5])-mu0-z[9]))
    if (min_lapse<=0 or cmax>2e-9 or scaled>1e-7 or mass>1e-8 or energy>1e-8):
        raise ArithmeticError(f"Budget failed {min_lapse,cmax,scaled,mass,energy}")
    return dict(rows,mu_adjustment=mass_adjustment,max_constraint=cmax,max_scaled_constraint=scaled,min_lapse=min_lapse,
                min_radius=min_radius,max_mass_error=mass,max_energy_error=energy)


def calculate(research):
    launches = json.loads((research/'HDBLAST_RETURN_FEEDBACK_20261212/coupled/results.json').read_bytes())
    results = {}
    for name in ("center","half_positive"):
        coarse, fine = (evolve(launches[name]["fine"], tight) for tight in (False, True))
        if fine["status"] != coarse["status"] or coarse.keys()!=fine.keys():
            raise ArithmeticError("Post-emission classifications changed")
        err = max(abs(v-coarse[k][key])/max(1.,abs(v)) for k,row in fine.items()
                  if isinstance(row,dict) for key,v in row.items())
        if err > 2e-7:
            raise ArithmeticError(f"Refinement changed the records by {err}")
        alternate = evolve(launches[name]["fine"], True, project_h=True)
        if fine["status"] != alternate["status"]:
            raise ArithmeticError("Projection changed classification")
        projected = dict(H_adjustment=alternate["tail"]["H"]-fine["tail"]["H"])
        for event in ("crest","gate","bounce","deceleration","equality","reverse"):
            if event in fine:
                projected[event+"_shift"] = alternate[event]["elapsed"]-fine[event]["elapsed"]
        if "bounce" in fine:
            projected["radius_shift"] = alternate["bounce"]["a"]-fine["bounce"]["a"]
            projected["late_share_shift"] = alternate["late"]["radiation_share"]-fine["late"]["radiation_share"]
        results[name] = dict(fine,max_refinement=err,projection=projected)
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--research",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(calculate(args.research),sort_keys=True,indent=2,allow_nan=False)+"\n")
