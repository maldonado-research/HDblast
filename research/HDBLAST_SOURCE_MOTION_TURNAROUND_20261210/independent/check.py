"""Advance outgoing null cuts independently of the source proper-time integration."""
import argparse
import json
from math import asinh, cosh, exp, log, sinh, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq


A0, MU0 = 2.0, 4.0
R0, V0 = 1.9979, 3.0
RESIDUAL = 0.1
DURATION = 0.0002
RELEASE_WIDTH = 0.05


def lapse(r, mass):
    return 1 + r*r - mass/(r*r)


def first_light():
    travel = quad(lambda r: 1/lapse(r, MU0), R0, A0, epsabs=1e-15)[0]

    def elapsed(t):
        a = sqrt(A0*A0-t*t)
        return a/(a*a-t)

    t = brentq(lambda t: quad(elapsed, 0., t, epsabs=1e-15)[0]-travel, 0., 0.1, xtol=1e-15)
    a = sqrt(A0*A0-t*t)
    return t, a, -t/(a*a)


def source_energy():
    # Rationalized smaller root of the ordinary positive-normal angular junction.
    return MU0/(2*(sqrt(1+R0**2+V0**2)+sqrt(lapse(R0, MU0)+V0**2)))


def luminosity(source_time, duration):
    x = max(0., min(1., source_time/duration))
    z = min(x, 1-x)
    left_tail = z**4*(35+z*(-84+z*(70-20*z)))
    remaining = left_tail if x >= 0.5 else 1-left_tail
    e0 = source_energy()
    e = e0*(RESIDUAL + (1-RESIDUAL)*remaining)
    p = e0*(1-RESIDUAL)*140*x**3*(1-x)**3/duration
    return e, p


def source_fields(radius, shifted_rapidity, energy):
    root = sqrt(1 + radius*radius)
    rapidity = shifted_rapidity + log(energy/source_energy())
    beta = root*cosh(rapidity)
    speed = root*sinh(rapidity)
    normal = beta-2*energy/radius**2
    mass = 4*energy*(beta-energy/radius**2)
    return beta, speed, normal, mass, root*exp(rapidity)-2*energy/radius**2


def receiver_fields(radius, clock_factor, mass):
    w = clock_factor
    density = ((w-1)**2+1/radius**2-mass/radius**4)/(2*w)
    return density, w-1-density


def integrate_pulse(vacuum_fraction, duration, resolution=96):
    front, a1, h1 = first_light()

    def fields(y):
        s, r, chi, a, w, vacuum = y[:6]
        energy, power = luminosity(s, duration)
        beta, v, normal, mass, bs = source_fields(r, chi, energy)
        e, h = receiver_fields(a, w, mass)
        bw = a*w
        redshift = bs/bw
        flux = 2*power*redshift**2/a**3
        return energy, power, beta, v, normal, mass, bs, e, h, bw, redshift, flux

    def rhs(u, y):
        s, r, chi, a, w, vacuum = y[:6]
        energy, power, beta, v, normal, mass, bs, e, h, bw, g, flux = fields(y)
        radiation = e-vacuum
        return [bs, v*bs, -(r*beta/(1+r*r)+2*energy/r**3)*bs, a*h*bw,
                (1/a**2-2*mass/a**4-4*w*radiation)*bw, vacuum_fraction*flux*bw,
                bw, 2*power*g*bs, 4*power*bs*bs, (1-vacuum_fraction)*flux*a**4*bw]

    def end(u, y):
        return y[0] - duration

    end.terminal = True
    end.direction = 1
    initial = [0., R0, asinh(V0/sqrt(1+R0**2)), a1, 1+h1, 0., front, 0., 0., 0.]
    sol = solve_ivp(rhs, (0., 10*duration), initial, method="DOP853", events=end, dense_output=True,
                    max_step=duration/resolution, rtol=3e-13, atol=7e-16)
    if not sol.success or not sol.t_events[0].size:
        raise ArithmeticError("Emission did not complete")

    errors = dict(mass=0., radiation=0., junction=0., vacuum=0.)
    minima = dict(gap=10., source_lapse=10., receiver_lapse=10., source_normal=10.,
                  source_ray_factor=10., receiver_ray_factor=10.)
    for y in sol.sol(np.linspace(0., sol.t[-1], 257)).T:
        s, r, chi, a, w, vacuum, tau, received, mass_lost, radiative_constant = y
        energy, power, beta, v, normal, mass, bs, e, h, bw, g, flux = fields(y)
        for k, val in dict(mass=mass+mass_lost-MU0, radiation=(e-vacuum)*a**4-radiative_constant,
                           junction=normal**2-v*v-lapse(r, mass), vacuum=min(vacuum, 0.)).items():
            errors[k] = max(errors[k], abs(val))
        for k, val in dict(gap=a-r, source_lapse=lapse(r, mass), receiver_lapse=lapse(a, mass),
                           source_normal=normal, source_ray_factor=bs, receiver_ray_factor=bw).items():
            minima[k] = min(minima[k], val)
    if max(errors.values()) > 2e-10 or min(minima.values()) <= 0:
        raise ArithmeticError((errors, minima))
    return dict(front_time=front, retarded_time=sol.t[-1], receiver_time=tau, receiver_radius=a,
                receiver_H=h, total_density=e, vacuum_density=vacuum, radiation_constant=radiative_constant,
                receiver_energy=received, source_radius=r, source_speed=v, source_energy=energy, mass=mass,
                ray_factor=bs, min_on_pulse=minima, max_errors=errors)


def flash_limit(fraction):
    energy = source_energy()
    front, a, h = first_light()
    beta_g = sqrt(lapse(R0, MU0) + V0*V0)
    delta_mu = 2*energy*(beta_g+V0)*(1-RESIDUAL**2)
    e = delta_mu/(2*a**4*(1+h))
    rconst = (1-fraction)*e*a**4
    return dict(front_time=front, retarded_time=0., receiver_time=front, receiver_radius=a,
                receiver_H=h-e, total_density=e, vacuum_density=fraction*e,
                radiation_constant=rconst, receiver_energy=a**3*e, source_radius=R0,
                source_speed=sqrt(1+R0*R0)*sinh(asinh(V0/sqrt(1+R0*R0))+log(RESIDUAL)),
                source_energy=energy*RESIDUAL, mass=MU0-delta_mu)


def post_certificate(tail):
    a, mass, vacuum, c = (tail[k] for k in ("receiver_radius", "mass", "vacuum_density", "radiation_constant"))
    alpha, beta, gamma = vacuum*(2+vacuum), mass+2*(1+vacuum)*c, c*c

    def f(y):
        return alpha*y + beta/y + gamma/y**3-1

    if alpha == 0:
        return dict(classification="continued_contraction")
    min_y = sqrt((beta+sqrt(beta**2+12*alpha*gamma))/(2*alpha))
    cert = dict(potential_minimum_y=min_y, potential_at_minimum=f(min_y))
    if min_y>=a*a or f(min_y)>=0:
        return dict(classification="continued_contraction", **cert)
    root_y = brentq(f, min_y, a*a, xtol=2e-15)
    b = sqrt(root_y)

    def elapsed(q):
        # Factored potential and a=b+q² remove the integrable square-root singularity.
        y = (b+q*q)**2
        slope = alpha - beta/(y*root_y) - gamma*(y*y+y*root_y+root_y**2)/(y*root_y)**3
        return 2/sqrt((2*b+q*q)*slope)

    t = tail["receiver_time"]+quad(elapsed, 0, sqrt(a-b), epsabs=2e-13)[0]
    t_return = t + quad(elapsed, 0, sqrt(A0-b), epsabs=2e-13)[0]
    return dict(classification="bounce", radius=b, receiver_time=t, return_time=t_return, **cert)


def post_outgoing(tail, cert):
    """Advance both timelike surfaces even for source events close to the future horizon."""
    mass, energy, vacuum = (tail[k] for k in ("mass", "source_energy", "vacuum_density"))
    horizon = sqrt((sqrt(1+4*mass)-1)/2)
    tstart, astart = tail["receiver_time"], tail["receiver_radius"]
    initial = [log(tail["source_radius"]-horizon), astart, 1+tail["total_density"]+tail["receiver_H"], tstart]
    if tail["source_speed"] >= 0:
        raise ArithmeticError("Postpulse source must be on the infalling branch for this audit")

    def rhs(u, y):
        q, a, w, tau = y
        r = horizon+exp(q)
        beta = mass/(4*energy)+energy/r**2
        v = -sqrt(beta**2-1-r*r)
        normal = beta-2*energy/r**2
        # B_s=(r-r_h)fac/(beta_gap-v); evolve log(r-r_h) without subtractive cancellation.
        fac = (r+horizon)*(r*r+1+horizon*horizon)/r**2
        e, h = receiver_fields(a, w, mass)
        return [v*fac/(normal-v), a*a*h*w, (1/a**2-2*mass/a**4-4*w*(e-vacuum))*a*w, a*w]

    def event(u, y):
        if cert["classification"] == "bounce":
            return receiver_fields(y[1], y[2], mass)[1]
        return 0.9*astart-y[1]

    event.direction = 1
    event.terminal = True
    sol = solve_ivp(rhs, (0.,12.), initial, method="DOP853", rtol=5e-12, atol=4e-14, events=event,
                    max_step=0.025, dense_output=True)
    if not sol.success or not sol.t_events[0].size:
        raise ArithmeticError("Cut clock did not resolve the requested postpulse endpoint")
    minima = dict(gap=10., source_lapse=10., receiver_lapse=10., receiver_ray_factor=10.)
    max_constant_error = 0.
    for q, a, w, t in sol.sol(np.linspace(0,sol.t[-1],401)).T:
        r = horizon+exp(q)
        e, h = receiver_fields(a, w, mass)
        max_constant_error = max(max_constant_error, abs(a**4*(e-vacuum)-tail["radiation_constant"]))
        for k, v in dict(gap=a-r, source_lapse=lapse(r, mass), receiver_lapse=lapse(a, mass),
                         receiver_ray_factor=a*w).items():
            minima[k] = min(minima[k], v)
    if min(minima.values()) <= 0 or max_constant_error > 2e-9:
        raise ArithmeticError((minima, max_constant_error))
    answer = dict(event="upward_H_zero" if cert["classification"]=="bounce" else "radius_at_90pct_of_tail",
                  receiver_time=t, a=a, H=h, source_radius=r, mass=mass, radiation_density=e-vacuum,
                  receiver_proper_time_after_tail=t-tstart, minimum_cut_margins=minima,
                  max_radiation_constant_error=max_constant_error)
    if cert["classification"] == "bounce":
        dh = 1/a**2 - 4*(1+e)*(e-vacuum)-2*mass/a**4
        if dh<=0 or abs(a-cert["radius"])>2e-9 or abs(t-cert["receiver_time"])>2e-8:
            raise ArithmeticError((dh, t, a, cert))
        answer["dH_dtau"] = dh
    return answer


def check_internal_release(tail, cert):
    """Use conserved radiative energy and the expanding Friedmann root on the receiver clock."""
    vacuum0 = tail["vacuum_density"]
    mass = tail["mass"]
    c0 = tail["radiation_constant"]

    def components(x, a, c):
        z = 1-x
        # Fraction still unconverted: integral of 140 y³(1-y)³ from x to 1.
        vacuum = vacuum0*z**4*(35+z*(-84+z*(70-20*z)))
        e = vacuum+c/a**4
        adot = sqrt(a*a*e*(2+e)+mass/a**2-1)
        return vacuum, adot

    def rhs(x, y):
        a, c = y
        _, adot = components(x, a, c)
        return [RELEASE_WIDTH*adot, vacuum0*a**4*140*x**3*(1-x)**3]

    sol = solve_ivp(rhs, (0., 1.), (A0,c0), method="DOP853", rtol=3e-13, atol=7e-15, first_step=.001, max_step=.02)
    if not sol.success:
        raise ArithmeticError(sol.message)
    a, c = sol.y[:,-1]
    _, adot = components(1., a, c)
    if min(sol.y[1]) < c0-1e-12 or adot<=0:
        raise ArithmeticError("Nonpositive outward motion or decreasing radiation budget during release")

    beta, gamma = mass+2*c, c*c
    maximum = brentq(lambda a: beta/a**2+gamma/a**6-1, a, 2*a, xtol=2e-15)
    max_y = maximum**2

    def to_maximum(q):
        y = (maximum-q*q)**2
        coeff = beta/(y*max_y) + gamma*(max_y**2+max_y*y+y*y)/(max_y*y)**3
        return 2/sqrt((2*maximum-q*q)*coeff)

    release_end = cert["return_time"]+RELEASE_WIDTH
    time_max = release_end+quad(to_maximum, 0., sqrt(maximum-a), epsabs=2e-13)[0]
    return dict(return_time=cert["return_time"], release_end_time=release_end, release_end_radius=a,
                release_end_H=adot/a, release_end_radiation=c/a**4, maximum_time=time_max,
                maximum_radius=maximum, maximum_radiation=c/maximum**4,
                local_share_of_linear_fourth_power_terms=2*c/(2*c+mass))


def compare_primary(result, primary):
    """Compare separately regenerated solutions without reading them into the independent evolution."""
    deviation = {}
    def compare(name, left, right):
        err = abs(left-right)
        deviation[name] = max(deviation.get(name,0.), err)
        if err>2e-8:
            raise ArithmeticError(f"Independent solver differs at {name}: {left} and {right}")

    for data in result["finite"].values():
        p = primary["cases"][str(data["vacuum_fraction"])]
        tail = data["tail"]
        for key, pkey in dict(receiver_time="tau", source_radius="R", receiver_H="H", mass="mass",
                              source_speed="v", receiver_radius="a", vacuum_density="vacuum",
                              receiver_energy="deposited").items():
            compare("tail/"+key, tail[key], p["tail"][pkey])
        bounce = data["certificate"]["classification"] == "bounce"
        if bounce != ("bounce" in p):
            raise ArithmeticError("Turnaround classifications differ")
        if bounce:
            post = data["post"]
            for key, pkey in dict(receiver_time="tau", source_radius="R", a="a", radiation_density="radiation").items():
                compare("bounce/"+key, post[key], p["bounce"][pkey])
            compare("bounce/Hdot", post["dH_dtau"], p["bounce_Hdot"])
            compare("outward_return/tau", data["certificate"]["return_time"], p["outward_return"]["tau"])

    p = primary["cases"]["0.8"]
    release = result["radiation_epoch"]
    for key, stage, pkey in [("release_end_time","release_end","tau"),("release_end_radius","release_end","a"),
                              ("release_end_H","release_end","H"),("release_end_radiation","release_end","radiation"),
                              ("maximum_radius","maximum","a"),("maximum_time","maximum","tau"),
                              ("maximum_radiation","maximum","radiation")]:
        compare(key, release[key], p[stage][pkey])
    compare("critical_fraction", result["critical_vacuum_fraction"], primary["critical_fraction_in_bracket_0_70_to_0_75"])
    print(f"Cross-checks vs primary: {len(deviation)} fields, maximum absolute deviation {max(deviation.values()):.3g}")


def calculate():
    fractions = (0., .7, .75, .8, 1.)
    rows = {}
    for frac in fractions:
        tail = integrate_pulse(frac, DURATION)
        cert = post_certificate(tail)
        post = post_outgoing(tail, cert)
        rows[f"{frac:g}"] = dict(vacuum_fraction=frac, tail=tail, certificate=cert, post=post)
    refinements = []
    flash = flash_limit(.8)
    for n in (1, 4, 16, 64):
        tail = rows["0.8"]["tail"] if n==1 else integrate_pulse(.8, DURATION/n)
        err = {k:abs(tail[k]-flash[k]) for k in
               ("mass","source_radius","receiver_time","source_speed","receiver_energy","receiver_H","total_density")}
        if refinements and any(value > .28*refinements[-1]["absolute_errors"][key] for key,value in err.items()):
            raise ArithmeticError("Shrinking widths did not converge to the recoil and impulsive transfer prediction")
        refinements.append(dict(width=DURATION/n, absolute_errors=err))
    def threshold(eta):
        return post_certificate(integrate_pulse(eta,DURATION))["potential_at_minimum"]
    critical = brentq(threshold, .7, .75, xtol=2e-13)
    reference = rows["0.8"]
    release = check_internal_release(reference["tail"], reference["certificate"])
    return dict(critical_vacuum_fraction=critical, radiation_epoch=release, inputs=dict(wall_initial_radius=A0, initial_gap_mass=MU0, inner_mass=0., source_initial_radius=R0,
                            source_initial_speed=V0, source_rest_energy=source_energy(), emitted_fraction=1-RESIDUAL,
                            source_proper_width=DURATION),
                finite=rows, impulsive=flash, shrinking_widths=refinements)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path(__file__).with_name("results.json"))
    parser.add_argument("--primary", type=Path, help="Compare against a separately regenerated source-clock record")
    args = parser.parse_args()
    result = calculate()
    if args.primary:
        compare_primary(result, json.loads(args.primary.read_text()))
    args.output.parent.mkdir(exist_ok=True, parents=True)
    args.output.write_text(json.dumps(result, sort_keys=True, indent=2, allow_nan=False)+"\n")
