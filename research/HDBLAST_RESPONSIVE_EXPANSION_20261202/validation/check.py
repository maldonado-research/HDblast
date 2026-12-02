"""Reconstruct shell expansion from its recorded stress and separate paired radius differences."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq


def stress_sources(energy, pressure, normal):
    """Three terms in the coefficient q of the squared-radius equation."""
    return np.column_stack((energy - 3*pressure, -energy*(energy + 3*pressure), -2*normal))


def propagate(time, coefficient, forcing, initial_value, initial_velocity):
    """Integrate y'' = coefficient(t) y + forcing(t), sharing a clock across right-hand sides."""
    value = np.empty_like(forcing)
    velocity = np.empty_like(forcing)
    value[0], velocity[0] = initial_value, initial_velocity
    for i, step in enumerate(np.diff(time)):
        half = step/2
        c0, c1 = coefficient[i:i+2]
        f0, f1 = forcing[i:i+2]
        cm, fm = (c0+c1)/2, (f0+f1)/2
        y, v = value[i], velocity[i]
        a1 = c0*y+f0
        v2 = v+half*a1
        a2 = cm*(y+half*v)+fm
        v3 = v+half*a2
        a3 = cm*(y+half*v2)+fm
        v4 = v+step*a3
        a4 = c1*(y+step*v3)+f1
        value[i+1] = y + step*(v+2*v2+2*v3+v4)/6
        velocity[i+1] = v + step*(a1+2*a2+2*a3+a4)/6
    return value, velocity


def analytic_controls():
    # Closed expanding wall with constant vacuum density and a nonzero bulk mass.
    t = np.linspace(0., .8, 257)
    a0, h0, e = 3., .35, .08
    scale = e*(2+e)
    w = 2*np.sqrt(scale)
    s0 = a0**2
    mass = s0**2*(h0**2+1/s0-scale)
    exact = (s0 - 2/w**2)*np.cosh(w*t) + 2*s0*h0*np.sinh(w*t)/w + 2/w**2
    exact_v = w*(s0-2/w**2)*np.sinh(w*t) + 2*s0*h0*np.cosh(w*t)
    const = np.ones_like(t)
    stress = stress_sources(e*const, -e*const, 0*const)
    s, v = propagate(t, 2*stress.sum(axis=1), -2*const[:,None], s0, 2*s0*h0)
    residual = (v[:,0]/(2*s[:,0]))**2 + 1/s[:,0] - scale - mass/s[:,0]**2
    vacuum_error = np.max(abs(s[:,0]/exact-1))
    if vacuum_error > 2e-12 or np.max(abs(v[:,0]-exact_v)) > 1e-11 or max(abs(residual)) > 1e-12:
        raise ValueError("Closed vacuum-energy solution mismatch")

    # A radiation fluid has nonzero rho^2 gravity even though its material trace is zero.
    # Integrate exact Friedmann flight time to radius and invert it at each time knot.
    energy_constant, mass, start = 2.3, 6., 4.
    def speed(squared_radius):
        return 2*np.sqrt(2*energy_constant + mass - squared_radius + (energy_constant/squared_radius)**2)
    def flight(squared_radius):
        return quad(lambda s: 1/speed(s), start, squared_radius, epsrel=3e-13)[0]
    finish = 6.
    total_time = flight(finish)
    radiation_errors = []
    for n in (32,64,128,256):
        time = np.linspace(0.,total_time,n+1)
        exact = np.array([brentq(lambda s: flight(s)-tau, start, finish, xtol=1e-14)
                          for tau in time])
        energy = energy_constant / exact**2
        terms = stress_sources(energy, energy/3, 0*energy)
        result, _ = propagate(time,2*terms.sum(axis=1),np.full((n+1,1),-2.),start,speed(start))
        radiation_errors.append(float(abs(result[-1,0]/finish-1)))
    if min(np.asarray(radiation_errors[:-1])/radiation_errors[1:]) < 3.8 or radiation_errors[-1]>3e-8:
        raise ValueError("Radiation flight-time convergence failed")

    # Independently verify propagation of a nonzero initial Friedmann defect with
    # nonzero bulk flux, normal pressure and a changing equation of state.
    def dynamics(t,y):
        a,h,energy,mass = y
        pressure = (.11+.07*np.sin(2*t))*energy
        normal = .003*(1+np.cos(3*t))
        flux = .002*np.sin(3*t)
        return [a*h, (1+energy)*(1-2*energy-3*pressure)-1-mass/a**4-2*normal-h**2,
                2*flux-3*h*(energy+pressure), -4*a**4*(h*normal+(1+energy)*flux)]
    solution = solve_ivp(dynamics, (0.,.55), [3.,.31,.09,3.], method="DOP853",
                         rtol=2e-13,atol=1e-15, t_eval=np.linspace(0.,.55,65))
    a,h,energy,mass = solution.y
    defect = a**2*(h**2+a**-2-energy*(2+energy)-mass/a**4)
    defect_error = np.max(abs(defect-defect[0]))
    if not solution.success or defect_error > 2e-11:
        raise ValueError("Friedmann defect fails its exact propagation law")
    return dict(closed_vacuum_radius_squared_max_relative_error=float(vacuum_error),
                radiation_endpoint_relative_errors=radiation_errors,
                radiation_intervals=[32,64,128,256],
                nonzero_flux_initial_weighted_defect=float(defect[0]),
                nonzero_flux_weighted_defect_max_change=float(defect_error))


def reconstruction(time, radius, hubble, e, p, normal):
    sq = radius**2
    sources = stress_sources(e,p,normal)
    value, vel = propagate(time,2*sources.sum(axis=1),np.full((len(time),1),-2.),
                           sq[0],2*sq[0]*hubble[0])
    return dict(radius_max_relative_error=float(max(abs(np.sqrt(value[:,0])/radius-1))),
                hubble_max_relative_error=float(max(abs(vel[:,0]/(2*value[:,0]*hubble)-1))),
                final_radius=float(np.sqrt(value[-1,0])),
                final_hubble=float(vel[-1,0]/(2*value[-1,0])))


def attribution(time, ref_radius, ref_h, ref_components, radius, hubble, components, normal_differences):
    sq = radius**2
    ref_sq = ref_radius**2
    coefficient = 2*ref_components.sum(axis=1)
    drive = 2*sq[:,None]*(components-ref_components)
    normal_drive = 2*sq[:,None]*normal_differences
    drive = np.column_stack((drive,normal_drive))
    zero = np.zeros(drive.shape[1])
    shift, velocity = propagate(time,coefficient,drive,zero,zero)
    # A separate column accounts for a possible initial radius and H difference.
    init, ini_v = propagate(time,coefficient,np.zeros((len(time),1)),
                            sq[0]-ref_sq[0],2*(sq[0]*hubble[0]-ref_sq[0]*ref_h[0]))
    normal_shift, normal_velocity = shift[:,3:], velocity[:,3:]
    shift = np.column_stack((shift[:,:3],init))
    velocity = np.column_stack((velocity[:,:3],ini_v))
    radius_fraction = shift / (ref_radius*(radius+ref_radius))[:,None]
    h_fraction = (velocity - 2*ref_h[:,None]*shift)/(2*sq*ref_h)[:,None]
    direct = radius/ref_radius-1
    direct_h = hubble/ref_h-1
    result = dict(
        term_order=["material_trace","density_squared_gravity","bulk_normal_pressure","initial_state"],
        radius_fraction_contributions=radius_fraction[-1].tolist(),
        hubble_fraction_contributions=h_fraction[-1].tolist(),
        radius_fraction_direct=float(direct[-1]), hubble_fraction_direct=float(direct_h[-1]),
        radius_fraction_reconstructed=float(radius_fraction[-1].sum()),
        hubble_fraction_reconstructed=float(h_fraction[-1].sum()),
        normal_pressure_parts=["incoming_wave_pressure","outgoing_wave_pressure","magnetic_normal_tension"],
        normal_pressure_radius_fraction_contributions=(
            normal_shift[-1]/(ref_radius[-1]*(radius[-1]+ref_radius[-1]))).tolist(),
        normal_pressure_hubble_fraction_contributions=(
            (normal_velocity[-1]-2*ref_h[-1]*normal_shift[-1])/(2*sq[-1]*ref_h[-1])).tolist(),
        max_absolute_radius_fraction_error=float(max(abs(radius_fraction.sum(axis=1)-direct))),
        max_absolute_hubble_fraction_error=float(max(abs(h_fraction.sum(axis=1)-direct_h))),
    )
    omega = np.sqrt(max(0., -coefficient.min()))
    phase = omega*(time[-1]-time[0])
    if coefficient.max() <= 0 and phase < np.pi:
        result["minimum_kernel_over_time_lag"] = float(np.sinc(phase/np.pi))
        result["maximum_kernel_over_time_lag"] = 1.
    return result


def parent_stress(hist, time, initial_y):
    """Independently reconstruct the parent stress on its archived scalar plateau."""
    t = hist["t"]
    a,h,e,d,theta,u,K,X,B,I,R = (hist[k] for k in ("a","H","e","D","theta","u","K","X","B","incoming","R"))
    gamma = np.hypot(1.,u)
    enthalpy = 2.5*theta + np.hypot(1.,1.5*theta)
    rest = d/a**3
    gas = rest*(enthalpy*gamma-theta/gamma)
    gas_pressure = rest*(theta+enthalpy*u**2/3)/gamma
    field = .5*K*(X**2+B**2)
    massive_neutral = R*(initial_y-d)/a**3
    driver = e - gas - field - massive_neutral
    p = driver + gas_pressure + field/3
    N = I**2+(X-I)**2-.5*B**2
    if np.min(driver)<0 or np.min(massive_neutral)<0 or time[0]<t[0] or time[-1]>t[-1]:
        raise ValueError("Invalid interval or parent reconstruction")
    q = stress_sources(e,p,N)
    q_from_geometry = np.gradient(h,t,edge_order=2)+2*h**2+1/a**2
    error = np.max(abs(q.sum(axis=1)-q_from_geometry))
    if error>2e-6:
        raise ValueError(f"Parent stress and kinematic squared-radius coefficients disagree by {error}")
    sample = lambda x: np.interp(time,t,x)
    return dict(a=sample(a), H=sample(h), e=sample(e), p=sample(p), N=sample(N),
                normal_components=np.column_stack((sample(-2*I**2),sample(-2*(X-I)**2),sample(B**2))),
                coefficient_check=float(error))


def run(histories, traces):
    import runpy

    prepare = runpy.run_path(str(Path(__file__).resolve().parents[1]/"matter/source.py"))["prepare"]
    result = {"analytic_controls": analytic_controls(), "parents": {}, "runs": {}, "matched_cases": {}}
    groups = {}
    for path in sorted(traces.glob("a*.npz")):
        name, power, steps, seed, mode = path.stem.split("-",4)
        key = "-".join((name,power,steps,seed))
        groups.setdefault(name, {}).setdefault(key, {})[mode] = path
    if not groups:
        raise ValueError("No archived kinetic traces")
    for label, settings in groups.items():
        with np.load(histories/(label+".npz"),allow_pickle=False) as raw:
            hist = dict(raw)
        initial_y = prepare(hist)["Y"]
        parent_cache = {}
        for key, modes in settings.items():
            projections = {}
            for mode, path in modes.items():
                with np.load(path,allow_pickle=False) as trace:
                    t,r,h,e,p,normal,mass,flux,B = (trace[k] for k in ("t","a","H","e","p","normal","mu","flux","B"))
                if any(np.any(~np.isfinite(x)) for x in (t,r,h,e,p,normal,mass)) or np.any(np.diff(t)<=0):
                    raise ValueError("Nonfinite trace or invalid clock")
                clock_key = (len(t), t[0], t[-1])
                if clock_key not in parent_cache:
                    parent = parent_stress(hist,t,initial_y)
                    parent_cache[clock_key] = (t,parent)
                    tag = f"{label}-{len(t)-1}"
                    verification = reconstruction(t,parent["a"],parent["H"],parent["e"],parent["p"],parent["N"])
                    result["parents"][tag] = dict(kinematic_coefficient_max_error=parent["coefficient_check"],
                                                  **verification)
                parent_time, parent = parent_cache[clock_key]
                if not np.array_equal(t,parent_time):
                    raise ValueError("Different sampling on purportedly common clock")
                target = reconstruction(t,r,h,e,p,normal)
                end_response = target["final_radius"]/parent["a"][-1]-1
                end_h = target["final_hubble"]/parent["H"][-1]-1
                ref_components = stress_sources(parent["e"],parent["p"],parent["N"])
                components = stress_sources(e,p,normal)
                entry = dict(pressure_reconstruction=target,
                             implied_endpoint_radius_fraction_vs_parent=float(end_response),
                             implied_endpoint_hubble_fraction_vs_parent=float(end_h))
                if mode in ("live","common_mass"):
                    b2 = np.einsum("ij,ij->i",B,B)
                    modes_n = np.column_stack((-normal-.5*b2-flux, -normal-.5*b2+flux, b2))
                    diff_n = modes_n - parent["normal_components"]
                    if not np.allclose(diff_n.sum(axis=1),components[:,2]-ref_components[:,2],
                                       atol=2e-13,rtol=3e-10):
                        raise ValueError("Normal pressure components disagree")
                    measured = attribution(t,parent["a"],parent["H"],ref_components,r,h,components,diff_n)
                    # Both are fractions of the fluid-parent value, including absolute
                    # errors on the almost-zero response of the stronger launch.
                    if (measured["max_absolute_radius_fraction_error"] > 2e-7
                            or measured["max_absolute_hubble_fraction_error"] > 1e-6):
                        raise ValueError("Integrated pressure disagrees with the live expansion history")
                    entry["dynamic_attribution"] = measured
                    defect = h**2+1/r**2-e*(2+e)-mass/r**4
                    entry["maximum_friedmann_defect_over_H2"] = float(np.max(abs(defect/h**2)))
                    # The exact pressure representation gains +2sF when the original
                    # acceleration law is integrated off the Friedmann constraint surface.
                    corrected, _ = propagate(t,2*(components.sum(axis=1)+defect),np.full((len(t),1),-2.),
                                              r[0]**2,2*r[0]**2*h[0])
                    entry["with_defect_radius_max_relative_error"] = float(max(abs(np.sqrt(corrected[:,0])/r-1)))
                    projections[mode] = {"radius":measured["radius_fraction_direct"],
                                         "hubble":measured["hubble_fraction_direct"]}
                else:
                    projections[mode] = {"radius":end_response, "hubble":end_h}
                result["runs"][path.stem] = entry
            if "fixed" in projections and "live" in projections:
                frozen, live = projections["fixed"], projections["live"]
                result["matched_cases"][key] = dict(
                    prescribed_stress_radius_fraction=float(frozen["radius"]),
                    responsive_radius_fraction=float(live["radius"]),
                    difference_from_updating_stresses=float(live["radius"]-frozen["radius"]),
                    prescribed_stress_hubble_fraction=float(frozen["hubble"]),
                    responsive_hubble_fraction=float(live["hubble"]),
                )
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--histories", type=Path,required=True)
    parser.add_argument("--traces", type=Path,required=True)
    parser.add_argument("--output", type=Path,required=True)
    args = parser.parse_args()
    data = run(args.histories,args.traces)
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
