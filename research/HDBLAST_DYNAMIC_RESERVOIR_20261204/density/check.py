"""Follow a field and a pre-budgeted emitter through the dilution-controlled opening."""
import argparse
import json
from math import cos, exp, pi, sin
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from wall import DensityWall, LOG_WIDTH, ONSET_DENSITY, gate, inputs

ENERGY = 0.0006
END = 12.0


def trial(state, potential, transfer, phase, *, energy=ENERGY, strength=2e5, port=2.0,
          rtol=4e-10):
    start = transfer @ [cos(phase), sin(phase)]
    w = DensityWall(state, potential, energy, start, strength, port)
    if gate(0, w.dust0) != (0.0, 0.0):
        raise ArithmeticError("Gate is already open at the matched endpoint")
    sol = w.solve(END, rtol=rtol)
    times = np.unique(np.r_[sol.t, np.linspace(0, sol.t[-1], 351)])
    raw = sol.sol(times)
    bg = np.array([w.background(t,y) for t,y in zip(times,raw.T)]).T
    a, V, slope, k, X, sheet, K, dust, e, p, H, I, O, J, Pn, pump = bg
    n, q, v, rad, B, D, u, fin, fout, work, heat, expansion = raw[:12]
    source = 2*energy*(raw[12]**2+raw[13]**2)
    far, to_wall, external = raw[14:17]
    wall_error = max(abs(e - e[0] - fin + fout + expansion))
    emit_error = max(abs(source + far + to_wall - external - source[0])
                     / (source[0] + source + abs(far) + abs(to_wall) + abs(external)))
    # Check the shell energy and the derived acceleration directly along the numerical flow.
    flux_error = 0.0
    pressure_ratios = []
    for j in np.unique(np.linspace(0,len(times)-1,125).astype(int)):
        y = raw[:,j]
        der = w.rhs(times[j], y)
        _, gn = gate(n[j], w.dust0)
        pclock = 2*strength*q[j]*gn*B[j]*X[j]/3
        edot = (slope[j]*v[j] + v[j]*der[2] + der[3] + k[j]*B[j]*der[4]
                + X[j]*der[5] - 3*H[j]*(dust[j]+2*K[j]))
        hdot_constraint = ((1+e[j])*edot + der[6]/2)/H[j] + 1/a[j]**2
        hdot_gravity = 1/a[j]**2-3*(1+e[j])*(e[j]+p[j])-2*u[j]-2*Pn[j]
        flux_error = max(flux_error, abs(hdot_constraint-hdot_gravity))
        pressure_ratios.append(abs(pclock)/dust[j])
    phi = w.initial["phi"] + raw[19]
    if (min(phi) <= 0.06 or max(phi) >= 0.36 or min(rad) < -1e-14
        or wall_error >= 2e-9 or emit_error >= 2e-8 or flux_error >= 2e-12):
        raise ArithmeticError((wall_error, emit_error, flux_error, min(phi), max(phi)))
    # u=mu/a^4, with an event on first zero; do not continue through it.
    hit_mass = len(sol.t_events[0]) > 0
    if not hit_mass and (min(u) <= 0 or sol.t[-1] != END):
        raise ArithmeticError("Invalid accepted interval")
    majority = sol.t_events[2]
    span = 0.0
    for j in range(0,len(majority),2):
        stop = majority[j+1] if j+1 < len(majority) else sol.t[-1]
        span = max(span, float(sol.sol(stop)[0]-sol.sol(majority[j])[0]))

    def event(index):
        events = sol.t_events[index]
        if not len(events):
            return None
        t = float(events[0])
        return {"time":t,"radius":w.initial["a"]*exp(float(sol.sol(t)[0]))}

    return {
        "source_energy_per_copy_at_launch":energy,
        "source_energy_per_copy_at_120":float(source[0]/2),
        "gate_begins_at_radius":w.initial["a"]*(w.dust0/ONSET_DENSITY)**(1/3),
        "gate_fully_open_at_radius":w.initial["a"]*(w.dust0/(ONSET_DENSITY*0.8))**(1/3),
        "first_saddle":event(1), "first_well":event(3), "first_radiation_majority":event(2),
        "majority_efolds":span, "mass_zero":event(0),
        "end_time":float(sol.t[-1]), "end_radius":float(a[-1]),
        "end_radiation_fraction":float(rad[-1]/e[-1]),
        "clock_expansion_work_signed":float(raw[17,-1]),
        "clock_expansion_work_absolute":float(raw[18,-1]),
        "port_expansion_work_signed":float(external[-1]),
        "pressure_within_neutral_density":bool(max(pressure_ratios) < 1),
        "endpoint_energy_budgets_pass":bool(wall_error < 2e-9 and emit_error < 2e-8),
        "sampled_acceleration_identity_pass":bool(flux_error < 2e-12),
    }


def compare_phases(state, potential, source_map, include_half_energy):
    if source_map.shape != (2,2) or abs(np.linalg.det(source_map)-1) > 1e-7:
        raise ValueError("Invalid shielded transfer matrix")
    if state["active"] != 1 or state["mass"] <= 0 or state["action"] <= 0:
        raise ArithmeticError("Missing inherited massive neutral population")
    phases = {str(i):trial(state, potential, source_map, pi*i/4) for i in range(8)}
    tests = {"port_off":trial(state, potential, source_map, 0, port=0),
             "axial_off":trial(state, potential, source_map, 0, strength=0)}
    if include_half_energy:
        # These use the original geometry. The full budget reruns have their own endpoints.
        half_indices = {0, 4} | {int(i) for i, row in phases.items() if row["first_saddle"] is not None}
        for i in sorted(half_indices):
            tests[f"half_energy_{i}"] = trial(state, potential, source_map, pi*i/4, energy=ENERGY/2)
    successes = [int(i) for i,row in phases.items() if row["first_saddle"] is not None]
    if successes:
        anchor = min(successes)
        theta = pi*anchor/4
        tests[f"port_off_{anchor}"] = trial(state, potential, source_map, theta, port=0)
        tests[f"axial_off_{anchor}"] = trial(state, potential, source_map, theta, strength=0)
    for key in (k for k in tests if k.startswith(("port_off","axial_off"))):
        if tests[key]["first_saddle"] is not None:
            raise ArithmeticError("Unexpected crossing with one transfer link removed")
    if tests["axial_off"]["end_radiation_fraction"] != 0:
        raise ArithmeticError("A decoupled field produced radiation")
    return {"phase_grid":phases,"controls":tests}


def run(carry, allocated):
    potential, inherited = inputs()
    results = {}
    for label,state in sorted(inherited.items()):
        results[label] = compare_phases(state, potential, np.asarray(carry["rows"][label]["transfer"]),
                                        include_half_energy=True)
    split = {}
    for label,row in sorted(allocated["rows"].items()):
        result = {"parent_status":row["status"], "gate_stayed_closed":row["gate_stayed_closed"]}
        if row["status"] == "upper_radius_limit" and row["gate_stayed_closed"]:
            result.update(compare_phases(row["final"], potential, np.asarray(row["transfer"]),
                                         include_half_energy=False))
        split[label] = result
    return {"parameters":{"density_start":ONSET_DENSITY,"density_finish":0.8*ONSET_DENSITY,
                          "phase_spacing_radians":pi/4,"log_density_width":LOG_WIDTH,
                          "energy_per_copy":ENERGY,"time_after_matching":END},
            "rows":results,"fixed_budget":split}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",required=True,type=Path)
    parser.add_argument("--carry",type=Path,default=HERE.parent/"supply/carried.json")
    parser.add_argument("--allocated",type=Path,default=HERE.parent/"supply/allocated.json")
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(json.loads(args.carry.read_bytes()), json.loads(args.allocated.read_bytes())),indent=2,
                                      sort_keys=True,allow_nan=False)+"\n")
