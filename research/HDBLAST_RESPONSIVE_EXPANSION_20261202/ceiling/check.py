"""Local, radius-history-independent kinetic energy bounds for the postbirth shell."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad


PRIOR = Path(__file__).resolve().parents[2] / "HDBLAST_POSTBIRTH_LAUNCH_20261202"
SCALE = np.array([.04/np.sqrt(2.), .04/np.sqrt(2.), 1.])
R_MAX = 1.05
RATE_MAX = 40 * R_MAX * (1 - R_MAX**-2)**1.5


def physical_inputs(h, duration):
    start = h["t"][0]
    t = np.r_[h["t"][h["t"] < start+duration], start+duration]
    if t[-1] > h["t"][-1] or not np.all(np.diff(t) > 0):
        raise ValueError("Uncovered input waveform")
    k = h["K"][0]
    if not np.all(h["K"] == k) or k <= 0:
        raise ValueError("An evolving gauge coupling requires a new energy source term")
    e0 = SCALE*np.array([h[key][0] for key in ("E1","E2","X")])
    b0 = SCALE*np.array([h[key][0] for key in ("B1","B2","B")])
    incoming = SCALE*np.column_stack([np.interp(t,h["t"],h[key]) for key in ("I1","I2","incoming")])
    mid = (incoming[:-1]+incoming[1:])/2
    # Two times the exact integral of the squared linear interpolant.
    squared = lambda v: np.einsum("ij,ij->i",v,v)
    fluence = np.dot(np.diff(t),(squared(incoming[:-1])+4*squared(mid)+squared(incoming[1:]))/3)
    return .5*k*(e0@e0+b0@b0), float(fluence)


def transfer_cap(storage, fluence, birth, current):
    """Invert C <= b + sqrt(Z (S-C)), also retaining the supply ceiling."""
    supply = storage + fluence + birth
    base = birth + np.sqrt(current*fluence)
    if base >= supply:
        return supply
    gap = supply-base
    root = 2*gap/(np.sqrt(current)+np.sqrt(current+4*gap))
    cap = base+np.sqrt(current)*root
    if abs(cap-base-np.sqrt(current*max(0.,supply-cap))) > 2e-11*max(1.,supply):
        raise ArithmeticError("Outgoing-energy root mismatch")
    return cap


def bounds(storage, fluence, total_rest, a0, charge, duration, shrink=0.):
    """Uniform for integral max(-H,0) dt <= shrink throughout the interval."""
    cumulative_birth = total_rest*(-np.expm1(-RATE_MAX*duration))/a0**3
    kinetic_birth = (R_MAX-1)*cumulative_birth
    z = RATE_MAX*duration
    clock = duration + (2*np.expm1(-z) - .5*np.expm1(-2*z))/RATE_MAX
    quadrature = quad(lambda t: np.expm1(-RATE_MAX*t)**2, 0, duration)[0]
    if not np.isclose(clock, quadrature, rtol=2e-12, atol=1e-15):
        raise ArithmeticError("Charge clock mismatch")
    z0 = .5*(charge*total_rest/a0**3)**2 * clock
    total_birth = R_MAX*cumulative_birth
    field_and_total_gas = np.exp(4*shrink)*(storage+fluence+total_birth)
    field_and_kinetic = np.exp(5*shrink)*(storage+fluence+kinetic_birth)
    kinetic_transfer = np.exp(5*shrink)*transfer_cap(storage,fluence,kinetic_birth,z0*np.exp(shrink))
    total_transfer = np.exp(4*shrink)*transfer_cap(storage,fluence,total_birth,z0*np.exp(2*shrink))
    return dict(uniform_upper=float(min(kinetic_transfer,total_transfer)),
                total_energy_upper=float(field_and_total_gas), kinetic_energy_upper=float(field_and_kinetic),
                kinetic_current_and_outgoing_upper=float(kinetic_transfer),
                total_current_and_outgoing_upper=float(total_transfer),
                birth_rest_density_cap_at_initial_volume=float(cumulative_birth))


def necessary_threshold(cap, low, high, target):
    """Return a lower endpoint whose conservative cap is still below target."""
    if cap(low) >= target:
        return None
    while cap(high) < target:
        high *= 2
    for _ in range(55):
        m = (low+high)/2
        if cap(m) < target:
            low = m
        else:
            high = m
    return float(low)


def analyze(h, duration, y0, target):
    storage, fluence = physical_inputs(h,duration)
    a0 = h["a"][0]
    q = float(h["charge_to_mass"])
    def cap(f,shrink=0.):
        return bounds(storage,f,y0,a0,q,duration,shrink)
    original = cap(fluence)
    minimum_f = necessary_threshold(lambda f: cap(f)["uniform_upper"],fluence,max(fluence*2,target),target)
    log_shrink = necessary_threshold(lambda s: cap(fluence,s)["uniform_upper"],0.,.5,target)
    return dict(start_radius=float(a0),neutral_rest_inventory=float(y0),initial_field_density=float(storage),
                total_local_incident_fluence=fluence,max_decay_rate=RATE_MAX,
                original_launch_endpoint_target=target, noncontracting=original,
                min_total_fluence_to_allow_target=minimum_f,
                min_extra_wave_fluence_to_allow_target=(float((np.sqrt(minimum_f)-np.sqrt(fluence))**2)
                                                       if minimum_f is not None else None),
                min_integrated_contraction_to_allow_target=log_shrink,
                equivalent_single_shrink_fraction=(float(-np.expm1(-log_shrink)) if log_shrink is not None else None))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--histories",type=Path,required=True)
    p.add_argument("--matter",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    args=p.parse_args()
    source=json.loads(args.matter.read_text())
    previous=json.loads((PRIOR/"particles/results.json").read_text())
    targets={r["history"].split("_")[1]:r["kinetic_density"] for r in previous["rows"]
             if r["history"].startswith("a1000_") and "series" in r}
    result={}
    for name,state in sorted(source["runs"].items()):
        with np.load(args.histories/(name+".npz"),allow_pickle=False) as h:
            result[name]=analyze(h,previous["matched_age"],state["initial"]["Y"],targets[name.split("_")[1]])
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(result,indent=2,sort_keys=True,allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
