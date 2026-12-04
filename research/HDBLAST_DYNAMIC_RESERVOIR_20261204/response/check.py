"""First variation of the dynamically charged wall on two native control histories."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import runpy
import subprocess
import tempfile

import numpy as np
from scipy.integrate import cumulative_trapezoid, solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from scipy.special import expit

HEIGHT = 0.111
BARRIER = 0.0003
MASS = 4.0
DAMPING = 4.0
QB = BARRIER * np.sqrt(12 * HEIGHT * BARRIER / (1 - 2 * BARRIER)) / MASS
END = 0.05
TIMES = [0.015, 0.02, 0.03, END]
STEP_COUNTS = (8_000, 16_000, 32_000)
REFINEMENT_LIMIT = 2e-12
ADAPTIVE_LIMIT = 3e-8


def ramp(phi):
    """Inherited first ascent before either later ramp is active."""
    x = (phi - 0.004) / 0.008
    y = np.clip(x, 1e-12, 1 - 1e-12)
    return np.where(x <= 0, 0.0, np.where(x >= 1, 1.0, expit(1 / (1 - y) - 1 / y)))


def slopes(state, coefficients):
    z, dz, c, dc = state
    forcing, friction, restoring = coefficients
    return dz, forcing - friction * dz - restoring * z, dc, -friction * dc - restoring * c


def shifted(state, rates, interval):
    return tuple(x + interval * dx for x, dx in zip(state, rates))


def fixed_grid(field, steps):
    """Integrate both first variations with classical RK4 on the same proper-time grid."""
    grid = np.linspace(0., END, 2*steps + 1)
    _, H, phi, X, B = field(grid).T
    activated = ramp(phi)
    coefficients = np.column_stack((
        2 * activated * X * B / QB, 3 * H + DAMPING, MASS**2 * activated,
    )).tolist()
    step = END / steps
    sample_steps = {round(t / step) for t in TIMES}
    if len(sample_steps) != len(TIMES) or any(abs(round(t/step)*step-t) > 1e-15 for t in TIMES):
        raise ValueError("Requested times must be on the integration grid")
    state = (0., 0., 1., 0.)
    samples = []
    for i in range(steps):
        left, middle, right = coefficients[2*i:2*i+3]
        k1 = slopes(state, left)
        k2 = slopes(shifted(state, k1, step/2), middle)
        k3 = slopes(shifted(state, k2, step/2), middle)
        k4 = slopes(shifted(state, k3, step), right)
        state = tuple(x + (step/6) * (a + 2*(b+c) + d)
                      for x, a, b, c, d in zip(state, k1, k2, k3, k4))
        if i+1 in sample_steps:
            samples.append((state[0], state[2]))
    return np.asarray(samples)


def calculate(trace):
    t = trace[:, 0]
    if t[0] != 0 or t[-1] < END or np.any(np.diff(t) <= 0):
        raise ValueError("Control trace must increase from zero through the stated endpoint")
    if trace[:, 3].max() >= 0.36:
        raise ValueError("Later terms in the charge ramp are active")
    field = CubicSpline(t, trace[:, 1:], axis=0)
    crossings = np.flatnonzero((trace[:-1, 3] < 0.004) & (trace[1:, 3] >= 0.004))
    if not len(crossings):
        raise ValueError("Control trajectory never reaches the charge ramp")
    j = int(crossings[0])
    onset = brentq(lambda time: field(time)[2] - 0.004, t[j], t[j+1], xtol=1e-15)

    def rhs(time, y):
        _, H, phi, X, B = field(time)
        S = ramp(phi)
        # z = dq/dlambda; c = dq/dq_initial, both at lambda=q_initial=0.
        # Add a scale to the very small driven coordinate for uniform tolerances.
        z, dz, c, dc = y
        return [
            dz, 2 * S * X * B / QB - (3 * H + DAMPING) * dz - MASS**2 * S * z,
            dc, -(3 * H + DAMPING) * dc - MASS**2 * S * c,
        ]

    # The thinned and full trajectories use identical RK abscissas; an adaptive
    # step controller cannot contribute a second interpolation effect.
    trials = [fixed_grid(field, count) for count in STEP_COUNTS]
    for coarse, fine in zip(trials, trials[1:]):
        if np.max(np.abs(fine - coarse) / (1 + np.abs(fine))) > REFINEMENT_LIMIT:
            raise ArithmeticError("Fixed-time-grid response failed step refinement")
    samples = trials[-1]
    sol = solve_ivp(rhs, (onset, END), (0., 0., 1., 0.), method="DOP853",
                    t_eval=TIMES, rtol=2e-11, atol=2e-12, max_step=0.00012)
    if not sol.success:
        raise RuntimeError(sol.message)
    adaptive = sol.y[[0, 2], :].T
    if np.max(np.abs(adaptive - samples) / (1 + np.abs(samples))) > ADAPTIVE_LIMIT:
        raise ArithmeticError("Independent adaptive and fixed-grid responses disagree")
    rows = []
    for time, (z, c) in zip(TIMES, samples):
        rows.append({"t": time, "S": float(ramp(field(time)[2])),
                     "dq_per_lambda_over_qb": float(z), "dq_per_seed": float(c)})

    # Integrate on the native knots (and the exact named times) two ways.
    nodes = np.unique(np.r_[t[t < END], onset, END])
    a, _, phi, X, B = field(nodes).T
    S = ramp(phi)
    Y2 = (a*a*B)**2
    direct = cumulative_trapezoid(2 * a**3 * S * X * B, nodes, initial=0)
    switched = 0.5 * cumulative_trapezoid(Y2, S, initial=0)
    boundary = 0.5 * (S*Y2 - S[0]*Y2[0])
    integrated = boundary - switched
    discrepancy = np.max(np.abs(integrated-direct))/np.max(np.abs(direct))
    early = nodes <= onset
    free_integral = np.trapezoid(a[early]**-3, nodes[early])

    # In the closed, single homogeneous scalar model [q(0),q(t*)]=iJ/N.
    # Localizing to one saddle distance at both slices requires N >= J/(2 q_b^2).
    return {
        "onset_t": float(onset),
        "samples": rows,
        "axial_impulse_per_lambda": float(direct[-1]),
        "endpoint_term_per_lambda": float(boundary[-1]),
        "gate_subtraction_per_lambda": float(switched[-1]),
        "maximum_relative_faraday_discrepancy": float(discrepancy),
        "precharge_integral_dt_over_a3": float(free_integral),
        "isolated_action_min_for_rms_qb_on_both_slices": float(free_integral/(4*np.pi**2*QB**2)),
    }


def full_difference():
    """Use the native nonlinear solver twice, independently of the variational IVP."""
    folder = Path(__file__).resolve().parent
    research = folder.parents[1]
    native = runpy.run_path(str(folder.parent / "native/check.py"))
    holdout = json.loads((research / native["PARENT_DIR"] / "holdout.json").read_text())
    angle = holdout["selected_angles"]["center"]
    epsilon = 0.01
    with tempfile.TemporaryDirectory(prefix="hdblast-weak-axial-") as tmp:
        directory = Path(tmp)
        binary = directory / "solver"
        native["build"](binary, research)
        def run(sign):
            trace = directory / f"trace-{sign}.bin"
            args = native["input_args"]("quad_mesh", angle, "gated", trace, research)
            args[3] = str(END)
            args[44] = str(sign * epsilon / 2.e5)
            subprocess.run([binary, *args], check=True, stdout=subprocess.DEVNULL)
            state = np.fromfile(trace, dtype=np.float64).reshape(-1, native["TRACE_COLS"])[-1]
            if abs(state[native["T"]] - END) > 1e-12:
                raise ArithmeticError("Native centered-difference trajectory stopped early")
            return float(state[native["Y"]])
        with ThreadPoolExecutor(max_workers=2) as pool:
            minus, plus = pool.map(run, (-1, 1))
    return {"coupling_magnitude": epsilon, "q_over_qb_negative": minus,
            "q_over_qb_positive": plus, "centered_derivative_over_qb": (plus-minus)/(2*epsilon)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=Path(__file__).with_name("history.npz"))
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    with np.load(args.input, allow_pickle=False) as archive:
        if set(archive.files) != {"quad_mesh", "oct_mesh"}:
            raise ValueError("Expected both registered native controls")
        meshes = {name: calculate(archive[name]) for name in sorted(archive.files)}
        decimated = {}
        for name in meshes:
            data = archive[name]
            idx = np.unique(np.r_[np.arange(0, len(data), 4), len(data)-1])
            decimated[name] = calculate(data[idx])
    def final_response(row):
        return row["samples"][-1]["dq_per_lambda_over_qb"]
    result = {"t_end": END, "q_saddle": float(QB), "meshes": meshes,
              "time_integration": {"rk4_step_counts": list(STEP_COUNTS),
                                   "step_refinement_limit": REFINEMENT_LIMIT,
                                   "adaptive_comparison_limit": ADAPTIVE_LIMIT},
              "relative_mesh_difference_in_final_response":
              abs(final_response(meshes["quad_mesh"])/final_response(meshes["oct_mesh"])-1),
              "relative_every_fourth_knot_difference_in_final_response":
              {k: abs(final_response(v)/final_response(meshes[k])-1) for k, v in decimated.items()}}
    finite = full_difference()
    finite["relative_difference_from_variation"] = abs(
        finite["centered_derivative_over_qb"]/final_response(meshes["quad_mesh"]) - 1)
    if finite["relative_difference_from_variation"] > 1e-6:
        raise ArithmeticError("Weak nonlinear runs disagree with the first variation")
    if any(row["maximum_relative_faraday_discrepancy"] > 1e-5 for row in meshes.values()):
        raise ArithmeticError("Integrated axial drive fails the independent flux check")
    result["full_native_centered_difference"] = finite
    args.output.write_text(json.dumps(result, sort_keys=True, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
