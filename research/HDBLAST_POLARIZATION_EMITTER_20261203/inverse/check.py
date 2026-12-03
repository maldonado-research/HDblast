"""Test passive-oscillator compatibility with the archived compact launch."""
import argparse
import json
from pathlib import Path
import runpy
import subprocess
import tempfile

import numpy as np
from scipy.integrate import cumulative_trapezoid, simpson


STUDY = Path(__file__).resolve().parents[1]
PARENT = "HDBLAST_AXIAL_ENERGY_ORIGIN_20261202"
POLAR = "HDBLAST_POLARIZATION_20261121"
MESHES = ("nominal", "double_mesh", "quad_mesh")
GRID_SIZE = 801


def insert(source, line, addition):
    if source.count(line) != 1:
        raise ValueError(f"Unexpected count for inherited probe location: {line}")
    return source.replace(line, line + "\n" + addition)


def prepare(research, work):
    parent = runpy.run_path(str(research / PARENT / "launch/scan.py"))
    settings, command, run = parent["assemble"](research / POLAR, work)
    cpp = work / "scan.cpp"
    # The C++ probe reads diagnostics already calculated by the original runs.
    source = "#include <fstream>\n" + cpp.read_text()
    output = work / "outer.bin"
    source = insert(source, "    int steps = 0;", f"""
    out["inverse_source_cutoff"] = width * stop;
    std::ofstream probe({json.dumps(str(output))}, std::ios::binary);
    if (!probe) throw std::runtime_error("Cannot open inverse probe");""")
    source = insert(source, "        s.rhs(y, dy, check ? &z : nullptr);", """
        if (!check) throw std::runtime_error("Missing early source diagnostic");
        const double emitter_sample[] = {y[SU], z.r, z.i, z.o, y[EMITTED], y[RETURNED]};
        probe.write(reinterpret_cast<const char*>(emitter_sample), sizeof(emitter_sample));""")
    cpp.write_text(source)
    prior = research / POLAR / "parent/parent/parent/prior"
    subprocess.run(
        ["g++", "-std=c++17", "-O3", "-I", str(prior / "boost"), str(cpp),
         "-o", str(work / "scan")],
        check=True,
    )
    return parent, settings, command, run, output


def quadrature_weights(sigma):
    # Simpson weights for a shared uniform source-clock grid, including both endpoints.
    if sigma.size % 2 != 1:
        raise ValueError("An odd number of grid points is required")
    weights = np.ones(sigma.size)
    weights[1:-1:2] = 4
    weights[2:-1:2] = 2
    return weights * (sigma[-1] - sigma[0]) / (3 * (sigma.size - 1))


def least_return(data, grid, omega, coupling):
    # Three trajectories on exactly the same *recorded* radius and return. Only
    # column zero is driven. The other two span all differences of initial data.
    sigma, radius, _, outgoing = data[:4]
    reference_radius = np.interp(grid[0], sigma, radius)
    def evolve(variables, r, o):
        z, p = variables  # z = omega*q/reference_radius
        dz = omega * (r / reference_radius) * p
        dp = -omega * (reference_radius / r) * z - 0.5 * coupling**2 * p
        dp[0] += coupling * r * o
        return np.array([dz, dp])

    # Use the fixed fourth-order 3/8-rule between successive forcing knots
    # and requested output times. No adaptive decision crosses an interpolation kink.
    native = sigma[(sigma > grid[0]) & (sigma < grid[-1])]
    knots = np.union1d(grid, native)
    steps = np.diff(knots)
    phase = np.array([0., 1./3, 2./3, 1.])
    stage_times = knots[:-1, None] + steps[:, None] * phase
    stage_r = np.interp(stage_times, sigma, radius)
    stage_o = np.interp(stage_times, sigma, outgoing)
    v = np.array([[0., 1., 0.], [0., 0., 1.]])
    momenta = np.empty((knots.size, 3))
    momenta[0] = v[1]
    for j, h in enumerate(steps):
        rr, oo = stage_r[j], stage_o[j]
        k1 = evolve(v, rr[0], oo[0])
        k2 = evolve(v + h*k1/3, rr[1], oo[1])
        k3 = evolve(v + h*(k2 - k1/3), rr[2], oo[2])
        k4 = evolve(v + h*(k1 - k2 + k3), rr[3], oo[3])
        v += h * (k1 + 3*k2 + 3*k3 + k4) / 8
        momenta[j+1] = v[1]
    r = np.interp(grid, sigma, radius)
    waves = -(coupling / (2 * r[:, None])) * momenta[np.searchsorted(knots, grid)]
    weights = 2 * r**3 * quadrature_weights(grid)
    weighted_waves = np.sqrt(weights)[:, None] * waves
    forced = weighted_waves[:, 0]
    homogeneous = weighted_waves[:, 1:]
    initial_fit, _, rank, singular = np.linalg.lstsq(homogeneous, -forced, rcond=None)
    if rank != 2:
        raise ValueError("Homogeneous source trajectories lost rank")
    residual = forced + homogeneous @ initial_fit
    minimum = float(residual @ residual)
    energy_returned = float(weights @ np.interp(grid, sigma, outgoing)**2)
    if not (0 < minimum <= float(forced @ forced)):
        raise ValueError("Invalid least radiated energy")
    return {
        "minimum_inward_energy_on_recorded_history": minimum,
        "energy_returning_from_collar_in_window": energy_returned,
        "minimum_over_window_return": minimum / energy_returned,
        "best_initial_q": float(initial_fit[0] * reference_radius / omega),
        "best_initial_p": float(initial_fit[1]),
        "homogeneous_design_condition": float(singular[0] / singular[-1]),
    }


def fixed_step_minima(data, grid, depth):
    """Independent RK4 integration of unscaled q,p on a finer clock grid."""
    sigma, radius, _, outgoing = data[:4]
    clock = np.linspace(grid[0], grid[-1], 4 * (grid.size - 1) + 1)
    midpoint_clock = 0.5 * (clock[1:] + clock[:-1])
    step = clock[1] - clock[0]
    r, o = (np.interp(clock, sigma, x) for x in (radius, outgoing))
    mr, mo = (np.interp(midpoint_clock, sigma, x) for x in (radius, outgoing))
    scales = np.array([0.5, 1., 2.])
    w = scales[:, None] / depth
    g = 2 * np.sqrt(w)

    def deriv(v, radius_at_step, return_at_step):
        q, p = v
        dp = -w**2 * q / radius_at_step - g**2 * p / 2
        dp[:, 0] += g[:, 0] * radius_at_step * return_at_step
        return np.array([radius_at_step * p, dp])

    # For each frequency, propagate the driven solution and two initial conditions.
    v = np.array([[[0., 1., 0.]] * 3, [[0., 0., 1.]] * 3])
    momentum = np.empty((clock.size, 3, 3))
    momentum[0] = v[1]
    for j in range(clock.size - 1):
        k1 = deriv(v, r[j], o[j])
        k2 = deriv(v + step * k1 / 2, mr[j], mo[j])
        k3 = deriv(v + step * k2 / 2, mr[j], mo[j])
        k4 = deriv(v + step * k3, r[j+1], o[j+1])
        v += step * (k1 + 2*k2 + 2*k3 + k4) / 6
        momentum[j+1] = v[1]
    # Form the three-by-three Gram matrix by direct integration, then eliminate
    # the two freely fitted initial data via its Schur complement.
    fits = {}
    for j, scale in enumerate(scales):
        p = momentum[:, j, :]
        weight = g[j, 0]**2 * r / 2
        gram = simpson(weight[:, None, None] * p[:, :, None] * p[:, None, :],
                       x=clock, axis=0)
        coordinates = np.linalg.solve(gram[1:, 1:], -gram[1:, 0])
        fits[str(scale)] = (float(gram[0, 0] + gram[0, 1:] @ coordinates),
                            float(coordinates[0]), float(coordinates[1]))
    return fits


def source_load(data):
    sigma, r, incoming, outgoing, emitted, _ = data
    two_q = 2 * emitted[-1]
    power = 4 * r**3 * incoming * (incoming + outgoing)
    accumulated = cumulative_trapezoid(power, x=sigma, initial=0.)
    peak = int(np.argmax(accumulated))
    cross_term = simpson(4 * r**3 * incoming * outgoing, x=sigma)
    if not np.isclose(accumulated[-1] - two_q, cross_term, rtol=1e-6, atol=1e-11):
        raise ValueError("Prescribed wave load does not close on emitted-energy ledger")
    return {
        "two_times_parent_emitted_energy": float(two_q),
        "peak_cumulative_net_work": float(accumulated[peak]),
        "source_clock_of_peak_net_work": float(sigma[peak]),
        "final_cumulative_net_work": float(accumulated[-1]),
        "final_cross_term_against_return": float(cross_term),
        "peak_net_work_over_two_times_emitted": float(accumulated[peak] / two_q),
        "last_native_sample_with_nonzero_I": float(sigma[np.flatnonzero(incoming)[-1]]),
    }


def examine(data, grid, depth):
    sigma, radius, incoming, outgoing, emitted, returned = data
    if (not np.isfinite(data).all() or np.min(radius) <= 0 or
            not np.all(np.diff(sigma) > 0) or sigma[0] > grid[0] or sigma[-1] < grid[-1]):
        raise ValueError("Invalid outer trajectory or insufficient source-clock coverage")
    mask = (sigma >= grid[0]) & (sigma <= grid[-1])
    if not mask.any() or np.any(incoming[mask] != 0.) or np.ptp(emitted[mask]) != 0.:
        raise ValueError("Incident source characteristic is not dark on the window")
    field = np.interp(grid, sigma, radius**2 * outgoing)
    lower, upper = int(np.argmin(field)), int(np.argmax(field))
    check_energy = quadrature_weights(grid) @ np.interp(grid, sigma, 2 * radius**3 * outgoing**2)
    native_energy = np.interp(grid[-1], sigma, returned) - np.interp(grid[0], sigma, returned)
    if not np.isclose(check_energy, native_energy, rtol=5e-5, atol=1e-12):
        raise ValueError("Return field sample does not close on parent energy ledger")
    witness = np.interp(np.array([3., 5.]) * depth, grid, field)
    cases = {}
    for scale in (0.5, 1.0, 2.0):
        omega = scale / depth
        coupling = 2 * np.sqrt(omega)
        cases[str(scale)] = least_return(data, grid, omega, coupling)
    return {
        "source_clock_of_minimum": float(grid[lower]),
        "source_clock_of_maximum": float(grid[upper]),
        "min_r2_O": float(field[lower]),
        "max_r2_O": float(field[upper]),
        "best_constant_uniform_residual": float((field[upper] - field[lower]) / 2),
        "two_clock_half_difference": float(abs(witness[1] - witness[0]) / 2),
        "two_face_net_electromagnetic_work_for_both_copies": source_load(data),
        "emitted_primary_energy": float(emitted[-1]),
        "returned_energy_ledger_in_window": float(native_energy),
        "sampled_return_energy_in_window": float(check_energy),
        "probe_count_in_window": int(mask.sum()),
        "samples_r2_O_at_each_depth": np.interp(depth*np.arange(2, 7), grid, field).tolist(),
        "critical_oscillators_by_omega_depth": cases,
    }, field


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--research", type=Path, default=STUDY.parent)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--traces", type=Path)
    args = parser.parse_args()
    if args.traces:
        args.traces.mkdir(parents=True, exist_ok=True)
    rows, curves = {}, {}
    with tempfile.TemporaryDirectory(prefix="hdblast-inverse-emitter-") as temp:
        parent, cfg, command, run, binary = prepare(args.research.resolve(), Path(temp))
        depth = cfg["depth"]
        grid = np.linspace(2 * depth, 6 * depth, GRID_SIZE)
        for mesh in MESHES:
            factor, cells = parent["METHODS"][mesh]
            settings = dict(cfg, sample=0, end=7 * depth, cfl=cfg["cfl"] * factor,
                            early_cells=cfg["early_cells"] * cells,
                            late_cells=cfg["late_cells"] * cells, final_gauge_increment=2.5)
            cutoff = run(command, settings)["inverse_source_cutoff"]
            data = np.fromfile(binary).reshape(-1, 6).T
            if cutoff >= grid[0] or np.any(data[2, data[0] >= cutoff] != 0.):
                raise ValueError("Source waveform exceeds its archived proper-time support")
            rows[mesh], curves[mesh] = examine(data, grid, depth)
            if mesh == "quad_mesh":
                fixed = fixed_step_minima(data, grid, depth)
                for scale, (energy, q, p) in fixed.items():
                    case = rows[mesh]["critical_oscillators_by_omega_depth"][scale]
                    reference = [case[k] for k in ("minimum_inward_energy_on_recorded_history",
                                                   "best_initial_q", "best_initial_p")]
                    if not np.allclose([energy, q, p], reference, rtol=2e-5, atol=1e-12):
                        raise ValueError("Independent least-energy fit disagrees")
                    case["fixed_step_check_minimum_energy"] = energy
                    case["fixed_step_check_initial_q"] = q
                    case["fixed_step_check_initial_p"] = p
            if args.traces:
                np.savez_compressed(args.traces / (mesh + ".npz"),
                                    **dict(zip(("sigma", "r", "I", "O", "emitted", "returned"), data)))
    result = {
        "prescribed_pulse_proper_time_cutoff": cutoff,
        "source_proper_time_window": [float(grid[0]), float(grid[-1])],
        "two_witness_source_times": [3 * depth, 5 * depth],
        "samples_on_common_grid": GRID_SIZE,
        "runs": rows,
        "max_r2_O_difference_from_quad_on_common_grid":
            {mesh: float(np.max(np.abs(curves[mesh] - curves["quad_mesh"]))) for mesh in MESHES[:-1]},
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
