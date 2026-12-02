"""Independent radial transport and a coherent decomposition of the received wave."""

import argparse
import json
import runpy
from pathlib import Path
import subprocess
import tempfile

import numpy as np

LOBATTO = np.array([-1.0, -np.sqrt(0.2), np.sqrt(0.2), 1.0])
PARTS = ("initial_collar", "outer_source", "shell_outgoing")


def interpolate_nodes(values, points):
    cells = values.shape[-3]
    ids = np.minimum(np.floor(cells * points).astype(int), cells - 1)
    x = 2 * (points * cells - ids) - 1
    weights = np.ones((len(x), 4))
    for i in range(4):
        for j in range(4):
            if i != j:
                weights[:, i] *= (x - LOBATTO[j]) / (LOBATTO[i] - LOBATTO[j])
    return np.einsum("...xkc,xk->...xc", values[..., ids, :, :], weights)


def coefficients(geometry):
    r, rx, u, n, nx = np.moveaxis(geometry, -1, 0)
    if np.min(r) <= 0 or np.min(n) <= 0:
        raise ValueError("Transport requires a positive radius and lapse")
    v = n * u / r
    g = n * rx / r
    return np.stack(
        [
            n,
            nx + 1.5 * (g - v),
            -0.5 * (g + v),
            0.5 * (g - v),
            -nx - 1.5 * (g + v),
            -2 * n / r**3,
            n * r,
        ],
        axis=-1,
    )


def propagate(exe, work, t, geo, seed, outer, wall_out, cells, depth):
    n = cells + 1
    x = np.linspace(0.0, 1.0, n)
    packet = work / "packet.bin"
    with packet.open("wb") as stream:
        for offset in range(0, len(t), 64):
            section = slice(offset, offset + 64)
            metric = interpolate_nodes(geo[section], x)
            coef = coefficients(metric).reshape(len(metric), 7 * n)
            np.column_stack(
                [t[section], outer[section], wall_out[section], coef]
            ).tofile(stream)
    initial = work / "initial.bin"
    interpolate_nodes(seed.reshape(seed.shape[0], 4, 9), x).tofile(initial)
    result = work / "return.bin"
    subprocess.run(
        [str(exe), str(packet), str(initial), str(result), str(n), str(depth)],
        check=True,
    )
    wave = np.fromfile(result).reshape(len(t), 3, 3)
    if not np.isfinite(wave).all():
        raise ArithmeticError("Nonfinite independent wave evolution")
    return wave


def gram(t, wave):
    # Exact twice-integral of each dot product of two linear interpolants.
    mid = (wave[:-1] + wave[1:]) / 2

    def outer(a):
        return np.einsum("tim,tjm->tij", a, a)

    return np.einsum(
        "t,tij->ij",
        np.diff(t) / 3.0,
        outer(wave[1:]) + 4 * outer(mid) + outer(wave[:-1]),
    )


def squared_signal(t, wave):
    return float(gram(t, wave[:, None, :])[0, 0])


def manufactured(exe, work):
    # Exact traveling massive Maxwell mode on a finite constant-radius cylinder.
    r, depth, frequency_x = 1.3, 0.85, 7.0
    omega = np.hypot(frequency_x, 2 / r)
    t = np.linspace(0.0, 1.15, 1601)
    x = (np.arange(12)[:, None] + (1 + LOBATTO) / 2) * depth / 12
    ampl = np.array([0.75, -0.25, 0.5])

    def wave(time, level):
        phase = frequency_x * level + omega * time
        e = np.cos(phase)
        z = frequency_x / omega * e
        return np.stack(
            [0.5 * (e + z), 0.5 * (e - z), r / omega * np.sin(phase)], axis=-1
        )

    seed = wave(0.0, x)[:, :, None, :] * ampl[None, None, :, None]
    geo = np.broadcast_to([r, 0.0, 0.0, 1.0, 0.0], (len(t), 12, 4, 5))
    tube = wave(t, depth)[:, 0, None] * ampl
    wall = wave(t, 0.0)[:, 1, None] * ampl
    exact = wave(t, 0.0)[:, 0, None] * ampl
    errors = []
    for cells in (48, 96, 192):
        pred = propagate(exe, work, t, geo, seed, tube, wall, cells, depth).sum(axis=1)
        errors.append(
            float(np.sqrt(squared_signal(t, pred - exact) / squared_signal(t, exact)))
        )
    if not errors[2] < 0.002 or min(np.log2(np.array(errors[:-1]) / errors[1:])) < 1.7:
        raise ValueError(("Exact finite-domain wave control failed", errors))
    return dict(cells=[48, 96, 192], relative_rms=errors)


def analyze(exe, work, state, trace):
    t = trace["t"]
    g, wall_in, outer, e = (
        trace[k] for k in ["geo", "wall_incoming", "outer_incoming", "E"]
    )
    if len(t) != len(g) or np.any(np.diff(t) <= 0) or not np.isfinite(g).all():
        raise ValueError("Invalid final coupled geometry")
    depth = float(trace["depth"])
    seed = state["state"]
    if not np.allclose(seed[0, 0, :, 0], wall_in[0], rtol=1e-8, atol=1e-12):
        raise ValueError("Initial field is inconsistent with the full solution")
    # The physical outgoing characteristic supplied by the live shell includes
    # its response to all earlier incoming components. Hold this boundary trace
    # fixed to identify trajectories entering the collar through each surface.
    wall_out = e - wall_in
    recorded_fluence = squared_signal(t, wall_in)
    if recorded_fluence <= 0:
        raise ValueError("Missing recorded receiver signal")
    grids = []
    for cells in (24, 48, 96):
        parts = propagate(exe, work, t, g, seed, outer, wall_out, cells, depth)
        net = parts.sum(axis=1)
        matrix = gram(t, parts)
        fluence = squared_signal(t, net)
        if not np.isclose(matrix.sum(), fluence, atol=1e-22, rtol=1e-12):
            raise ArithmeticError("Coherent source accounting failed")
        rms = float(np.sqrt(squared_signal(t, net - wall_in) / recorded_fluence))
        peak = float(
            np.max(np.linalg.norm(net - wall_in, axis=1))
            / np.max(np.linalg.norm(wall_in, axis=1))
        )
        grids.append(
            dict(
                cells=cells,
                relative_rms_wave_discrepancy=rms,
                max_wave_discrepancy_over_peak=peak,
                fluence=fluence,
                fluence_gram=matrix.tolist(),
                fluence_relative_discrepancy=fluence / recorded_fluence - 1,
            )
        )
    if grids[-1]["relative_rms_wave_discrepancy"] >= 0.002:
        raise ArithmeticError(
            "The independent wave differs from the coupled signal by over 0.2% RMS"
        )
    if not np.all(np.diff([row["relative_rms_wave_discrepancy"] for row in grids]) < 0):
        raise ArithmeticError(
            "Radial refinement did not reduce the independent wave discrepancy"
        )
    sampling = np.unique(
        np.r_[
            np.flatnonzero(t - t[0] < 0.03),
            np.arange(0, len(t), max(1, (len(t) - 1) // 1024)),
            len(t) - 1,
        ]
    )
    series = np.column_stack(
        [t - t[0], np.linalg.norm(parts, axis=2), np.linalg.norm(net, axis=1)]
    )
    budget = runpy.run_path(str(Path(__file__).with_name("energy.py")))[
        "combined_bound"
    ](state, trace)
    source_ray_error = None
    if np.any(outer):
        frame = runpy.run_path(
            str(Path(__file__).resolve().parents[1] / "frame/check.py")
        )
        selected = t < t[0] + 0.04
        collar = frame["Collar"](t[selected], g[selected], depth)
        ray = frame["measured"](
            collar,
            t[selected],
            trace["tube_time"][selected],
            t[0],
            outer[selected],
            parts[selected, 1, :],
        )
        source_ray_error = ray["full_minus_direct_over_direct_peak_within_pulse"]
    return dict(
        combined_energy=budget,
        source_only_minus_direct_over_direct_peak=source_ray_error,
        recorded_fluence=recorded_fluence,
        outer_boundary_fluence_in_source_frame=squared_signal(
            trace["tube_time"], outer
        ),
        grids=grids,
        series_columns=["age", *PARTS, "sum_magnitude"],
        series=series[sampling].tolist(),
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--birth", type=Path, required=True)
    p.add_argument("--traces", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    with tempfile.TemporaryDirectory(prefix="hdblast-wave-origins-") as tmp:
        work = Path(tmp)
        exe = work / "transport"
        subprocess.run(
            [
                "g++",
                "-O3",
                "-std=c++17",
                "-ffp-contract=off",
                str(Path(__file__).with_name("transport.cpp")),
                "-o",
                str(exe),
            ],
            check=True,
        )
        out = dict(exact_wave=manufactured(exe, work), part_order=PARTS, launches={})
        for name in ("a1000_quad", "a1001_quad"):
            (trace_path,) = args.traces.glob(name + "-*-8192-*-full.npz")
            with np.load(
                args.birth / (name + ".npz"), allow_pickle=False
            ) as state, np.load(trace_path, allow_pickle=False) as trace:
                out["launches"][name] = analyze(exe, work, state, trace)
                if name == "a1000_quad":
                    target = float(
                        trace["gas_e"][-1] - trace["born"][-1] / trace["a"][-1] ** 3
                    )
                    late_energy = float(np.sum(trace["emitted"][-1]))
        dark = out["launches"]["a1001_quad"]["combined_energy"]
        if dark["total_tube_emission_upper"] != 0 or late_energy <= 0:
            raise ValueError(
                "The controlled comparison needs a dark source and a nonzero reference pulse"
            )
        initial = (
            dark["initial_brane_field_energy"]
            + dark["both_initial_radial_fields_upper"]
            + dark["all_birth_recoil_upper"]
        )
        gain = dark["density_gain_per_unit_initial_or_external_energy_upper"]
        required = max(0.0, target / gain - initial) * (1.0 - 1e-10)
        out["stronger_outer_source_threshold"] = dict(
            original_particle_density_target=target,
            original_late_emitted_energy=late_energy,
            minimum_outer_energy_to_allow_target=required,
            minimum_in_original_late_pulse_units=required / late_energy,
            uniform_density_upper_with_one_original_late_pulse=gain
            * (initial + late_energy),
        )
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
        json.dumps(out, sort_keys=True, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    main()
