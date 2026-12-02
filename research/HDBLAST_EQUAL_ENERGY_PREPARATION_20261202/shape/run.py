"""Match source-frame energy and signed field integral for a reversed outer pulse."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import math
from pathlib import Path
import runpy
import shlex
import subprocess
import tempfile

import numpy as np
from scipy.optimize import brentq
from scipy.integrate import simpson

PARENT = "HDBLAST_AXIAL_ENERGY_ORIGIN_20261202"
POLAR = "HDBLAST_POLARIZATION_20261121"


def unique_replace(code, old, new):
    if code.count(old) != 1:
        raise ValueError(f"Unexpected parent source at {old[:50]}")
    return code.replace(old, new)


def build(research, work):
    driver = runpy.run_path(str(research / PARENT / "launch/scan.py"))
    cfg, command, run = driver["assemble"](research / POLAR, work)
    path = work / "scan.cpp"
    source = path.read_text()
    source = unique_replace(
        source, "double incoming(double tau,", "double native_incoming(double tau,"
    )
    source = unique_replace(
        source,
        "struct Oscillator {",
        """
double incoming(double tau, double dose, double norm, double stop) {
    static const std::string mode = std::getenv("HDBLAST_SHAPE");
    if (mode=="forward") return native_incoming(tau,dose,norm,stop);
    if (mode=="negative") return -native_incoming(tau,dose,norm,stop);
    if (mode!="reverse") throw std::runtime_error("Unknown pulse shape");
    static const double warp = std::stod(std::getenv("HDBLAST_WARP"));
    if (std::abs(warp)>=1.) throw std::runtime_error("Nonmonotone source time warp");
    static const double delay = std::stod(std::getenv("HDBLAST_DELAY"));
    tau -= delay;
    double duration=width*stop;
    if (tau<=0. || tau>=duration) return 0.;
    double x=tau/duration;
    double argument=(1.-x)*(1.-warp*x)*duration;
    double jacobian=1.+warp*(1.-2.*x);
    return jacobian*native_incoming(argument,dose,norm,stop);
}
struct Oscillator {""",
    )
    source = "#include <fstream>\n" + source
    source = unique_replace(
        source,
        "    int steps = 0;",
        """
    std::ofstream emission_trace;
    if (const auto file=std::getenv("HDBLAST_SHAPE_TRACE"))
        emission_trace.open(file,std::ios::binary);
    int steps = 0;""",
    )
    source = unique_replace(
        source,
        "        s.rhs(y, dy, check ? &z : nullptr);",
        """
        s.rhs(y, dy, check ? &z : nullptr);
        if (emission_trace.is_open() && t<.008) {
            if (!check) throw std::runtime_error("Missing emitter geometry");
            double row[]={t,y[SU],z.r,incoming(y[SU],dose,norm,stop),y[EMITTED]};
            emission_trace.write(reinterpret_cast<const char*>(row),sizeof(row));
        }""",
    )
    path.write_text(source)
    prior = research / POLAR / "parent/parent/parent/prior"
    subprocess.run(
        [
            "g++",
            "-std=c++17",
            "-O3",
            "-I",
            str(prior / "boost"),
            str(path),
            "-o",
            str(work / "scan"),
        ],
        check=True,
    )
    return driver, cfg, command, run


def launcher(command, work, shape, warp=0.0, trace=None, delay=0.0):
    script = work / ("invoke_" + shape)
    prefix = f"HDBLAST_SHAPE={shlex.quote(shape)} HDBLAST_WARP={warp:.17g} HDBLAST_DELAY={delay:.17g}"
    if trace is not None:
        prefix += " HDBLAST_SHAPE_TRACE=" + shlex.quote(str(trace))
    script.write_text(
        "#!/bin/sh\nexec env " + prefix + " " + shlex.quote(str(command)) + ' "$@"\n'
    )
    script.chmod(0o755)
    return script


def measure(trace_path, end, duration, delay=0.0):
    t, sigma, r, inc, em = np.fromfile(trace_path).reshape(-1, 5).T
    if not np.all(np.diff(t) > 0) or not np.all(np.diff(sigma) > 0):
        raise ValueError("Invalid source trajectory")
    if (
        np.any(inc[(sigma <= delay) | (sigma >= delay + duration)] != 0)
        or sigma[-1] <= delay + duration
    ):
        raise ValueError("Unsupported emission time")
    flux = 2 * r**3 * inc**2
    proper = simpson(flux, x=sigma)
    signed = simpson(inc, x=sigma)
    if abs(proper - end) > max(1e-13, 3e-9 * end) or not abs(em[-1] - end) < 1e-13:
        raise ValueError(("Source energy quadrature differs from solver", proper, end))
    return dict(
        area=float(signed),
        unweighted_squared_area=float(simpson(inc**2, x=sigma)),
        source_energy_check=float(proper),
        energy_centroid=float(simpson(sigma * flux, x=sigma) / proper),
        minimum=float(inc.min()),
        maximum=float(inc.max()),
        samples=len(t),
    )


def check_spectra(source, duration, bound):
    # Cross-check the complex time-reversal identity against actual telemetry.
    # Frequencies in cycles per pulse range from zero to 30 in steps of 1/4.
    phase = 2 * np.pi * np.arange(121) / 4

    def transform(trace):
        sigma, incident = trace
        return np.asarray(
            [
                simpson(incident * np.exp((-1j * p / duration) * sigma), x=sigma)
                for p in phase
            ]
        )

    forward, reverse, matched = (
        transform(source[key]) for key in ("forward", "reversed", "reversed_matched")
    )
    dc = forward[0].real
    exact_residual = float(
        np.max(np.abs(reverse - np.exp(-1j * phase) * forward.conj())) / dc
    )
    matched_residual = float(np.max(np.abs(np.abs(matched) - np.abs(forward))) / dc)
    if exact_residual > 3e-9 or matched_residual > bound + 3e-9:
        raise ValueError("Sampled source spectra failed the analytic reversal bounds")
    return dict(
        frequencies=len(phase),
        max_cycles_per_pulse=30,
        pure_reversal_complex_identity_residual_over_dc=exact_residual,
        matched_magnitude_difference_over_dc=matched_residual,
    )


def spectral_bound(warp, stop):
    # Dimensionless profile sqrt(L)*(1-L), L = logistic(4*(s-3)).
    # Both edge tapers are exactly one on [0.35,stop-0.125]. The integral
    # there is (sqrt(L_right)-sqrt(L_left))/2, a strict area lower bound.
    def root_logistic(s):
        return 1 / math.sqrt(1 + math.exp(-4 * (s - 3)))

    interior = root_logistic(stop - 0.125) - root_logistic(0.35)
    peak = 2 / (3 * math.sqrt(3))
    absolute_warp = abs(warp)
    return absolute_warp / (1 - absolute_warp) + absolute_warp * stop * peak / interior


def fit_centroid(short_run, target, center, duration, scratch):
    # Two well-scaled observables: E/E_ref and center/T. Use fixed small
    # finite differences to avoid estimating derivatives from roundoff.
    def residual(parameters):
        curvature, relative_delay = parameters
        delay = relative_delay * duration
        if not (abs(curvature) < 1 and relative_delay >= 0):
            raise ValueError("Calibration left the positive, causal pulse family")
        early = short_run("reverse", curvature, scratch, delay)
        energy = early["tube_incident_proper_energy"]
        meter = measure(scratch, energy, duration, delay)
        return np.array(
            [energy / target - 1.0, (meter["energy_centroid"] - center) / duration]
        )

    parameters = np.array([0.0, (2 * center - duration) / duration])
    step = 1e-4
    for _ in range(6):
        residuals = residual(parameters)
        if np.linalg.norm(residuals, np.inf) < 3e-13:
            return float(parameters[0]), float(parameters[1] * duration)
        jacobian = np.column_stack(
            [
                (residual(parameters + d) - residuals) / step
                for d in (np.array([step, 0.0]), np.array([0.0, step]))
            ]
        )
        parameters -= np.linalg.solve(jacobian, residuals)
    raise ValueError("Unconverged measured-energy/centroid calibration")


def suite(mesh, amplitude, work, traces, setup):
    driver, cfg, command, run = setup
    factor, cells = driver["METHODS"][mesh]
    settings = dict(
        cfg,
        dose=cfg["dose"] * amplitude**2,
        end=0.009,
        sample=0,
        cfl=cfg["cfl"] * factor,
        early_cells=cfg["early_cells"] * cells,
        late_cells=cfg["late_cells"] * cells,
    )
    work.mkdir()

    def short_run(shape, warp=0.0, trace=None, delay=0.0):
        result = run(launcher(command, work, shape, warp, trace, delay), settings)
        if result["tube_proper_time"] < 0.005 or abs(result["end_tau"] - 0.009) > 1e-12:
            raise ValueError("Emitter integration did not finish")
        return result

    def emission(shape, warp=0.0):
        return short_run(shape, warp)["tube_incident_proper_energy"]

    duration = 0.001 * (3 + np.log(39) / 4 + 0.0625)
    scratch = work / "calibration.bin"
    target = short_run("forward", 0.0, scratch)["tube_incident_proper_energy"]
    center = measure(scratch, target, duration)["energy_centroid"]
    delayed_warp, delay = fit_centroid(short_run, target, center, duration, scratch)

    def difference(warp):
        return emission("reverse", warp) / target - 1.0

    warp = brentq(difference, -0.05, 0.05, xtol=1e-13)
    results = {}
    source = {}
    for name, shape, parameter, onset in [
        ("centroid_matched", "reverse", delayed_warp, delay),
        ("forward", "forward", 0.0, 0.0),
        ("reversed", "reverse", 0.0, 0.0),
        ("reversed_matched", "reverse", warp, 0.0),
        ("negative", "negative", 0.0, 0.0),
    ]:
        trace = work / (name + ".bin")
        early = short_run(shape, parameter, trace, onset)
        energy = early["tube_incident_proper_energy"]
        meter = measure(trace, energy, duration, onset)
        t, sigma, r, inc, em = np.fromfile(trace).reshape(-1, 5).T
        source[name] = (sigma, inc)
        if traces is not None:
            np.savez_compressed(
                traces / f"{amplitude:g}-{mesh}-{name}.npz",
                t=t,
                sigma=sigma,
                r=r,
                I=inc,
                emitted=em,
            )
        row = driver["solve"](
            (cfg, launcher(command, work, shape, parameter, delay=onset), run),
            amplitude,
            mesh,
        )
        birth = row.get("birth")
        if birth and abs(birth["left"]["emitted"] - energy) > 3e-13 * max(1.0, energy):
            raise ValueError("Birth and calibrated emission histories disagree")
        early_observables = [
            "end_tau",
            "end_radius",
            "end_scalar",
            "end_scalar_velocity",
            "end_sheet_energy_density",
            "wall_incident_proper_energy",
            "wall_outgoing_proper_energy",
            "comoving_wave_to_sheet",
            "comoving_scalar_to_sheet",
        ]
        results[name] = dict(
            onset=float(onset),
            warp=float(parameter),
            emitted=energy,
            early={k: early[k] for k in early_observables},
            fractional_emission_error=energy / target - 1,
            emitter=meter,
            evolution=row,
        )
        print(
            amplitude,
            mesh,
            name,
            row["status"],
            row.get("end_time"),
            onset,
            parameter,
            flush=True,
        )
    if (
        abs(results["centroid_matched"]["emitter"]["energy_centroid"] - center)
        > 3e-12 * duration
    ):
        raise ValueError("Energy-weighted time of emission mismatch")
    reference = results["forward"]["emitter"]["area"]
    if any(
        results[n]["emitter"]["minimum"] < 0
        for n in ("forward", "reversed", "reversed_matched", "centroid_matched")
    ):
        raise ValueError("Negative lobe in a positive profile")
    if abs(results["negative"]["emitter"]["area"] / reference + 1) > 1.0e-12:
        raise ValueError("Polarity control lost area")
    if results["negative"]["emitter"]["maximum"] > 0:
        raise ValueError("Positive lobe in the negative control")
    original = results["forward"]["evolution"]
    flipped = results["negative"]["evolution"]
    if original["status"] != flipped["status"]:
        raise ValueError("The polarity control changed the stopping rule")
    if original.get("birth"):
        for side in ("left", "right"):
            for key in ("t", "a", "H", "K", "phi", "field", "electric", "magnetic"):
                sign = -1 if key in ("electric", "magnetic") else 1
                np.testing.assert_allclose(
                    flipped["birth"][side][key],
                    sign * original["birth"][side][key],
                    rtol=2e-11,
                    atol=1e-14,
                )
    for row in results.values():
        diagnostics = row["evolution"].get("diagnostics")
        if diagnostics is not None and (
            diagnostics["friedmann_error"] >= 1e-7
            or diagnostics["min_lapse"] <= 0
            or diagnostics["min_areal_radius"] <= 0
        ):
            raise ValueError("Parent geometry checks failed")
    for key in ("reversed_matched", "centroid_matched"):
        if abs(results[key]["emitter"]["area"] / reference - 1) > 3e-9:
            raise ValueError("Matched reversed signal lost signed area")
        if abs(results[key]["fractional_emission_error"]) > 1e-11:
            raise ValueError("Source failed energy calibration")
    bound = spectral_bound(warp, duration / 0.001)
    return dict(
        mesh=mesh,
        amplitude=amplitude,
        support_duration=float(duration),
        runs=results,
        max_fourier_magnitude_error_over_dc_upper=bound,
        sampled_spectrum=check_spectra(source, duration, bound),
        centroid_matched_fourier_magnitude_error_over_dc_upper=spectral_bound(
            delayed_warp, duration / 0.001
        ),
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--research", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--jobs", type=int, default=2)
    p.add_argument("--traces", type=Path)
    p.add_argument(
        "--meshes",
        nargs="+",
        default=["nominal", "double_mesh", "quad_mesh"],
        choices=["nominal", "double_mesh", "quad_mesh", "half_step"],
    )
    p.add_argument("--amplitudes", nargs="+", type=float, default=[1.0])
    args = p.parse_args()
    if args.jobs < 1 or any(a <= 0 or not np.isfinite(a) for a in args.amplitudes):
        p.error("Jobs and finite launch amplitudes must be positive.")
    if args.traces is not None:
        args.traces.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="hdblast-pulse-order-") as temp:
        work = Path(temp)
        setup = build(args.research.resolve(), work)

        def one(case):
            mesh, amplitude = case
            return suite(
                mesh, amplitude, work / (mesh + str(amplitude)), args.traces, setup
            )

        with ThreadPoolExecutor(args.jobs) as pool:
            rows = list(
                pool.map(one, [(m, a) for a in args.amplitudes for m in args.meshes])
            )
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
        json.dumps(dict(cases=rows), sort_keys=True, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    main()
