"""Test a production angular.hpp against direct finite-mass spin traces and angle draws."""
import argparse
import ctypes
import json
import runpy
import subprocess
import tempfile
from pathlib import Path

import numpy as np

reference_module = runpy.run_path(str(Path(__file__).with_name('reference.py')))
run = reference_module['run']
spin_traces = reference_module['spin_traces']


def test(library, reference, attempts):
    double = ctypes.c_double
    double_array = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
    uint_array = np.ctypeslib.ndpointer(np.uint32, flags="C_CONTIGUOUS")
    library.evaluate.argtypes = [double, double, ctypes.c_int, ctypes.c_uint,
                                 double_array, double_array, double_array,
                                 ctypes.POINTER(double), ctypes.POINTER(double)]
    library.evaluate.restype = None
    library.sample.argtypes = [double, ctypes.c_int, ctypes.c_uint, ctypes.c_uint,
                               uint_array, ctypes.POINTER(double)]
    library.sample.restype = None
    # Include the endpoints and angles close to each forward/backward exchange peak.
    z = np.unique(np.r_[np.linspace(-1, 1, 41), 1-np.geomspace(1.e-12, .01, 11),
                        -1+np.geomspace(1.e-12, .01, 11)])
    error_max = 0.
    max_bin_z = 0.
    max_acceptance_z = 0.
    envelope_max = 0.
    rows = []
    for j, row in enumerate(reference["records"]):
        s = row["s"]
        beta = np.sqrt(1-4/s)
        differential = spin_traces(s, z)
        for kind, label in enumerate(("pole", "unlike", "like")):
            stats = row["values"][label]
            for product_ratio in (1., 1.7, 1.e4):
                product = s/4 * product_ratio
                found, upper = np.zeros(len(z)), np.zeros(len(z))
                cupper = double()
                gupper = double()
                library.evaluate(s, product, kind, len(z), z, found, upper,
                                 ctypes.byref(cupper), ctypes.byref(gupper))
                expected = 2 * beta / product_ratio * differential[kind]
                abs_rel = float(np.max(abs(found/expected-1)))
                error_max = max(abs_rel, error_max)
                envelope_max = max(float(np.max(found/upper)), cupper.value/gupper.value,
                                   envelope_max)
                if abs_rel > 1.e-8 or np.any(found/upper > 1+1e-12) or cupper.value > gupper.value:
                    raise ArithmeticError((s, kind, abs_rel))
                if product_ratio == 1:
                    cm_upper = cupper.value

            bins = np.zeros(4, dtype=np.uint32)
            sampled_ratio = double()
            library.sample(s, kind, attempts, 19277+43*j+kind, bins, ctypes.byref(sampled_ratio))
            envelope_max = max(sampled_ratio.value, envelope_max)
            accept_prob = stats["cm_flux_sigma"]/cm_upper
            # Each bin includes proposal rejection in its predicted probability.
            probabilities = np.asarray(stats["angular_bin_probabilities"]) * accept_prob
            deviations = (bins-attempts*probabilities)/np.sqrt(attempts*probabilities*(1-probabilities))
            if abs(accept_prob-1) < 1e-12:
                if bins.sum() != attempts:
                    raise ArithmeticError("Standalone pole proposal must be accepted")
                acceptance_z = 0.
            else:
                acceptance_z = float((bins.sum()-attempts*accept_prob)/
                                     np.sqrt(attempts*accept_prob*(1-accept_prob)))
            max_bin_z = max(max_bin_z, float(np.max(abs(deviations))))
            max_acceptance_z = max(max_acceptance_z, abs(acceptance_z))
            rows.append(dict(s=s, channel=label, counts=bins.tolist(),
                             expected_acceptance=accept_prob, acceptance_z=acceptance_z,
                             bin_z_scores=deviations.tolist()))
    if max(max_acceptance_z, max_bin_z) > 6 or envelope_max > 1+1e-12:
        raise ArithmeticError("Independent rate or angular check outside preset tolerances")
    return dict(energies=len(reference["records"]), directions=len(z),
                energy_product_ratios=[1., 1.7, 1.e4], attempts_per_energy_and_channel=attempts,
                angular_bin_edges=reference["angle_bin_edges"], max_relative_differential_error=error_max,
                max_tested_kernel_to_bound=envelope_max, max_absolute_bin_z_score=max_bin_z,
                max_absolute_integrated_rate_z_score=max_acceptance_z, trials=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--header-dir", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--attempts", type=int, default=262144)
    options = parser.parse_args()
    reference = run()
    with tempfile.TemporaryDirectory() as tmp:
        library_path = Path(tmp)/"sampler.so"
        subprocess.run(["c++", "-std=c++17", "-O2", "-fPIC", "-shared",
                        "-I", str(options.header_dir), str(Path(__file__).with_name("sampler.cpp")),
                        "-o", str(library_path)], check=True)
        result = test(ctypes.CDLL(str(library_path)), reference, options.attempts)
    options.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
