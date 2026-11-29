"""Compare first reactions of the evolving pair scheduler with its exact Poisson law."""
import argparse
import json
import runpy
import subprocess
import tempfile
from pathlib import Path

import numpy as np

reference_module = runpy.run_path(str(Path(__file__).with_name('reference.py')))
MASS = reference_module['MASS']
measurement = reference_module['measurement']


def benchmark(exe, tmp, n):
    rows = []
    # Two tracks of each sign; directions are either separated by charge or mixed.
    cases = [("separated", 1., 1., 0.), ("pole", 1., 1., 0.),
             ("positive", 1.5, 1., 0.), ("negative", 1.5, 1., 0.),
             ("mixed", 1.5, 1., 0.), ("mixed", 1.5, 1.5, .35),
             ("comoving", 1., 1., 0.),
             ("separated_cut_inside", .9825, 1., 0.),
             ("separated_cut_outside", .989, 1., 0.),
             ("mixed_cut_inside", .9825, 1., 0.)]
    for i,(mode, ratio, a, birth) in enumerate(cases):
        s = (ratio*MASS)**2
        sigmas = measurement(s, 24)
        unlike = sigmas["unlike"]["cm_flux_sigma"]
        like = sigmas["like"]["cm_flux_sigma"]
        pole = sigmas["pole"]["cm_flux_sigma"]
        if mode == "pole":
            rates = np.array([2*pole, 0., 0.])
        elif mode.startswith("separated"):
            rates = np.array([2*unlike, 0., 0.])
        elif mode == "positive":
            rates = np.array([0., .5*like, 0.])
        elif mode == "negative":
            rates = np.array([0., 0., .5*like])
        elif mode == "comoving":
            rates = np.zeros(3)
        else:
            rates = np.array([unlike, .5*like, .5*like])
        if mode.endswith("cut_inside"):
            rates[0] = 0.  # Suppress only the eligible opposite-charge process.
        # This is the same physical density in both mixed cases. The second
        # changes only radius and creation time.
        density = .8/(rates.sum() if rates.sum() else 2*unlike)
        intensity = rates*density/a**3
        tape, summary = tmp/"events.dat", tmp/"summary.txt"
        subprocess.run([str(exe), mode, str(s), str(density), str(a), str(birth),
                        str(n), str(tape), str(summary), str(726913+i)], check=True)
        events = np.fromfile(tape, dtype=np.float64).reshape((-1,7))
        boxes = events[:,0].astype(int)
        first = events[np.unique(boxes,return_index=True)[1]]
        if np.any(first[:,0]%1 < birth-1e-12):
            raise ValueError("Collision before creation")
        actual = np.bincount(first[:,1].astype(int), minlength=3)
        actual = np.r_[actual, n-actual.sum()]
        total = intensity.sum()
        none = np.exp(-(1-birth)*total)
        expected = np.r_[intensity/total*(1-none) if total else intensity, none]
        error = actual-n*expected
        if np.any(error[(expected==0)|(expected==1)]):
            raise ValueError("An impossible event was recorded")
        std = np.sqrt(n*expected*(1-expected))
        z = np.divide(error, std, out=np.zeros_like(std), where=std>0)
        half = ((birth+1)/2-birth)*total
        midpoint_probability = -np.expm1(-half)
        before_midpoint = int(np.count_nonzero(first[:,0]%1 < (birth+1)/2))
        timing_z = ((before_midpoint-n*midpoint_probability)/
                    np.sqrt(n*midpoint_probability*(1-midpoint_probability))
                    if 0 < midpoint_probability < 1 else 0.)
        diag = np.loadtxt(summary)
        if max(abs(z)) > 6 or abs(timing_z)>6 or max(diag[7:9])>1.e-9:
            raise ArithmeticError((mode, z.tolist(), timing_z, diag.tolist()))
        rows.append(dict(mode=mode, sqrt_s_over_M=ratio, scale_factor=a, birth_offset=birth,
                         expected_first_channel_or_no_event_probabilities=expected.tolist(),
                         observed_counts=actual.tolist(), first_channel_z_scores=z.tolist(),
                         midpoint_timing_z_score=timing_z, max_pair_energy_error=diag[7],
                         max_pair_momentum_error=diag[8]))
    return dict(trials_per_case=n, first_channels=["unlike", "positive-positive",
                "negative-negative", "no collision"], cases=rows)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--header-dir", type=Path, required=True)
    cli.add_argument("--output", type=Path, required=True)
    cli.add_argument("--trials", type=int, default=16384)
    args = cli.parse_args()
    with tempfile.TemporaryDirectory() as d:
        tmp = Path(d)
        exe = tmp/"clock"
        subprocess.run(["c++", "-O2", "-std=c++17", "-I", str(args.header_dir),
                        str(Path(__file__).with_suffix(".cpp")), "-o", str(exe)], check=True)
        results = benchmark(exe, tmp, args.trials)
    args.output.write_text(json.dumps(results, indent=2, allow_nan=False) + "\n")
