"""Check the sign and amplitude of returning waves against an analytic response."""
import argparse
import json
import math
from pathlib import Path
import runpy
import tempfile

import numpy as np


def half_line_return(time, radius, end, terms):
    # Inverse Laplace transform of (1-sqrt(1+4/(r*s)^2))/(2*end*s^2).
    coeff = 1.0
    result = np.zeros_like(time)
    for k in range(1, terms + 1):
        coeff *= (1.5 - k) / k
        result -= .5 * coeff * (2 * time / radius)**(2*k) * (time/end) / math.factorial(2*k+1)
    return result


def check():
    inherited = Path(__file__).resolve().parents[2] / "HDBLAST_AXIAL_CURRENT_20261121/return/response.py"
    api = runpy.run_path(str(inherited))
    radius, depth, end = .4, .2, .3
    time = np.linspace(0, end, 1025)
    electric = time/end
    drive = np.column_stack((electric, -2*electric, np.zeros_like(electric)))
    exact = half_line_return(time, radius, end, 13)
    if end >= 2*depth or not np.allclose(exact, half_line_return(time, radius, end, 17), rtol=0., atol=1.e-16):
        raise ValueError("Analytic comparison requires an unreflected, resolved reference")
    output = []
    with tempfile.TemporaryDirectory() as folder:
        work = Path(folder)
        geometry = np.zeros((2, 4, 4, 5))
        geometry[..., 0], geometry[..., 3] = radius, 1.
        np.savez(work/'metric.npz', geo=geometry, t=np.array([0., end]), depth=depth)
        grid = api['prepare'](work/'metric.npz', work)
        for refine in (1, 2, 4, 8):
            inward, _ = api['calculate'](grid, work, time, drive, refine=refine)
            if np.any(inward[:, 2]) or not np.allclose(inward[:, 1], -2*inward[:, 0], rtol=2e-14, atol=1e-15):
                raise ValueError("Independent polarizations failed superposition")
            error = np.max(np.abs(inward[:, 0] - exact)) / abs(exact[-1])
            output.append(dict(cells=4*refine, endpoint=float(inward[-1, 0]), relative_peak_error=float(error)))
    for coarse, fine in zip(output, output[1:]):
        if not fine['relative_peak_error'] < coarse['relative_peak_error']/5.:
            raise ValueError("Return no longer converges to the analytic half-line result under refinement")
    if output[-1]['relative_peak_error'] > 1.e-7:
        raise ValueError("Resolved drive disagrees with the exact short-time return")
    return dict(radius=radius, depth=depth, end_time=end, first_possible_outer_echo=2*depth,
                exact_endpoint=float(exact[-1]), meshes=output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(check(), indent=2, allow_nan=False)+'\n')
