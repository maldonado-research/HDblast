"""First-pass scalar forecast from the prior study's published stopping states."""
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.special import expit


HERE = Path(__file__).resolve().parent
PRIOR = HERE.parents[1] / "HDBLAST_POLARIZATION_EMITTER_20261203/live/results.json"
CASES = ("double_mesh_two_mode", "quad_mesh_two_mode", "quad_half_two_mode", "oct_mesh_two_mode")
START = .36
WIDTH = .01
K_GAIN = 3400.
V_DROP = .05
B_PROXY = .032


def switch(phi):
    u = np.asarray((phi - START) / WIDTH, dtype=float)
    interior = (u > 0) & (u < 1)
    out = np.zeros(u.shape)
    out[u >= 1] = 1
    v = u[interior]
    out[interior] = expit(1 / (1 - v) - 1 / v)
    return out


def frozen_turn(pi, b, x):
    barrier = .5 * K_GAIN * (b*b - x*x) - V_DROP
    kinetic = pi*pi / 2
    if barrier <= kinetic:
        raise ValueError("Frozen model passes entire preparation switch")
    return float(brentq(lambda phi: barrier*switch(phi) - kinetic, START, START + WIDTH))


def forecasts(path):
    rows = {r["label"]: r for r in json.loads(Path(path).read_bytes())["rows"]}
    out = {}
    for case in CASES:
        r = rows[case]
        phi, a, pi = r["end_phi"], r["end_radius"], r["diagnostics"]["end_pi"]
        if r["status"] != "parent_contraction_stop" or not (0 < phi < START and pi > 0):
            raise ValueError("Unexpected archived prediction initial state")
        out[case] = {
            "parent_stop_time": r["end_time"], "parent_stop_phi": phi, "parent_stop_pi": pi,
            "flat_segment_comoving_momentum": a**3*pi,
            "latest_first_entry_if_still_contracting": r["end_time"] + (START - phi)/pi,
            "central_frozen_field_turn": frozen_turn(pi, B_PROXY, 0.),
            "frozen_sensitivity_turns": [frozen_turn(pi, .04, 0.), frozen_turn(pi, .025, .01)],
        }
    return out


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--previous", type=Path, default=PRIOR)
    args = parser.parse_args()
    print(json.dumps(forecasts(args.previous), indent=2, allow_nan=False))
