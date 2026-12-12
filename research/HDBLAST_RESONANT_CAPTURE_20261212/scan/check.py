"""Stress tests of a fixed scalar response under changed source and receiver parameters."""
import argparse
from dataclasses import asdict
import json
from math import atan2
from pathlib import Path
import runpy

import numpy as np


def calculate(research):
    live = runpy.run_path(str(Path(__file__).resolve().parents[1]/'live/check.py'))
    f = live['prior'](research)
    p = f['Parameters']()
    center = f["prepare"](research, 'center')
    offset = f["prepare"](research, 'half_positive')

    def check(launch, port):
        first, row = [live["solve"](launch, p, port, fine=fine) for fine in (False, True)]
        error = live["refinement"](first, row)
        pulse = row["pulse"]
        event = row.get("bounce", row.get("reversal"))
        if pulse["min_velocity"] < -1e-10:
            raise ArithmeticError("Check initial drive sign")
        result = dict(status=row["status"], received=row["tail"]["received"],
                      mismatch=pulse["mismatch_fraction"], friction=pulse["damping_fraction"],
                      min_gap=pulse["min_gap"], final_bulk_mass=pulse["mu"],
                      tail_a=row["tail"]["a"], tail_H=row["tail"]["H"],
                      tail_velocity=row["tail"]["velocity"], tail_r=row["tail"]["r"],
                      tail_phi=row["tail"]["phi"], event_phi=event["phi"], event_a=event["a"],
                      event_time=event["elapsed"], refinement=error)
        if "crest" in row:
            result.update(crest_time=row["crest"]["elapsed"], finish_H=row["finish"]["H"])
        return result

    src = center[0]
    start = atan2(src.y0[1], src.y0[0])
    delta = atan2(offset[0].y0[1], offset[0].y0[0])-start
    omega = float(src.matrix[0, 2])
    mixtures = []
    for quarter in range(-6, 11):
        factor = quarter/4
        angle = start+factor*delta
        donor = type(src)(src.energy, angle, omega, src.g, src.fraction)
        if not np.array_equal(donor.matrix, src.matrix):
            raise ArithmeticError("Donor dynamics changed")
        launch = (donor, *center[1:])
        record = check(launch, live['Port']())
        mixtures.append(dict(factor=factor, angle=angle, design=factor in (0., 1.), **record))
    controls = {}
    for name, launch in (('center', center), ('half_positive', offset)):
        rows = []
        for parameter, values in (("gain", [85.,90.,100.,105.]), ("scale", [60.,80.]),
                                  ("core", [1.,3.,5.]), ("orthogonal", [.005,.009,.0095,.01,.012])):
            for value in values:
                port = live['Port'](**{parameter:value})
                rows.append(dict(changed=parameter, port=asdict(port), **check(launch, port)))
        controls[name] = rows
    return dict(mixtures=mixtures, controls=controls)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--research", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(calculate(args.research), indent=2, sort_keys=True, allow_nan=False)+"\n")
