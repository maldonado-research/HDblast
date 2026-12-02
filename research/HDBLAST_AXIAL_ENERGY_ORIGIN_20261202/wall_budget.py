"""Audit the local wall energy in its changing proper volume up to the first charged births."""
import argparse
import json
from pathlib import Path

import numpy as np


def evaluate(h):
    time, radius = h["t"], h["a"]
    volume = radius**3
    if (time[0] != 0 or np.any(np.diff(time) <= 0) or np.any(radius <= 0)
            or np.any(h["rad_density"] != 0) or np.any(h["gas_density"] != 0)):
        raise ValueError("The prebirth proper-volume ledger requires the empty charged and radiation sectors")
    scalar = h["scalar_energy3"]
    field_density = h["K"] * (h["X"]**2 + h["B"]**2) / 2
    axial = volume * field_density
    parent = volume * h["parent_density"]
    full = h["total_shell3"]
    if max(abs(x[0]) for x in (scalar, axial, parent, full)) > 1e-12:
        raise ValueError("Expected zero initial matter-sector energy")

    incoming, outgoing = h["shell_in3"], h["shell_out3"]
    pressure_work = -h["shell_pressure3"]
    scalar_to_axial = -h["scalar_em3"]
    scalar_to_parent = h["parent_mass3"] + h["parent_drive3"]
    scalar_volume_work = -h["scalar_pressure3"]
    parent_volume_work = -h["parent_pressure3"]
    dv = np.diff(volume)
    # The scalar has rho=pi^2/2+V(phi), p=pi^2/2-V(phi).
    scalar_pressure = h["pi"]**2 - scalar / volume
    mean_pressure = (scalar_pressure[1:] + scalar_pressure[:-1]) / 2
    scalar_work_steps = -mean_pressure * dv
    scalar_work_quadrature = np.r_[0., np.cumsum(scalar_work_steps)]
    axial_work_steps = -(field_density[1:] + field_density[:-1]) * dv / 6
    axial_work_quadrature = np.r_[0., np.cumsum(axial_work_steps)]

    def peak(delta):
        return float(np.max(np.abs(delta)))

    checks = {
        "matter_components": peak(full - (scalar + axial + parent)),
        "total_energy": peak(full - pressure_work - incoming + outgoing),
        "driver_scalar": peak(scalar - scalar_volume_work + scalar_to_axial + scalar_to_parent),
        "parent_oscillator": peak(parent - parent_volume_work - scalar_to_parent),
        "scalar_pressure_native_vs_quadrature": peak(scalar_volume_work - scalar_work_quadrature),
        "axial_energy_with_independent_pressure": peak(axial - scalar_to_axial - incoming + outgoing - axial_work_quadrature),
        "total_pressure_vs_components": peak(pressure_work - scalar_work_quadrature - parent_volume_work - axial_work_quadrature),
    }
    if max(checks.values()) > 5e-6:
        raise ValueError(f"Proper-volume energy accounting differs: {checks}")

    def sample(i):
        return {key: float(arr[i]) for key, arr in {
            "time": time, "radius": radius, "phi": h["phi"], "scalar": scalar, "axial": axial,
            "neutral_parent": parent, "total": full, "wall_inward": incoming,
            "wall_outward": outgoing, "net_pressure_work_on_matter": pressure_work,
            "pressure_work_on_scalar": scalar_volume_work, "scalar_to_axial": scalar_to_axial,
            "scalar_to_parent": scalar_to_parent, "pressure_work_on_parent": parent_volume_work,
            "pressure_work_on_axial_quadrature": axial_work_quadrature}.items()}

    # The parent scalar potential has reached its initial plateau at phi=.012.
    # The final release starts at phi=.5265 on this specific benchmark.
    def first_crossing(value):
        crossings = np.flatnonzero(h["phi"] >= value)
        if not crossings.size:
            raise ValueError(f"Scalar did not cross {value}")
        return int(crossings[0])

    milestones = {"initial": 0, "first_potential_plateau": first_crossing(.012),
                  "minimum_radius": int(np.argmin(radius)), "start_of_release": first_crossing(.5265),
                  "maximum_scalar_energy": int(np.argmax(scalar)), "last_zero_daughter_state": -1}
    quadrants = {}
    for label, pressure_mask in (("negative_pressure", mean_pressure < 0),
                                 ("nonnegative_pressure", mean_pressure >= 0)):
        for motion, mask in (("expansion", dv > 0), ("contraction", dv < 0)):
            quadrants[f"{label}_{motion}"] = float(np.sum(scalar_work_steps[pressure_mask & mask]))
    return dict(samples={name: sample(i) for name, i in milestones.items()},
                scalar_pressure_work_by_sign=quadrants, max_absolute_ledger_residuals=checks)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("history", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    with np.load(args.history) as source:
        result = evaluate(dict(source))
    args.output.write_text(json.dumps(result, allow_nan=False, indent=2) + "\n")
