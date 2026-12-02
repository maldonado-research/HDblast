"""Reconstruct the initial scalar impulse from a measured wall electric field."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_simpson, simpson

END = 0.010
CAP_FIELD = (0.2 + np.log(40.0)) * 0.001 / np.sqrt(8 / 0.12)


def gauge_slope(phi):
    """Derivative of the registered smoothed, capped wall coupling before preparation."""
    width = 0.001
    strength = np.sqrt(8 / 0.12) / width
    log_cap = np.log(40.0)
    s = abs(strength * phi)
    q = np.clip((s - log_cap + 0.2) / 0.4, 0.0, 1.0)
    exponent = np.where(
        s <= log_cap - 0.2, s, log_cap - 0.2 + 0.4 * (q - 2.5 * q**4 + 3 * q**5 - q**6)
    )
    taper = (1 - q) ** 3 * (1 + 3 * q + 6 * q**2)
    return width * np.exp(np.copysign(exponent, phi)) * strength * taper


def reconstruct(data):
    # Interpolate the end of the last partial step without extending the histories.
    t = data["t"]
    if t[0] != 0 or t[-1] < END or np.any(np.diff(t) <= 0):
        raise ValueError("The early impulse window is not covered")
    x = np.r_[t[t < END], END]
    a, phi, pi, electric = (
        np.interp(x, t, data[key]) for key in ("shell_radius", "phi", "pi", "wall_e")
    )
    if np.max(phi) >= 0.004 or a[0] != 2.0 or phi[0] != 0 or pi[0] != 0:
        raise ValueError(
            "The zero-potential initial branch is required throughout the impulse window"
        )
    magnetic = 2 * cumulative_simpson(a * electric, x=x, initial=0.0) / a**2
    w = 0.5 * a**3 * gauge_slope(phi)
    electric_kick = float(simpson(w * electric**2, x=x))
    magnetic_kick = float(-simpson(w * magnetic**2, x=x))
    measured = float(a[-1] ** 3 * pi[-1])
    err = abs(electric_kick + magnetic_kick - measured) / abs(measured)
    if not np.isfinite(err) or err > 1e-5:
        raise ValueError(("Early scalar impulse did not close", err))
    measure = w * electric**2
    centroid = float(simpson(x * measure, x=x) / electric_kick)
    ncap = int(np.searchsorted(phi, CAP_FIELD))
    if (
        ncap >= len(phi)
        or np.any(np.diff(phi[: ncap + 1]) < 0)
        or np.any(phi[ncap:] < CAP_FIELD)
    ):
        raise ValueError("The scalar did not cross the coupling plateau monotonically")
    # Identical initial phi knots have zero measure in the state-coordinate integral.
    new = np.r_[True, np.diff(phi[: ncap + 1]) > 0]
    # Coalesce pre-arrival values below floating-point resolution on this axis.
    # Interpolating subnormal separations across traces can overflow even where F vanishes.
    new[1:] &= phi[1 : ncap + 1] > np.spacing(CAP_FIELD)
    phi_knots = phi[: ncap + 1][new]
    field_knots = (electric[: ncap + 1] ** 2 - magnetic[: ncap + 1] ** 2)[new]
    a6 = a[: ncap + 1][new] ** 6
    z = np.r_[phi_knots[phi_knots < CAP_FIELD], CAP_FIELD]
    intensity = np.interp(z, phi_knots, field_knots)
    size = np.interp(z, phi_knots, a6)
    weighted = float(np.trapezoid(gauge_slope(z) * size * intensity, z))
    phase_error = abs(weighted - measured**2) / measured**2
    if not np.isfinite(phase_error) or phase_error > 4e-5:
        raise ValueError(("State-coordinate impulse failed", phase_error))
    return dict(
        t=x,
        weight=w,
        drive=electric**2 - magnetic**2,
        phi_knots=z,
        geometric_factor=size,
        state_intensity=intensity,
        stats=dict(
            end_phi=float(phi[-1]),
            electric_impulse=electric_kick,
            magnetic_impulse=magnetic_kick,
            actual_momentum=measured,
            relative_momentum_residual=err,
            electric_force_centroid=centroid,
            plateau_entry_shell_time=float(
                np.interp(CAP_FIELD, phi[: ncap + 1], x[: ncap + 1])
            ),
            state_coordinate_impulse_squared=weighted,
            relative_squared_impulse_residual=phase_error,
        ),
    )


def compare(target, base):
    # Both integrals use one shared clock. Linear reconstruction to the common
    # comparison grid is also applied to the reconstructed momentum identity.
    t = np.union1d(target["t"], base["t"])
    w1, f1 = (np.interp(t, target["t"], target[key]) for key in ["weight", "drive"])
    w0, f0 = (np.interp(t, base["t"], base[key]) for key in ["weight", "drive"])
    wmid = 0.5 * (w1 + w0)
    fmid = 0.5 * (f1 + f0)
    # Trapezoids on the merged time grid remain stable for nearly coincident knots.
    intensity = float(np.trapezoid(wmid * (f1 - f0), t))
    sensitivity = float(np.trapezoid(fmid * (w1 - w0), t))
    p0 = base["stats"]["actual_momentum"]
    net = target["stats"]["actual_momentum"] - p0
    if abs(net - intensity - sensitivity) > 5e-6 * p0:
        raise ValueError("Wave-intensity and scalar-response decomposition failed")
    # Reparameterize this same launch by progress through the active coupling.
    phi = np.union1d(target["phi_knots"], base["phi_knots"])
    changed_geometry, changed_field = (
        np.interp(phi, target["phi_knots"], target[key])
        for key in ("geometric_factor", "state_intensity")
    )
    reference_geometry, reference_field = (
        np.interp(phi, base["phi_knots"], base[key])
        for key in ("geometric_factor", "state_intensity")
    )
    slope = gauge_slope(phi)
    radius_term = np.trapezoid(
        slope
        * 0.5
        * (changed_field + reference_field)
        * (changed_geometry - reference_geometry),
        phi,
    )
    field_term = np.trapezoid(
        slope
        * 0.5
        * (changed_geometry + reference_geometry)
        * (changed_field - reference_field),
        phi,
    )
    p1 = target["stats"]["actual_momentum"]
    norm = p0 * (p1 + p0)
    residual = abs((p1 - p0) / p0 - (radius_term + field_term) / norm)
    if not np.isfinite(residual) or residual > 7e-6:
        raise ValueError(("State-coordinate change did not close", residual))
    return dict(
        momentum_fractional_difference=net / p0,
        at_fixed_scalar_field_contribution_over_baseline=float(field_term / norm),
        at_fixed_scalar_radius_contribution_over_baseline=float(radius_term / norm),
        state_coordinate_difference_error_over_baseline=float(residual),
        net_field_intensity_contribution_over_baseline=intensity / p0,
        scalar_response_weight_contribution_over_baseline=sensitivity / p0,
        decomposition_error_over_baseline=abs(net - intensity - sensitivity) / p0,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scan", type=Path, required=True)
    parser.add_argument("--traces", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    scan = json.loads(args.scan.read_text())
    rows = scan["rows"] if isinstance(scan, dict) else scan
    res = {}
    base = {}
    for row in rows:
        with np.load(args.traces / (row["label"] + ".npz"), allow_pickle=False) as data:
            res[row["label"]] = reconstruct(data)
        if row["width_factor"] == 1.0 and row["onset"] == 0.0:
            base[row["budget_amplitude"], row["mesh"]] = res[row["label"]]
    output = {}
    for row in rows:
        state = res[row["label"]]
        root = base[row["budget_amplitude"], row["mesh"]]
        output[row["label"]] = {**state["stats"], **compare(state, root)}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
        json.dumps(
            dict(common_shell_time=END, rows=output),
            indent=2,
            sort_keys=True,
            allow_nan=False,
        )
        + "\n"
    )


if __name__ == "__main__":
    main()
