"""Trace the direct radial characteristic independently of the Maxwell solver."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_trapezoid


LOB = (1 + np.array([-1., -1 / np.sqrt(5.), 1 / np.sqrt(5.), 1.])) / 2
CENTER = 6.2546
DURATION = .006


def compact(tube_time):
    """Second transverse profile, with its fixed multiplier factored out."""
    u = (tube_time - CENTER) / DURATION + .5
    return np.where((u > 0) & (u < 1), np.sqrt(8 / (3 * DURATION)) * np.sin(np.pi * u)**2, 0.)


class Collar:
    def __init__(self, time, data, depth):
        self.time = np.asarray(time)
        self.data = np.asarray(data)
        self.depth = float(depth)
        self.cells = self.data.shape[1]
        if self.data.shape != (len(self.time), self.cells, 4, 5) or np.any(np.diff(self.time) <= 0):
            raise ValueError("Expected increasing times and four radial nodes per cell")
        if np.any(self.data[..., 0] <= 0) or np.any(self.data[..., 3] <= 0):
            raise ValueError("Nonpositive radius or lapse")

    def sample(self, time, x):
        if np.min(time) < self.time[0] or np.max(time) > self.time[-1]:
            raise ValueError("Ray left recorded time interval")
        scaled = np.clip(x / self.depth * self.cells, 0., self.cells)
        cell = min(int(scaled), self.cells - 1)
        node = scaled - cell
        weights = np.array([np.prod([(node - y) / (xi - y) for j, y in enumerate(LOB) if i != j])
                            for i, xi in enumerate(LOB)])
        # Absolute times can be irregular. Spatial interpolation stays inside an element.
        index = np.clip(np.searchsorted(self.time, time, side="right") - 1, 0, len(self.time) - 2)
        fraction = (time - self.time[index]) / (self.time[index + 1] - self.time[index])
        left = np.einsum("i,nij->nj", weights, self.data[index, cell])
        right = np.einsum("i,nij->nj", weights, self.data[index+1, cell])
        return left + fraction[:, None] * (right - left)


def trace(collar, emitted_at, steps):
    """Advance time, log frequency gain and log diagonal field gain on null rays."""
    step = collar.depth / steps
    y = np.column_stack((emitted_at, np.zeros((len(emitted_at), 2))))

    def derivative(x, state):
        r, rx, u, lapse, nx = collar.sample(state[:, 0], x).T
        return np.column_stack((1 / lapse, nx / lapse, nx / lapse + 1.5 * (rx - u) / r))

    for i in range(steps):
        x = collar.depth - i * step
        a = derivative(x, y)
        b = derivative(x - step / 2, y + step * a / 2)
        c = derivative(x - step / 2, y + step * b / 2)
        d = derivative(x - step, y + step * c)
        y += (step / 6) * (a + 2*b + 2*c + d)
    arrived = y[:, 0]
    frequency = np.exp(y[:, 1])
    diagonal = np.exp(y[:, 2])
    radius_src = collar.sample(emitted_at, collar.depth)[:, 0]
    radius_wall = collar.sample(arrived, 0.)[:, 0]
    radius_gain = frequency * (radius_src / radius_wall)**1.5
    if np.any(np.diff(arrived) <= 0):
        raise ValueError("Emission order reversed on direct rays")
    return arrived, frequency, diagonal, radius_gain, radius_src, radius_wall


class Manufactured:
    """Smooth transport coefficients with an exact time-dependent ray map."""
    depth = .035
    time_origin = 1.3
    radial_gradient = -.8
    expansion = .75

    def sample(self, time, x):
        r = np.exp(self.expansion * time + self.radial_gradient * x)
        nx = 1 / (time + self.time_origin)
        lapse = 1 + x * nx
        return np.column_stack((r, self.radial_gradient * r, self.expansion * r / lapse,
                                lapse, nx))


def analytic():
    c = Manufactured()
    t = np.linspace(.02, .07, 257)
    tau0 = t + c.time_origin
    arrival = np.sqrt(tau0 * (tau0 + 2 * c.depth)) - c.time_origin
    exact_q = (arrival + c.time_origin) / tau0
    exact_g = exact_q * np.exp(1.5*(c.radial_gradient*c.depth + c.expansion*(t-arrival)))
    tw, q, amp, gain, _, _ = trace(c, t, 32)
    errors = {"arrival_abs_error": float(np.max(abs(tw-arrival))),
              "frequency_abs_error": float(np.max(abs(q-exact_q))),
              "diagonal_abs_error": float(np.max(abs(amp-exact_g))),
              "radius_law_abs_error": float(np.max(abs(gain-exact_g)))}
    if max(errors.values()) > 3e-12:
        raise ValueError(("Time-dependent analytic ray check", errors))
    return errors


def measured(collar, time, tube, birth_time, outer_incoming, wall_incoming):
    # Reconstruct the emission clock by integrating the lapse, independently
    # of both the supplied proper-clock values and the characteristic solver.
    time = np.asarray(time)
    tube = np.asarray(tube)
    n_src = collar.sample(time, collar.depth)[:, 3]
    reconstructed = tube[0] + cumulative_trapezoid(n_src, time, initial=0)
    clock_error = np.max(abs(tube - reconstructed))
    if clock_error > 2e-7:
        raise ValueError(("Emitting clock disagrees with lapse integral", clock_error))

    start, stop = CENTER - DURATION/2, CENTER + DURATION/2
    if np.any(outer_incoming[:, [0, 2]] != 0):
        raise ValueError("Unexpected postbirth input in either early channel")
    profile = compact(tube)
    nominal = outer_incoming[:, 1]
    if np.any(profile):
        multiplier = (profile @ nominal) / (profile @ profile)
        profile_discrepancy = np.max(abs(nominal - multiplier * profile)) / np.max(abs(nominal))
        if multiplier <= 0 or profile_discrepancy > 1e-9:
            raise ValueError("Recorded boundary differs from the inherited compact profile")
    else:
        multiplier = 0.
        profile_discrepancy = 0.
        if np.any(nominal):
            raise ValueError("Expected no postbirth boundary emission")
    pulse_present = tube[0] <= start and stop <= tube[-1]
    if not pulse_present and tube[0] < stop:
        raise ValueError("Insufficient record for a complete source pulse")
    if pulse_present:
        source_clock = np.linspace(start, stop, 601)
        t = np.interp(source_clock, tube, time)
    else:
        t = np.linspace(time[0]+.003, min(time[0]+.028,time[-1]-.004), 601)
    tw, q, amp, gain, r_src, r_wall = trace(collar, t, steps=max(48, 4*collar.cells))
    double_tw, _, _, double_gain, _, _ = trace(collar, t, steps=max(96, 8*collar.cells))
    # Finite differences of the emission and reception clocks determine an
    # independent frequency ratio. Use N(t_e,d) to avoid differencing a large clock offset.
    q_clock = collar.sample(t, collar.depth)[:, 3] / np.gradient(tw, t, edge_order=2)
    result = {
        "postbirth_direct_emission_present": bool(pulse_present),
        "max_normalized_analytic_emitter_discrepancy": float(profile_discrepancy),
        "outer_profile_multiplier": float(multiplier),
        "source_clock_at_birth": float(np.interp(birth_time,time,tube)),
        "max_source_clock_integral_discrepancy": float(clock_error),
        "emission_grid_rays": len(t),
        "one_way_travel_time_range": [float(np.min(tw-t)), float(np.max(tw-t))],
        "received_frequency_over_emitted_range": [float(min(q)), float(max(q))],
        "max_frequency_difference_from_clock_jacobian": float(np.max(abs(q - q_clock))),
        "max_gain_difference_from_radius_identity": float(np.max(abs(amp / gain - 1))),
        "ray_refinement_max_travel_difference": float(max(abs(tw-double_tw))),
        "ray_refinement_max_relative_gain_difference": float(max(abs(gain/double_gain-1)))}
    if pulse_present:
        shape = compact(source_clock)
        weights = 2*r_src**3*shape**2
        out = np.trapezoid(weights, source_clock)
        received = np.trapezoid(2*r_wall**3*(amp*shape)**2, tw)
        mean_frequency = np.trapezoid(weights*q, source_clock)/out
        result.update(emitted_proper_energy_per_unit_solid_angle=float(multiplier**2*out),
                      direct_received_proper_energy_per_unit_solid_angle=float(multiplier**2*received),
                      direct_arrival_start_peak_end_age=(tw[[0,300,-1]]-birth_time).tolist(),
                      direct_received_over_emitted_proper_energy=float(received/out),
                      source_energy_weighted_frequency=float(mean_frequency),
                      direct_pulse_peak_gain=float(np.max(amp*shape)/np.max(shape)))
        # Compare at the actual output knots without smoothing the sharply peaked
        # full waveform. Inversion here is of the independently computed ray map.
        within = (time >= tw[0]) & (time <= tw[-1])
        launch_clock = np.interp(time[within], tw, source_clock)
        packet = multiplier * compact(launch_clock) * np.interp(time[within], tw, amp)
        total = wall_incoming[within, 1]
        result["full_minus_direct_over_direct_peak_within_pulse"] = float(
            np.max(abs(total-packet))/np.max(abs(multiplier*shape*amp)))
        if abs(received/out - mean_frequency) > 3e-6:
            raise ValueError(("Direct proper-energy identity", result))
    if result["max_frequency_difference_from_clock_jacobian"] > 2e-6 or result[
            "max_gain_difference_from_radius_identity"] > 3e-6:
        raise ValueError(("Geometric consistency check failed",result))
    return result


def geometric_evolution(time, geo, incoming, outgoing, potential):
    """Kinematics across the collar and constraint propagation at the outer tube."""
    radius, radial, velocity, lapse, _ = np.moveaxis(geo, -1, 0)
    motion = cumulative_trapezoid(lapse * velocity, time, axis=0, initial=0)
    residual = abs(motion - (radius - radius[0])) / radius

    r, rx, u, n = (v[:, -1, -1] for v in (radius, radial, velocity, lapse))
    # The three field channels carry physical amplitudes in the outer
    # orthonormal frame. The mass includes the closed-S^3 curvature term.
    magnetic = 2*potential/r[:, None]**2
    incident_sq = np.sum(incoming**2, axis=1)
    emitted_sq = np.sum(outgoing**2, axis=1)
    pressure = incident_sq + emitted_sq - np.sum(magnetic**2, axis=1)/2
    net_inward = incident_sq - emitted_sq
    mass = r**2 * (1 + r**2 + u**2 - rx**2)
    mass_work = -4 * r**3 * n * (pressure*u - net_inward*rx)
    integrated = cumulative_trapezoid(mass_work, time, initial=0)
    scale = float(np.trapezoid(abs(mass_work), time))
    discrepancy = integrated - (mass - mass[0])
    return dict(
        radius_time_integral_max_fraction=float(np.max(residual)),
        outer_radius_time_integral_max_fraction=float(np.max(residual[:, -1, -1])),
        outer_initial_geometric_mass=float(mass[0]),
        outer_final_geometric_mass=float(mass[-1]),
        outer_mass_change_from_waves=float(integrated[-1]),
        outer_mass_gross_transfer=scale,
        outer_mass_balance_max_absolute=float(np.max(abs(discrepancy))),
        outer_mass_balance_max_over_gross=(float(np.max(abs(discrepancy)) / scale)
                                          if scale else None))


def check_static_geometry():
    # The vacuum collar r=sinh(x+c) has zero mass and no radiation flux.
    x = np.linspace(.3, .32, 4)
    r = np.sinh(x)
    rx = np.cosh(x)
    n = rx / rx[0]
    data = np.stack((r, rx, np.zeros_like(x), n, r/rx[0]), axis=-1)
    t = np.linspace(0., .1, 5)
    geo = np.tile(data[None, None, :, :], (len(t), 1, 1, 1))
    zeros = np.zeros((len(t), 3))
    record = geometric_evolution(t, geo, zeros, zeros, zeros)
    if abs(record["outer_final_geometric_mass"]) > 1e-15 or record["outer_mass_balance_max_absolute"] != 0:
        raise ValueError("Static vacuum collar failed")
    return record["outer_final_geometric_mass"]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--traces", required=True, type=Path)
    p.add_argument("--output", required=True, type=Path)
    args = p.parse_args()
    rows = {}
    for label in ("a1000_quad", "a1001_quad"):
        for mode in ("frozen", "full"):
            key = label + "-" + mode
            path = args.traces / (label + "-13-8192-70163-" + mode + ".npz")
            with np.load(path, allow_pickle=False) as f:
                selected = np.flatnonzero(f["t"] < f["t"][0]+.04)
                t, tube = f["t"][selected], f["tube_time"][selected]
                geo = f["geo"]
                c = Collar(t, geo[selected], f["depth"])
                rows[key] = measured(c, t, tube, t[0], f["outer_incoming"][selected],
                                     f["wall_incoming"][selected])
                external = f["outer_incoming"]
                if np.any(np.diff(f["tube_time"]) <= 0) or np.any(external[:, [0, 2]] != 0):
                    raise ValueError("Invalid source clock or unexpected early-mode emission")
                if np.any(external[selected[-1]+1:] != 0):
                    raise ValueError("Unexpected source beyond the complete pulse window")
                budget = geometric_evolution(f["t"], geo, external, f["outer_outgoing"], f["outer_potential"])
                if (budget["radius_time_integral_max_fraction"] > 1e-7 or
                    (mode == "full" and budget["outer_mass_balance_max_over_gross"] > 2e-5)):
                    raise ValueError(("Metric evolution or mass balance discrepancy", key, budget))
                rows[key]["full_interval_geometry"] = budget
    old, new = rows["a1000_quad-frozen"], rows["a1000_quad-full"]
    if not np.isclose(old["outer_profile_multiplier"], new["outer_profile_multiplier"], rtol=2e-12, atol=0.):
        raise ValueError("The moving shell changed the prescribed proper-time source")
    difference = {
        "peak_arrival_time_shift": (new["direct_arrival_start_peak_end_age"][1]
                                    - old["direct_arrival_start_peak_end_age"][1]),
        "relative_change_in_emitted_proper_energy": (new["emitted_proper_energy_per_unit_solid_angle"]
                                                     / old["emitted_proper_energy_per_unit_solid_angle"] - 1),
        "relative_change_in_direct_received_proper_energy": (
            new["direct_received_proper_energy_per_unit_solid_angle"]
            / old["direct_received_proper_energy_per_unit_solid_angle"] - 1)
    }
    report = dict(manufactured=analytic(), manufactured_static_mass=check_static_geometry(),
                  histories=rows, nominal_full_minus_frozen=difference)
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(report,indent=2,sort_keys=True,allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
