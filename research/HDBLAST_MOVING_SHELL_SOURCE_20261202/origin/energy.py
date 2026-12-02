"""Bound energy of the charged gas, brane fields and both radial collars."""

import numpy as np

A = 5 * (1 + np.sqrt(5.0)) / 6
B = 5 * (1 - np.sqrt(5.0)) / 6
NODAL_TO_BERNSTEIN = np.array(
    [
        [1.0, 0.0, 0.0, 0.0],
        [-1.0, A, B, 1 / 3],
        [1 / 3, B, A, -1.0],
        [0.0, 0.0, 0.0, 1.0],
    ]
)


def bernstein(rows):
    return np.einsum("ij,...jk->...ik", NODAL_TO_BERNSTEIN, rows)


def elevate_derivative(coeff, dx):
    qs = (3 / dx) * np.diff(coeff, axis=-1)
    d0, d1, d2 = np.moveaxis(qs, -1, 0)
    return np.stack((d0, (d0 + 2 * d1) / 3, (2 * d1 + d2) / 3, d2), axis=-1)


def slab_bounds(c):
    lo = c.min(axis=-1)
    hi = c.max(axis=-1)
    low = np.minimum(lo[:-1], lo[1:])
    high = np.maximum(hi[:-1], hi[1:])
    return low, high


def magnitude(b):
    return np.maximum(abs(b[0]), abs(b[1]))


def pumping(t, geometry, dx):
    growth = []
    residuals = []
    for offset in range(0, len(t) - 1, 64):
        sl = slice(offset, offset + 65)
        b = bernstein(geometry[sl])
        r, rx, u, n, nx = np.moveaxis(b, -1, 0)
        rlow, rhigh = slab_bounds(r)
        nlow, nhigh = slab_bounds(n)
        ulo, uhi = slab_bounds(u)
        if np.min(rlow) <= 0 or np.min(nlow) <= 0:
            raise ValueError("Singular metric")
        nu_products = np.stack([nlow * ulo, nlow * uhi, nhigh * ulo, nhigh * uhi])
        nu_low = nu_products.min(axis=0)
        nu_high = nu_products.max(axis=0)
        # Margin for cancellation in differentiating positive radii and lapses.
        dt = np.diff(t[sl])[:, None]
        eps = 256 * np.finfo(float).eps * np.maximum(1.0, rhigh + nhigh)
        ex = magnitude(slab_bounds(nx - elevate_derivative(n, dx))) + eps / dx
        er = magnitude(slab_bounds(rx - elevate_derivative(r, dx))) + eps / dx
        drdt = np.diff(r, axis=0) / dt[:, :, None]
        et = (
            np.maximum(
                abs(drdt.min(axis=-1) - nu_high), abs(drdt.max(axis=-1) - nu_low)
            )
            + eps / dt
        )
        consistency = ex + 3 * nhigh * er / rlow + 3 * et / rlow
        rates = np.hypot(
            magnitude(slab_bounds(nx)), np.maximum(abs(nu_low), abs(nu_high)) / rlow
        )
        growth.extend(np.max(rates + consistency + eps, axis=1))
        residuals.extend(np.max(consistency, axis=1))
    return np.array(growth), np.array(residuals)


def combined_bound(state, trace):
    t = trace["t"]
    geom = trace["geo"]
    a = trace["a"]
    depth = float(state["depth"])
    dx = depth / geom.shape[1]
    if np.any(np.diff(a) < 0) or np.any(trace["H"] < 0):
        raise ValueError("Expanding-wall energy bound used on a contracting history")
    if not np.array_equal(geom[:, 0, 0, 0], a) or not np.all(geom[:, 0, 0, 3] == 1.0):
        raise ValueError("Wall/collar data refer to different clocks or radii")
    if not np.array_equal(geom[:, :-1, -1, [0, 3]], geom[:, 1:, 0, [0, 3]]):
        raise ValueError("Radial flux weights must agree at neighboring cell faces")
    radius = bernstein(geom[0])[:, :, 0]
    seed = state["state"]
    b = bernstein(seed.reshape(seed.shape[0], 4, 9)).reshape(seed.shape)
    max_abs = np.max(abs(b), axis=1)
    hi = radius.max(axis=1)
    lo = radius.min(axis=1)
    transverse = max_abs[:, :, 0] ** 2 + max_abs[:, :, 1] ** 2
    one_collar = dx * np.sum(
        hi[:, None] ** 3 * transverse + 2 * max_abs[:, :, 2] ** 2 / lo[:, None]
    )
    gas = trace["gas_e"] - trace["born"] / a**3
    inventory = float(trace["Y"][0])
    if trace["born"].max() > inventory or abs(gas[0]) > 1e-12:
        raise ValueError("Initial or released matter outside energy budget")
    wall0 = a[0] ** 3 * float(trace["em"][0])
    # Compact postbirth boundary mode has unit integral f(tau)^2 over its support.
    # As soon as support can enter a slab, allow the entire pulse's energy.
    tube_time = trace["tube_time"]
    if np.any(np.diff(tube_time) <= 0):
        raise ValueError("Source clock must advance")
    center = 6.2546
    half_duration = 0.003
    overlap = (tube_time[:-1] < center + half_duration) & (
        tube_time[1:] > center - half_duration
    )
    source_cap = 0.0
    clock_factor = 1.0
    if np.any(overlap):
        rmax = np.maximum(geom[:-1, -1, -1, 0], geom[1:, -1, -1, 0])[overlap].max()
        nwall = np.maximum(geom[:-1, -1, -1, 3], geom[1:, -1, -1, 3])
        clock_factor = max(
            1.0, float((nwall / (np.diff(tube_time) / np.diff(t)))[overlap].max())
        )
        source_cap = 2 * rmax**3 * float(state["source_scale"]) ** 2 * clock_factor
    rates, defect = pumping(t, geom, dx)
    dt = np.diff(t)
    hmin = np.minimum(trace["H"][1:], trace["H"][:-1])
    wall_rate = np.maximum(
        0.0, 3 * (np.diff(a) / dt / np.minimum(a[1:], a[:-1]) - hmin)
    )
    rates = np.maximum(rates, wall_rate)
    integral = np.cumsum(dt * rates)
    energy = (
        wall0
        + 2 * one_collar
        + 0.05 * inventory
        + np.maximum.accumulate(overlap) * source_cap
    ) * np.exp(integral)
    # A is nondecreasing; the left volume bounds the entire subinterval.
    upper = energy / a[:-1] ** 3
    if np.any(gas[1:] > upper):
        raise ValueError("The actual particle energy crossed its combined-energy bound")
    return dict(
        density_gain_per_unit_initial_or_external_energy_upper=float(
            (np.exp(integral) / a[:-1] ** 3).max() * 1.0000000001
        ),
        both_initial_radial_fields_upper=float(2 * one_collar),
        initial_brane_field_energy=float(wall0),
        all_birth_recoil_upper=0.05 * inventory,
        total_tube_emission_upper=float(source_cap),
        source_clock_padding_factor=clock_factor,
        wall_interpolation_max_growth=float(wall_rate.max()),
        max_geometric_growth_rate=float(rates.max()),
        metric_consistency_padding_integral=float(np.diff(t) @ defect),
        total_geometric_growth_exponent=float(integral[-1]),
        kinetic_density_uniform_upper=float(upper.max() * 1.0000000001),
        kinetic_density_endpoint_upper=float(energy[-1] / a[-1] ** 3 * 1.0000000001),
    )
