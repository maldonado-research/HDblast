"""Necessary stress-moment bounds on a single isotropic kinetic component."""

import argparse
import json
from pathlib import Path

import mpmath as mp
import numpy as np


def to_rest(velocity):
    """Boost a contravariant four-vector into a frame moving at velocity v."""
    velocity = np.asarray(velocity, dtype=float)
    speed_squared = velocity @ velocity
    if not 0 <= speed_squared < 1:
        raise ValueError("A massive matter frame must be timelike")
    gamma = 1 / np.sqrt(1 - speed_squared)
    boost = np.eye(4)
    boost[0, 0] = gamma
    boost[0, 1:] = boost[1:, 0] = -gamma * velocity
    boost[1:, 1:] += (gamma**2 / (1 + gamma)) * np.outer(velocity, velocity)
    return boost


def diagnostic(tensor):
    """Return dimensionless bounds and the energy rest frame of the ensemble."""
    tensor = np.asarray(tensor, dtype=float)
    if tensor.shape != (4, 4) or not np.isfinite(tensor).all() or tensor[0, 0] <= 0:
        raise ValueError("Expected a finite positive-energy stress tensor")
    normalized = tensor / tensor[0, 0]
    if np.max(np.abs(normalized - normalized.T)) > 2e-12:
        raise ValueError("The supplied stress tensor is asymmetric")
    # Individual charge streams can move at nearly light speed. The subtraction
    # that zeroes the energy flux loses digits even for an accurate input tensor.
    # Extra arithmetic precision protects the transformation of the measured data.
    with mp.workdps(45):
        raw = mp.matrix(tensor.tolist())
        data = (raw + raw.T) / (2 * raw[0, 0])
        eigenvalues, vectors = mp.eig(data * mp.diag([-1, 1, 1, 1]))
        if max(abs(mp.im(x)) for x in eigenvalues) > mp.mpf("1e-30"):
            raise ValueError("No real spectrum for the stress tensor")
        eigenvalues = [mp.re(x) for x in eigenvalues]
        index = min(range(4), key=eigenvalues.__getitem__)
        direction = vectors[:, index]
        v = mp.matrix([mp.re(direction[j] / direction[0]) for j in (1, 2, 3)])
        speed_squared = mp.fdot(v, v)
        if speed_squared >= 1:
            raise ValueError("No timelike energy frame")
        gamma = 1 / mp.sqrt(1 - speed_squared)
        boost = mp.eye(4)
        boost[0, 0] = gamma
        for i in range(3):
            boost[0, i+1] = boost[i+1, 0] = -gamma * v[i]
            for j in range(3):
                boost[i+1, j+1] += gamma**2 / (1+gamma) * v[i] * v[j]
        rest = boost * data * boost.T
        energy = rest[0, 0]
        if energy <= 0:
            raise ValueError("Nonpositive rest-frame energy")
        principal = sorted(mp.eigsy(rest[1:, 1:], eigvals_only=True))
        expected = sorted(x for j, x in enumerate(eigenvalues) if j != index)
        flux_error = mp.norm(rest[1:, 0]) / energy
        if max(flux_error, abs(1 + eigenvalues[index] / energy),
               *(abs(a-b) / energy for a, b in zip(principal, expected))) > mp.mpf("1e-25"):
            raise ValueError("Inconsistent energy-frame transformation")
        pressure = np.asarray([float(x / energy) for x in principal])
        energy = float(energy)
        velocity = np.asarray([float(x) for x in v])
    if pressure.min() < -2e-8 or pressure.sum() > 1 + 2e-8:
        raise ValueError("Stress outside the kinetic pressure domain")
    excess = float(np.sum(pressure - pressure[0]))
    return {
        "landau_velocity_in_wall_frame": velocity.tolist(),
        "energy_rest_over_wall": energy,
        "rest_principal_pressures_over_rest_energy": pressure.tolist(),
        "comoving_min_residual_fraction": excess,
        "any_one_velocity_min_residual_fraction": excess * (1 + pressure[0]) / (1 + pressure[-1]),
        "rest_flux_relative_residual": float(flux_error),
    }


def checks():
    hot = np.diag([1., .27, .27, .27])
    beam_speed = .97
    beam = np.diag([1., 0., 0., beam_speed**2])
    boost = to_rest([.33, -.15, .2])
    for tensor, excess in [(hot, 0), (beam, beam_speed**2)]:
        for test in (tensor, boost @ tensor @ boost.T):
            row = diagnostic(test)
            np.testing.assert_allclose(
                [row["comoving_min_residual_fraction"], row["any_one_velocity_min_residual_fraction"]],
                [excess, excess / (1 + excess)], atol=3e-13)
    # A moving isotropic gas plus two equal residual rays saturates the general bound.
    small, middle, large = .08, .19, .51
    d = middle + large - 2 * small
    residual_energy = d * (1 + small) / (1 + large)
    directed = d - residual_energy
    longitudinal = large - small - directed
    transverse = middle - small
    speed = np.sqrt(residual_energy * longitudinal) / (1 - residual_energy + small)
    moving = to_rest([0., 0., -speed])
    total = moving @ np.diag([1-d, small, small, small]) @ moving.T
    for sign in (-1, 1):
        ray = [1., 0., sign * np.sqrt(transverse/residual_energy), -np.sqrt(longitudinal/residual_energy)]
        total += .5 * residual_energy * np.outer(ray, ray)
    np.testing.assert_allclose(total, np.diag([1., small, middle, large]), atol=4e-15)
    measured = diagnostic(boost @ total @ boost.T)
    np.testing.assert_allclose(measured["any_one_velocity_min_residual_fraction"], residual_energy, atol=2e-14)
    rng = np.random.default_rng(15822)
    min_slack = 1.0
    for _ in range(100):
        velocity = rng.uniform(-.45, .45, 3)
        moving = to_rest(velocity)
        isotropic = moving @ hot @ moving.T
        momentum = rng.normal(size=(5, 3)) * 3
        gammas = np.sqrt(1 + np.sum(momentum**2, axis=1))
        four = np.column_stack([gammas, momentum])
        residual = (four.T / gammas) @ four * rng.uniform(.005, .15)
        combined = isotropic + residual
        row = diagnostic(combined)
        rest = to_rest(row["landau_velocity_in_wall_frame"])
        known_fraction = (rest @ residual @ rest.T)[0, 0] / (rest @ combined @ rest.T)[0, 0]
        min_slack = min(min_slack, known_fraction - row["any_one_velocity_min_residual_fraction"])
    if min_slack < -1e-12:
        raise AssertionError("Bound exceeds a known feasible residual fraction")
    return {"boosted_isotropic_and_counterstream_examples": True,
            "saturating_example_residual_fraction": residual_energy,
            "tested_moving_isotropic_plus_positive_mixtures": 100,
            "minimum_slack_in_random_mixtures": float(min_slack)}


def analyze(raw):
    results = []
    for row in raw["rows"]:
        species = row["species"]
        counts = [species[s]["count"] for s in ("negative", "positive")]
        tensors = [np.asarray(species[s]["mean_stress_energy"]) for s in ("negative", "positive")]
        pooled = np.average(tensors, axis=0, weights=counts)
        result = {key: row[key] for key in ("history", "power", "steps", "seed", "collisions")}
        result["pooled"] = diagnostic(pooled)
        for key, tensor in zip(("negative", "positive"), tensors):
            result[key] = diagnostic(tensor)
        if "series" in row:
            path = np.asarray(row["series"], dtype=float)
            expansion = path[:, 1] / path[0, 1] - 1
            if not np.all(np.diff(expansion) > 0):
                raise ValueError("Matched expansions require a monotone radius")
            matches = []
            for target in (.10, .15, .20):
                if target <= expansion[-1]:
                    matches.append({
                        "fractional_radius_increase": target,
                        "age": float(np.interp(target, expansion, path[:, 0])),
                        "local_kinetic_density": float(np.interp(target, expansion, path[:, 3])),
                    })
            result["matched_expansion"] = matches
        results.append(result)
    if not results:
        raise ValueError("No endpoint samples")
    return {"self_checks": checks(), "rows": results}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    if args.self_test:
        print(json.dumps(checks(), indent=2))
        return
    if args.input is None or args.output is None:
        parser.error("use --input and --output, or --self-test")
    result = analyze(json.loads(args.input.read_text()))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
