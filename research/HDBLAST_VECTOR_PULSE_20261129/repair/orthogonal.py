"""Unlike-charge cross-section changes for two finite-mass J=1 completions.

The changes of the integrated total and quadrupole cross sections are computed
from J<=3 matrices by Clebsch--Gordan multiplication and orthogonality.
The independent phases use a polar decomposition and direct K eigenphases.
"""
import argparse
import importlib.util
import json
from pathlib import Path

import numpy as np
from scipy.linalg import polar


def load_waves(path):
    spec = importlib.util.spec_from_file_location("parent_waves", path)
    waves = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(waves)
    return waves


def transforms(pole, exchange, x, waves):
    s = x*x
    beta = np.sqrt(1 - 4*waves.m**2/s)
    y = waves.WIDTH * (s + 2*waves.m**2) * beta
    identity = np.eye(4)
    unit_phase, _ = polar(identity + 1j * exchange)
    phase_S = unit_phase @ (identity + 2j * pole) @ unit_phase

    rank_one = (pole / waves.pole_eigenvalue(x)).real
    if x == 1:
        _, basis = np.linalg.eigh(rank_one)
        q, v = basis[:, :-1], basis[:, -1]
        eigenvalues, directions = np.linalg.eigh(q.T @ exchange @ q)
        o = q @ directions
        phases = (1 + 1j*eigenvalues)/(1 - 1j*eigenvalues)
        k_S = (o * phases) @ o.T - np.outer(v, v)
    else:
        k_matrix = exchange - (y / (s - 1)) * rank_one
        eigenvalues, directions = np.linalg.eigh(k_matrix)
        phases = (1 + 1j * eigenvalues) / (1 - 1j * eigenvalues)
        k_S = (directions * phases) @ directions.T
    values = dict(product_of_phases=phase_S, summed_K=k_S)
    for unitary in values.values():
        if np.linalg.norm(unitary.conj().T @ unitary - identity) > 2e-12:
            raise ArithmeticError("Elastic phase failed the norm check")
    return {name:(S-identity)/(2j) for name,S in values.items()}


def moment_changes(x, a, changed, waves):
    # Values of <1 m, 2 0 | J m> in helicity-difference order (0,+1,-1,0).
    cg = {
        1: np.array([-2, 1, 1, -2]) / np.sqrt(10),
        2: np.array([0, 1, -1, 0]) / np.sqrt(2),
        3: np.array([np.sqrt(3/5), np.sqrt(2/5), np.sqrt(2/5), np.sqrt(3/5)]),
    }
    ordered_helicities = [0, 1, -1, 0]
    if list(waves.LAMBDA) != ordered_helicities:
        raise ValueError("Unrecognized helicity ordering")
    change = changed - a[1]
    sq = abs(change)**2
    delta_norm = 2*np.vdot(a[1], change).real + sq.sum()
    delta_legendre = np.sum(np.outer(cg[1], cg[1])*sq)
    for j, factors in cg.items():
        delta_legendre += 2*np.vdot(a[j]*np.outer(factors, factors), change).real
    beta_sq = 1-4*waves.m**2/x**2
    norm = 12*np.pi/(x*x*beta_sq)
    return dict(total_delta_in_inverse_M_squared=float(norm*delta_norm),
                quadrupole_delta_in_inverse_M_squared=float(norm*(delta_norm-delta_legendre)))


def make_rows(waves, xs):
    proj = waves.Projection(32, 3)
    out = []
    for x in xs:
        pole, bg, _ = proj.matrices(x)
        initial = pole + bg
        changed = transforms(pole[1], bg[1], x, waves)
        out.append(dict(energy_over_mass=x, alternatives={
            name:moment_changes(x, initial, physical, waves) for name, physical in changed.items()}))
    return out


def compare(rows, reference):
    published = json.loads(reference.read_text())
    previous = published["rows"]
    if len(rows) != len(previous):
        raise ValueError("The cross-section calculations used different grids")
    absolute = dict(total=0.0, quadrupole=0.0)
    fractional = dict(total=0.0, quadrupole=0.0)
    counts = 0
    for row, ref in zip(rows, previous):
        if row["energy_over_mass"] != ref["x"]:
            raise ValueError("Different test energies")
        original = ref["cross_sections"]["original"]
        for alternative, target in (("product_of_phases", "phase"), ("summed_K", "K")):
            new = ref["cross_sections"][target]
            own = row["alternatives"][alternative]
            for key in ("total", "quadrupole"):
                error = abs(own[key + "_delta_in_inverse_M_squared"] - (new[key] - original[key]))
                absolute[key] = max(absolute[key], error)
                fractional[key] = max(fractional[key], error / original[key])
                counts += 1
    if max(fractional.values()) > 2e-11:
        raise ArithmeticError(fractional)
    return dict(comparisons=counts, max_absolute_difference_in_inverse_M_squared=absolute,
                max_difference_over_original_moment=fractional)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--waves", type=Path, required=True)
    p.add_argument("--energies", type=float, nargs="+",
                   default=[.9, .97, .9785169268076412, .9829594597352044,
                            .9865034769975528, .995, 1., 1.005, 1.0179, 1.03, 1.1])
    p.add_argument("--compare", type=Path, help="Numerical angular result from repair.py")
    p.add_argument("--output", type=Path)
    args = p.parse_args()
    rows = make_rows(load_waves(args.waves), args.energies)
    payload = dict(rows=rows)
    if args.compare:
        payload["verification"] = compare(rows, args.compare)
    result = json.dumps(payload, sort_keys=True, indent=2, allow_nan=False) + "\n"
    if args.output:
        args.output.write_text(result)
    else:
        print(result, end="")
