"""Odd response with only the homogeneous oscillator squeezed. See triplets.md."""
import argparse
import cmath
import csv
from functools import lru_cache
from math import fsum, isclose, pi
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from vacuum_check import one_homogeneous, transform, require

PRIOR = HERE.parent / "HDBLAST_ACTIVATION_20261228"
TABLE = HERE / "triplets.csv"
UNIT = 16 * pi**2
REFERENCE = "320_512_1"


def records(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def label(row):
    return row["grid"], row["src"], row["case"]


@lru_cache(None)
def inputs(grid):
    groups = {}
    for row in records(PRIOR / f"phases_{grid}.csv"):
        z = groups.setdefault((row["src"], row["case"]), [])
        require(int(row["n"]) == len(z)+1, "level order")
        z.append(complex(float(row["x"]), float(row["y"])))
    require(len(groups) == 8, "phase inputs")
    return groups


def check_phase(j, L, z, expected):
    """Direct Fock creation coefficient integrated in time relative to readout."""
    size = 4096

    def integrand(s):
        t = (s-1)*L
        u = cmath.exp(1j*t)
        field = u + z.conjugate()*u.conjugate()
        return 140*(s*(1-s))**3 * cmath.exp(1j*(2*j-1)*t) * field

    direct = sum(integrand((i+.5)/size) for i in range(size))/size
    require(abs(direct-expected) < 3e-13, "time direction and phase")


def response(M, L, z):
    """Return vacuum, original and sign-reversed coefficients at fixed cutoff."""
    upper = (3*M+1)//2
    F = [transform(3, j*L) for j in range(upper+1)]
    S = [cmath.exp(-1j*j*L)*a for j, a in enumerate(F)]
    for j in (4, round(2/L), upper):
        check_phase(j, L, z, S[j] + z.conjugate()*S[j-1])
    terms = [(one_homogeneous(j, M), j) for j in range(4, upper+1)]
    scale = (2/3)*(L/UNIT)**2

    def odd(a):
        return scale*fsum(w*abs(S[j]+a.conjugate()*S[j-1])**2
                          for w, j in terms)/(1-abs(a)**2)

    vac, plus, minus = (odd(a) for a in (0j, z, -z))
    # Independent real quadratic form about the midpoint of the pulse.
    midpoint = (z*cmath.exp(-1j*L)).real
    corr = fsum(w*F[j]*F[j-1] for w, j in terms)
    diagonal = fsum(w*(F[j]**2 + abs(z)**2*F[j-1]**2) for w, j in terms)
    for sign, coefficient in ((1, plus), (-1, minus)):
        predicted = scale*(diagonal+sign*2*corr*midpoint)/(1-abs(z)**2)
        require(isclose(coefficient, predicted, rel_tol=2e-12), "midpoint identity")
    require(midpoint < 0 < corr and 0 < plus < vac < minus, "sign and ordering")
    return vac, plus, minus, midpoint


def calculate():
    rotations = records(HERE / "rotation.csv")
    switches = {(label(row), int(row["cutoff"])): row for row in records(HERE / "switching.csv")}
    require(len(rotations) == len(set(map(label, rotations))) == 32, "coverage")
    for row in rotations:
        grid, src, case = label(row)
        Z = inputs(grid)[src, case]
        M = len(Z)
        require(M == int(grid.split("_")[1]), "level cutoff")
        switch = switches[label(row), M]
        L, z = float(switch["eta"]), Z[0]
        vac, plus, minus, midpoint = response(M, L, z)
        require(isclose(vac, float(switch["odd_vacuum"]), rel_tol=3e-12), "odd vacuum")
        original, flipped = float(row["original"]), float(row["flipped"])
        ratio = flipped/original
        require(isclose(ratio, float(row["ratio"]), rel_tol=1e-12), "ratio")
        require(isclose(original, float(switch["odd_full"]), rel_tol=3e-10), "original")
        q = [abs(a)**2 for a in Z]
        energy = fsum(n**3*p/(1-p) for n, p in enumerate(q, 1))
        yield dict(grid=grid, src=src, case=case, eta=L, z1_real=z.real, z1_imag=z.imag,
                   midpoint_real=midpoint, energy_fraction=q[0]/((1-q[0])*energy),
                   vacuum_odd=vac, original=original, flipped=flipped, ratio=ratio,
                   control_original=plus, control_flipped=minus, control_ratio=minus/plus,
                   change_original=plus/original-1, change_flipped=minus/flipped-1,
                   change_ratio=(minus/plus)/ratio-1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="regenerate triplets.csv")
    rows = list(calculate())
    if parser.parse_args().write:
        with TABLE.open("w", newline="") as f:
            out = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
            out.writeheader()
            out.writerows(rows)
    saved = records(TABLE)
    require(len(saved) == len(rows), "stored row count")
    for rec, ref in zip(rows, saved):
        require(list(rec) == list(ref), "stored columns")
        for key, value in rec.items():
            if isinstance(value, str):
                require(ref[key] == value, key)
            else:
                require(isclose(float(ref[key]), value, abs_tol=5e-12, rel_tol=3e-10), key)
    print("Verified", len(rows), "homogeneous-mode controls")
    base = {(r["src"], r["case"]): r for r in rows if r["grid"] == REFERENCE}
    for key in ("change_original", "change_flipped", "change_ratio"):
        print("max absolute", key, max(abs(r[key]) for r in rows))
    for key in ("control_original", "control_flipped", "control_ratio"):
        print("max fractional departure from reference", key,
              max(abs(r[key]/base[r["src"], r["case"]][key]-1) for r in rows))
    fractions = [r["energy_fraction"] for r in rows]
    print("Range of energy fractions", min(fractions), max(fractions))


if __name__ == "__main__":
    main()
