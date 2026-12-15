"""Replay bounds for a trial Yukawa width on the fixed delayed histories."""
import argparse
import csv
from math import atan2, exp, gamma, isclose, pi, sqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
BATH = ROOT.parent / "HDBLAST_THERMAL_BATH_20261215"
DELAY = ROOT.parent / "HDBLAST_DISCHARGE_20261215"
G, GSTAR, MPL, HC = 0.01, 106.75, 2.435e18, 1.973269804e-16
N = int(GSTAR / 3.5)
TABLE = ROOT / "yukawa.csv"


def read(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def key(row):
    drag = row.get("drag", row.get("g"))
    q = row.get("q0", row.get("q_initial", 1 / 3))
    return row["case"], float(row["stretch"]), float(drag), round(float(q), 10)


def require(check, detail):
    if not check:
        raise ValueError(detail)


def audit(d, t):
    r, beta = float(d["H_end_over_mass"]), float(t["beta_end"])
    mass = .02 * HC / float(t["L_m"])
    z, u = r * sqrt((2 - beta) / 3), r * sqrt((1 - 2 * beta) / 3)
    e, w = r * r * (1 - beta), r * r * beta
    d0 = 3 * r + G
    require(0 < beta < .5 and 0 < d0 < 2 and mass > 0, key(d))
    low = 2 * (e - d0 * z * u) / (2 + d0)
    high = 2 * (e - d0 * z * u) / (2 - d0)
    slope = 1.5 * sqrt(3 * high + w)
    tail = 2 * high * exp(-36) * (1 + slope * 37 / G)**(2 / 3)
    vinf_min = (G * z * u + (1 - max(r, G) / 2) * low
                * (3 * sqrt(low) / G)**(2 / 3) * 9 / 20)
    vcut = e * float(d["visible_gain"])
    temp = (sqrt(MPL * mass) * (90 * vcut / (GSTAR * pi**2))**.25
            * exp(-float(d["expansion"])))
    require(0 < vinf_min < vcut and isclose(temp, float(d["temperature_GeV"]),
                                           rel_tol=1e-9), key(d))
    require(isclose(tail / vcut, float(d["relative_tail_bound"]), rel_tol=1e-9), key(d))
    chi = 2 * sqrt(8 * pi * G) * sqrt(6) * MPL / mass

    # Integrate the field-dependent width once in Z. The bounded primitive
    # controls the integral even if each zero-crossing window is very narrow.
    peak = max(r, G)
    slope = 1.5 * sqrt(G * z * u + (1 + peak / 2) * high + w)
    primitive = 3 * pi / (16 * chi)
    moment = 2 / G * (1 + 2 * slope / G * gamma(8 / 3)**(3 / 5))**(5 / 3)
    single = 2 * G * primitive * (u + sqrt(high * (1 + peak**2)) * moment)
    many = single * sqrt(N)
    min_amp = sqrt(low) * exp(-3) / (1 + slope * 6 / G)
    tail_six = 2 * high * exp(-6) * (1 + slope * 7 / G)**(2 / 3)
    return dict(case=d["case"], stretch=d["stretch"], drag=d["drag"], q0=d["q0"],
                mass_GeV=mass, initial_mass_ratio_1=chi * z,
                N_threshold=(chi * z)**2,
                first_zero_sigma_max=(pi / 2 - atan2(u, z)) / (1 - d0 / 2),
                qF_30_min_to_6=(chi * min_amp)**2 / (4 * N),
                after_6_max=tail_six / vcut,
                fraction_1_max=single / vcut,
                fraction_30_max=many / vcut,
                analytic_30_max=many / vinf_min,
                Tcut_over_mass=temp / mass, Pauli_cut_max=mass / (3 * temp))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="regenerate yukawa.csv")
    args = parser.parse_args()
    bath = read(BATH / "remap.csv") + read(BATH / "variation.csv")
    rows = [r for r in read(DELAY / "delayed.csv") if float(r["rate"]) == G]
    lookup = {key(t): t for t in bath}
    require(len(lookup) == len(bath) == len(rows) == 45 and
            set(lookup) == {key(d) for d in rows}, "history keys differ")
    out = [audit(d, lookup[key(d)]) for d in rows]
    fields = list(out[0])
    if args.write:
        with TABLE.open("w", encoding="utf-8", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
            writer.writeheader()
            for row in out:
                writer.writerow({k: v if isinstance(v, str) else format(v, ".12g")
                                 for k, v in row.items()})
    saved = read(TABLE)
    require(len(saved) == len(out) and list(saved[0]) == fields, "table structure")
    for new, old in zip(out, saved):
        require(key(new) == key(old), "row mismatch")
        for name in fields[4:]:
            require(isclose(new[name], float(old[name]), rel_tol=2e-10), (key(new), name))
    for drag in sorted({float(r["drag"]) for r in out}):
        group = [r for r in out if float(r["drag"]) == drag]
        print(f"{len(group)} histories with prior drag {drag:g}")
        for name in fields[4:]:
            values = [r[name] for r in group]
            print(f"  {name:24s} {min(values):.8g} to {max(values):.8g}")
    print("Verified", len(out), "Yukawa rows")


if __name__ == "__main__":
    main()
