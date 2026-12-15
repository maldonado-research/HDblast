"""First-turn and all-time dilution limits with a restoring particle force."""
import argparse
import csv
from math import acos, asin, atan2, exp, isclose, pi, sin, sqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
THERMAL = ROOT.parent / "HDBLAST_THERMAL_BATH_20261215"
LATE = ROOT.parent / "HDBLAST_DISCHARGE_20261215"
NU = 4/7 * 10.75 * (10.75/106.75)**(1/3)
TARGET = 0.10
LABELS = ("case", "stretch", "drag", "q0")
OUTPUT = ROOT / "bound.csv"


def read(path):
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def key(row):
    q = row.get("q_initial", row.get("q0", 1/3))
    return (row["case"], float(row["stretch"]), float(row.get("g", row.get("drag"))),
            round(float(q), 10))


def require(condition, message):
    if not condition:
        raise ValueError(message)


def duration(y, chord=False):
    b = 1.5*y / (1 + 1.5*pi*y)
    return pi/2 - b/(1+b) if chord else acos(b) / sqrt(1-b*b)


def outward(y, chord=False):
    return (1 + 1.5*y*duration(y, chord))**(2/3)


def minimum_time(y, P, L, hidden):
    # Given an initial local state, normalize its scale factor to unity.
    M = (1 - 3*y*P/L) / (1 - 1.5*y)
    slope = 1.5 * sqrt(M*L + hidden)
    needed = NU * hidden / (TARGET*L)
    return M, max(0., ((needed/M)**1.5 - 1) / slope)


def evaluate(d, t, c):
    r, beta = float(d["H_end_over_mass"]), float(t["beta_end"])
    require(0 < r < 2/3 and 0 < beta < .5, key(d))
    Z = r * sqrt((2-beta)/3)
    U = r * sqrt((1-2*beta)/3)
    E, W = Z*Z + U*U, r*r*beta
    delta = NU*W/E
    angle = atan2(U, Z)
    cutoff = asin(sqrt(2/3))
    I = cutoff-angle + 1.5*(sin(2*cutoff)-sin(2*angle))
    G = exp(r*I/(1-1.5*r))
    C = 1/(1/r + 2*(pi/2-angle) - I/2)
    cap = G * outward(C)
    M, wait = minimum_time(r, Z*U, E, W)

    sigma, x, u, y, h, dstar = (float(c[k]) for k in
        ("sigma_star", "x_star", "U_star", "y_star", "hidden", "delta_instant"))
    for a, b in ((delta, float(t["delta_exit"])), (h*x**4, W),
                 (u*u + h, y*y), (dstar, NU*h/u**2)):
        require(isclose(a, b, rel_tol=1e-9), (key(d), a, b))
    require(0 < y <= C and x >= 1 and u > 0 and sigma > 0, key(d))
    require(x**4*u*u/E <= G and x**3*u*u/E <= M*(1-1.5*y), key(d))
    star_cap = x**4*u*u/E * outward(y)
    star_M, star_wait = minimum_time(y, 0., u*u, h)
    require(isclose(delta/star_cap, dstar/outward(y), rel_tol=1e-9), key(d))
    require(0 < duration(y) <= duration(y, True) <= pi/2, key(d))
    require(star_cap <= cap and sigma + star_wait >= wait, key(d))
    return dict(**{k: d[k] for k in LABELS}, delta_exit=delta, G_max=G,
                y_star_max=C, turn_gain_max=cap, turn_delta_min=delta/cap,
                turn_gain_max_from_star=star_cap, turn_delta_min_from_star=dstar/outward(y),
                duration_max_from_star=duration(y), chord_delta_min_from_star=dstar/outward(y, True),
                M_exit=M, M_star=star_M, sigma_min=wait, sigma_min_from_star=sigma+star_wait)


def verify_repeated(t, star, later):
    # Complement later.py with the zero-spacing bound and a check of the
    # timing inequality at the endpoints of the unknown momentum baseline.
    y = float(t["y_turn"])
    b = 1.5*y
    gap = pi/2 + (pi/2 + asin(b))/sqrt(1-b*b)
    fraction = .16/pi**3
    required = float(later["duration_min"])
    require(.12492 < y < .12570 and 3.36182 < gap < 3.36343, "spacing")
    require(gap/fraction < 651.80 < 682.53 < required, "conditional exclusion")
    a, s, rho, v = (float(t[k]) for k in ("a_turn", "S_turn", "rho_f", "V_turn"))
    hidden = float(star["hidden"])
    last = 0.
    for baseline in (0., rho/2, rho):
        A = (s*s + rho - baseline) / (1-b)
        B = (hidden+v)/a**4 + baseline
        C = (NU*hidden/TARGET-v)/a**4 - baseline
        X = C/A
        require(X > 1, "target beyond turn")
        # Direct antiderivative, independent of the rationalized form in later.py.
        z0, z1 = sqrt(A+B), sqrt(A*X+B)
        J = 2*((z1**3-z0**3)/3 - B*(z1-z0))/A**2
        if baseline == 0.:
            require(isclose(J, required, rel_tol=1e-10), "turn wait")
        require(J >= last, "momentum baseline")
        last = J


def verify_turns(stars, bounds):
    turns = read(ROOT / "turns.csv") + read(ROOT / "species.csv")
    jobs = {(key(row), int(row["N"]), float(row["lam"])) for row in turns}
    rates = (0., 1e-6, 1e-5, 3e-5, 1e-4, 3e-4, 1e-3, 1e-2)
    require(len(turns) == 1080 and jobs == {
        (k, n, rate) for k in stars for n in (1, 30, 160) for rate in rates
    }, "kinetic grid")
    timing = [r for r in read(ROOT / "later.csv") if float(r["drag"]) == .30
              and int(r["N"]) == 1 and float(r["lam"]) == .0001]
    later = {key(r): r for r in timing}
    require(len(timing) == len(later) == 40, "timing keys")
    for t in turns:
        k = key(t)
        star, bound = stars[k], bounds[k]
        a, S, v, rho, duration, delta = (float(t[name]) for name in
            ("a_turn", "S_turn", "V_turn", "rho_f", "sigma_turn", "delta_flash"))
        L = S*S + rho + v/a**4
        require(0 < duration <= bound["duration_max_from_star"], (k, "phase"))
        require(0 < a**3 * L <= float(star["U_star"])**2, (k, "virial"))
        require(isclose(delta, NU*float(star["hidden"])/(a**4*L), rel_tol=1e-9)
                and delta >= bound["turn_delta_min_from_star"], (k, "dilution"))
        if k[2] == .30 and int(t["N"]) == 1 and float(t["lam"]) == .0001:
            verify_repeated(t, star, later[k])
    print("Verified 1080 kinetic turns and 40 conditional repeated-production limits.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="regenerate bound.csv")
    parser.add_argument("--turns", action="store_true", help="also test kinetic turns.csv")
    args = parser.parse_args()
    d = [r for r in read(LATE / "delayed.csv") if float(r["rate"]) == .01]
    t = read(THERMAL / "remap.csv") + read(THERMAL / "variation.csv")
    c = read(ROOT / "crossings.csv")
    old, stars = ({key(r): r for r in table} for table in (t, c))
    require(len(t) == len(c) == len(d) == len(old) == len(stars) == 45
            and set(map(key, d)) == set(old) == set(stars), "input keys")
    rows = [evaluate(r, old[key(r)], stars[key(r)]) for r in d]
    strong = [r for r in rows if float(r["drag"]) == .30]
    require(len(strong) == 40 and all(r["turn_delta_min"] > .32671 and
            r["turn_delta_min_from_star"] > .47130 and r["sigma_min"] > 21.54 and
            r["sigma_min_from_star"] > 28.04 for r in strong), "strongest drag")
    if args.write:
        with OUTPUT.open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
            writer.writeheader()
            for row in rows:
                writer.writerow({k: v if k in LABELS else format(v, ".14g")
                                 for k, v in row.items()})
    for a, b in zip(rows, read(OUTPUT), strict=True):
        require(list(a) == list(b) and key(a) == key(b), "output labels")
        for k in a:
            if k not in LABELS:
                require(isclose(a[k], float(b[k]), rel_tol=1e-11), (key(a), k))
    print("Verified 45 bound.csv rows and first-zero consistency.")
    if args.turns:
        verify_turns(stars, {key(r): r for r in rows})


if __name__ == "__main__":
    main()
