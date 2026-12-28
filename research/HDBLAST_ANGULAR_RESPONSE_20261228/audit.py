"""Check the archived angular results and recompute the reported comparisons."""
import csv
from pathlib import Path
from math import isfinite, sin, isclose

if not __debug__:
    raise SystemExit("Enable assertions")


def read(name, count):
    with (Path(__file__).parent / (name + ".csv")).open() as f:
        data = [{k: float(v) for k, v in row.items()} for row in csv.DictReader(f)]
    assert len(data) == count and all(isfinite(v) for d in data for v in d.values())
    return data


def pct(x, y):
    assert min(x, y) > 0
    return 100 * (y / x - 1)


linear = read("linear", 48)
growth = read("growth", 261)
for d in linear:
    assert .220 < d["first_return"] < .224
    if d["cells"] == 640:
        assert d["paired_error_015"] < .00035
        key = "k%d_r%d_l%d" % (d["k"], int(d["eta"] > 0), d["degree"])
        for ix in (75, 110, 260):
            assert growth[ix][key] == d["z_%03d" % (ix / 5)]
assert growth[110]["k0_r0_l3"] > 598
assert 1 < growth[110]["k200_r0_l3"] < 1.03
assert max(d["paired_error_all"] for d in linear) > 1.e10  # Known loss of precision
for d in read("early", 8):
    assert (.341 < d["angle_022"] < .342 if not d["k"] else .001 < d["angle_022"] < .00102)

ang = read("orientation", 501)
assert max(sin(d["A_r0"])**2 for d in ang) > .999
assert max(abs(d["B_r0"]) for d in ang) < 1.02e-8
wall = read("receiver", 81)
opposite = []
changes = {}
for i, d in enumerate(wall):
    r = d["radius"]
    assert r == (400+i)/100
    for name in ("A", "B", "small5", "small4"):
        for suffix in ("", "_at_tau"):
            changes[name, r, suffix] = pct(d[name+"_control"+suffix], d[name+"_echo"+suffix])
    if changes["A", r, ""] * changes["B", r, ""] < 0:
        opposite.append(r)
assert opposite == [i/100 for i in range(453, 470)]
for d in read("grids", 26):
    name = ("small%d" % d["degree"] if d["seed"] < 1.e-10 else "A" if not d["k"] else "B")
    if d["cells"] == 640:
        for col, suffix in [("response_percent", ""), ("timed_percent", "_at_tau")]:
            assert abs(d[col]-changes[name, 4.5, suffix]) < 1.e-9
        assert d["wall_mass_error"] < 8.e-7 and d["charge_error"] < 1.31e-8
    assert abs(d["response_percent"]-{"A":-.128, "B":-.035, "small5":.314, "small4":.314}[name]) < .004

scanned = {}
for d in read("scan", 120):
    p = pct(d["rho_control"], d["rho_echo"])
    assert isclose(p, d["percent"], abs_tol=1.e-9) and d["max_wall_mass_error"] < 6.e-5
    if d["radius"] == 4.:
        ratio = d["rho_echo"]/d["rho3_echo"]
        assert abs(ratio-d["ratio4_over_3_echo"]) < 1.e-11
        assert (ratio < .63325) == (d["k"] == 0)
    scanned[d["cells"], d["k"], d["radius"], d["seed"]] = p
assert len(scanned) == 120
for n in (160, 320):
    for seed, sign in [(1.e-10, 1), (3.1622776601684e-10, -1)]:
        assert sign*(scanned[n, 0, 4.5, seed] - scanned[n, 200, 4.5, seed]) > .01
    for j in range(12):
        seed = float("%.14g" % (10.**(-12+j*.5 if j < 9 else j-16)))
        assert scanned[n, 200, 4., seed] > -.36
        assert (scanned[n, 0, 4., seed] < -.36) == (j < 11)
    assert scanned[n, 0, 4., 1.e-5] > .21
print("At R=4.50, A small, A, B in percent", *(changes[n, 4.5, ""] for n in ("small5", "A", "B")))
print("Opposite signs at", len(opposite), "of", len(wall), "sampled radii")
print("Scan checked including the failed cutoff at 1e-5 radians")

for d in read("two_radii", 28):
    ratio = d["rho4"]/d["rho3"]
    assert abs(ratio-d["ratio"]) < 1.e-11
    correct = (ratio < .63325) == (d["k"] == 0)
    assert d["classified_correctly"] == correct
    assert correct == (d["k"] == 200 or d["eta"] >= .05)
print("Two-radius test checked including failures at reflection amplitudes 0.01 and 0.025")
