"""Rational checks of the scalar work comparison on every enclosed turn."""
import csv
from fractions import Fraction as F
from pathlib import Path

if not __debug__:
    raise SystemExit("Keep assertions enabled.")

with Path(__file__).with_name("enclosures.csv").open() as file:
    turns = [r for r in csv.DictReader(file) if r["outcome"] == "turn"]

assert len(turns) == 26
required = F(".000322")
force = F(".0082")
time_cap = F("5.54")
for row in turns:
    q = F(row["alpha_min"])**4 * F(row["rho_min"])
    upper = F(row["t_max"])
    assert 0 < upper < time_cap
    assert q > required
    assert F(row["gamma_min"]) * q > upper * force**2

wave_force = F("7e-10")
wave_impulse = F("1.5e-15")
variation = F("3.34")
assert F(".00614") * F(".01313") < F(".009")**2
assert 302*F(".009") + 17*F(".03") + (F(".02")+wave_force)*time_cap < variation
assert required > variation * F("9.6e-5")
assert wave_force < force * F("9e-8")
assert wave_impulse * variation < required * F("1.6e-11")
assert 302*F(".009") + 17*F(".03") + 9*(F(".032")+2*wave_force) < F("3.52")
assert F("3.52") * wave_impulse == F("5.28e-15") < required
assert required > F("3.52") * F("9.14e-5")
print("Verified absolute and net scalar work comparisons for all", len(turns), "turning rows.")
