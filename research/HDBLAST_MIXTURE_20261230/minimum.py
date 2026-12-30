"""Check sharpness at the saved decimal values. Python 3.12, standard library."""
from collections import defaultdict
import csv
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit("Use Python with assertions enabled.")
source = Path(__file__).resolve().parent.parent / "HDBLAST_SUPPLY_20261230/stress.csv"
if len(sys.argv) > 1:
    source = Path(sys.argv[1])
assert sha256(source.read_bytes()).hexdigest() == "5a38b3c47e64b03d70fc83bb6eb5bcbd68ce184fcbc7b6b7f18f19c9d9eaadbf"
groups = defaultdict(list)
with source.open() as data:
    for row in csv.DictReader(data):
        R, rho, quantum, reserve, x, inc, ret, j, P = (
            F(row[k]) for k in "R rho rhoq reserve excess incoming returned j normal".split()
        )
        E = (inc + ret)/2 - P
        A = E - P
        V = 20*(rho - quantum - reserve/(10000*R**4)) - A - 64*F("0.0055")**2*(1+x)
        N = E + P - V
        t = (V - N)/2 - A/6
        s = (P + 3*t - E)/3
        assert 4 <= R <= F(19, 4) and min(A, N, V, s) > 0 and j*j <= V*N
        e, p = E - s, P - s
        assert p == N and e == N + A and (e-p)/3 == t-s
        assert 0 < p < e and j*j < e*p
        # Exact cone check. Write the weights as (e ± d)/2 with c*d = j.
        c2 = p/e
        d2 = j*j/c2
        assert d2 < e*e and e*c2 + s == P and e*(1-c2)/3 + s == t
        groups[row["run"]].append(s/E)
fractions = [q for group in groups.values() for q in group]
assert len(groups) == 6 and len(fractions) == 5732
for key, group in [*groups.items(), ("all", fractions)]:
    print(key, len(group), f"{float(min(group)):.12f}", f"{float(max(group)):.12f}")
