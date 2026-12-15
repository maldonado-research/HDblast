"""Compare all three fluxes between two independent boundary treatments."""
from runpy import run_path
from pathlib import Path

if not __debug__:
    raise RuntimeError("Enable assertions")

base = Path(__file__).resolve().parent
reference = run_path(str(base/'contour.py'))['main']()
absorption = run_path(str(base/'absorb.py'))['main']()
assert set(reference) == set(absorption) and len(reference) == 4
peak = max(max(abs(reference[k]-absorption[k])) for k in reference)
print('Largest difference between the two sets of outgoing fractions %.4g' % peak)
assert peak < 1e-7
