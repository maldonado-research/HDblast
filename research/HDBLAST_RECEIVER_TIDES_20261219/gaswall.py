"""Small-time receiver comparison with NumPy. Run beside wall.py.

All ratios divide signed coefficients by their leading proper-time terms.
The checks test asymptotic behavior, not a bound on discretization error.
"""
import runpy
from pathlib import Path
import numpy as np

if not __debug__:
    raise RuntimeError("Use Python with assertions enabled")


def ratios(solve, n, end):
    perfect = solve(n=n, ell=2, rate=1., end=end)
    gas = solve(n=n, ell=2, rate=1., end=end, gamma=0.)
    ell = 2
    L = ell*(ell+2)
    t = gas["tau"][-1]
    r = gas["r"][0]
    s = 2*gas["drho"][0]/gas["N"][0]**2
    assert s > 0 and t > 0
    assert np.array_equal(gas["tau"], perfect["tau"])

    def difference(name):
        return gas[name][-1]-perfect[name][-1]

    def split(row):
        return row["Wplus"][-1]-row["Wminus"][-1]

    return np.array([
        gas["Pi"][-1]/(s*t**3/15),
        split(gas)/(6*s*t**2/5),
        split(perfect)/(2*s*t**2),
        difference("E4")/(-s*t**2/10),
        difference("M")/((L-3)*s*t**4/(90*r**2)),
        difference("R3geo")/(L*(L-3)*s*t**4/(45*r**4)),
        difference("dgeo")/(L*(L-3)*s*t**5/(1350*r**4)),
    ])


if __name__ == "__main__":
    solve = runpy.run_path(str(Path(__file__).with_name("wall.py")))["solve"]
    print("n, end, signed ratios to leading terms")
    print("           Pi  split(gas) split(fluid)  dE4   dM   dR3    dDensity")
    for n in (19,25):
        vals = []
        for end in (.02,.01,.005):
            a = ratios(solve, n, end)
            vals.append(a)
            print(f"{n:2d} {end:6.3f} " + " ".join(f"{x:8.5f}" for x in a))
        # Linear extrapolation in the launch time removes the first correction.
        assert np.all(np.diff(abs(np.array(vals)-1),axis=0) < 0)
        assert np.max(abs(2*vals[-1]-vals[-2]-1)) < .012
    print("All seven short-time ratios approach one on both grids.")
