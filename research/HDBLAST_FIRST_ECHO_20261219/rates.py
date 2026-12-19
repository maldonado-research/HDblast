"""Short-time comparison of echo.py with the coefficients in leading.md.

Use the delta tables. Directly subtracting the order-one reference from
the physical history can lose the small seventh-order rate signal.
"""
from pathlib import Path
from runpy import run_path
import numpy as np

if not __debug__:
    raise RuntimeError("Use Python with assertions enabled")

echo = run_path(str(Path(__file__).with_name("echo.py")))
# Rows are Z, X and equal-age local power. Columns are the first return,
# gas minus perfect fluid and Gamma=1 minus Gamma=0. See leading.py.
coefficients = np.array([
    [0.00323592393173916, 0.00104822656167201, -0.000271175763309243],
    [0.000443885312995769, 8.62737910841159e-5, -1.48793285766388e-5],
    [2.57182699973218e-5, 4.16551413137763e-6, -6.15780985553343e-7],
])
orders = np.array([[2,3,4],[4,5,6],[5,6,7]])


def compare(nodes, time):
    results = [echo["solve"](n=nodes, ell=2, rate=1., end=echo["RET"]+time,
                             gamma=gamma)[0] for gamma in (None,0.,1.)]
    fields = np.array([[row[name][-1] for row in results]
                       for name in ("Z","X","power")])
    contrast = np.diff(fields, axis=1, prepend=0.)
    return contrast/(coefficients*time**orders)


if __name__ == "__main__":
    print("Rows Z, X, local power. Columns first response, gas vs fluid, rate 1 vs 0.")
    for t in (.04,.02,.01,.005):
        lower = compare(25,t)
        higher = compare(35,t)
        separation = np.max(abs(lower-higher))
        print("time",t,"largest ratio difference between grids",f"{separation:.3g}")
        print(higher)
        assert separation < 2e-4
        assert np.max(abs(higher-1)) < 1.1*t
    print("All signed short-time ratios consistent with the leading terms.")
