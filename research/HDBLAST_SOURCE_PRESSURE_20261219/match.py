"""Match the old K=2 integral with a different pressure history. SciPy required."""
from pathlib import Path
import runpy

from scipy.optimize import brentq

calc = runpy.run_path(str(Path(__file__).with_name("independent.py")))
START = calc["START"]
TARGET = 1.0568242627433  # earlier exposure_check.py, ratio of mean fluxes
REPLAY = 1.57437641625    # cost.py, maximum material pressure rate at K=2


def comparison(step):
    data = calc["launch"](step)
    s, row = data
    lo, hi = calc["limits"](row[2])
    minimum = 3*row[2]*(hi-lo)/calc["E"]
    assert abs(minimum-.1783745417101) < 1e-12

    def trial(rate):
        measure = calc["experiment"](rate, step, data)
        ref = measure(s)[0]
        switch = brentq(lambda t: measure(t)[-1], s+.001, START, xtol=2e-13)
        vals, changed, floor, cap, alpha, slope = measure(switch)
        assert abs(slope) < 1e-15 and s < floor[0] < switch < START < cap[0]
        ratios = [v/r for v, r in zip(vals, ref, strict=True)]
        return *ratios, switch, changed[1], alpha

    matched = brentq(lambda rate: trial(rate)[0]-TARGET, 1., 2., xtol=2e-13)
    first = trial(matched)
    second = trial(REPLAY)
    assert abs(first[0]-TARGET) < 1e-13
    assert minimum <= matched < REPLAY and second[0] > first[0] and second[1] < first[1]
    print('P, mean flux ratio, closing density and yield ratios, turn age, turn label, opening fraction')
    for pressure, row in ((matched, first), (REPLAY, second)):
        print(*(f'{v:.13g}' for v in (pressure, *row)))
    print('reduction of peak pressure rate', 1-matched/REPLAY)
    return matched, *first, *second


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    coarse, fine = comparison(.125), comparison(.0625)
    drift = max(abs(a-b) for a,b in zip(coarse, fine, strict=True))
    print('largest absolute step change', drift)
    assert drift < 1e-10
