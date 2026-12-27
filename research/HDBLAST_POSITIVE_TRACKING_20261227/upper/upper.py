"""Integrated upper bound on normalized angular error. Integer inequalities only."""
from pathlib import Path
from runpy import run_path

grid = run_path(str(Path(__file__).resolve().parents[1] / 'lower' / 'lower.py'))
rate, step, left, right = (grid[k] for k in ('RATE', 'STEP', 'LEFT', 'RIGHT'))
I, sigma, profile = (grid[k] for k in ('I', 'sigma', 'profile'))
D = 10**8  # The quantile cube root is enclosed in a cell of width 1/D.


def area(data, ticks):
    """Upper numerator and exact denominator for one branch, T = ticks/rate."""
    beta = 25*rate-352*ticks     # B = 1 - 14.08 T, in units of 1/(25 rate)
    assert beta > 0
    total = 0
    for J, f, lower, upper in data:
        # At a given time at most one edge can be receding.
        speed = max(lower.hi, upper.hi)
        if speed <= 0:
            continue
        # Enclose the root x(1+25x^2)^2 = 16 T speed / (B f.lo).
        target = 400*ticks*speed*D**5
        scale = beta*f.lo
        lo, hi = 0, D
        assert 0 < target <= scale*26**2*D**5
        while hi-lo > 1:
            k = (lo+hi)//2
            if scale*k*(D*D+25*k*k)**2 < target:
                lo = k
            else:
                hi = k
        # At the root the maximum equals B x^3(1+75x^2)/2.
        total += J.hi*beta*hi**3*(D*D + 75*hi**2)
    energy = (sigma(I(left*step))-sigma(I(right*step))).lo
    assert energy > 0
    # The same interval scale occurs in J and energy and cancels.
    return total, 50*rate*D**5*rate*energy


def main():
    assert step*rate == grid['S'] and rate == 50000
    assert left*100 == 52*rate and right*100 == 80*rate
    num, pi = grid['num'], grid['pi']
    w = num(1000, 62)*pi
    assert (num(4, 1000)*w*num(3, 4)).hi < num(165, 1000).lo
    assert (num(4, 1000)*w*w).hi < num(11).lo
    expected = {
        ('A', 5): [821, 5022, 2922], ('A', 8): [2871, 15012, 8942],
        ('B', 5): [1602, 9062, 5332], ('B', 8): [5327, 25481, 15404],
    }
    for mode in 'AB':
        data = [profile(mode, i) for i in range(left, right)]
        for ticks in (5, 8):
            a, d = area(data, ticks)
            b, e = area(data, 2*ticks)
            assert d == e
            rows = [-(-10**8*n//den) for n, den in ((a,d), (b,d), (a+b,2*d))]
            assert rows == expected[mode, ticks]
            print(mode, 'tau', f'0.{ticks*2:05d}', 'TV upper bounds in ppm',
                  *(f'{v//100}.{v%100:02d}' for v in rows))


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable Python assertions.')
    main()
