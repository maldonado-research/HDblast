"""Finite S^3 pair channels on a static half-cylinder.  See symmetry.md."""
import csv
import math
from pathlib import Path
import sys


B = 0.1                      # kappa / M
LAMBDA = 4.0                 # RM times sin of the opening half-angle
RADII = (2, 3, 3.5, 4, 6, 8, 10, 20, 40, 80, 160, 320, 640, 1280, 2560, 5120, 10240)


def nodes(n):
    """Open Fejer type I rule on theta in (0, pi/2), with u = sin(theta)^2."""
    for j in range(n):
        a = (j + 0.5) * math.pi / n
        w = 1.0 - math.fsum(2 * math.cos(2*k*a) / (4*k*k - 1)
                           for k in range(1, n//2 + 1))
        theta = math.pi * (1 - math.cos(a)) / 4
        yield (math.sin(theta)**2, math.cos(theta)**2,
               w * math.pi * math.sin(2*theta) / (2*n))


def leg(p_squared):
    return math.sqrt(p_squared) / (p_squared + B**2)


def weight(grid, t, cut=None):
    """J(t), or its energy in the two legs above the single-leg energy cut."""
    a = t if cut is None else max(t, cut)
    span = 1 - t - a
    if span <= 0:
        return 0.0

    def integrand(u, v, w):
        # Form x - t and 1 - x - t without subtracting nearby numbers.
        left = (a - t) + span * u
        right = span * v
        factor = 1.0 if cut is None else 2 * (left + t)
        return (factor * w * leg(left * (left + 2*t))
                * leg(right * (right + 2*t)))

    return span * math.fsum(integrand(*node) for node in grid)


def radial_exact():
    return ((1 + 2*B**2) * math.log1p(1/B**2) - 2*B * math.atan(1/B)) / (1 + 4*B**2)


def max_l(rho):
    """Largest open degree.  A channel at threshold carries zero weight."""
    n = 1
    while 4 * n * (n + 2) < rho**2:
        n += 1
    return n - 1


def finite(grid, rho):
    channels = [(n*n, math.sqrt(n*n - 1) / rho) for n in range(1, max_l(rho) + 2)]
    total = math.fsum(deg * weight(grid, t) for deg, t in channels)
    radial = weight(grid, 0.) / total
    sin_angle = min(1., LAMBDA / rho)
    cap = math.fsum(deg * weight(grid, t, t/sin_angle) for deg, t in channels) / total
    assert 0 < radial <= cap + 1e-14 <= 1 + 1e-12
    if rho <= LAMBDA:
        assert abs(cap - 1.) < 1e-13
    gap = 1.
    if len(channels) > 1:
        t1 = channels[1][1]
        q = t1 / (1 - t1)
        gap = q*q / (1 + math.sqrt(1 - q*q))
        assert radial < 1
    else:
        assert radial == 1
    return dict(RM=rho, lmax=len(channels)-1, sum_over_RM3=total/rho**3,
                radial=radial, scaled_radial=radial*rho**3, gap=gap,
                cap=cap, scaled_cap=cap*rho**3)


def limits(grid):
    integral = math.fsum(w * u**2 * weight(grid, u/2) for u, _, w in grid) / 8
    cap = math.fsum(n*n * weight(grid, 0., math.sqrt(n*n-1)/LAMBDA)
                    for n in range(1, math.ceil(math.sqrt(1 + LAMBDA**2))))
    edge = math.fsum(w*u**4*leg(u*u)*leg(v*v) for u, v, w in grid)
    flat_cap = 2*edge*LAMBDA**3 / (3*integral)
    return integral, radial_exact()/integral, cap/integral, flat_cap


def check():
    coarse, fine = (tuple(nodes(n)) for n in (64, 128))
    assert abs(weight(fine, 0.) - radial_exact()) < 1e-11
    assert max_l(3.46) == 0 and max_l(3.47) == 1
    # Endpoint behavior at an opening threshold.
    epsilon = 1e-8
    check_j = weight(fine, (1-epsilon)/2) * 8*B**4 / (math.pi * epsilon**2)
    assert abs(check_j - 1) < 2e-6
    rows = [finite(fine, rho) for rho in RADII]
    low, high = limits(coarse), limits(fine)
    errors = [abs(a/b - 1) for a, b in zip(low, high)]
    for row in rows:
        other = finite(coarse, row['RM'])
        errors.extend(abs(other[k]/row[k] - 1) for k in row if row[k])
    print('Z_h, scaled radial limit, scaled cap limits (cylinder, continuum)', *high)
    print('limiting relative excess in cap', high[2]/high[3] - 1)
    print('maximum relative change on doubling nodes', max(errors))
    print('largest RM', rows[-1])
    assert max(errors) < 1e-11
    for key, value in zip(('sum_over_RM3', 'scaled_radial', 'scaled_cap'), high):
        assert abs(rows[-1][key]/value - 1) < 1e-4
    assert abs(rows[-1]['gap'] * RADII[-1]**2 - 1.5) < 0.005
    return rows


def main():
    if not __debug__:
        raise SystemExit('Keep assertions enabled')
    rows = check()
    if len(sys.argv) == 2:
        with Path(sys.argv[1]).open('x', newline='') as handle:
            out = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator='\n')
            out.writeheader()
            out.writerows(rows)
    elif len(sys.argv) == 1:
        with Path(__file__).with_suffix('.csv').open(newline='') as handle:
            saved = list(csv.DictReader(handle))
        for row, old in zip(rows, saved, strict=True):
            assert row.keys() == old.keys()
            for k, value in row.items():
                assert math.isclose(value, float(old[k]), rel_tol=1e-10)
    else:
        raise SystemExit('usage: python3 -IB symmetry.py [new.csv]')


if __name__ == '__main__':
    main()
