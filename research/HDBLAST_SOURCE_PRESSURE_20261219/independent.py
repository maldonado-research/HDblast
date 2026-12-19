"""Finite exposure with a rate limit on surface pressure. Requires SciPy.

Integrate the wall's proper age directly. Follow the first inward ray, find the
moving pressure boundaries by events, then examine schedules with one switch to
rising pressure. The numerical search is confined to this family.
"""
from math import sqrt

from scipy.integrate import solve_ivp
from scipy.optimize import brentq

E, B = 1.8, 9/8
A = sqrt(1 + E*E)
C = 2*A - 1/A
START, END = 3.671418026706, 4.671418026706
Z0 = .40539201703575862
EPS = 1e-15


def limits(b):
    cap = (A-b)/(2*E)
    return cap*(C/b - 1)/3, cap


def equations(row, mode, rate):
    z, x, b, u, p, Y, heat, work, sensor = row
    floor, cap = limits(b)
    mass = E**2*(A*A - b*b)
    H = (x*x - 1 - z*z + mass*z**4)/(2*x)
    du = b*z/x
    if mode in ('full', 'launch'):
        p = cap
    if mode == 'off':
        p = floor
    db = 6*b*(p-floor)*du
    dp = {'launch': -db/(2*E), 'full': -db/(2*E),
          'off': 0., 'down': -rate*du, 'up': rate*du}[mode]
    gain = E**2*b*db/x
    # The last component starts as inverse radius along the incoming ray.
    # After its arrival it integrates the incident flux in 1e-6 units.
    sensor_rate = ((1 + sensor**2 - mass*sensor**4)*z/(2*x)
                   if mode == 'launch' else 1e6*z**4*gain)
    return (-H*z, 2*(B**2-1)-2*(x-B)**2-z*z, db, du, dp, gain,
            z*gain, H*z*Y, sensor_rate)


def track(age, end, row, mode, rate, step):
    def hit(t, v):
        floor, cap = limits(v[2])
        if mode == 'launch':
            return 1/E-v[8]
        if mode == 'down':
            return (v[4]-floor).real
        if mode == 'up':
            return (cap-v[4]).real
        return 1.

    hit.terminal = True
    res = solve_ivp(lambda t, v: equations(v, mode, rate), (age, end), row,
                    method='DOP853', events=hit, max_step=step, rtol=5e-14, atol=1e-16)
    assert res.success
    for v in res.y.T.real:
        z, x, b, _, p, Y, heat, work, _ = v
        floor, cap = limits(b)
        assert floor-1e-12 <= p <= cap+1e-12
        assert abs(z*Y - heat + work) < 2e-12
        H = sqrt((B+Y*z**4)**2 - 1 - z*z + E**2*(A*A-b*b)*z**4)
        assert abs(x-B-Y*z**4-H) < 3e-12
    return res.t[-1], res.y[:, -1].copy(), res.status == 1


def launch(step):
    b0 = sqrt(A*A-8/E**2)
    x0 = B + sqrt(B*B-1-Z0**2+8*Z0**4)
    row = (Z0, x0, b0, 0., limits(b0)[1], 0., 0., 0., Z0)
    s, seed, hit = track(0., START, row, 'launch', 0., step)
    assert hit and abs(seed[3]-.50490940702548449) < 1e-12
    assert abs(s-2.2377428738681) < 1e-11
    seed[8] = 0.
    return s, seed


def experiment(rate, step, seed_data):
    s, seed = seed_data
    b0 = seed[2]
    assert rate >= 3*b0*(limits(b0)[1]-limits(b0)[0])/E - 1e-13

    def measure(switch):
        assert s <= switch <= START
        row = seed.copy()
        age, mode = s, 'down'
        floor, cap = None, None
        for i, end in enumerate((switch, START, END)):
            while age < end:
                age, row, hit = track(age, end, row, mode, rate, step)
                if hit and mode == 'down':
                    floor = age, row[3]
                    mode = 'off'
                elif hit and mode == 'up':
                    cap = age, row[3].real
                    mode = 'full'
            if i == 0:
                mode = 'up' if switch > s else 'full'
                # Delaying the switch by dt changes p by -factor * dt.
                # The cap event needs no time shift for b, z, x or flux
                # since these rates coincide just before and after it.
                factor = (2 if floor is None else 1)*rate*row[2]*row[0]/row[1]
                changed = age, row[3], row[4]
                row = row.astype(complex)
                row[4] += EPS*1j
            if i == 1:
                lo, hi = limits(row[2])
                opening = ((row[4]-lo)/(hi-lo)).real
                row[8] = 0.
        signal = 1e-6*row[8]/(END-START)
        result = signal.real, (row[0]**4*row[5]).real, row[5].real
        return result, changed, floor, cap, opening, -factor*signal.imag/EPS

    return measure


def survey(step):
    seed = launch(step)
    s, start_row = seed
    b = start_row[2]
    minimum = 3*b*(limits(b)[1]-limits(b)[0])/E

    def grazing(rate):
        floor, _, hit = track(s, START, start_row, 'down', rate, step)
        assert hit
        return experiment(rate, step, seed)(floor)[-1]

    root = brentq(grazing, .70, .90, xtol=5e-14)
    print('rate at contact', root)
    print('P, switch age, switch u, opening fraction, cap age, '
          'flux ratio, closing density ratio, closing yield ratio')
    result = [root]
    for rate in (minimum, .2, .25, .5, root, 1., 2., 4.):
        measure = experiment(rate, step, seed)
        ref = measure(s)[0]
        assert abs(ref[0]-8.39788543331e-7) < 2e-18

        def slope(t):
            return measure(t)[-1]

        best = brentq(slope, s+.001, START, xtol=1e-13)
        vals, changed, floor, cap, opening, derivative = measure(best)
        assert abs(derivative) < 1e-16
        assert 0 < opening < 1 and START < cap[0] < END
        if rate < root:
            assert floor is None
        if rate > root:
            assert s < floor[0] < best
        if rate == root:
            touch = track(s, START, start_row, 'down', rate, step)[0]
            assert abs(touch-best) < 1e-10
        for t in (best-.0005, best+.0005):
            delta = 1e-6
            left = measure(t-delta)[0][0]
            right = measure(t+delta)[0][0]
            assert abs((right-left)/(2*delta)-slope(t)) < 1e-13
            assert slope(t)*(best-t) > 0 and max(left, right) < vals[0]
        ratios = [v/r for v, r in zip(vals, ref, strict=True)]
        assert ratios[0] > 1 > max(ratios[1:])
        line = [rate, *changed[:2], opening, cap[0], *ratios]
        result.extend(line)
        print(*(f'{v:.13g}' for v in line))
    return result


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    coarse, fine = survey(.125), survey(.0625)
    worst = max(abs(a-b) for a, b in zip(coarse, fine, strict=True))
    print('largest absolute step change', worst)
    assert worst < 1e-10
