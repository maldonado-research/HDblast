"""Solve the two-sided pulse with a moving pair threshold in the donor clock."""
import argparse
from dataclasses import replace
import json
from math import exp, hypot, log, sinh, sqrt
from pathlib import Path
import runpy

import numpy as np
from scipy.integrate import solve_ivp


def previous(research):
    return runpy.run_path(str(research / "HDBLAST_PULSE_STORAGE_20261212/field/check.py"))


def pair_pulse(field, launch, ratio, q, fine=False, depth=None, depletion=False):
    """Invert the kinematics for fixed q. Split the ODE at every carrier band exit/entry."""
    p = field['Parameters'](momentum=q)
    source, duration, r0, alpha0, front, mu0 = launch
    rest0 = source(0.)[0]
    # Last four states integrate the bulk mass, delivered and diverted energy, and live count.
    y0 = [front['a'], front['H'], 0., 0., 0., 0., r0, alpha0, front['tau'], mu0, 0., 0., 0.]

    def ray(s, y):
        a, h, phi, u, b, r, radius, alpha = y[:8]
        if phi >= p.width:
            raise ArithmeticError("Use the full mass shoulder for an early crest")
        rest, power = source(s)
        v = sqrt(1+radius**2)*sinh(alpha+log(rest/rest0))
        beta = sqrt(1+radius**2+v*v)
        bs = beta+v-2*rest/radius**2
        mu = 4*rest*(beta-rest/radius**2)
        e = p.potential(phi)[0]+u*u/2+b+r
        g = bs/(a*(1+e+h))
        mass = exp(-p.coupling*phi)
        particle = hypot(mass, 4.7*q/a)
        k = ratio*particle/g
        return k, g, particle, power, mu, bs, v, beta, rest, e, mass

    def lower(s, y):
        return ray(s, y)[0]-1

    def upper(s, y):
        return ray(s, y)[0]-4

    lower.terminal = upper.terminal = True
    lo = 0.
    z = y0
    initial = ray(lo, z)[0]
    state = -1 if initial < 1 else (1 if initial > 4 else 0)
    segments = []
    while lo < duration:
        lower.direction = 1 if state == -1 else -1
        upper.direction = -1 if state == 1 else 1
        diverted = float(state != 0)
        species = replace(p, direct=diverted)

        def rhs(s, y):
            a, radius = y[0], y[6]
            _, g, particle, power, mu, bs, v, beta, rest, _, _ = ray(s, y)
            w = 2*power*g
            loss = diverted
            if depth is not None and state == 0:
                optical = depth*(4.7*q/a)/particle
                loss = 1/(1+optical) if depletion else exp(-optical)
            active = species if loss == diverted else replace(species, direct=loss)
            mat = field['material'](active, y, mu, w*g/a**3)
            return [*(np.array(mat)/g), v, -radius*beta/(1+radius**2)-2*rest/radius**3,
                    1/g, -4*power*bs, w, w*loss, (1-loss)*w/particle-p.decay*y[-1]/g]

        sol = solve_ivp(rhs, (lo, duration), z, method="DOP853", rtol=4e-13 if fine else 1e-11,
                        atol=8e-16 if fine else 2e-14, max_step=duration/(512 if fine else 192),
                        dense_output=True, events=(lower, upper))
        if not sol.success or sol.t[-1] <= lo or len(segments) > 20:
            raise ArithmeticError('Unresolved band switch')
        segments.append((state, sol))
        lo, z = sol.t[-1], sol.y[:, -1]
        state = 0 if state else (-1 if len(sol.t_events[0]) else 1)

    def evaluate(s):
        for index, (mode, segment) in enumerate(segments):
            if s <= segment.t[-1] or index == len(segments)-1:
                y = segment.sol(s)
                return mode, y, ray(s, y)
        raise ArithmeticError('Missing segment')

    check = count = 0.
    gap = gmin = float("inf")
    windows = []
    for mode, segment in segments:
        end = segment.t[-1]
        windows.append(dict(mode=mode, start=segment.t[0], end=end,
                            fraction=(segment.y[10, -1]-segment.y[10, 0])/z[10]))
        grid = np.linspace(segment.t[0], end, max(32, int(1024*(end-segment.t[0])/duration)))
        for s, y in zip(grid, segment.sol(grid).T):
            k, g, particle, power, mu, bs, v, _, _, e, _ = ray(s, y)
            a, h, b, R = y[0], y[1], y[4], y[6]
            if (mode == 0 and not 1-1e-10 <= k <= 4+1e-10 or mode == 1 and k < 4-1e-10
                    or mode == -1 and k > 1+1e-10 or min(1+R**2-mu/R**2, g, bs, a-R) <= 0):
                raise ArithmeticError('Mode or geometry mismatch')
            gap, gmin = min(gap, a-R), min(gmin, g)
            check = max(check, abs(y[9]-mu), abs(a**4*(h*h+a**-2-e*(2+e))-mu))
            count = max(count, abs(b*a**3-y[12]*particle))
    if check > 2e-8 or count > 1e-9:
        raise ArithmeticError("Energy or particle ledger failed")
    _, _, _, _, mu, _, v, *_ = ray(duration, z)
    pulse = dict(windows=windows, min_gap=gap, min_g=gmin, mu=mu, donor_speed=v,
                 duration=duration, tail_clock=z[8], delivered=z[10], prompt_fraction=z[11]/z[10],
                 scaled_live_number=z[12], mass_residual=check, count_residual=count)
    return pulse, z[:6], evaluate


def evolve(field, launch, ratio, q, fine, depth=None, depletion=False):
    pulse, y, evaluate = pair_pulse(field, launch, ratio, q, fine, depth, depletion)
    p = field["Parameters"](momentum=q)
    mu = pulse['mu']
    row = dict(ratio=ratio, q=q, pulse=pulse, tail=field["record"](y, p, mu, 0.))
    if y[3] <= 0:
        raise ArithmeticError("Separate reversal during illumination")
    passage, after = field["enter"](y, p, mu, fine)
    row.update(passage)
    if not passage["entered"]:
        row["status"] = "first_ascent_failed"
        return row, evaluate
    coast, _ = field["initial_coast"](after, passage["exit"]["t"], p, mu, fine)
    row.update(coast)
    if 'bounce' not in coast or 'cut' in coast or 'maximum' in coast:
        raise ArithmeticError("Unexpected coast")
    row["status"] = "expanding_at_25"
    amin = row['bounce']['a']
    emax = row['tail']['e']*(row['tail']['a']/amin)**6
    bound = sqrt(row['tail']['a']**2*emax*(2+emax)+mu/amin**2-1)
    if bound >= -pulse['donor_speed']:
        raise ArithmeticError("Recheck donor ordering")
    row['receiver_infall_bound'] = bound
    return row, evaluate


def calculate(research):
    field = previous(research)
    out = {}
    for name in ('center', 'half_positive'):
        launch = field['prepare'](research, name)
        rows = []
        for ratio, q in ((4.18, .005), (4.18, .010), (4.18, .015),
                         (4.2, .005), (4.2, .010), (4.2, .015)):
            a, _ = evolve(field, launch, ratio, q, False)
            b, _ = evolve(field, launch, ratio, q, True)
            err = max(abs(a[k][v]-b[k][v]) for k in ('tail', 'exit', 'crest', 'bounce', 'last')
                      if k in b for v in ('a', 'H', 'e', 't', 'phi', 'u'))
            w1, w2 = [r['pulse']['windows'] for r in (a, b)]
            err = max(err, abs(a['pulse']['prompt_fraction']-b['pulse']['prompt_fraction']),
                      max(abs(i['end']-j['end']) for i, j in zip(w1, w2, strict=True)))
            if (a['status'] != b['status'] or err > 1e-7
                    or [w['mode'] for w in w1] != [w['mode'] for w in w2]):
                raise ArithmeticError("Refine switch resolution")
            b['refinement_max_absolute'] = err
            rows.append(b)
        out[name] = rows
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--research", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(calculate(args.research), indent=2, sort_keys=True, allow_nan=False)+"\n")
