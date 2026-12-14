"""Evolve the archived delay model from contact to two candidate matching slices.

n = log(a/a_contact), not log(a/a_bounce).  Units are those of dynamic.py.
The Hubble rate and the bulk mass are evolved through both slices. No projection
onto a spatially flat solution is made here.
"""
from importlib.util import module_from_spec, spec_from_file_location
from math import exp, isclose
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicHermiteSpline

HERE = Path(__file__).resolve().parent
previous = HERE.parent / "HDBLAST_SHELL_SPECTRUM_20261214"
spec = spec_from_file_location("descent", previous / "dynamic.py")
descent = module_from_spec(spec)
spec.loader.exec_module(descent)
line = descent.line
R = -0.3
CASES = ("0-16384", "1-16384")
MODELS = ((.03, .01), (.02, .01), (.02, .03), (.02, .1), (.02, .3))


def _bounce(x, y):
    return y[1]


def _first(x, y):
    return y[0] - 6


def _last(x, y):
    return y[0] - 7


_last.terminal = True


def _slice(line,case, m, g, n, y):
    """Report positive densities and independently check the Friedmann constraint."""
    value, H, p, u, X, mass, E, t, G, fluid = map(float, y)
    assert abs(value - n) < 1.e-10
    a = line.a0 * exp(n)
    channel = X * exp(-4 * n)
    d = mass / a**4
    e = line.potential(p, m)[0] + .5*u*u + channel + fluid
    assert min(H, u, d, channel, fluid) > 0 and p > line.D + line.W
    assert abs(e - E) < 1.e-10
    assert abs(H*H + a**-2 - e*(2+e) - d) < 1.e-10
    return dict(case=case, m=m, g=g, n=n, p=p, u=u, fluid=fluid,
                channel=channel, d=d, H=H, a=a)


def _contract(x, y):
    return y[0] + .5


_contract.terminal = True
_contract.direction = -1


def track(case, m, g, fine, model=line, monitor=False):
    """Apply the method of steps in conformal time through n=7.

    Use the original pulse and the full outgoing amplitude A = alpha*u - back,
    with back = R*A_delayed. Store X = alpha**4 * channel so that its derivative
    with respect to the conformal clock is A**2 - back**2. This avoids recovering
    a tiny channel density by subtracting two much larger densities.
    """
    line = model
    pre, drive = line.pulse(case, fine)
    cutoff = pre[7, -1]
    y = np.r_[pre[:, -1], 0.]
    y[4] *= exp(4*y[0])
    y[7] = line.inputs[case]["incident"][-1][0]
    assert abs(y[4] - y[8]) < 1.e-10
    scale = 2 if fine else 1
    split = max(.05, cutoff+.04) if line.Z != 1 else .05
    grids = (pre[7], np.linspace(cutoff, split, 1000*scale+1),
             np.linspace(split, line.DELAY, 2000*scale+1))
    limits = (cutoff/160, .00025, .024)
    old = [None]*3
    stops = (_bounce, _first, _last) + ((_contract,) if monitor else ())
    events = [[] for event in stops]
    defect = 0.
    for k in range(25):
        current = []
        for i, (nodes, limit) in enumerate(zip(grids, limits)):
            # Split off each input image, including the jump in drive at cutoff.
            if not k and not i:
                states = pre
                hit = False
            else:
                def rate(x, state):
                    n, H, p, u, X, mass, E, t, G, fluid = state
                    alpha = exp(n)
                    back = R*float(old[i](x)) if k else 0.
                    total = X/alpha**4 + fluid
                    q = line.rhs((n, H, p, u, total, mass, E, t, G), m, back=back)
                    x = min(max((p-line.D)/line.W, 0.), 1.)
                    damp = g*x*x*(3-2*x)*u
                    power = (alpha*u - back)**2
                    return (alpha*H, alpha*q[1], alpha*u, alpha*(q[3] - damp),
                            line.Z*(power - back**2), alpha*q[5], alpha*q[6], alpha,
                            line.Z*power, alpha*(damp*u - 4*H*fluid))

                sol = solve_ivp(rate, (nodes[0], nodes[-1]), y, method="DOP853",
                                dense_output=True, events=stops,
                                rtol=2.e-12 if fine else 2.e-10,
                                atol=2.e-15 if fine else 2.e-13,
                                max_step=limit/scale)
                assert sol.success, (k,i,y)
                if monitor and len(sol.t_events[3]):
                    final = sol.y[:, -1]
                    assert abs(final[0]+.5)<1e-10 and final[1]<0
                    assert len(sol.t_events[2]) == 0
                    return dict(exit_n=-.5, time=final[7], H=final[1],
                                turns=len(events[0])+len(sol.t_events[0])), []
                assert sol.y[0,-1]>-.5, (k,i,sol.y[:,-1])
                y = sol.y[:, -1]
                for bucket, points in zip(events, sol.y_events, strict=True):
                    bucket.extend(points)
                hit = sol.status == 1
                if hit:
                    nodes = np.r_[nodes[nodes < sol.t[-1] - 1.e-10], sol.t[-1]]
                states = sol.sol(nodes)
                assert min(states[4]) >= 0 and min(states[9]) >= -1.e-14
                if m == .03 and g == .01 and events[0]:
                    # Sample the hypotheses of the seed bound after the minimum.
                    bounce = events[0][0]
                    assert 4.69 < line.a0 < 4.71
                    assert .97 <= exp(bounce[0]) <= 4.61/line.a0
                    assert 0 < bounce[6] < .014
                    assert y[7]-bounce[7] < 60
                    assert bounce[2] >= .014
                    mask = states[7] >= bounce[7]
                    assert np.all(states[2, mask] >= .014)
                    assert np.all(states[1, mask] > -1.e-10)
                # The archived sampler uses the sum of both radiation components.
                states[4] = np.exp(-4*states[0])*states[4] + states[9]
            fn, _, residual, _, _ = line.record(
                nodes, states[:9], m, drive if not k and not i else 0.,
                old[i], R if k else 0.)
            defect = max(defect, residual)
            if hit:
                assert all(len(group) == 1 for group in events[:3])
                assert defect < 1.e-10, (case, m, g, defect)
                slices = [_slice(line,case, m, g, n, group[0])
                        for n, group in zip((6, 7), events[1:3], strict=True)]
                if monitor:
                    return dict(exit_n=7., time=y[7], H=y[1], turns=1), slices
                return slices
            if k or i:
                # The archived derivative of alpha*u needs the additional drag.
                x = np.clip((states[2]-line.D)/line.W, 0., 1.)
                friction = g*x*x*(3-2*x)
                correction = np.exp(2*states[0])*states[3]*friction
                fn = CubicHermiteSpline(nodes, fn(nodes), fn(nodes, 1) - correction)
            current.append(fn)
        old = current
    raise AssertionError("Matching slices not reached")


def run():
    """Check two resolutions and return the twenty fine matching records."""
    if not __debug__:
        raise SystemExit("Enable assertions")
    rows = []
    for case in CASES:
        for m, g in MODELS:
            coarse = track(case, m, g, False)
            fine = track(case, m, g, True)
            for a, b in zip(coarse, fine, strict=True):
                assert a["case"] == b["case"]
                for key in ("p", "u", "fluid", "channel", "d", "H", "a"):
                    assert isclose(a[key], b[key], rel_tol=2.e-6), (key, a, b)
            rows.extend(fine)
            print("Checked matching slices", case, m, g, flush=True)
    return rows
