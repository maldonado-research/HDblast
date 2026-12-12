"""Check finite-interval heat bounds on the pulse, using sampled receiver histories."""
from math import atan, expm1, pi, sqrt
from pathlib import Path
import json
import runpy

import numpy as np
from scipy.integrate import cumulative_simpson, simpson
from scipy.optimize import brentq


def bounds(rate, duration):
    d = rate*duration
    # Solve the equivalent equation z + atan(z/d) = pi.
    z = brentq(lambda y: y+atan(y/d)-pi, pi/2, pi, xtol=1e-14)
    return d*d/(d*d+z*z), -expm1(-d/2)


def kernel(tail, rate):
    """Reconstruct storage and heat without using the integrated x or r histories."""
    time, a, u = tail['history'][:, [1, 2, 17]].T
    if time[0] != 0 or np.min(np.diff(time)) <= 0 or np.min(a) <= 0:
        raise ArithmeticError("Check receiver clock")
    U = a*a*u
    weight = np.exp(rate*time)
    X = sqrt(rate)*cumulative_simpson(weight*U, x=time, initial=0.)/weight
    dX = sqrt(rate)*U - rate*X
    R = rate*simpson(X**2, x=time)
    B = simpson(U**2, x=time)
    W = sqrt(rate)*simpson(X*U, x=time)
    storage = .5*X[-1]**2
    heat_limit, transfer_limit = bounds(rate, time[-1])
    checks = dict(x=abs(X[-1]/(a[-1]**2*tail['x'])-1),
                  r=abs(R/(a[-1]**4*tail['r'])-1),
                  transfer=abs((R+storage)/W-1),
                  norm=abs((R+2*storage+simpson(dX**2, x=time)/rate)/B-1))
    if not (0 < R/B < heat_limit and 0 < W/B < transfer_limit and
            max(checks.values()) < 1.e-7):
        raise ArithmeticError((checks, R/B, heat_limit, W/B, transfer_limit))
    return dict(duration=time[-1], heat=R/B, transfer=W/B, heat_limit=heat_limit,
                transfer_limit=transfer_limit, relative_errors=checks)


if __name__ == "__main__":
    pulse = runpy.run_path(str(Path(__file__).with_name("pulse.py")))
    exp, march = pulse["solver"]()
    for f in (0., 1.):
        for rate in (.01, .3, 10.):
            t = march(exp.source(f), exp.p, exp.port, 2048, -1, exp.gap, rate=rate, trace=True)
            print(json.dumps(dict(f=f, rate=rate, **kernel(t,rate)), allow_nan=False))
