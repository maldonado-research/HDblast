"""Independent expanding-branch check for the stationary emitter and passive wall.

Run python3 -IB crosscheck.py with SciPy. Use the retarded clock up to
the last ray and wall time thereafter. Stop at H=0.01, N=95 or t=450.
The longest connected interval is measured only over this integration.
"""
from dataclasses import dataclass
from math import exp, pi, sin, sqrt, tanh

from scipy.integrate import solve_ivp

RADIUS = 1.8
CORE = sqrt(1 + RADIUS**2)
G = sqrt(10)
DEPTH, WIDTH, DECAY = .039, .03, .05


@dataclass(frozen=True)
class Result:
    start_t: float
    start_n: float
    end_t: float
    end_n: float
    stop_t: float
    stop_w: float
    stop_h: float
    count: int
    censored: bool
    budget_error: float

    @property
    def gain(self):
        return self.end_n - self.start_n


def integrate(tau, eta=1., fine=False):
    """Use b for the source and u = F / sqrt(gamma) for the receiver."""
    if tau < 0 or not 0 <= eta <= 1:
        raise ValueError("Invalid relaxation time or drive")
    # The first component integrates t during the pulse and w thereafter.
    # The last tracks the continuity equation separately from the fields.
    y = [0., 0., 0., 0., 0., 0., sqrt(CORE**2 - 8/RADIUS**2), 0.]
    crossings = []
    error = 0.
    for left, right in ((0., .02), (.02, .78), (.78, .8), (.8, None)):
        live = right is not None

        def evaluate(s, state):
            clock, n, phi, v, r, u, b, budget = state
            ramp = max(0., min(1., s/.02, (.8-s)/.02)) if live else 0.
            window = .96 * sin(.5*pi*ramp)**2
            # From m = e^2 (a^2 - b^2) and dm/dw = -P
            db = window * b * (CORE-b) * (4*b-2*CORE+1/CORE) / RADIUS
            z = exp(-n)/2
            bulk = RADIUS**2 * (CORE**2 - b*b) * z**4
            p = tanh(phi/WIDTH)
            rho = r + DEPTH*p*p + (v*v + tau*u*u)/2
            excess = rho*(2+rho)
            h = sqrt(excess + bulk - z*z)
            wd = z/(1+rho+h)
            drive = RADIUS * wd * sqrt(b*db*z**3)
            acceleration = excess - bulk - (1+rho)*(3*v*v+4*r) - drive**2
            target = 2*eta*drive - G*v
            if tau == 0:
                u = target
            du = (target-u)/tau if tau else 0.
            dv = G*u - (3*h + DECAY)*v - 2*(DEPTH/WIDTH)*p*(1-p*p)
            dr = (eta*drive-u)**2 + (1-eta**2)*drive**2 + DECAY*v*v - 4*h*r
            dbudget = drive**2 - h*(3*v*v+4*r)
            if live:
                rhs = (1/wd, h/wd, v/wd, dv/wd, dr/wd, du/wd, db, dbudget/wd)
            else:
                rhs = (wd, h, v, dv, dr, du, 0., dbudget)
            return rhs, acceleration, h, abs(budget-rho)

        def rhs(s, state):
            return evaluate(s, state)[0]

        def crossing(s, state):
            return evaluate(s, state)[1]

        def cap(s, state):
            return state[1]-95

        def slow(s, state):
            return evaluate(s, state)[2]-.01

        cap.terminal = slow.terminal = True
        if live:
            bounds = left, right
        else:
            bounds = y[0], 450.
            y[0] = left
        sol = solve_ivp(rhs, bounds, y, method="DOP853",
                        atol=2e-16 if fine else 2e-14,
                        rtol=3e-13 if fine else 3e-11,
                        max_step=(.002 if live else .08)/(2 if fine else 1),
                        events=(crossing, cap, slow))
        if not sol.success:
            raise RuntimeError(sol.message)
        if sol.y[4].min() < -1e-14 or sol.y[6].max() >= CORE:
            raise ArithmeticError("Negative bath or depleted source")
        for s, state in zip(sol.t, sol.y.T):
            error = max(error, evaluate(s, state)[3])
        for s, state in zip(sol.t_events[0], sol.y_events[0]):
            crossings.append((state[0] if live else s, state[1]))
        y = sol.y[:, -1]
        if sol.status == 1:
            break

    t, w = (y[0], sol.t[-1]) if live else (sol.t[-1], y[0])
    _, acceleration, h, _ = evaluate(sol.t[-1], y)
    # Initially decelerating. A final unmatched start gives a lower bound.
    censored = len(crossings) % 2 == 1
    if censored != (acceleration > 0):
        raise ArithmeticError("Crossing parity disagrees with the final acceleration")
    if censored:
        crossings.append((t, y[1]))
    start, end = max(zip(crossings[::2], crossings[1::2]),
                     key=lambda pair: pair[1][1]-pair[0][1],
                     default=((0., 0.), (0., 0.)))
    return Result(*start, *end, t, w, h, len(crossings)//2,
                  censored and end == crossings[-1], error)


def check():
    print("tau gain t_start t_end t_stop w_stop H_stop count budget_error gain_change")
    from pathlib import Path
    import csv
    with Path(__file__).with_name('response.csv').open(newline='') as table:
        saved = {float(r['tau']):float(r['gain']) for r in csv.DictReader(table)
                 if float(r['eta'])==1.}
    for tau in (0., .00343, .01, .0116913, .0116915, .05, .1, .2, .5, 1.):
        rough = integrate(tau)
        row = integrate(tau, fine=True)
        change = abs(row.gain - rough.gain)
        if (row.censored or row.count != rough.count or change > 1e-7
                or abs(row.gain-saved[tau])>1e-6 or row.budget_error > 1e-11
                or (tau == .0116913 and min(row.gain, rough.gain) <= 60)
                or (tau == .0116915 and max(row.gain, rough.gain) >= 60)):
            raise ArithmeticError(f"Check failed at tau={tau}")
        print(f"{tau:g} {row.gain:.10f} {row.start_t:.8f} {row.end_t:.8f} "
              f"{row.stop_t:.8f} {row.stop_w:.8f} {row.stop_h:.8f} "
              f"{row.count} {row.budget_error:.2e} {change:.2e}", flush=True)


if __name__ == "__main__":
    check()
