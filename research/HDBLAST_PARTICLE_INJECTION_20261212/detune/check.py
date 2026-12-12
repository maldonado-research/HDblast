"""Freeze the designed carrier schedule and track a cohort for every emission stage."""
import argparse
import json
from math import exp, log, sqrt, sinh
from pathlib import Path
import runpy

import numpy as np
from scipy.integrate import solve_ivp


def replay(field, launch, program, end, error_ppm, steps, history=None):
    source, duration, r0, alpha, front, mu0 = launch
    p = field["Parameters"]()
    rest0 = source(0.)[0]
    # y = a, H, scalar, velocity, radiation, receiver time, source radius, rapidity,
    # deposited energy, independent ODE for particle energy density, prompt energy.
    y = np.array([front['a'], front['H'], 0., 0., 0., front['tau'], r0, alpha, 0., 0., 0.])
    # Comoving q^2 and e^(lambda*tau_birth) times the comoving number in M0 units.
    q2 = np.empty(4*steps+1)
    weights = np.empty_like(q2)
    n = 0
    closure = 0.
    balance = 0.
    qsq_min = float("inf")
    qsq_max = -float("inf")
    stage_signs = set()
    gap_min = float("inf")

    def material(z, extra=None):
        a, h, phi, u, r, tau = z[:6]
        if phi > p.width+p.shoulder:
            raise ArithmeticError("Excessive crest overshoot")
        if extra is not None:
            q2[n], weights[n] = extra
        stop = n + int(extra is not None)
        m = exp(-p.coupling*phi)
        energies = np.sqrt(m*m+(4.7/a)**2*q2[:stop])
        w = weights[:stop]
        scale = exp(-p.decay*tau)/a**3
        b = scale*np.sum(energies*w)
        trace = scale*m*m*np.sum(w/energies)
        e = p.height*(phi/p.width)**2*(3-2*phi/p.width)+u*u/2+b+r
        return m, b, trace, e

    def rates(z, mu, flux, converted, b, trace, e):
        a, h, phi, u, r = z[:5]
        slope = 6*p.height*phi*(1-phi/p.width)/p.width**2
        coupling = p.coupling
        force = coupling*trace
        return np.array([a*h, a**-2-2*mu/a**4-(1+e)*(3*u*u+4*b-trace+4*r)-flux,
                         u, force-slope-(3*h+p.damping)*u,
                         (1-converted)*flux+p.damping*u*u+p.decay*b-4*h*r, 1.,
                         0., 0., a**3*flux, converted*flux-h*(4*b-trace)-p.decay*b-force*u,
                         (1-converted)*a**3*flux])

    def donor(s, z, e):
        nonlocal gap_min
        a, h, R, alpha = z[0], z[1], z[6], z[7]
        rest, power = source(s)
        v = sqrt(1+R*R)*sinh(alpha+log(rest/rest0))
        beta = sqrt(1+R*R+v*v)
        mu = 4*rest*(beta-rest/R**2)
        g = (beta+v-2*rest/R**2)/(a*(1+e+h))
        gap_min = min(gap_min, a-R)
        if min(g, a-R, 1+R*R-mu/R**2) <= 0:
            raise ArithmeticError("Invalid ray geometry")
        return mu, g, 2*power*g*g/a**3, v, -R*beta/(1+R*R)-2*rest/R**3

    def verify(z, mu, b, e):
        nonlocal balance, closure
        a, h = z[:2]
        closure = max(closure, abs(a**4*(h*h+a**-2-e*(2+e))-mu))
        balance = max(balance, abs(b-z[9]))

    def stage(s, z, extra=None):
        nonlocal qsq_min, qsq_max
        m, b, trace, e = material(z, extra)
        mu, g, flux, v, acc = donor(s, z, e)
        if extra is None:
            verify(z, mu, b, e)
        # Prescribed source energy in M0 units, with power and end time held fixed.
        energy = program(s)[2][0]*(1+error_ppm*1e-6)*g/4.18
        raw = (z[0]/4.7)**2*(energy-m)*(energy+m)
        stage_signs.add(np.sign(raw))
        if extra is None:
            qsq_min, qsq_max = min(qsq_min, raw), max(qsq_max, raw)
        converted = float(raw >= 0)
        dz = rates(z, mu, flux, converted, b, trace, e)/g
        dz[6:8] = v, acc
        birth = dz[8]*converted/energy*exp(p.decay*z[5])
        return dz, max(0., raw), birth

    # RK4 on the receiver, source and the measure of newly born particles. Each
    # accepted step keeps all four comoving momenta. Temporary stages are replaced.
    dt = end/steps
    for i in range(steps):
        s = i*dt
        k1, x1, b1 = stage(s, y)
        k2, x2, b2 = stage(s+dt/2, y+k1*dt/2, (x1, b1*dt/2))
        k3, x3, b3 = stage(s+dt/2, y+k2*dt/2, (x2, b2*dt/2))
        k4, x4, b4 = stage(s+dt, y+k3*dt, (x3, b3*dt))
        y += dt/6*(k1+2*k2+2*k3+k4)
        q2[n:n+4] = x1, x2, x3, x4
        weights[n:n+4] = np.array([b1, 2*b2, 2*b3, b4])*dt/6
        n += 4
    stage(end, y)
    if len(stage_signs) != 1 or 0 in stage_signs:
        raise ArithmeticError("Split a threshold crossing during the programmed interval")

    def tail(s, z):
        _, b, trace, e = material(z)
        mu, g, flux, v, acc = donor(s, z, e)
        dz = rates(z, mu, flux, 0., b, trace, e)/g
        dz[6:8] = v, acc
        return dz

    def integrate(fun, span, z, **kw):
        sol = solve_ivp(fun, span, z, method="DOP853", rtol=1e-12, atol=1e-15, **kw)
        if not sol.success:
            raise ArithmeticError(sol.message)
        return sol

    finish = integrate(tail, (end, duration), y, max_step=duration/200)
    for s, z in zip(finish.t, finish.y.T):
        _, b, trace, e = material(z)
        mu = donor(s, z, e)[0]
        verify(z, mu, b, e)
    y = finish.y[:, -1]
    out = dict(error_ppm=error_ppm, steps=steps, signed_q2_min=qsq_min, signed_q2_max=qsq_max,
               tail_phi=y[2], tail_speed=y[3], deposited=y[8], prompt_fraction=y[10]/y[8],
               gap=gap_min)

    def rhs(t, z):
        _, b, trace, e = material(z)
        return rates(z, mu, 0., 0., b, trace, e)

    def crest(t, z):
        return z[2]-p.width

    def reversal(t, z):
        return z[3]

    reversal.direction = -1
    crest.terminal = reversal.terminal = True
    if qsq_max < 0:
        if y[2] != 0 or y[3] != 0 or y[9] != 0:
            raise ArithmeticError("Pair-free solution moved")
        out.update(status="no_pairs", event_t=0., event_phi=0.)
    else:
        if y[3] <= 0:
            raise ArithmeticError("Resolve early reversal")
        # RK stages can sample slightly above the crest before locating it. Use
        # a smooth continuation of the left-hand force for event location only.
        stop = integrate(rhs, (0., .2), y, events=(crest, reversal), max_step=5e-5)
        if history is not None:
            history.extend(zip(stop.t, stop.y[2]))
        if not stop.status:
            raise ArithmeticError("No ascent event")
        for z in stop.y.T:
            _, b, trace, e = material(z)
            verify(z, mu, b, e)
        out.update(status="crest" if len(stop.t_events[0]) else "reversal",
                   event_t=stop.t[-1], event_phi=stop.y[2, -1])
    out.update(constraint_residual=closure, energy_residual=balance)
    return out


def calculate(research):
    live = runpy.run_path(str(Path(__file__).resolve().parents[1]/"live/check.py"))
    field = live["previous"](research)
    result = {}
    for name in ("center", "half_positive"):
        launch = field["prepare"](research, name)
        design, program = live["evolve"](field, launch, 4.18, .005, True)
        first, second = design['pulse']['windows']
        if first["mode"] or second["mode"] != -1:
            raise ArithmeticError("Reference program changed")
        rows = []
        for ppm in (-20, -10, 0, 70, 80):
            a, b = [replay(field, launch, program, first['end'], ppm, steps) for steps in (1024, 2048)]
            err = max(abs(a[k]-b[k]) for k in ("event_phi", "event_t", "tail_phi", "tail_speed",
                                               "deposited", "prompt_fraction"))
            if (a['status'] != b['status'] or err > 1e-6 or b['constraint_residual'] > 1e-6
                    or b['energy_residual'] > 1e-8):
                raise ArithmeticError("Resolution or constraint failure")
            if ppm == 0:
                b['control_error'] = max(abs(b['event_t']-design['crest']['t']),
                                         abs(b['tail_phi']-design['tail']['phi']))
                if b['control_error'] > 1e-7:
                    raise ArithmeticError("Programmed control differs from design")
            b['refinement_max_absolute'] = err
            rows.append(b)
        result[name] = rows
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--research", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(calculate(args.research), indent=2, sort_keys=True, allow_nan=False)+"\n")
