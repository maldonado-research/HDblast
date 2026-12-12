"""Calibrate a smooth local coupling against the ideal ascending, matched wall."""
import argparse
import json
from math import exp, log, sinh, sqrt
from pathlib import Path
import runpy

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import roots_legendre


CORE = .1
L_MIN, L_MAX = .1, 1e4
SELECTION = (95., 69.)


def ideal(launch, p, fine):
    """Advance with the mismatched power set to zero, evolving K=u²/2."""
    src, end, r0, alpha0, front, mu0 = launch
    if src.fraction != .5:
        raise ValueError("Source normalization differs")
    init = [front["a"], front["H"], 0., 0., 0., r0, alpha0, front["tau"], mu0, 0., 0., 0.]

    def ray(z, y):
        a, h, phi, k, rad, radius, alpha = y[:7]
        osc = src.state(end*z*z)
        energy = .5*src.energy*(1+osc@osc)
        signal = -src.g@osc[2:]
        speed = sqrt(1+radius**2)*sinh(alpha+log(energy/src.energy))
        beta = sqrt(1+radius**2+speed**2)
        mass = 4*energy*(beta-energy/radius**2)
        bs = beta+speed-2*energy/radius**2
        v, slope = p.potential(phi)[:2]
        e = k+rad+v
        g = bs/(a*(1+e+h))
        j = g*sqrt(src.energy/a**3)*signal
        return mass, energy, speed, beta, g, j, v, slope, e, bs, .5*src.energy*signal**2

    def rhs(z, y):
        a, h, phi, k, rad, radius = y[:6]
        mass, energy, speed, beta, g, j, v, slope, e, bs, power = ray(z, y)
        # Trial stages can step just outside the physical half line at first light.
        u = sqrt(2*max(0., k))
        ds = 2*end*z
        dt = ds/g
        force = j*j-2*(3*h+p.damping)*k-slope*u
        work = -3*h*a**3*(k-v+rad/3)
        return [dt*a*h, dt*(a**-2-2*mass/a**4-(1+e)*(6*k+4*rad)-j*j),
                dt*u, dt*force, dt*(2*p.damping*k-4*h*rad),
                ds*speed, ds*(-radius*beta/(1+radius**2)-2*energy/radius**3), dt,
                -4*ds*power*bs, 2*ds*power*g, dt*2*p.damping*k*a**3, dt*work]

    sol = solve_ivp(rhs, (0., 1.), init, dense_output=True, method="DOP853",
                    max_step=1/(640 if fine else 320), rtol=5e-13 if fine else 3e-12,
                    atol=1e-18 if fine else 1e-16)
    if not sol.success or min(sol.y[3]) < 0:
        raise ArithmeticError("Ideal ascending trajectory failed")

    # Quadrature uses donor time s=end*z² to resolve the first-light power laws.
    nodes, weights = roots_legendre(384 if fine else 192)
    z = (1+nodes)/2
    states = sol.sol(z)
    a, h, phi, k, rad, radius, _, _, ledger, received, _, work = states
    mu, _, _, _, g, j, _, _, e, bs, _ = np.array([ray(t,y) for t,y in zip(z,states.T)]).T
    mass_error = max(max(abs(mu-ledger)), max(abs(a**4*(h*h+a**-2-e*(2+e))-mu)))
    energy_error = max(abs(a**3*e-received-work))
    if (min(min(a-radius), min(g), min(bs), min(1+radius**2-mu/radius**2)) <= 0
            or min(k) <= 0 or min(j) <= 0 or max(phi) >= p.width or
            mass_error > 1e-8 or energy_error > 1e-9):
        raise ArithmeticError("Check physical branch and ledgers")
    aT, hT, phiT, kT, rT, _, _, tauT, muT, W, damping, _ = sol.y[:, -1]
    vT = p.potential(phiT)[0]
    if not 0 < phiT < p.width:
        raise ArithmeticError("Solution left the intended ascending branch")
    measure = weights*end*z*a**3/(W*g)
    error = abs(np.sum(measure*j*j)-1.)
    if error > 1e-10:
        raise ArithmeticError("Quadrature and delivery ledger disagree")
    g0 = ray(0., init)[4]
    onset = g0**2*sqrt(src.energy/front["a"]**3)*(src.g@(-src.matrix@src.y0)[2:])
    scale = sqrt(1.5)*(.4*sqrt(2/3)*onset*1.e6)**.2
    rec = dict(a=aT, H=hT, phi=phiT, velocity=sqrt(2*kT), r=rT, V=vT, mu=muT,
               density=vT+kT+rT, tau=tauT, received=W, damping=damping, prompt=0.,
               potential_share=vT/(vT+kT+rT), onset=onset, onset_scale=scale,
               quadrature_error=error, mass_error=mass_error, energy_error=energy_error)
    return rec, (1.e6*phi, np.sqrt(2*k), j, measure)


def fit(curves):
    """Eliminate the linear gain exactly at each trial L. Search all sampled slope changes."""
    def basis(x, u, scale):
        return u*(x*x+CORE**2)**(-.1)/(1+(x/scale)**2)

    def evaluate(gain, scale):
        residual = {name:float(np.sum(w*(j-gain*basis(x,u,scale))**2))
                    for name, (x, u, j, w) in curves.items()}
        return dict(gain=gain, scale=scale, mismatch=residual, mean=sum(residual.values())/len(residual))

    def calibrate(names):
        x, u, j, w = np.hstack([np.array(curves[name]) for name in names])

        def projected(q):
            scale = exp(q)
            b = basis(x, u, scale)
            gain = np.sum(w*j*b)/np.sum(w*b*b)
            residual = j-gain*b
            slope = -2*gain*np.sum(w*residual*b*(2*x*x/(x*x+scale*scale)))
            return slope, gain, scale, np.sum(w*residual**2)

        samples = np.linspace(log(L_MIN), log(L_MAX), 161)
        slopes = [projected(q)[0] for q in samples]
        roots = [brentq(lambda q: projected(q)[0], samples[i], samples[i+1], xtol=1e-14)
                 for i in range(len(slopes)-1) if slopes[i] <= 0 <= slopes[i+1]]
        _, gain, scale, _ = min((projected(t) for t in [*roots, samples[0], samples[-1]]),
                                 key=lambda candidate: candidate[-1])
        if not gain > 0 or not L_MIN < scale < L_MAX:
            raise ArithmeticError("Expected positive interior fit")
        return evaluate(gain, scale)

    return dict(selected=evaluate(*SELECTION), joint=calibrate(list(curves)),
                **{name:calibrate([name]) for name in curves})


def calculate(research):
    field = runpy.run_path(str(research/"HDBLAST_PULSE_STORAGE_20261212/field/check.py"))
    p = field["Parameters"]()
    results = []
    for fine in (False, True):
        curves, paths = {}, {}
        for name in ("center", "half_positive"):
            paths[name], curves[name] = ideal(field["prepare"](research, name), p, fine)
        results.append(dict(ideal=paths, fits=fit(curves)))
    coarse, fine = results
    change = max(abs(coarse["fits"][key][param]-row[param])/max(1., row[param])
                 for key, row in fine["fits"].items() for param in ("gain", "scale", "mean"))
    if change > 1e-8:
        raise ArithmeticError("Calibration changed on refinement")
    return dict(fine, core=CORE, max_scaled_fit_change=change)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--research", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(calculate(args.research), indent=2, sort_keys=True, allow_nan=False)+"\n")
