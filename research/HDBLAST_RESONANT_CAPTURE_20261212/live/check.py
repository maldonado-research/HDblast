"""A localized scalar absorbs a signed pulse through a displacement-dependent coupling."""
import argparse
from dataclasses import dataclass
import json
from math import exp, log, sinh, sqrt
from pathlib import Path
import runpy

import numpy as np
from scipy.integrate import solve_ivp


@dataclass(frozen=True)
class Port:
    gain: float = 95.
    scale: float = 69.
    core: float = .1
    orthogonal: float = 0.

    def b(self, phi):
        x = phi*1e6
        return self.gain*(x*x+self.core**2)**(-.1)/(1+(x/self.scale)**2)


def prior(research):
    return runpy.run_path(str(research/'HDBLAST_PULSE_STORAGE_20261212/field/check.py'))


def state(z, p, mu, t):
    a, h, phi, u, r, w, q, loss, work = z[:9]
    v = p.potential(phi)[0]
    e = v+u*u/2+r
    return dict(elapsed=t, a=a, H=h, phi=phi, velocity=u, r=r, V=v, density=e, mu=mu,
                received=w, prompt=q, damping=loss, pressure_work=work,
                energy_error=a**3*e-w-work, potential_share=v/e, radiation_share=r/e,
                constraint=h*h+1/a**2-mu/a**4-e*(2+e))


def material(z, p, port, mu, j):
    a, h, phi, u, r = z[:5]
    v, slope = p.potential(phi)[:2]
    b = port.b(phi)
    e = v+u*u/2+r
    pressure = u*u/2-v+r/3
    flux = j*j
    incoming = sqrt(1-port.orthogonal)*j
    mismatch = (incoming-b*u)**2+port.orthogonal*flux
    friction = p.damping*u*u
    return np.array([a*h, a**-2-2*mu/a**4-(1+e)*(3*u*u+4*r)-flux, u,
                     2*b*incoming-(b*b+p.damping+3*h)*u-slope,
                     mismatch+friction-4*h*r, a**3*flux, a**3*mismatch,
                     a**3*friction, -3*h*pressure*a**3])


def pulse(launch, p, port, fine, trace=False, trace_stride=8):
    source, duration, r0, alpha0, front, mu0 = launch
    if source.fraction != .5 or not 0 <= port.orthogonal <= 1:
        raise ValueError("Check mode and power normalization")
    z0 = [front['a'], front['H'], 0., 0., 0., 0., 0., 0., 0., r0, alpha0, front['tau'], mu0]

    def ray(s, z):
        a, h, phi, u, rad = z[:5]
        radius, alpha = z[9:11]
        modes = source.state(s)
        rest = .5*source.energy*(1+float(modes@modes))
        signal = -float(source.g@modes[2:])
        v = sqrt(1+radius**2)*sinh(alpha+log(rest/source.energy))
        beta = sqrt(1+radius**2+v*v)
        mu = 4*rest*(beta-rest/radius**2)
        bs = beta+v-2*rest/radius**2
        e = p.potential(phi)[0]+.5*u*u+rad
        g = bs/(a*(1+e+h))
        j = g*sqrt(source.energy/a**3)*signal
        return rest, v, beta, mu, bs, g, j, e

    def rhs(s, z):
        radius = z[9]
        rest, v, beta, mu, bs, g, j, _ = ray(s, z)
        rates = material(z, p, port, mu, j)/g
        return [*rates, v, -radius*beta/(1+radius**2)-2*rest/radius**3, 1/g,
                -4*source(s)[1]*bs]

    sol = solve_ivp(rhs, (0., duration), z0, method='DOP853', dense_output=True,
                    max_step=duration/(512 if fine else 160), rtol=4e-13 if fine else 1e-11,
                    atol=5e-16 if fine else 1e-14)
    if not sol.success:
        raise ArithmeticError(sol.message)
    grid = np.linspace(0., duration, 1025)
    values = sol.sol(grid)
    a, h, phi, u, rad, w, q, loss, work, R, alpha, tau, ledger = values
    rest, v, beta, mu, bs, g, j, e = np.array([ray(s, z) for s, z in zip(grid, values.T)]).T
    mass_error = max(max(abs(ledger-mu)), max(abs(a**4*(h*h+a**-2-e*(2+e))-mu)))
    energy_error = max(abs(a**3*e-w-work))
    if (min(min(a-R), min(bs), min(g), min(1+R*R-mu/R**2)) <= 0 or
            mass_error > 2e-8 or energy_error > 2e-9 or min(rad) < -1e-13):
        raise ArithmeticError("Ray geometry, bulk mass or energy budget error")
    bw = a*(1+e+h)
    rec = dict(min_donor_radius=min(R), max_donor_radius=max(R), min_radius=min(a),
               max_radius=max(a), min_bw=min(bw), max_bw=max(bw),
               null_duration_upper=(tau[-1]-tau[0])/min(bw),
               mu=mu[-1], first_light=tau[0], last_light=tau[-1], donor_end=duration,
               donor_speed=v[-1], donor_radius=R[-1], min_gap=min(a-R), min_g=min(g),
               max_mass_error=mass_error, max_energy_error=energy_error, max_phi=max(phi),
               min_phi=min(phi), min_velocity=min(u), max_H=max(h), min_H=min(h),
               mismatch_fraction=q[-1]/w[-1], damping_fraction=loss[-1]/w[-1])
    if trace:
        rec["profile"] = [[tau[i]-tau[0], j[i], port.b(phi[i])*u[i], phi[i], w[i], q[i]]
                          for i in range(0, len(grid), trace_stride)]
    return rec, sol.y[:9, -1]


def expand(z0, p, port, mu, fine):
    """After 25, enforce the expanding Friedmann root and evolve log distance and log r."""
    initial = p.minimum-z0[2]

    def decode(z):
        a = z0[0]*exp(z[0])
        d, r = exp(z[1]), exp(z[3])
        u = d*z[2]
        v = .5*p.m2*d*d
        e = v+.5*u*u+r
        h = sqrt(e*(2+e)+mu/a**4-a**-2)
        return a, h, d, u, v, r, e

    def rhs(t, z):
        a, h, d, u, v, r, e = decode(z)
        gamma = p.damping+port.b(p.minimum-d)**2
        return h, -z[2], p.m2+z[2]*(z[2]-3*h-gamma), gamma*u*u/r-4*h

    def equality(t, z):
        *_, r, e = decode(z)
        return 2*r-e

    def deceleration(t, z):
        a, h, d, u, v, r, e = decode(z)
        return h*h+1/a**2-2*mu/a**4-(1+e)*(3*u*u+4*r)

    sol = solve_ivp(rhs, (25., 5000.), [0., log(initial), z0[3]/initial, log(z0[4])],
                    method="DOP853", dense_output=True, events=(equality, deceleration),
                    max_step=1. if fine else 4., rtol=1e-12 if fine else 2e-11, atol=1e-14)
    if not sol.success or any(len(ts) != 1 for ts in sol.t_events):
        raise ArithmeticError("Late trajectory failed")

    def at(t):
        a, h, d, u, v, r, e = decode(sol.sol(t))
        return dict(elapsed=t, a=a, H=h, phi=p.minimum-d, distance=d, velocity=u, V=v,
                    r=r, density=e, radiation_share=r/e, friedmann_ratio=h*h/(2*r))
    return dict(late=at(5000.), equality=at(sol.t_events[0][0]), deceleration=at(sol.t_events[1][0]))


def solve(launch, p, port, fine=False, late=False, trace=False):
    info, z0 = pulse(launch, p, port, fine, trace)
    mu = info["mu"]
    out = dict(pulse=info, tail=state(z0, p, mu, 0.))
    if info["max_H"] >= 0 or info["max_phi"] >= p.width or z0[3] <= 0:
        raise ArithmeticError("Check for events during illumination")

    def rhs(t, z):
        return material(z, p, port, mu, 0.)

    def crest(t, z): return z[2]-p.width
    def gate(t, z): return z[2]-p.width-p.shoulder
    def reversal(t, z): return z[3]
    reversal.direction = -1
    gate.terminal = reversal.terminal = True
    opts = dict(method='DOP853', rtol=3e-13 if fine else 1e-11, atol=5e-16 if fine else 2e-14)
    ascent = solve_ivp(rhs, (0., .2), z0, max_step=6e-5 if fine else .0002,
                       events=(crest, gate, reversal), **opts)
    if not ascent.success or not ascent.status:
        raise ArithmeticError("Unresolved ascent")
    if len(ascent.t_events[0]):
        out["crest"] = state(ascent.y_events[0][0], p, mu, ascent.t_events[0][0])
    t, z = ascent.t[-1], ascent.y[:, -1]
    if len(ascent.t_events[2]):
        if "crest" in out:
            raise ArithmeticError("Reverse on shoulder")
        out.update(status="first_ascent_failed", reversal=state(z, p, mu, t))
        return out
    out["gate"] = state(z, p, mu, t)

    def bounce(t, z): return z[1]
    def cut(t, z): return z[0]-4.1
    cut.terminal = True
    coast = solve_ivp(rhs, (t, 25.), z, max_step=.05 if fine else .1,
                      events=(bounce, cut), **opts)
    if (not coast.success or coast.status or len(coast.t_events[0]) != 1
            or coast.y[1, -1] <= 0 or min(coast.y[3]) <= 0):
        raise ArithmeticError("Coast requires review")
    turn = state(coast.y_events[0][0], p, mu, coast.t_events[0][0])
    finish = state(coast.y[:, -1], p, mu, 25.)
    amin = turn['a']
    cap = out['tail']['density']*(z0[0]/amin)**6
    speed = sqrt(z0[0]**2*cap*(2+cap)+mu/amin**2-1)
    if speed >= -info['donor_speed']:
        raise ArithmeticError("Check for source contact")
    out.update(status="expanding_at_25", bounce=turn, finish=finish, inward_speed_bound=speed)
    if late:
        out.update(expand(coast.y[:, -1], p, port, mu, fine))
    return out


def refinement(coarse, fine):
    if coarse["status"] != fine["status"]:
        raise ArithmeticError("Resolution changed the outcome")
    err = max(abs(a[k]-b[k])/max(1., abs(b[k]))
              for name in ("tail","reversal","crest","gate","bounce","finish","equality","deceleration","late")
              if name in fine for a,b in [(coarse[name],fine[name])]
              for k in ("elapsed","H","a","density","r","phi","velocity"))
    if err > 2e-6:
        raise ArithmeticError("Refinement changed numerical results")
    return err


def calculate(research):
    f = prior(research)
    result = {}
    for name in ("center","half_positive"):
        launch = f["prepare"](research, name)
        p = f["Parameters"]()
        relaxed = solve(launch, p, Port(), late=True)
        row = solve(launch, p, Port(), fine=True, late=True, trace=True)
        row['refinement'] = refinement(relaxed, row)
        result[name] = row
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--research", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(calculate(args.research), indent=2, sort_keys=True, allow_nan=False)+"\n")
