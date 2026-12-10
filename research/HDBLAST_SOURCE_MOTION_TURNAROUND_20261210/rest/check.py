"""Independent sources and launch screens in the ordinary five-dimensional branch."""
import argparse
import json
from math import asinh, exp, sqrt

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq


def metric(radius, mass):
    return 1 + radius**2 - mass / radius**2


def energy_and_ratio(radius, interior, gap, speed):
    beta_i = sqrt(metric(radius, interior) + speed**2)
    beta_g = sqrt(metric(radius, gap) + speed**2)
    energy = (gap - interior) / (2 * (beta_i + beta_g))
    # Both expressions of the positive Doppler factor are useful at high boost.
    incoming = metric(radius, interior) / (beta_i + speed) if speed >= 0 else beta_i - speed
    return energy, incoming / (beta_i + beta_g)


def radius_and_delay(initial, source):
    """Use the closed vacuum-wall solution and the outgoing null time of flight."""
    gap = initial**2
    flight = quad(lambda r: 1 / metric(r, gap), source, initial, epsabs=2e-14)[0]
    horizon2 = (sqrt(1 + 4*gap) - 1) / 2

    def residual(t):
        def integrand(tau):
            a2 = gap - tau**2
            return sqrt(a2) / (a2 - tau)
        return quad(integrand, 0, t, epsabs=2e-14)[0] - flight

    hi = horizon2 / 2
    while residual(hi) < 0:
        hi = (hi + horizon2) / 2
    tau = brentq(residual, 0, hi, xtol=2e-14)
    return sqrt(gap - tau**2), tau


def speed_boundary(source, interior, gap, threshold_ratio):
    q = (1 - threshold_ratio) / threshold_ratio
    f_i, f_g = metric(source, interior), metric(source, gap)
    w2 = (q*f_i + f_g) / (q*(q + 1))
    return (f_i - w2) / (2*sqrt(w2))


def launch_sweep():
    checked = excluded = finite = 0
    max_inverse_error = 0.
    min_rest_margin = float("inf")
    illustration = []
    for initial in (0.6, 1., 2., 4.):
        gap = initial**2
        horizon = sqrt((sqrt(1 + 4*gap) - 1) / 2)
        for distance in (0.1, 0.5, 0.9, 0.999):
            r = horizon + distance * (initial - horizon)
            arrival, tau = radius_and_delay(initial, r)
            for inner_fraction in (0., 0.1, 0.4, 0.7):
                interior = inner_fraction*gap
                e0, ratio = energy_and_ratio(r, interior, gap, 0)
                m = interior + (gap - interior)*ratio
                margin = 2*m - arrival**2
                reference = interior + 4*e0**2/r**2 + tau**2
                assert abs(margin-reference) < 2e-13 * (1 + gap)
                min_rest_margin = min(min_rest_margin, margin/gap)
                k = (arrival**2 / 2 - interior) / (gap - interior)
                for x in (0., 0.2, 0.5, 0.75):
                    checked += 1
                    if k <= x**2:
                        excluded += 1
                        continue
                    target = (k - x**2) / (1 - x**2)
                    vstar = speed_boundary(r, interior, gap, target)
                    assert vstar > 0
                    def residual(v):
                        _, doppler_ratio = energy_and_ratio(r, interior, gap, v)
                        return x**2 + (1-x**2)*doppler_ratio - k
                    hi = 1.
                    while residual(hi) > 0:
                        hi *= 2
                    root = brentq(residual, 0, hi, xtol=2e-14)
                    max_inverse_error = max(max_inverse_error, abs(root-vstar)/(1+vstar))
                    assert residual(vstar*0.999) > 0 > residual(vstar*1.001)
                    finite += 1
                    if initial == 2 and distance == 0.9 and inner_fraction == 0:
                        illustration.append(dict(residual_energy_fraction=x, v_critical=vstar,
                                                 source_radius=r, arrival_radius=arrival, arrival_time=tau))
    assert max_inverse_error < 2e-13
    return dict(grid_cases=checked, no_speed_can_pass=excluded, finite_speed_boundaries=finite,
                minimum_dimensionless_rest_margin=min_rest_margin,
                largest_relative_inverse_error=max_inverse_error,
                illustrative_speed_thresholds=illustration)


def trace(initial, radius, interior, speed, source_w, duration, loss):
    """Advance rapidity measured by the static interior observer and the local energy ledger."""
    gap = initial**2
    e0, _ = energy_and_ratio(radius, interior, gap, speed)
    theta0 = asinh(speed / sqrt(metric(radius, interior)))
    j0 = interior + 2*e0*sqrt(metric(radius, interior))*exp(-theta0)
    b0 = (gap-j0)/(2*e0**2)

    def state_values(r, theta, energy):
        shape = sqrt(metric(r, interior))
        plus, minus = shape*exp(theta), shape*exp(-theta)
        beta_i, v = (plus+minus)/2, (plus-minus)/2
        beta_g, B = beta_i - 2*energy/r**2, plus - 2*energy/r**2
        return beta_i, v, beta_g, B, minus

    def rhs(s, state):
        r, theta, energy, _, _ = state
        beta_i, v, beta_g, B, minus = state_values(r, theta, energy)
        interior_slope = r + interior/r**3
        phase = s/duration
        power = e0*loss*30*phase**2*(1-phase)**2/duration
        return [
            v,
            -interior_slope*beta_i/metric(r, interior)-power/energy
            -2*energy/r**3+3*source_w*beta_g/r,
            -power-3*source_w*energy*v/r,
            -4*power*B,
            2*energy*(interior_slope+2*energy*minus/r**3-3*source_w*minus*B/r),
        ]

    sol = solve_ivp(rhs, (0., duration), [radius, theta0, e0, gap, j0],
                    method="DOP853", t_eval=np.linspace(0., duration, 65),
                    rtol=3e-13, atol=2e-15)
    if not sol.success:
        raise RuntimeError(sol.message)
    residual = 0.
    min_margin = float("inf")
    b_samples = []
    for r, theta, energy, mu, j_integrated in sol.y.T:
        beta_i, _, beta_g, B, minus = state_values(r, theta, energy)
        assert energy > 0 and metric(r, mu) > 0 and beta_g > 0 and B > 0
        j_constraint = interior + 2*energy*minus
        mu_constraint = interior + 4*energy*(beta_i-energy/r**2)
        residual = max(residual, abs(mu-mu_constraint), abs(j_integrated-j_constraint),
                       abs(mu-(j_constraint + 2*energy*B)))
        assert j_constraint >= j0 - 3e-11
        min_margin = min(min_margin, mu - j0)
        b_samples.append(B/energy)
        if source_w == 0:
            assert mu >= j0 + 2*b0*energy**2 - 3e-11
    assert residual < 3e-10 and min_margin > 0
    if source_w == 0:
        assert max(np.diff(b_samples)) < 0
    return dict(launch_radius=radius, initial_receiver_radius=initial, inner_mass=interior,
                source_w=source_w, launch_speed=speed, duration=duration, radiated_fraction=loss,
                minimum_mass_minus_floor=min_margin, max_identity_error=residual,
                final_gap_mass=sol.y[3,-1], final_floor_functional=sol.y[4,-1])


def main():
    report = dict(launch_screen=launch_sweep())
    report["source_traces"] = [
        trace(initial=2., radius=r, interior=i, speed=v, source_w=w, duration=d, loss=f)
        for r,i,v,w,d,f in ((1.8, 0., 0., 0., 0.03, 0.35),
                             (1.85, 0.35, -0.3, 0., 0.02, 0.7),
                             (1.8, 0.4, 0.8, 0., 0.04, 0.5),
                             (1.8, 0.35, 0., -0.3, 0.03, 0.6),
                             (1.8, 0.6, 0.9, -1., 0.02, 0.7))
    ]
    # With nonzero interior mass and outward motion, shorten the dust pulse
    # at fixed fractional release and compare the exact impulse mass to the ODE.
    radius, interior, speed, loss = 1.8, 0.4, 0.8, 0.5
    _, ratio = energy_and_ratio(radius, interior, 4., speed)
    residual = 1 - loss
    impulse_mass = interior + (4-interior)*(residual**2 + (1-residual**2)*ratio)
    mass_errors = []
    for duration in (1e-2, 1e-3, 1e-4, 1e-5):
        finite_mass = trace(2., radius, interior, speed, 0., duration, loss)["final_gap_mass"]
        mass_errors.append(finite_mass - impulse_mass)
    assert all(0 < later < earlier*0.11 for earlier, later in zip(mass_errors,mass_errors[1:]))
    report["sharpness"] = dict(durations=[1e-2,1e-3,1e-4,1e-5], finite_minus_impulse=mass_errors,
                              source_radius=radius, interior=interior, speed=speed,
                              residual_fraction=residual, impulse_mass=impulse_mass)
    # A positive source pressure can make J decrease even outside the horizon.
    # At zero flux this sign change does not remove mass from the gap.
    r, interior, v, initial = 1.8, 0., 0., 2.
    E, _ = energy_and_ratio(r, interior, initial**2, v)
    beta = sqrt(metric(r,interior) + v*v)
    B = beta + v - 2*E/r**2
    mu0 = interior + 4*E*(beta - E/r**2)
    assert metric(r,mu0) > 0
    pressure_ratio = 1.
    slope = 2*E*(r + interior/r**3 + 2*E*(beta-v)/r**3
                 - 3*pressure_ratio*(beta-v)*B/r)
    assert slope < 0
    report["positive_pressure_sign_control"] = dict(r=r, energy=E, interior=interior,
                                                    mu0=mu0, initial_receiver_radius=initial, speed=v, w=pressure_ratio,
                                                    derivative_J=slope)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", help="Save the recomputed result JSON to this file")
    opt = parser.parse_args()
    data = json.dumps(main(), indent=2, sort_keys=True) + "\n"
    if opt.output:
        from pathlib import Path
        Path(opt.output).write_text(data)
    else:
        print(data, end="")
