"""Impulsive source and exact turning test for a vacuum-radiation mixture."""
import argparse
import json
from math import asinh, exp, log, sinh, sqrt
from pathlib import Path

from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq


def front(a0, radius):
    mu0 = a0**2
    horizon = sqrt(2 * mu0 / (1 + sqrt(1 + 4 * mu0)))
    if not horizon < radius < a0:
        raise ValueError("The starting radii must be ordered in the untrapped gap")

    travel = quad(lambda r: 1/(1 + r*r - mu0/(r*r)), radius, a0)[0]

    def retarded_clock(tau):
        radius_squared = mu0 - tau*tau
        return sqrt(radius_squared)/(radius_squared - tau)

    def residual(tau):
        return quad(retarded_clock, 0, tau)[0] - travel

    # The outgoing clock diverges at the future horizon; bracket from inside.
    tau_h = (sqrt(1 + 4*mu0) - 1)/2
    high = tau_h/2
    while residual(high) < 0:
        high = (high + tau_h)/2
    tau = brentq(residual, 0, high, xtol=1e-15)
    a = sqrt(mu0 - tau*tau)
    return tau, a, -tau/(a*a)


def flash(a0, radius, speed, x):
    """Two symmetric sources, interior masses zero; x=E_after/E_before."""
    if not 0 < x <= 1:
        raise ValueError("Require a positive residual rest fraction")
    tau, a, H = front(a0, radius)
    mu0 = a0**2
    bi = sqrt(1 + radius**2 + speed**2)
    bg = sqrt(1 + radius**2 + speed**2 - mu0 / radius**2)
    energy = mu0/(2*(bi + bg))
    loss = 2*energy*(bg + speed)*(1 - x*x)
    mu = mu0 - loss
    density = loss/(2*a**4*(1+H))
    lapse = sqrt(1 + radius**2)
    recoil = lapse*sinh(asinh(speed/lapse) + log(x))
    ein = x*energy
    source_junction = 4*ein*sqrt(1 + radius**2 + recoil*recoil) - 4*ein**2/radius**2
    Hout = H - density
    wall_junction = density*(2+density) + mu/a**4 - 1/a**2
    assert abs(mu - source_junction) < 2e-12
    assert abs(Hout*Hout - wall_junction) < 1e-13
    return dict(a0=a0, R0=radius, v0=speed, x=x, source_energy=energy,
                tau_front=tau, a=a, H_before=H, H_after=Hout, density=density,
                mu=mu, source_velocity_after=recoil)


def coefficients(a, density, mu, radiation_fraction):
    if a <= 0 or density <= 0 or mu < 0 or not 0 <= radiation_fraction <= 1:
        raise ValueError("Unphysical postpulse state")
    V = density*(1-radiation_fraction)
    C = density*radiation_fraction*a**4
    return V*(2 + V), mu + 2*(1+V)*C, C


def mixture(a, density, mu, radiation_fraction):
    """Return X_min, G_min and G(X)=a_dot**2, at X=a**2, for V>0."""
    K, L, C = coefficients(a, density, mu, radiation_fraction)
    if K <= 0:
        raise ValueError("Pure radiation has no outer bounce")
    def G(X):
        return K*X + L/X + C**2/X**3 - 1
    Xmin = sqrt((L + sqrt(L*L + 12*K*C*C))/(2*K))
    return Xmin, G(Xmin) if Xmin else -1.0, G


def turning(a, density, mu, radiation_fraction):
    """Strict turning classification for contracting, allowed initial states."""
    if radiation_fraction == 1:
        return None
    Xmin, minimum, G = mixture(a, density, mu, radiation_fraction)
    if G(a*a) <= 0:
        raise ValueError("Turning test expects a strictly contracting initial state")
    if Xmin >= a*a or minimum >= 0:
        return None
    left = Xmin if Xmin > 0 else a*a/2
    while G(left) > 0:
        left /= 2
    return sqrt(brentq(G, left, a*a, xtol=5e-15))


def radiation_boundary(a, density, mu):
    def gap(q):
        Xmin, minimum, G = mixture(a, density, mu, q)
        return minimum if Xmin < a*a else G(a*a)
    if gap(0) >= 0:
        return None
    return brentq(gap, 0, 1-1e-12, xtol=5e-15)


def bounce_observables(source, q):
    a, density, mu = (source[key] for key in ("a", "density", "mu"))
    K, L, C = coefficients(a, density, mu, q)
    ab = turning(a, density, mu, q)
    if ab is None:
        raise ValueError("Selected mixture does not bounce")
    xb = ab**2
    # Subtract the exact root before evaluating G, to regularize proper time.
    def integrand(t):
        radius = ab + t*t
        X = radius*radius
        slope = K - L/(X*xb) - C*C*(X*X + X*xb + xb*xb)/(X**3*xb**3)
        return 2/sqrt((radius + ab)*slope)
    duration = quad(integrand, 0, sqrt(a-ab), epsabs=2e-13, epsrel=2e-13)[0]
    V = (1-q)*density
    rad = C/xb**2
    assert rad < V
    acc = K - 2*(1+V)*rad - 3*rad*rad - mu/xb**2
    assert acc > 0
    assert source["source_velocity_after"] < a*source["H_after"] < 0
    fg = 1 + xb - mu/xb
    assert fg > 0 and source["R0"] < a
    # Reintegrate the radius and H in proper time through the outer root.
    def rhs(_, state):
        radius, H = state
        r = C/radius**4
        return radius*H, 1/radius**2 - 4*(1+V+r)*r - 2*mu/radius**4
    def zero_h(_, state):
        return state[1]
    zero_h.direction = 1
    orbit = solve_ivp(rhs, [0, 1.1*duration], [a, source["H_after"]],
                      method="DOP853", rtol=4e-12, atol=1e-14, events=zero_h)
    abs_time_error = abs(orbit.t_events[0][0] - duration)
    abs_radius_error = abs(orbit.y_events[0][0,0] - ab)
    assert abs_time_error < 2e-10 and abs_radius_error < 2e-11
    return dict(q=q, bounce_radius=ab, front_to_bounce=duration,
                bounce_tau=source["tau_front"]+duration, acceleration_over_radius=acc,
                receiver_f_at_turn=fg, radiation_fraction_at_bounce=rad/(V+rad),
                contact_speed_margin=a*source["H_after"]-source["source_velocity_after"],
                independent_bounce_radius_error=abs_radius_error,
                independent_bounce_time_error=abs_time_error)


def study():
    result = {}
    for name, radius, speed, q in (("finite_reference", 1.9979, 3, .2),
                                   ("second_launch", 1.997, 2, .1)):
        source = flash(2, radius, speed, .1)
        a, e, m = (source[key] for key in ("a", "density", "mu"))
        critical = radiation_boundary(a, e, m)
        Xstar, Gstar, _ = mixture(a, e, m, critical)
        assert abs(Gstar)<2e-14
        assert turning(a, e, m, critical-.0001) is not None
        assert turning(a, e, m, critical+.0001) is None
        pure = turning(a, e, m, 0)
        K = e*(2+e)
        assert abs(pure-sqrt((1+sqrt(1-4*K*m))/(2*K)))<2e-14
        result[name] = dict(flash=source, maximum_initial_radiation_fraction=critical,
                            double_root_radius=sqrt(Xstar), pure_vacuum_bounce=pure,
                            mixture=bounce_observables(source,q))
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,default=Path(__file__).with_name("results.json"))
    args = parser.parse_args()
    args.output.write_text(json.dumps(study(), indent=2, sort_keys=True)+"\n")
