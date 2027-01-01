"""Numerical checks for expansion.md. Run with python3 -IB expansion.py."""

from math import cos, exp, isclose, pi, sin
from scipy.integrate import quad


def integral(function, stop):
    return quad(function, 0, stop, epsabs=1e-12, epsrel=2e-13)[0]


def check(actual, expected):
    if not isclose(actual, expected, rel_tol=2e-10, abs_tol=2e-10):
        raise AssertionError((actual, expected))


def oscillators(g, kappa):
    h = 1.5
    pole = kappa - h
    spring = g * kappa
    static = spring * kappa / pole

    # Take the transform directly from the Robin eigenfunction at the end.
    def coupling_squared(w):
        return 2 * spring**2 / (pi * g) * w**2 / (w**2 + pole**2)

    for p in (0, h, pole, 3 * pole):
        susceptibility = integral(
            lambda w: coupling_squared(w) / (w**2 + p**2), float("inf")
        )
        check(susceptibility, spring * kappa / (p + pole))
    check(static - spring, spring * h / pole)
    if 5**2 + spring - static >= 0:
        raise AssertionError("expected a negative static direction at X=5")

    def y(t):
        return 1.2 + sin(3 * t)

    for u in (0, 1 / kappa, 4 / kappa, 0.2):
        feedback = static * pole * integral(
            lambda t: exp(-(pole + h) * (u - t)) * y(t), u
        )
        drag = -spring * integral(
            lambda t: exp(-kappa * (u - t)) * 3 * cos(3 * t), u
        )
        slip = -spring * exp(-kappa * u) * y(0)
        check(feedback - spring * y(u), drag + slip)
        check(feedback - static * y(u), drag + slip - (static - spring) * y(u))
    print(f"kappa={kappa:.8g}   negative stiffness magnitude={static-spring:.9f}")


def line(incoming):
    """Test the boundary and an integrated energy balance for smooth packets."""
    g, kappa = 1.7, 4.0
    length, duration = 1.3, 0.8

    def s(t):
        return exp(0.6 * t + 0.18 * sin(2 * t))

    def h(t):
        return 0.6 + 0.36 * cos(2 * t)

    def packet(t):
        return exp(-5 * t**2)

    def waves(u, r):
        a, b = u - r, u + r
        outgoing = packet(a - 0.15)
        incident = incoming * packet(b - 1.1)
        value = (outgoing + incident) / s(a)
        da = -10 * (a - 0.15) * outgoing / s(a) - h(a) * value
        db = -10 * (b - 1.1) * incident / s(a)
        return value, da + db, db - da, db

    def endpoint(u):
        psi, _, gradient, _ = waves(u, 0)
        force = g * gradient
        return psi - force / (g * kappa), force

    # Differentiate the field and the boundary force separately.
    for u in (0, 0.1, 0.7, duration):
        step = 0.0002

        def derivative(index):
            return sum(
                weight * endpoint(u + delta * step)[index]
                for delta, weight in ((-2, 1), (-1, -8), (1, 8), (2, -1))
            ) / (12 * step)

        check(derivative(1) / kappa + endpoint(u)[1] + g * derivative(0),
              2 * g * waves(u, 0)[3])

    def densities(u, r):
        _, velocity, gradient, _ = waves(u, r)
        mass = g * s(u - r)**2
        return (
            mass * (velocity**2 + gradient**2) / 2,
            -mass * velocity * gradient,
            mass * h(u - r) * (gradient**2 - velocity**2),
        )

    change = integral(
        lambda r: densities(duration, r)[0] - densities(0, r)[0], length
    )
    inflow = integral(
        lambda u: densities(u, 0)[1] - densities(u, length)[1], duration
    )
    work = integral(
        lambda u: integral(lambda r: densities(u, r)[2], length), duration
    )
    check(change, inflow + work)
    if not incoming:
        check(work, 0)
    elif abs(work) < 0.01:
        raise AssertionError("test must resolve the contribution from modulation")
    print(f"incoming={incoming}   modulation work={work:.9f}   "
          f"balance residual={change - inflow - work:.2g}")


if __name__ == "__main__":
    for tau in (0.00343, 0.01):
        oscillators(10 / 0.282, 1 / (0.282 * tau))
    for amplitude in (0, 1):
        line(amplitude)
