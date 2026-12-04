"""Coverage bounds for finitely many shell-local initiations."""

from math import asin, ceil, degrees, pi, sin, sqrt

from scipy.integrate import quad


def coverage_bounds(initial_radius, potential):
    """A necessary number of initial points, using an earlier first crossing."""
    rows = []
    half_volume_angle = asin(
        1 / (initial_radius * sqrt((potential / 2) * (2 + potential / 2)))
    )
    for fraction in (0.25, 0.3923, 0.5):
        minimum_vacuum = (1 - fraction) * potential
        density_term = minimum_vacuum * (2 + minimum_vacuum)
        # u = 1/a in the conformal travel integral.
        max_light_angle = asin(1 / (initial_radius * sqrt(density_term)))
        direct = quad(lambda u: 1 / sqrt(density_term - u * u), 0, 1 / initial_radius)[
            0
        ]
        if abs(direct - max_light_angle) > 1e-14:
            raise ArithmeticError(
                "Light travel integral disagrees with its antiderivative"
            )
        for speed in (1.0, 0.5, 0.25):
            angle = speed * max_light_angle
            cap = (angle - sin(2 * angle) / 2) / pi
            integral = (2 / pi) * quad(lambda u: sin(u) ** 2, 0, angle)[0]
            required = fraction / cap
            if (
                ceil(required) != ceil(fraction / integral)
                or abs(cap / integral - 1) > 1e-10
            ):
                raise ArithmeticError("Cap quadrature changed the coverage bound")
            rows.append(
                dict(
                    converted_fraction=fraction,
                    speed=speed,
                    maximum_travel_radians=angle,
                    maximum_cap_fraction=cap,
                    required_sites_real=required,
                    minimum_sites=ceil(required),
                )
            )
    # A hemispherical cap is necessary to reach half the comoving volume from
    # one initial ball. Its radius can grow by no more than the light distance.
    radius = pi / 2 - half_volume_angle
    initial_cap_fraction = (radius - sin(2 * radius) / 2) / pi
    return dict(
        point_seeds=rows,
        one_ball_for_half_at_light_speed=dict(
            minimum_initial_angular_radius_degrees=degrees(radius),
            minimum_initial_comoving_volume_fraction=initial_cap_fraction,
        ),
    )
