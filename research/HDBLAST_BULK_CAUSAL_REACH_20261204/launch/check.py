"""Direct AdS5 null arrivals on a closed, pure-vacuum de Sitter shell."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

INPUTS = (
    Path(__file__).resolve().parents[2]
    / "HDBLAST_EMITTER_INTERFERENCE_20261203"
    / "runs"
)
FUTURE = math.pi / 2


def cap_fraction(angle):
    # Geodesic-cap volume divided by 2 pi^2 on the unit three-sphere.
    return (angle - math.sin(2 * angle) / 2) / math.pi


class VacuumShell:
    def __init__(self, energy):
        self.energy = energy
        self.scale = math.sqrt(energy * (2 + energy))
        self.lapse = 1 + energy
        self.k = self.scale / self.lapse

    def time(self, radius):
        return math.atan2(
            math.sqrt(max(0.0, (self.scale * radius) ** 2 - 1)), self.lapse
        )

    def radius(self, time):
        return math.sqrt(1 + (self.lapse * math.tan(time)) ** 2) / self.scale

    def radial_angle(self, time):
        return math.acos(self.k * math.cos(time))

    def flight(self, time, source_angle, theta):
        rho = self.radial_angle(time)
        # At theta near zero, the chord distance avoids loss of precision.
        chord_sq = (
            math.sin((rho - source_angle) / 2) ** 2
            + math.sin(rho) * math.sin(source_angle) * math.sin(theta / 2) ** 2
        )
        return 2 * math.asin(math.sqrt(max(0.0, min(1.0, chord_sq))))

    def arrival(self, emission, source_angle, theta, extent):
        # An initially luminous optical ball reduces the direct distance by
        # extent, down to zero inside the ball. Starts must be entirely interior.
        def margin(time):
            return (
                time
                - emission
                - max(0.0, self.flight(time, source_angle, theta) - extent)
            )

        if margin(0.0) >= 0:
            return {"status": "by_bounce"}
        # Distinguish a tangent-to-infinity threshold from a finite-time arrival.
        # At T_end, theta=pi/2 has d=pi/2, even for a displaced center.
        limit = (
            FUTURE
            - emission
            - max(0.0, math.acos(math.sin(source_angle) * math.cos(theta)) - extent)
        )
        if abs(limit) < 4e-15:
            return {"status": "asymptotic_threshold"}
        if limit < 0:
            return {"status": "unreachable"}
        time = brentq(margin, 0.0, FUTURE, xtol=6e-15)
        return {"status": "arrived", "T": time, "radius": self.radius(time)}

    def fraction(self, emission, source_angle, time, extent, at_infinity=False):
        if time < emission:
            return 0.0
        rho = FUTURE if at_infinity else self.radial_angle(time)
        available = time - emission + extent
        if available < abs(rho - source_angle):
            return 0.0
        if available >= rho + source_angle:
            return 1.0
        if not source_angle:
            return 1.0
        # Difference of cosines evaluated as a product of half-angle sines.
        numerator = math.sin((available + rho - source_angle) / 2) * math.sin(
            (available - rho + source_angle) / 2
        )
        sin_half_sq = numerator / (math.sin(rho) * math.sin(source_angle))
        angle = 2 * math.asin(math.sqrt(min(1.0, max(0.0, sin_half_sq))))
        return cap_fraction(angle)

    def outgoing_ray(self, emission, source_angle, launch_angle):
        """Return arrival time, shell angle and frequency ratio of a direct ray."""
        u = math.cos(launch_angle)
        cs, sn = math.cos(source_angle), math.sin(source_angle)
        path = math.atan2(
            cs / self.k - math.cos(emission), sn * u / self.k - math.sin(emission)
        )
        time = emission + path
        # The launch tree includes only strictly interior points in this calculation.
        cp, sp = math.cos(path), math.sin(path)
        theta = math.atan2(math.sin(launch_angle) * sp, sn * cp + cs * u * sp)
        cr = self.k * math.cos(time)
        sr = math.sqrt(1 - cr**2)
        cos_incidence = (cs * sp + sn * u * cp) / sr
        # dot(a) cos(rho) = sqrt(s) sin(T) from the exact brane trajectory,
        # equivalently sqrt(s sin²rho - cos²rho) on the expanding segment.
        speed_scaled = self.scale * math.sin(time)
        frequency_ratio = cr * (self.lapse * sr - speed_scaled * cos_incidence) / cs
        return time, theta, frequency_ratio

    def photon_budget(self, emission, source_radius):
        """Photon number and local first-contact energy for an isotropic point flash."""
        rs = math.atan(source_radius)
        cutoff = math.tan(emission) / source_radius
        opening = math.acos(max(-1.0, min(1.0, cutoff)))
        fraction = cap_fraction(opening)

        def weighted(alpha):
            _, _, frequency = self.outgoing_ray(emission, rs, alpha)
            return 2 / math.pi * math.sin(alpha) ** 2 * frequency

        energy = quad(weighted, 0, opening, epsabs=1e-13, epsrel=1e-13)[0]
        nodes, weights = np.polynomial.legendre.leggauss(40)
        independent = (
            opening
            / 2
            * sum(w * weighted((z + 1) * opening / 2) for z, w in zip(nodes, weights))
        )
        if abs(energy - independent) > 2e-12:
            raise ArithmeticError(
                "Received energy disagrees across angular quadratures"
            )
        for factor in (0.18, 0.5, 0.83):
            angle = factor * opening
            time, theta, frequency = self.outgoing_ray(emission, rs, angle)
            if abs(self.flight(time, rs, theta) - (time - emission)) > 1e-12:
                raise ArithmeticError(
                    "Source ray disagrees with receiver's null travel time"
                )
            # An independent fixed-receiver retarded clock derivative compares
            # nearby wave crests measured in that shell element's proper time.
            tau = math.copysign(
                math.acosh(self.scale * self.radius(time)) / self.scale, time
            )

            def retarded(detector_tau):
                radius = math.cosh(self.scale * detector_tau) / self.scale
                detector_time = math.copysign(self.time(radius), detector_tau)
                return (
                    detector_time - self.flight(detector_time, rs, theta)
                ) / math.cos(rs)

            step = 1e-4
            projected = (retarded(tau + step) - retarded(tau - step)) / (2 * step)
            if not math.isclose(projected, frequency, rel_tol=2e-8, abs_tol=1e-9):
                raise ArithmeticError(
                    "Oblique frequency and retarded-time derivative disagree"
                )
        return {
            "intercepted_fraction_of_emitted_photons": fraction,
            "summed_local_received_energy_over_static_source_energy": energy,
        }

    def launch(self, emission, source_radius, extent=0.0):
        source_angle = math.atan(source_radius)
        if (
            not -FUTURE < emission < FUTURE
            or source_angle + extent > self.radial_angle(emission) + 1e-13
        ):
            raise ValueError(
                "The source must lie in the modeled regular interior at emission"
            )
        events = {
            name: self.arrival(emission, source_angle, theta, extent)
            for name, theta in (
                ("nearest", 0.0),
                ("half", FUTURE),
                ("farthest", math.pi),
            )
        }
        margin = FUTURE - emission - FUTURE + extent
        if not source_angle and abs(margin) <= 4e-15:
            # The centered point at the bounce is null-related only to its
            # boundary limit. No shell worldline has finite reception.
            fraction = 0.0
        elif source_angle and abs(margin) <= 4e-15:
            fraction = 0.5
        else:
            fraction = self.fraction(emission, source_angle, FUTURE, extent, True)
        result = {
            "emission_T": emission,
            "source_radius": source_radius,
            "optical_ball_radius": extent,
            "events_in_expansion": events,
            "supremum_fraction_at_finite_times": fraction,
        }

        if (
            source_radius
            and not extent
            and source_angle < self.radial_angle(emission) - 1e-12
        ):
            result["isotropic_point_flash"] = self.photon_budget(
                emission, source_radius
            )
        return result

    def centered_light(self, radius):
        time = self.time(radius)
        launch = time - math.atan(radius)
        velocity = math.sqrt((self.scale * radius) ** 2 - 1)
        stretch = self.lapse * radius + velocity
        return {
            "reception_radius": radius,
            "reception_T": time,
            "central_emission_T": launch,
            "emission_to_reception_frequency_ratio": stretch,
            "received_energy_fraction": 1 / stretch,
            "fluence_per_unit_emitted_energy_per_unit_proper_three_volume": 1
            / (2 * math.pi**2 * radius**3 * stretch),
        }


def geometry_checks(shell, records):
    # Independent timelike trajectory in proper time starts at the minimum.
    largest = max(3 * row["final"]["a"] for row in records)
    tau = np.linspace(0.0, math.acosh(shell.scale * largest) / shell.scale, 201)

    def rhs(_, state):
        radius, speed, _time = state
        return [speed, shell.scale**2 * radius, shell.lapse * radius / (1 + radius**2)]

    sol = solve_ivp(
        rhs,
        [0.0, tau[-1]],
        [1 / shell.scale, 0.0, 0.0],
        t_eval=tau,
        rtol=2e-13,
        atol=1e-14,
        method="DOP853",
        max_step=0.2,
    )
    if not sol.success:
        raise ArithmeticError(sol.message)
    radius, speed, time = sol.y
    if max(abs(radius - np.cosh(shell.scale * tau) / shell.scale) / radius) > 2e-12:
        raise ArithmeticError(
            "Radius trajectory disagrees with the closed-form solution"
        )
    if max(abs(np.cos(time) * shell.k - 1 / np.sqrt(1 + radius**2))) > 2e-12:
        raise ArithmeticError("Optical distance and timelike trajectory disagree")
    direct = sol.y[0] * shell.lapse / (1 + radius**2) - speed / (1 + radius**2)
    if max(abs(direct * (shell.lapse * radius + speed) - 1)) > 1e-11:
        raise ArithmeticError(
            "Central-emission redshift disagrees with clock projection"
        )

    for source_angle, theta, time_value in (
        (0.3, 0.8, 0.2),
        (0.2, 1.5, -0.2),
        (0.9, 2.8, 1.0),
        (1.55, 0.01, 1.56),
    ):
        rho = shell.radial_angle(time_value)
        start = np.array([math.cos(source_angle), math.sin(source_angle), 0.0])
        end = np.array(
            [
                math.cos(rho),
                math.sin(rho) * math.cos(theta),
                math.sin(rho) * math.sin(theta),
            ]
        )
        distance = shell.flight(time_value, source_angle, theta)
        direction = end - (start @ end) * start
        direction = direction / np.linalg.norm(direction)
        geodesic = solve_ivp(
            lambda _, z: np.r_[z[3:], -z[:3]],
            (0.0, distance),
            np.r_[start, direction],
            rtol=2e-13,
            atol=1e-14,
            method="DOP853",
        )
        if np.max(np.abs(geodesic.y[:3, -1] - end)) > 5e-12:
            raise ArithmeticError("Unit-sphere geodesic failed to reach the receiver")
    # Independently integrate angular measure using first arrivals as thresholds.
    for emission, source_radius in ((-0.45, 0.35), (-0.2, 1.0), (0.0, 1.0), (0.2, 1.0)):
        rho_s = math.atan(source_radius)
        for tm in (0.7, 1.1, 1.54):
            if shell.flight(tm, rho_s, 0.0) > tm - emission:
                angle = 0.0
            elif shell.flight(tm, rho_s, math.pi) <= tm - emission:
                angle = math.pi
            else:
                angle = brentq(
                    lambda q: shell.flight(tm, rho_s, q) - (tm - emission), 0.0, math.pi
                )
            measured = (2 / math.pi) * quad(lambda u: math.sin(u) ** 2, 0.0, angle)[0]
            if abs(measured - shell.fraction(emission, rho_s, tm, 0.0)) > 2e-12:
                raise ArithmeticError("Finite-time coverage fails its angular integral")


def study():
    parents = json.loads((INPUTS / "holdout.json").read_text())["rows"]
    endpoints = [r for r in parents if r["status"] == "upper_radius_limit"]
    if len(endpoints) != 4:
        raise ValueError("Expected both positive-radius starts on two fine grids")
    shell = VacuumShell(
        json.loads((INPUTS / "plateau.json").read_text())["plateau_potential"]
    )
    geometry_checks(shell, endpoints)
    sources = {
        "early_extended_coverage_from_point": shell.launch(-0.45, 0.35),
        "early_partial_coverage_from_point": shell.launch(-0.2, 1.0),
        "offset_at_bounce": shell.launch(0.0, 1.0),
        "offset_after_bounce": shell.launch(0.2, 1.0),
        "center_at_bounce": shell.launch(0.0, 0.0),
    }
    data = {}
    for row in endpoints:
        radius = row["final"]["a"]
        time = shell.time(radius)
        received = shell.centered_light(radius)
        after = shell.centered_light(math.e * radius)
        point = shell.launch(received["central_emission_T"], 0.0)
        if not all(
            abs(event["radius"] / radius - 1) < 2e-11
            for event in point["events_in_expansion"].values()
        ):
            raise ArithmeticError(
                "Past-cone launch fails its forward shell-arrival check"
            )
        remaining = FUTURE - time
        threshold = 1 / math.tan(remaining)
        if (
            abs(
                threshold * shell.lapse / math.sqrt((shell.scale * radius) ** 2 - 1) - 1
            )
            > 2e-13
        ):
            raise ArithmeticError(
                "Late radial threshold disagrees with its algebraic form"
            )
        future = shell.launch(time, radius)
        local_horizon = math.asin(1 / (shell.scale * radius))
        if (
            abs(
                future["supremum_fraction_at_finite_times"]
                / cap_fraction(local_horizon)
                - 1
            )
            > 1e-9
        ):
            raise ArithmeticError(
                "Bulk and intrinsic horizons disagree on the vacuum shell"
            )
        fresh_core = shell.launch(time, 0.0, math.atan(2 * radius / 3))
        edge = fresh_core["events_in_expansion"]["nearest"]
        if (
            edge["status"] != "arrived"
            or abs(
                shell.time(edge["radius"])
                - math.atan(edge["radius"])
                - time
                + math.atan(2 * radius / 3)
            )
            > 2e-13
        ):
            raise ArithmeticError(
                "Extended central source failed its radial-null timing check"
            )
        data[row["label"]] = {
            "radius": radius,
            "launch_T": time,
            "remaining_global_time": remaining,
            "late_minimum_radius_for_any_contact_exclusive": threshold,
            "late_offset_point_at_three_quarter_radius": shell.launch(
                time, 0.75 * radius
            ),
            "late_point_on_shell": future,
            "late_centered_luminous_ball": fresh_core,
            "centered_flash_to_endpoint": received,
            "centered_flash_one_efold_later": after,
            "central_emission_window_for_one_efold": after["central_emission_T"]
            - received["central_emission_T"],
        }
    return {
        "assumed_plateau_energy": shell.energy,
        "vacuum_bounce_radius": 1 / shell.scale,
        "upper_global_time": FUTURE,
        "example_point_launches": sources,
        "matched_radius_controls": data,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    target = parser.parse_args().output
    result = study()
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(
        json.dumps(result, sort_keys=True, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    main()
