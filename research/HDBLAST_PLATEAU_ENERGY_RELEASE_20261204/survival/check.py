"""Causal bubble coverage and optimistic radiation production on an expanding S^3."""

import argparse
import json
import runpy
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp

HERE = Path(__file__).resolve().parent
PARENT = HERE.parents[1] / "HDBLAST_EMITTER_INTERFERENCE_20261203" / "runs"
CRITICAL = 9.0 / (4.0 * np.pi)
END = 20.0  # initial Hubble times from the measured endpoint
RATES = (0.0, 0.05, CRITICAL, 2.0)


def ball(angle):
    """Volume on the unit three-sphere, evaluated stably for small angles."""
    if not 0 <= angle < np.pi:
        raise ValueError("The unsaturated light-cone formula needs angle below pi")
    if angle < 0.02:
        z = angle * angle
        return 4 * np.pi / 3 * angle**3 * (1 - z / 5 + 2 * z * z / 105 - z**3 / 945)
    return 2 * np.pi * (angle - np.sin(angle) * np.cos(angle))


def simulate(
    initial, potential, eta, speed, feedback=True, max_step=0.10, closed_reference=False
):
    a0, h0 = initial["a"], initial["H"]
    dust0, stiff0 = initial["chi_energy"], 0.5 * initial["pi"] ** 2
    old_rad, mass = initial["sheet"], initial["mu"]
    if feedback and closed_reference:
        raise ValueError("Choose one expansion law")
    flat = not (feedback or closed_reference)

    def fields(y):
        n, optical, radiation = y[:3]
        a = a0 * np.exp(n)
        dust, stiff, sheet = (
            dust0 * np.exp(-3 * n),
            stiff0 * np.exp(-6 * n),
            old_rad * np.exp(-4 * n),
        )
        vacuum = potential * np.exp(-optical)
        newrad = potential * radiation
        energy = vacuum + newrad + dust + stiff + sheet
        pressure = -vacuum + stiff + (newrad + sheet) / 3
        hsquared = (energy * (2 + energy) + mass / a**4 - 1 / a**2) / h0**2
        if closed_reference:
            fixed_energy = potential + dust + stiff + sheet
            hsquared = (
                fixed_energy * (2 + fixed_energy) + mass / a**4 - 1 / a**2
            ) / h0**2
        if not flat and hsquared <= 0:
            raise ValueError(
                "An expanding-branch clock has reached its domain boundary"
            )
        h = np.sqrt(hsquared) if not flat else 1.0
        return a, h, energy, pressure, vacuum, newrad, sheet, dust, stiff

    def rhs(t, y):
        n, optical, radiation, c0, c1, c2, angle, displacement, work = y
        a, h, e, p, w, r, sheet, dust, stiff = fields(y)
        dI = 4 * np.pi * eta * c2
        curvature = (speed / (a * h0)) ** 2 if not flat else 0.0
        return [
            h,
            dI,
            dI * np.exp(-optical) - 4 * h * radiation,
            1 - 3 * h * c0,
            c0 - 2 * curvature * c2 - 2 * h * c1,
            2 * c1 - h * c2,
            speed / (a * h0),
            initial["pi"] * np.exp(-3 * n) / h0,
            3 * h * (dust + 2 * stiff + 4 * (r + sheet) / 3),
        ]

    def decreasing_volume(t, y):
        return 4 * np.pi * eta * y[5] - 3 * fields(y)[1]

    def majority(t, y):
        a, h, e, p, w, r, sheet, dust, stiff = fields(y)
        return r - (w + dust + stiff + sheet)

    def end_acceleration(t, y):
        a, h, e, p, w, r, sheet, dust, stiff = fields(y)
        return 3 * (1 + e) * (e + p) + mass / a**4 - e * (2 + e)

    events = [decreasing_volume, majority]
    if feedback:
        events.append(end_acceleration)
    for event in events:
        event.direction = 1
    sol = solve_ivp(
        rhs,
        [0, END],
        np.zeros(9),
        method="DOP853",
        dense_output=True,
        events=events,
        rtol=2e-11,
        atol=1e-13,
        max_step=max_step,
    )
    if not sol.success or sol.t[-1] != END or sol.y[6, -1] >= np.pi:
        raise ValueError("Run did not finish on the registered domain")
    times = np.linspace(0, END, 401)
    history = sol.sol(times)
    F = np.asarray([fields(row) for row in history.T])
    density = potential + old_rad + dust0 + stiff0
    if (
        np.max(np.abs(F[:, 2] + history[8] - density)) > 5e-10
        or np.min(history[2]) < -1e-12
        or np.max(np.abs(history[7]))
        >= min(initial["phi"] - 0.03000000000006, 0.36 - initial["phi"])
    ):
        raise ValueError(
            "Energy conservation, positivity or plateau-domain check failed"
        )

    def direct_cone(end):
        at_end = sol.sol(end)[6]

        def integrand(start):
            n = sol.sol(start)[0]
            # In the flat control the spatial volume is Euclidean.
            chi = max(0.0, at_end - sol.sol(start)[6])
            volume = 4 * np.pi * chi**3 / 3 if flat else ball(chi)
            return (a0 * h0 / speed) ** 3 * np.exp(3 * n) * volume

        I = eta * quad(integrand, 0, end, epsabs=3e-9, epsrel=5e-9, limit=100)[0]
        return abs(I - sol.sol(end)[1]) / max(1.0, I)

    # Evaluate early and intermediate causal histories before subtracting extremely
    # close conformal clocks at large expansion factors.
    if max(direct_cone(x) for x in (0.5, 2.0, 5.0)) > 2e-8:
        raise ValueError("Independent past-volume integral disagrees with the moments")
    if flat:
        expected = 4 * np.pi * eta / 3 * (-np.expm1(-times)) ** 3
        if max(abs(4 * np.pi * eta * history[5] - expected)) > 2e-10:
            raise ValueError("Flat de Sitter hazard disagrees with its exact solution")

    def event_result(i):
        if not len(sol.t_events[i]):
            return None
        x = float(sol.t_events[i][0])
        y = sol.sol(x)
        a, h, e, p, w, r, sheet, dust, stiff = fields(y)
        return dict(
            time_H0=x,
            efolds=y[0],
            vacuum_fraction=w / potential,
            new_radiation_fraction=r / e,
            H_over_H0=h,
        )

    # A thermal fraction can take any value up to r at the same e and p if
    # thermal and unthermalized products both redshift as massless particles.
    # Constant relaxation rates simply attach a thermalization clock to each
    # packet emitted earlier. Direct positive quadrature avoids cancellation.
    def bath_share(lam):
        if eta == 0 or lam == 0:
            return 0.0

        # The common dilution to END cancels between these two integrals.
        # Integrate in comoving units to resolve even an exponentially small
        # late radiation density in the fixed expanding reference.
        def packet(x):
            n, I, _, _, _, c2 = sol.sol(x)[:6]
            return 4 * np.pi * eta * c2 * np.exp(-I + 4 * n)

        total = quad(packet, 0, END, epsabs=1e-12, epsrel=5e-12, limit=120)[0]
        bath = quad(
            lambda x: packet(x) * (-np.expm1(-lam * (END - x))),
            0,
            END,
            epsabs=1e-12,
            epsrel=5e-12,
            limit=120,
        )[0]
        if not 0 <= bath <= total or total <= 0:
            raise ValueError("Inconsistent thermal fraction")
        return bath / total

    result = dict(
        eta=float(eta),
        wall_speed=speed,
        feedback=feedback,
        closed_reference=closed_reference,
        end_time_H0=END,
        false_volume_starts_decreasing=event_result(0),
        radiation_majority=event_result(1),
        deceleration=event_result(2) if feedback else None,
        end_efolds=history[0, -1],
        end_H_over_H0=F[-1, 1],
        end_phi=initial["phi"] + history[7, -1],
        end_optical_depth=history[1, -1],
        end_new_radiation_fraction=F[-1, 5] / F[-1, 2],
        end_false_log_volume_relative_to_initial=3 * history[0, -1] - history[1, -1],
        max_conformal_angle=history[6, -1],
        end_bath_share_of_new_radiation={
            str(lam): bath_share(lam) for lam in (0.0, 0.01, 1.0)
        },
    )
    return result, (times, history, F)


def calculate():
    source = json.loads((PARENT / "holdout.json").read_text())["rows"]
    potential = json.loads((PARENT / "plateau.json").read_text())["plateau_potential"]
    output = {}
    plot_runs = {}
    bounds = {}
    coverage_bounds = runpy.run_path(str(HERE / "seeds.py"))["coverage_bounds"]
    for record in source:
        label = record["label"]
        if record["status"] != "upper_radius_limit":
            continue
        state = record["final"]
        bounds[label] = coverage_bounds(state["a"], potential)
        rows = []
        for eta in RATES:
            for feedback in (False, True):
                data, series = simulate(state, potential, eta, 1.0, feedback)
                rows.append(data)
                if label == "oct_mesh_half_positive":
                    plot_runs[(eta, feedback)] = series
        if label == "oct_mesh_half_positive":
            # Holding eta fixed changes the physical rate by 1/v^3. Equality
            # in flat space and the size of the curvature correction can be tested.
            prescribed, _ = simulate(
                state, potential, 0.05, 1.0, feedback=False, closed_reference=True
            )
            rows.append(prescribed)
            slow, _ = simulate(state, potential, 0.05, 0.5)
            rows.append(slow)
            fine, _ = simulate(state, potential, 0.05, 1.0, max_step=0.05)
            ref = next(r for r in rows if r["eta"] == 0.05 and r["feedback"])
            for key in (
                "radiation_majority",
                "false_volume_starts_decreasing",
                "deceleration",
            ):
                if (ref[key] is None) != (fine[key] is None):
                    raise ValueError(f"Refinement changed event {key}")
                if ref[key] and abs(ref[key]["time_H0"] - fine[key]["time_H0"]) > 2e-8:
                    raise ValueError(f"Unresolved crossing {key}")
        output[label] = rows
    if len(output) != 4:
        raise ValueError("Expected four expanding terminal histories")
    return (
        dict(
            rate_definition="nucleations per proper four-volume times v^3/H0^4",
            fixed_flat_de_sitter_asymptotic_volume_threshold=CRITICAL,
            finite_seed_bounds=bounds,
            runs=output,
        ),
        plot_runs,
    )


def figure(path, curves):
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 2, figsize=(10, 3.9), layout="constrained")
    for feedback, color in ((False, "#976334"), (True, "#28676f")):
        time, history, F = curves[(0.05, feedback)]
        n, I = history[:2]
        description = "Evolving shell" if feedback else "Fixed de Sitter rate"
        axes[0].plot(time, 3 * n - I, label=description, color=color, lw=2)
        axes[1].plot(time, F[:, 5] / F[:, 2], label=description, color=color, lw=2)
    axes[0].set(
        ylabel="Log surviving physical volume / initial volume",
        title="Volume still in the high-energy state",
    )
    axes[0].set_yscale("symlog", linthresh=2)
    axes[0].axhline(0, color="#888", lw=0.6)
    axes[1].set(
        ylabel="New radiation / total energy density",
        title="Energy deposited in massless products",
        ylim=(-0.03, 1.03),
    )
    axes[1].axhline(0.5, ls=":", lw=1, color="#666")
    for ax in axes:
        ax.set(xlabel="Time since release onset (initial Hubble times)")
        ax.spines[["right", "top"]].set_visible(False)
        ax.legend(frameon=False, fontsize=9)
        ax.grid(axis="y", alpha=0.18)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=160)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--figure", type=Path)
    args = parser.parse_args()
    report, curves = calculate()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
        json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n"
    )
    if args.figure:
        figure(args.figure, curves)


if __name__ == "__main__":
    main()
