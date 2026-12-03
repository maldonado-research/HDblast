"""Plot the continued contraction, scalar reversal and local phase dependence."""

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


def compare_coupled(phase, native, parameters):
    """Check ratios from raw native exit/entry actions at the same phase and field planes."""
    fine_points = {}
    max_difference = 0.0
    num_points = 0
    for history in native["rows"]:
        mesh = history["mesh"]
        local = phase["rows"][mesh + "_two_mode"]["return_layer"]
        angles = np.asarray(local["phase_radians"])
        values = np.asarray(local["action_ratio"])
        expected_quarters = {0, 2} if mesh == "oct_mesh" else {0, 1, 2, 3}
        branches = history["branches"]
        step = min(b["step_mdelta"] for b in branches)
        fine = [b for b in branches if b["step_mdelta"] == step]
        if {b["phase_quarters"] for b in fine} != expected_quarters or len(fine) != len(
            expected_quarters
        ):
            raise ValueError(f"Missing coupled phase controls at {mesh}")
        points = []
        for branch in fine:
            phi = branch["phase"]
            (index,) = np.flatnonzero(np.isclose(angles, phi, rtol=0.0, atol=2e-14))
            entry, exit_state = branch["entry"], branch["exit"]
            np.testing.assert_allclose(
                [entry["phi"], exit_state["phi"]],
                [
                    parameters["drive_start"] + parameters["drive_width"],
                    parameters["drive_start"],
                ],
                rtol=0,
                atol=2e-17,
            )
            if entry["pi"] >= 0 or exit_state["pi"] >= 0 or entry["action"] <= 0:
                raise ValueError(
                    "Phase comparison requires a descending resolved traversal"
                )
            ratio = exit_state["action"] / entry["action"]
            if not np.isclose(ratio, branch["action_ratio"], rtol=2e-13, atol=0):
                raise ValueError(
                    f"Native output differs from endpoint actions at {mesh}, phase {phi}"
                )
            difference = abs(ratio / values[index] - 1.0)
            if difference > 2e-8:
                raise ValueError(
                    f"Native and local action ratios differ at {mesh}, phase {phi}: {ratio} vs {values[index]}"
                )
            bounds = local["phasor_bounds"]
            if not bounds["min_action_ratio"] <= ratio <= bounds["max_action_ratio"]:
                raise ValueError("Full-collar result outside all-phase enclosure")
            points.append((phi, ratio))
            max_difference = max(max_difference, difference)
            num_points += 1
        fine_points[mesh] = np.asarray(sorted(points))
    if set(fine_points) != {"quad_mesh", "oct_mesh"}:
        raise ValueError("Missing a coupled radial mesh")
    print(
        f"Verified {num_points} phase comparisons; largest relative action-ratio difference {max_difference:.3g}",
        flush=True,
    )
    return fine_points


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--live", type=Path, required=True)
    parser.add_argument("--traces", type=Path, required=True)
    parser.add_argument("--phase", type=Path, required=True)
    parser.add_argument(
        "--recross",
        type=Path,
        help="Coupled phase branches; defaults to the same product tree",
    )
    parser.add_argument("--previous", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    live = json.loads(args.live.read_bytes())
    rows = {r["label"]: r for r in live["rows"]}
    earlier = {r["label"]: r for r in json.loads(args.previous.read_bytes())["rows"]}
    report = json.loads(args.phase.read_bytes())
    styles = [
        ("double_mesh_two_mode", "2×", "#9c4835", ":"),
        ("quad_mesh_two_mode", "4×", "#356e9a", "--"),
        ("oct_mesh_two_mode", "8×", "#17544b", "-"),
    ]
    fig, (radius, scalar, phase) = plt.subplots(
        1, 3, figsize=(12.2, 4.0), layout="constrained"
    )
    for order, (label, mesh, color, linestyle) in enumerate(styles):
        if label not in rows:
            raise ValueError(f"Missing registered trajectory {label}")
        with np.load(args.traces / (label + ".npz"), allow_pickle=False) as z:
            # The x origins differ slightly between meshes. Use the same physical
            # event for all three and retain actual time intervals thereafter.
            t = z["t"]
            start = earlier[label]["end_time"]
            times = np.r_[start, t[t > start]]
            if len(times) < 2 or t[0] > start:
                raise ValueError(f"Trace does not span its historical cutoff: {label}")
            for ax, field in [(radius, "a"), (scalar, "phi")]:
                value = np.interp(times, t, z[field])
                ax.plot(
                    times - start,
                    value,
                    color=color,
                    ls=linestyle,
                    lw=1.8,
                    label=mesh,
                    zorder=4 - order,
                )
                ax.plot(
                    times[-1] - start,
                    value[-1],
                    marker="o",
                    color=color,
                    ms=4,
                    clip_on=False,
                )
    radius.set(title="Shell contraction", ylabel="Shell radius (a/L)")
    scalar.set(title="Scalar reversal", ylabel="Shell scalar (φ)")
    scalar.axhline(0.36, color="#8d8a83", lw=0.8, zorder=-1)
    scalar.axhline(0.03, color="#8d8a83", lw=0.8, zorder=-1)
    scalar.text(
        0.98,
        0.36,
        "preparation threshold",
        ha="right",
        va="bottom",
        transform=scalar.get_yaxis_transform(),
        color="#55514d",
        fontsize=8,
    )
    scalar.text(
        0.02,
        0.03,
        "neutral drive",
        ha="left",
        va="bottom",
        transform=scalar.get_yaxis_transform(),
        color="#55514d",
        fontsize=8,
    )
    for ax in (radius, scalar):
        ax.set_xlabel("Shell time since earlier stop (Δt/L)")
        ax.set_xlim(left=0.0)
    radius.legend(title="Radial mesh", frameon=False, ncol=1, fontsize=9)

    returning = report["rows"]["oct_mesh_two_mode"]["return_layer"]
    angles = np.asarray(returning["phase_radians"], dtype=float)
    ratios = np.asarray(returning["action_ratio"], dtype=float)
    if (
        angles.size < 2
        or angles.shape != ratios.shape
        or np.any(np.diff(angles) <= 0)
        or not np.isclose(angles[0], 0.0)
        or angles[-1] >= 2 * np.pi
        or not np.all(np.isfinite(angles))
        or not np.all(np.isfinite(ratios))
        or np.any(ratios < 0)
    ):
        raise ValueError("Invalid phase scan for the finest returning history")
    phase.axhline(1.0, lw=0.9, ls="--", color="#55514d", zorder=-1)
    phase.plot(
        np.r_[angles, 2 * np.pi],
        np.r_[ratios, ratios[0]],
        lw=1.8,
        color="#694a91",
        label="Local calculation",
    )
    source = args.recross or (args.live.parents[1] / "recross/results.json")
    fine_points = compare_coupled(
        report, json.loads(source.read_bytes()), live["parameters"]
    )
    phases, measured = fine_points["oct_mesh"].T
    phase.scatter(
        phases,
        measured,
        color="#b14727",
        zorder=4,
        marker="D",
        s=33,
        linewidth=0.7,
        edgecolors="white",
        clip_on=False,
        label="Coupled shell (8×)",
    )
    bounds = returning["phasor_bounds"]
    phase.axhline(
        bounds["max_action_ratio"],
        lw=0.75,
        ls=":",
        color="#82708b",
        zorder=-1,
        label="All-phase bounds",
    )
    phase.axhline(
        bounds["min_action_ratio"], lw=0.75, ls=":", color="#82708b", zorder=-1
    )
    phase.legend(
        loc="upper right",
        frameon=True,
        facecolor="white",
        framealpha=0.93,
        edgecolor="none",
        fontsize=8,
    )
    phase.set(
        xlim=(0, 2 * np.pi),
        xlabel="Oscillator phase at re-entry (radians)",
        ylabel="Outgoing / incoming neutral action",
        title="Local return through the drive",
    )
    phase.set_xticks(
        [0, np.pi / 2, np.pi, 3 * np.pi / 2, 2 * np.pi], ["0", "π/2", "π", "3π/2", "2π"]
    )
    for ax in (radius, scalar, phase):
        ax.spines[["right", "top"]].set_visible(False)
        ax.grid(axis="y", alpha=0.18)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.output, dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    main()
