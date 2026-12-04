"""Plot the closed preparation and the native-to-homogeneous matching experiment.

Run python -I -B figure.py alongside the archived JSONs. The underlying equations
and native input states are in these study directories:
https://github.com/maldonado-research/HDblast/tree/main/research/HDBLAST_EMPTY_MODE_PREPARATION_20261204
https://github.com/maldonado-research/HDblast/tree/main/research/HDBLAST_DYNAMIC_RESERVOIR_20261204/density
"""
import argparse
import json
import math
from pathlib import Path
import runpy

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import numpy as np

HERE = Path(__file__).resolve().parent
RECEIVER = HERE.parent / "HDBLAST_DYNAMIC_RESERVOIR_20261204" / "density"
CASES = {"center": ("Center", "#197277"), "half_positive": ("Positive offset", "#a7482d")}
GRIDS = {"oct_mesh": "8×", "quad_mesh": "4×"}


def read(path):
    return json.loads(path.read_bytes())


def preparation_panel(ax):
    model = runpy.run_path(str(HERE / "rectifier.py"))
    data = read(HERE / "rectifier-results.json")
    kinds = [
        ("smooth_even", "Smooth nonlinear, η = 0.96", "#146970", "-"),
        ("smooth_even_lower_coupling", "Smooth nonlinear, η = 0.90", "#c06232", "--"),
        ("odd_linear", "Odd linear, η = 0.96", "#675487", "-."),
    ]
    scale = 1e4
    for kind, label, color, style in kinds:
        expected = data["results"][kind]["center"]
        c = math.cos(data["preparation_angles"]["center"])
        solution = model["integrate"](c, kind, refined=True)
        node = solution.t_events[0][model["SWITCH_NODE"] - 1]
        times = np.linspace(0, node, 1201)
        _, y, _, py = solution.sol(times)[:4]
        energy = model["U0"] * ((model["R"] * y)**2 + py**2)
        np.testing.assert_allclose(energy[-1], expected["sixth_zero"]["slow_energy"], rtol=1e-8)
        np.testing.assert_allclose(node / model["OMEGA"], expected["sixth_zero_proper_time"], rtol=1e-9)
        if energy[0] != 0 or np.any(energy < 0):
            raise ValueError("Invalid plotted preparation energy")
        ax.plot(1e3 * times / model["OMEGA"], scale * energy, label=label,
                color=color, linestyle=style, linewidth=2.4)
        ax.plot(1e3 * node / model["OMEGA"], scale * energy[-1], "o", color=color, markersize=4)
    ref = scale * data["energy_comparison"]
    ax.axhline(ref, color="#454a53", ls=(0, (2, 3)), lw=1.3)
    ax.text(0.02, ref + 0.14, "0.0006 reference", transform=ax.get_yaxis_transform(),
            color="#454a53", size=9, va="bottom")
    ax.set(xlim=(0, 12), ylim=(-.19, 7.1), xticks=[0, 2, 4, 6, 8, 10, 12],
           yticks=[0, 1, 2, 3, 4, 5, 6, 7],
           xlabel="Emitter proper time (10⁻³ model units)",
           ylabel="Slow-mode energy (10⁻⁴ model units)")
    ax.legend(loc="upper left", bbox_to_anchor=(-.02, -.20), frameon=False, fontsize=9,
              ncol=1, handlelength=2.7, borderaxespad=0)
    ax.set_title("Closed preparation at fixed radius", loc="left", weight="bold", fontsize=14, pad=12)


def late_curve(row, density):
    state, prep = row["final"], row["prepared"]
    phase = prep["slow_phase"]
    transfer = np.array(row["transfer"])
    initial = transfer @ [math.cos(phase), math.sin(phase)]
    np.testing.assert_allclose(initial, transfer @ prep["slow_unit_quadratures"], atol=5e-13)
    wall = density["DensityWall"](state, 0.111, prep["slow_energy"], initial)
    sol = wall.solve(density["END"])
    times = np.unique(np.r_[sol.t, np.linspace(0., sol.t[-1], 1201), sol.t_events[2]])
    fields = sol.sol(times)
    bg = np.asarray([wall.background(t, y) for t, y in zip(times, fields.T)])
    radius, fraction = bg[:, 0], fields[3] / bg[:, 8]
    if (np.any(np.diff(radius) < 0) or radius[-1] <= radius[0] or not np.all(np.isfinite(fraction))
            or min(fraction) < -1e-9 or max(fraction) > 1 + 1e-8):
        raise ValueError("Invalid shell radius or radiation fraction")
    ref = row["receiver"]["primary"]
    np.testing.assert_allclose(fraction[-1], ref["end_radiation_fraction"], rtol=3e-7, atol=1e-17)
    np.testing.assert_allclose(radius[-1], ref["end_radius"], rtol=3e-7)
    first = ref["first_radiation_majority"]
    if bool(len(sol.t_events[2])) != (first is not None):
        raise ValueError("Radiation threshold event differs from the joint record")
    if first is not None:
        event = sol.t_events[2][0]
        np.testing.assert_allclose(state["a"] * np.exp(sol.sol(event)[0]), first["radius"], rtol=3e-7)
    return radius, fraction


def shell_panel(ax, records):
    density = runpy.run_path(str(RECEIVER / "check.py"))
    handles = []
    max_radius = 0.
    for case, (name, color) in CASES.items():
        for grid, grid_name in GRIDS.items():
            row = records[f"{grid}_{case}"]
            eligible = row["status"] == "upper_radius_limit" and row["gate_stayed_closed"]
            if eligible != ("receiver" in row):
                raise ValueError("Joint run and receiver eligibility disagree")
            if not eligible:
                continue
            a, fraction = late_curve(row, density)
            max_radius = max(max_radius, a[-1])
            if grid == "oct_mesh":
                line, = ax.plot(a, 100 * fraction, color=color, lw=2.5, label=f"{name} · {grid_name}")
                event = row["receiver"]["primary"]["first_radiation_majority"]
                if event is not None:
                    radius = event["radius"]
                    ax.scatter([radius], [50], color=color, s=21, zorder=5)
                    ax.annotate(f"a = {radius:,.0f}", (radius, 50), xytext=(8, 7),
                                textcoords="offset points", fontsize=9, color=color)
            else:
                # Equal log-radius spacing makes nearly coincident grid runs individually visible.
                samples = np.geomspace(a[0], a[-1], 18)
                line, = ax.plot(samples, 100*np.interp(samples, a, fraction), ls="none", marker="o",
                                color=color, markerfacecolor="white", markersize=4.1,
                                label=f"{name} · {grid_name}")
            handles.append(line)
    if not handles:
        return stopped_panel(ax, records)
    ax.set_xscale("log")
    ax.set_ylim(-3, 103)
    ax.set_xlim(115, 1.04 * max_radius)
    tick_values = [v * 10**p for p in range(2, int(np.ceil(np.log10(max_radius)))+1)
                   for v in (1, 2, 5) if 120 < v*10**p < max_radius]
    ax.set_xticks([120, *tick_values])
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, pos: f"{v:,.0f}"))
    ax.set_yticks([0, 25, 50, 75, 100])
    ax.axhline(50, color="#454a53", ls=(0, (2, 3)), lw=1.3)
    ax.text(.98, 52.0, "50% of shell energy", transform=ax.get_yaxis_transform(),
            size=9, ha="right", va="bottom", color="#454a53")
    ax.set(xlabel="Shell radius (model units, logarithmic scale)", ylabel="Radiation share of shell energy (%)")
    ax.set_title("Matched late shell evolution", loc="left", weight="bold", fontsize=14, pad=12)
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(-.02, -.20), frameon=False,
              fontsize=9, ncol=2, handlelength=2.3, columnspacing=1.1, borderaxespad=0)
    return "Right: the homogeneous late shell model starts at radius 120 with the actual transported oscillator state."


def stopped_panel(ax, records):
    positions = list(range(4))
    labels = []
    for pos, (grid, case) in zip(positions, ((g, c) for c in CASES for g in GRIDS)):
        row = records[f"{grid}_{case}"]
        a = row["final"]["a"]
        ax.plot(a, pos, marker="o" if grid == "oct_mesh" else "s", color=CASES[case][1], markersize=7)
        labels.append(f"{CASES[case][0]} · {GRIDS[grid]}")
    ax.axvline(120, color="#454a53", lw=1.3, ls="--", label="Matching radius")
    ax.set_yticks(positions, labels=labels)
    ax.set_xscale("log")
    ax.set_ylim(-.45, 3.45)
    ax.set_xlabel("Native stopping radius (model units, logarithmic scale)")
    ax.set_title("Native stopping states", loc="left", weight="bold", fontsize=14, pad=12)
    ax.legend(frameon=False, loc="upper left", bbox_to_anchor=(0, -.20), fontsize=9)
    return "Right: no native state reached the late match with its density-dependent interaction still closed."


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--joint", type=Path, default=HERE / "joint-results.json")
    parser.add_argument("--output", type=Path, default=HERE / "oscillator-handoff.png")
    args = parser.parse_args()
    rows = read(args.joint)["rows"]
    if set(rows) != {f"{grid}_{case}" for grid in GRIDS for case in CASES}:
        raise ValueError("Need all four jointly evolved preparation and mesh records")
    plt.rcParams.update({"font.family":"DejaVu Sans", "font.size":10, "axes.labelsize":10,
                         "axes.edgecolor":"#59616b", "axes.labelcolor":"#252b33",
                         "xtick.color":"#343b45", "ytick.color":"#343b45", "text.color":"#222a33"})
    fig, (left, right) = plt.subplots(1, 2, figsize=(11.4, 5.1))
    fig.subplots_adjust(left=.08, right=.98, bottom=.33, top=.79, wspace=.29)
    fig.text(.08,.932,"From an empty oscillator to a shell pulse", fontweight="bold", fontsize=19)
    for ax in (left, right):
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", color="#e0e3e7", lw=.7)
        ax.set_axisbelow(True)
    preparation_panel(left)
    caption = shell_panel(right, rows)
    fig.text(.08,.065, "Left: energy per source copy per unit solid angle in the center preparation. Curves end at the sixth donor zero crossing.",
             fontsize=9, color="#444c54")
    fig.text(.08,.031, caption, fontsize=9, color="#444c54")
    fig.savefig(args.output, dpi=200, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
