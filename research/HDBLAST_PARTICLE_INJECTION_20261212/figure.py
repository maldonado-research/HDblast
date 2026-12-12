"""Plot the center design and three first ascents, ending traces at their first event."""
import argparse
from pathlib import Path
import runpy

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
navy, teal, red, ink, grey = "#254b87", "#05736a", "#b84720", "#142d41", "#506679"


def draw(output):
    live = runpy.run_path(str(HERE / "live/check.py"))
    replay = runpy.run_path(str(HERE / "detune/check.py"))["replay"]
    field = live["previous"](HERE.parent)
    launch = field['prepare'](HERE.parent, "center")
    design, program = live['evolve'](field, launch, 4.18, .005, True)
    end = design["pulse"]["windows"][0]["end"]
    s = np.linspace(0., end, 1001)
    k = np.array([program(t)[2][0] for t in s])
    e = np.array([program(t)[1][10] for t in s])/design["pulse"]["delivered"]

    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10.5, "text.color": ink,
                         "axes.labelcolor": ink, "xtick.color": grey, "ytick.color": grey,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "axes.edgecolor": "#aec1c9", "axes.titleweight": "bold"})
    fig, (a, b) = plt.subplots(1, 2, figsize=(12, 5.75), gridspec_kw={"width_ratios": [1, 1.16]})
    fig.subplots_adjust(left=.075, bottom=.237, right=.964, top=.72, wspace=.245)
    fig.text(.035, .905, "How precisely must the pulse match the changing particle mass?",
             weight="bold", fontsize=18)
    fig.text(.036, .846, "HDblast   /   Central simulation     •     Fixed pulse power     •     Nominal mass ratio 4.18",
             color=grey, fontsize=11.5)
    for ax in (a, b):
        ax.grid(axis='y', color="#dfebef", lw=.9)
        ax.tick_params(length=0, pad=6)
        ax.set_axisbelow(True)
    a.set_title("1   Program the source energy", loc="left", pad=15, fontsize=13)
    a.fill_between(s*1e3, 1., k, color="#edf4fc")
    a.plot(s*1e3, k, color=navy, lw=2.6)
    a.set(xlim=(0, end*1e3+.03), ylim=(.91, 4.15), yticks=[1, 2, 3, 4], xticks=range(5))
    a.set_ylabel("Energy per quantum  /  ε", labelpad=8)
    a.set_xlabel("Emitter time  ×  1,000", labelpad=8)
    i = np.searchsorted(e, .95)
    a.axvline(s[i]*1e3, ls=":", color=grey, lw=1.3)
    a.text(s[i]*1e3+.08, 1.48, "95% of the energy\nhas arrived", color=grey)
    a.text(.12, 3.92, "Upper limit", color=grey, fontsize=9)
    b.set_title("2   Change its calibration and replay", loc="left", pad=15, fontsize=13)
    b.set(xlim=(6, 21.5), ylim=(94, 101.18), yticks=[94, 96, 98, 100], xticks=[6, 9, 12, 15, 18, 21])
    b.set_xlabel("Receiver time after pulse  ×  1,000", labelpad=8)
    b.set_ylabel("Field position  /  crest  (%)", labelpad=8)
    b.axhline(100., color=grey, lw=1.2, ls='--')
    b.text(6.3, 100.26, "Crest", color=grey)
    for ppm, color, label in [(0, navy, "Design"), (70, teal, "+70 ppm"), (80, red, "+80 ppm")]:
        trace = []
        row = replay(field, launch, program, end, ppm, 2048, trace)
        x, y = np.asarray(trace).T
        x, y = x*1e3, y*100/.0012
        b.plot(x, y, color=color, lw=2.5, linestyle="--" if ppm == 80 else "-")
        b.scatter(x[-1], y[-1], color=color, s=46, marker="X" if ppm == 80 else "o", zorder=6)
        if row["status"] == "crest":
            b.text(x[-1], 100.28, label, color=color, ha="center", weight="bold")
        else:
            b.annotate(label+"\nturns back", xy=(x[-1], y[-1]-.1), xytext=(19.3, 96.35),
                       color=color, weight="bold", ha="center", arrowprops=dict(arrowstyle="->", color=color))
    fig.text(.036, .066, "One ppm is one part per million. Curves end at first contact with the crest or the first reversal.",
             fontsize=10.3, color=grey)
    fig.text(.036, .025, "The model assumes perfect conversion when allowed during the programmed interval. Times are dimensionless.",
             fontsize=10.3, color=grey)
    fig.savefig(output, dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    draw(parser.parse_args().output)
