"""Rebuild routing.pdf with Python 3.12, Matplotlib 3.10.8 and NumPy 2.3.5."""
from pathlib import Path
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import FancyBboxPatch
import numpy as np

base = Path(__file__).resolve().parent.parent
title = "Thermal beams with the same recoil"
site = "https://maldonado-research.github.io/HDblast/arrival/#thermal-routing"
repo = ("https://github.com/maldonado-research/HDblast/blob/main/research/"
        "HDBLAST_THERMAL_ROUTING_20261227/")
ink, grey, teal, rust = "#123448", "#405966", "#00665E", "#A53E19"
rule, mist, warm = "#CADBD8", "#EBF5F3", "#FBEFE7"
mpl.rcParams.update({"font.family": "DejaVu Sans", "pdf.fonttype": 42, "text.color": ink,
                     "axes.labelcolor": ink, "xtick.color": grey, "ytick.color": grey})


def put(x, y, s, size=11, c=ink, bold=False, **kwargs):
    fig.text(x, y, s, fontsize=size, weight="bold" if bold else "normal", color=c,
             va="top", linespacing=1.42, **kwargs)


def line(y):
    fig.add_artist(mpl.lines.Line2D([.09, .91], [y, y], transform=fig.transFigure,
                                    lw=1, color=rule))


def page(n, tag, heading):
    global fig
    fig = plt.figure(figsize=(8.27, 10.8))
    put(.09, .948, "HDBLAST     /     "+tag, 10, teal, True)
    put(.91, .948, "27 DECEMBER 2026", 10, grey, True, ha="right")
    put(.088, .898, heading, 21, ink, True)
    line(.082)
    put(.09, .059, "Ricardo Maldonado", 9, grey, True)
    put(.375, .059, "Study", 9, teal, url=repo+"README.md")
    put(.495, .059, "Derivation", 9, teal, url=repo+"beam.md")
    put(.655, .059, "Checks", 9, teal, url=repo+"checks.md")
    put(.775, .059, "Site", 9, teal, url=site)
    put(.91, .059, f"{n} / 4", 9, grey, True, ha="right")


def para(y, s):
    put(.09, y, s, 10.9)


def section(y, s):
    put(.09, y, s, 14.5, teal, True)


def finish():
    fig.canvas.draw()
    boxes = []
    for item in fig.texts:
        bb = item.get_window_extent(fig.canvas.get_renderer())
        assert bb.x0 > .05*fig.bbox.width and bb.x1 < .95*fig.bbox.width, item.get_text()
        assert bb.y0 > .02*fig.bbox.height and bb.y1 < .98*fig.bbox.height, item.get_text()
        assert not any(bb.overlaps(prev) for prev in boxes), item.get_text()
        boxes.append(bb)
    pdf.savefig(fig)
    plt.close(fig)


def response():
    ax = fig.add_axes([.145, .431, .746, .205])
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.grid(axis="y", lw=.7, color=rule)
    ax.tick_params(length=0, pad=6, labelsize=9.5)
    x = np.linspace(0, 2.5, 1251)
    ax.axvspan(2, 2.5, color=warm)
    ax.axvline(1.25, ls="--", lw=1.05, color=grey)
    ax.text(1.275, .988, "Old edge ≈ 1.25", va="top", fontsize=9.2, color=grey)
    ax.text(2.25, .63, "Beyond\n2 f", ha="center", color=rust, weight="bold", fontsize=9.4)
    for scale, color, at, dy in [(1.06, teal, .84, -.25), (1.40, rust, 1.55, .13)]:
        w = 1/(1+(x/scale)**8)
        assert np.all(np.diff(w) <= 0) and abs(w[round(scale*500)]-.5) < 1.e-12
        ax.plot(x, w, lw=2.5, color=color)
        ax.plot(scale, .5, "o", color=color, ms=5.5)
        y = 1/(1+(at/scale)**8)
        ax.text(at, y+dy, f"Q = {scale:.2f} f", color=color, weight="bold",
                ha="right" if color == teal else "left", fontsize=9.4)
    ax.set(xlim=(0, 2.5), ylim=(0, 1.04), yticks=[0, .5, 1],
           xticks=np.arange(0, 2.51, .5))
    ax.set_xlabel("Direction  q / f", fontsize=10, labelpad=6)
    ax.set_ylabel("Filter weight  W", fontsize=10, labelpad=7)


def diagram():
    ax = fig.add_axes([.09, .547, .82, .128])
    ax.set(xlim=(0, 1), ylim=(0, 1))
    ax.axis("off")

    def node(x, y, w, name, bg, col):
        ax.add_patch(FancyBboxPatch((x-w/2, y-.13), w, .26,
                                    boxstyle="round,pad=0.004,rounding_size=0.025",
                                    fc=bg, ec="none", zorder=3))
        ax.text(x, y, name, ha="center", va="center", color=col,
                weight="bold", fontsize=9.4, zorder=4)

    for y, one, two in [(.76, "Fast", "Slow"), (.24, "Slow", "Fast")]:
        ax.plot([.14, .24, .76, .86], [.5, y, y, .5], color=grey, lw=1.2)
        ax.annotate("", xy=(.56, y), xytext=(.445, y),
                    arrowprops={"color": grey, "arrowstyle": "-|>", "lw": 1.2})
        for x, label in [(.36, one), (.64, two)]:
            node(x, y, .155, label, mist if label=="Fast" else warm,
                 teal if label=="Fast" else rust)
    node(.085, .5, .16, "Split", ink, "white")
    node(.915, .5, .16, "Combine", ink, "white")


with PdfPages(base/"routing.pdf", metadata={"Title": title, "Author": "Ricardo Maldonado",
                                            "CreationDate": None, "ModDate": None}) as pdf:
    page(1, "THERMAL RADIATION", title)
    para(.833, "A hot surface in the HDblast model emits radiation toward an expanding shell.\n"
               "Can a different beam deliver the same power and push just as hard? Two\n"
               "passive designs match both quantities in stationary calculations at every\n"
               "source age from 0.10001 to 0.52. The settings can change between ages.")
    section(.689, "A smooth filter leaves a measurable tail in the model")
    response()
    put(.09, .354, "The curves show the two limits of the filter search. The dots mark half transmission\n"
                   "relative to the peak. The emitted spectrum also depends on the thermal input.", 9.4, grey)
    put(.09, .265, "Over 2.4%", 19, rust, True)
    put(.51, .265, "Over 98.7%", 19, teal, True)
    put(.09, .224, "of power crosses the old outer edge.", 10.2)
    put(.51, .224, "of power stays inside q ≤ 2 f.", 10.2)
    para(.166, "These regions overlap. Here q = sin³ θ measures direction from the normal,\n"
               "f sets the target width and W = 1 / [1 + (q / Q)⁸]. An angular measurement\n"
               "could separate either design from the original sharp-edged beam.")
    finish()

    page(2, "TWO DESIGNS", "What can stay inside the shell?")
    para(.833, "Each copy of a spherical harmonic receives one independent thermal input.\n"
               "The active indices run from n = 2 to 1,300,000, with n² copies each. At fixed\n"
               "n, higher frequencies travel closer to the normal. A high-pass filter can\n"
               "therefore concentrate power near the normal without a sharp angular cutoff.")
    section(.692, "Two paths can share one unpredictable wave")
    diagram()
    para(.533, "Split the filtered wave equally. Pass each half through both resonant loops\n"
               "in opposite orders. Fixed linear filters commute here, so both signals agree\n"
               "at the combiner. This requires matched hardware, empty auxiliary inputs\n"
               "and no reflections between the stages. Each arm now uses both lifetimes.")
    section(.395, "The recoil can also be matched without loops")
    para(.347, "A reciprocal two-port filter alone also works. Adjusting its width and overall\n"
               "transmission matches the outgoing power J and its power-weighted mean\n"
               "cosine. Their product gives normal momentum per time in units with c = 1.")
    line(.246)
    put(.09, .224, "Below 201", 16, teal, True)
    put(.505, .224, "Above 243.47", 16, ink, True)
    put(.09, .188, "Energy stored per outgoing power", 10.2)
    put(.505, .188, "Shell limit in the same units", 10.2)
    put(.09, .143, "Both limits use millionths of the anti-de Sitter light crossing time. The shell gives internal\n"
                   "radiation a pressure of one third its energy density and neglects hardware stress.", 9.4, grey)
    finish()

    page(3, "THE REFLECTED WAVE", "What the outgoing wave cannot tell us")
    para(.833, "With the index limit of 1,300,000, the two designs already store different\n"
               "amounts. At age 0.10001 the numerical fits give 8.91 for the two-port and\n"
               "82.30 for the crossed loops, in the same millionths as on page 2. Both\n"
               "send about 7.38% of their power beyond the original beam edge.")
    section(.688, "Turn the same two-port filter around")
    para(.639, "Now keep every n ≥ 2 and use the reciprocal filter without loops. Reversing\n"
               "its ports leaves the transmitted amplitude and phase unchanged at every\n"
               "frequency for the same input. The phase of the reflected wave changes.\n"
               "This changes how much energy stays inside while the wave is scattered.")
    ax = fig.add_axes([.102, .339, .806, .149])
    ax.set(xlim=(0, 1150), ylim=(-.25, 2.65))
    ax.axis("off")
    for y, value, text, label, c in [
        (2, 176, "Below 176", "Original orientation", teal),
        (1, 243.5, "Below 243.5", "Shell ceiling", grey),
        (0, 1000, "Over 1,000", "Reversed orientation", rust)
    ]:
        ax.barh(y, value, height=.27, color=c)
        ax.text(0, y+.23, label, fontsize=9.9, weight="bold", color=ink)
        ax.text(value+20, y, text, va="center", fontsize=9.7, weight="bold", color=c)
    put(.09, .315, "Stored radiation energy per outgoing power at age 0.10001, in millionths of a time unit.\n"
                   "The bars mark analytical bounds. Only the original orientation fits the shell.", 9.4, grey)
    para(.232, "The original orientation stays below 176 throughout the tested ages. In\n"
               "reverse, even the additional indices through four million alone exceed\n"
               "the shell ceiling at age 0.10001. Retuning within the search range cannot\n"
               "fix this. Measuring the outgoing wave alone cannot determine the stored\n"
               "energy or the pressure it exerts.")
    finish()

    page(4, "HEAT AND WORK", "Can the source keep operating?")
    para(.834, "Matching separate ages leaves an energy problem. The shell’s pressure law\n"
               "requires the stored work per area to rise by more than 0.00000652 between\n"
               "ages 0.10001 and 0.52 if the storage bound holds. Simply absorbing every\n"
               "return as heat provides no such work. A conversion process is needed.")
    section(.689, "The cost of warm ports")
    para(.640, "At age 0.10001, all open channels together could radiate over 122 times\n"
               "the target at temperatures of 1.35 to 1.41 million in model units. If only the\n"
               "external input is cold, every loss channel contributes thermal noise.")
    put(.09, .535, "99.9891%", 20, rust, True)
    put(.337, .537, "The mean external power reflection beyond 2 f must exceed\n"
                    "this value to keep 98.7% inside. The average weights each\n"
                    "mode by its equilibrium power.", 9.8)
    line(.438)
    section(.412, "A conditional way to recover work")
    para(.367, "Counting all returns jointly gives a reversible work allowance above 6.13%\n"
               "of emitted energy. In an ideal cycle, isolate each depleted mode inside 2 f,\n"
               "raise its energy spacing by 14.4%, then lower it in 32 equal steps with full\n"
               "thermal resets. The hot bath supplies the emitted energy and the work.")
    put(.09, .242, "Over 5.22% of emitted energy per batch", 14.5, teal, True)
    para(.199, "This is mean work with free control and unlimited reset time. The next test\n"
               "is whether a finite shell can reset modes fast enough while paying for\n"
               "control and storage. These calculations establish neither a visible plasma\n"
               "nor a higher-dimensional origin of the Big Bang.")
    finish()
