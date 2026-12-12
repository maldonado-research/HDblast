"""Generate the comparison chart and a two-page summary from the 4096-step record."""
import json
from pathlib import Path
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
DATA = json.loads((HERE/"response-4096.json").read_text())
BLUE, ORANGE, INK, MUTED, LIGHT = "#176E82", "#B54822", "#122E42", "#456172", "#DCE6EB"
mpl.rcParams.update({"font.family": "DejaVu Sans", "text.color": INK, "axes.labelcolor": INK,
                     "xtick.color": MUTED, "ytick.color": MUTED, "pdf.fonttype": 42})


def chart():
    fig, axes = plt.subplots(1, 2, figsize=(10.6, 4.5))
    fig.subplots_adjust(left=.082, right=.979, top=.75, bottom=.21, wspace=.115)
    for ax, k, label in zip(axes, ("early", "late"), ("Earlier window", "Later window")):
        x = np.arange(1000, 1461, 10)/1000
        first, _, last = DATA["windows"][k]
        ax.set_title(f"{label}   /   {first:g} to {last:g}", fontsize=11, pad=11, loc="left")
        ax.set_axisbelow(True)
        ax.grid(axis="y", color=LIGHT, lw=.75)
        ax.axhline(0, color=INK, lw=1, zorder=1)
        for sign, color in [(-1, BLUE), (1, ORANGE)]:
            cases = [r[k]["cases"][:47] for r in DATA["rows"] if r["sign"] == sign]
            lo = np.min([[item["min_growth"] for item in z] for z in cases], axis=0)
            hi = np.max([[item["max_growth"] for item in z] for z in cases], axis=0)
            ax.vlines(x+sign*.002, lo, hi, color=color, lw=1.65)
        ax.set(xlim=(.989, 1.471), ylim=(-172, 152), xticks=[1, 1.10, 1.20, 1.30, 1.40, 1.46],
               yticks=[-150, -100, -50, 0, 50, 100, 150])
        ax.tick_params(axis="both", length=0, pad=5, labelsize=9)
        ax.spines[:].set_visible(False)
    axes[0].set_ylabel("Fractional growth rate", labelpad=8, fontsize=10)
    axes[1].tick_params(labelleft=False)
    fig.text(.526, .073, "Source radius (milliradians)", ha="center", fontsize=10)
    fig.text(.082, .90, "Whole pattern on the receiving shell", fontsize=14, weight="bold")
    fig.legend([Line2D([], [], color=c, lw=4) for c in (BLUE, ORANGE)],
               ["Fixed end", "Free end"], frameon=False, ncol=2,
               loc="upper right", bbox_to_anchor=(.985, .986), fontsize=11)
    fig.text(.082, .012, "Each bar spans the timing uncertainty and both channel laws. Positive values mean growth. Rates use inverse model time.",
             color=MUTED, fontsize=9)
    fig.savefig(HERE/"windows.png", dpi=190, facecolor="white")
    plt.close(fig)


URL = "https://github.com/maldonado-research/HDblast/"
ROOT = URL+"tree/main/research/HDBLAST_LOCAL_TENSOR_20261212/"
PLAN = URL+"commit/a5982e1dfea88adbfa1e5615c194fc60ba10c800"


def page(number, title):
    f = plt.figure(figsize=(8.5, 11))
    def text(y, value, size=11.5, color=INK, bold=False, x=.085, link=None):
        return f.text(x, 1-y, value, fontsize=size, weight="bold" if bold else "normal",
                      color=color, va="top", linespacing=1.38, url=link)
    text(.05, "HDBLAST    /    RESEARCH NOTE                                  12 DECEMBER 2026", 10, BLUE, True)
    text(.097, title, 21, bold=True)
    f.add_artist(Line2D([.085, .915], [.085, .085], color=LIGHT))
    text(.933, "Ricardo Maldonado     /     HDblast", 9, MUTED)
    text(.933, "Study and code", 9, BLUE, True, .55, ROOT)
    text(.933, "Test plan", 9, BLUE, True, .755, PLAN)
    text(.933, f"{number} / 2", 9, MUTED, x=.875)
    return f, text


def brief():
    with PdfPages(HERE/"brief.pdf", metadata={"Title": "Can a small patch reveal an echo?",
                  "CreationDate": None, "ModDate": None}) as pdf:
        f, t = page(1, "Can a small patch reveal an echo?")
        t(.157, "In the simulation, a wave reflects inside a source. A fixed end reverses the\n"
          "wave’s sign. A free end preserves it. We asked whether a small patch pushing\n"
          "in different directions could reveal which kind of echo had returned.", 12)
        t(.255, "First test with a fixed spatial pattern", 14, BLUE, True)
        t(.293, "The earlier test selected 49 ripple sizes. When we included the rest of the\n"
          "pattern, a wider patch made both signals fade. A search in the model suggested\n"
          "a later time to look. We recorded a prediction before testing 23 new patch sizes.")
        ax = f.add_axes([.046, .312, .91, .324])
        ax.imshow(plt.imread(HERE/"windows.png"))
        ax.set_axis_off()
        t(.703, "All 23 new sizes passed at the later time", 14, BLUE, True)
        t(.745, "For the smooth patches we tested, the whole pattern grew with a fixed end\n"
          "and faded with a free end. Both ways of modeling the channel length agreed.\n"
          "A second wave calculation matched all 36 signs checked at selected times.")
        t(.846, "These are related calculations in one model. They use no observations of the sky.", 10.5, ORANGE, True)
        pdf.savefig(f)
        plt.close(f)
        f, t = page(2, "Where the echo test breaks")
        t(.156, "The patch represents a directional stress on an emitting shell. It sends a ripple\n"
          "through a five-dimensional space to the shell that represents our universe.\n"
          "We prescribe the stress and the alignment of the two mirrored sources.")
        t(.259, "A small source cannot fill the old filter", 14, BLUE, True)
        t(.306, "9.45 parts per million", 23, bold=True)
        t(.365, "That is about the largest share of squared stress strength that can fit into the\n"
          "old 49 orders at a radius of 0.00146 radians. The bound requires the stress\n"
          "itself to be confined, transverse and trace-free, including at the patch edge.\n"
          "It measures neither emitted energy nor the odds of the hypothesis being true.")
        t(.492, "The direction of the push matters too", 14, BLUE, True)
        t(.535, "Adding the 53 tested profiles in any positive proportions preserved the later\n"
          "signs when they shared the same center, orientation and time history. Reversing\n"
          "one profile changed the result. Subtracting the narrowest standard patch from\n"
          "the widest, with each first set to equal strength, made both signals grow.")
        t(.668, "When the patch spreads, the distinction fails", 14, BLUE, True)
        t(.712, "We then let the pattern spread at half the local speed of light, a chosen test\n"
          "value. At the middle reading, only 9 of the 47 standard sizes still distinguished\n"
          "the echoes. By the last reading both signals faded for all 47 sizes. We need a\n"
          "material model that predicts how far and how fast the pattern spreads.")
        t(.85, "The simulated receiving shell is contracting. No hot Big Bang has been produced.", 10.5, ORANGE, True)
        pdf.savefig(f)
        plt.close(f)


if __name__ == "__main__":
    chart()
    brief()
