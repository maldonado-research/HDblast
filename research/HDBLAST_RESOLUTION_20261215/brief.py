"""Build the two-page HDblast detector overview (Python, ReportLab, DejaVu).

Run python3 -I -B brief.py with design.csv in this directory, or supply
the directory containing design.csv as the sole argument. The table uses that file.
Interval bounds are quoted from basis.md and sample_bounds.py.
"""
import argparse
import csv
from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.lib.utils import simpleSplit
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas


HERE = Path(__file__).resolve().parent
WEB = "https://maldonado-research.github.io/HDblast/resolution/"
STUDY = "https://github.com/maldonado-research/HDblast/blob/main/research/HDBLAST_RESOLUTION_20261215/"
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("study", type=Path, nargs="?", default=HERE)
folder = parser.parse_args().study
with (folder / "design.csv").open(encoding="utf-8") as f:
    data = {(row["test"], float(row["width"])): row for row in csv.DictReader(f)}
assert len(data) == 28
ideal = data["bands", 0]
assert 15500 < int(ideal["n"]) <= 15800
assert float(data["bands", .1]["minus"]) > float(data["bands", .1]["plus"])
assert float(data["bands", .2]["minus"]) < float(data["bands", .2]["plus"])

for name, font in [("Body", "DejaVuSans"), ("Bold", "DejaVuSans-Bold"), ("Head", "DejaVuSerif")]:
    pdfmetrics.registerFont(TTFont(name, "/usr/share/fonts/truetype/dejavu/"+font+".ttf"))

c = canvas.Canvas(str(HERE/"brief.pdf"), pagesize=(612, 792), invariant=1)
c.setTitle("HDblast | Can energy counts reveal which way energy flows?")
c.setAuthor("Ricardo Maldonado")
c.setSubject("Sharp energy thresholds, mean transfer and a two-source detector test")
ink, teal, rust, note = "#142F3D", "#00665E", "#A24019", "#3F5661"
rule, pale, warm = "#CBDAD8", "#EAF5F2", "#FAF2E9"


def text(x, y, s, size=10.5, font="Body", color=ink, align="left"):
    width = pdfmetrics.stringWidth(s, font, size)
    x -= width * {"left": 0, "center": .5, "right": 1}[align]
    assert 45 <= x and x+width <= 567 and 20 < y < 776, (s, x, width)
    c.setFont(font, size)
    c.setFillColor(HexColor(color))
    c.drawString(x, 792-y, s)
    return width


def paragraph(y, s, limit, x=47, width=517, size=10.6, lead=15.5, color=note):
    lines = simpleSplit(s, "Body", size, width)
    assert y + lead*(len(lines)-1) <= limit, (s, y + lead*(len(lines)-1), limit)
    for part in lines:
        text(x, y, part, size, color=color)
        y += lead


def line(x, y, right, bottom, color=rule, weight=.7):
    c.setStrokeColor(HexColor(color))
    c.setLineWidth(weight)
    c.line(x, 792-y, right, 792-bottom)


def box(x, y, width, height, color=pale):
    c.setFillColor(HexColor(color))
    c.roundRect(x, 792-y-height, width, height, 6, stroke=0, fill=1)


def link(x, y, s, url):
    width = text(x, y, s, 9.3, "Bold", teal)
    line(x, y+2, x+width, y+2, teal, .45)
    c.linkURL(url, (x, 792-y-4, x+width, 792-y+11), relative=0, thickness=0)


def base(pg, category, title):
    text(47, 36, "HDBLAST     /     ENERGY TRANSFER", 9, "Bold", teal)
    text(565, 36, "Ricardo Maldonado    •    15 December 2026", 9, color=note, align="right")
    line(47, 48, 565, 48)
    text(47, 74, category, 9, "Bold", rust)
    text(47, 109, title, 22.4, "Head")
    line(47, 739, 565, 739)
    link(47, 760, "Interactive detector comparison", WEB)
    link(257, 760, "Full study and code on GitHub", STUDY+"README.md")
    text(565, 760, f"MODEL STUDY      {pg} / 2", 8.8, "Bold", note, "right")


base(1, "UNKNOWN SOURCE     /     A LIMIT ON ENERGY BINS",
     "Can counts tell us which way energy flows?")
paragraph(138, "A parent particle converts into a pair. A moving quantum source can supply energy to the pair or take energy back. Can we tell which happened on average by counting how often the pair energy exceeds a set of thresholds?", 174, size=11.0, lead=16.2)

box(47, 190, 518, 97)
text(61, 212, "Any fixed finite list of sharp thresholds can miss the sign", 12, "Bold", teal)
paragraph(234, "In this regulated scattering model, for every such list we can construct two incoming states with identical probabilities in every bin and opposite mean energy shifts. Their free arrival times at the entrance have the same distribution. The conversion probabilities agree, as do the mean and variance of the incoming kinetic energy.", 277, 61, 489, 10.1, 14.2, ink)

text(47, 315, "How the construction works", 13, "Bold")
paragraph(336, "The two states are reflections in incoming energy. A polynomial change to their densities leaves the chosen counts unchanged while shifting their mean transfers in opposite directions. The proof uses the distinct onsets of the thresholds, analytic continuation and a separate interval calculation for the cut at the parent energy.", 387, size=10.25, lead=14.8)

text(47, 416, "One threshold at the parent energy", 13, "Bold")
paragraph(436, "In this example the fraction of pairs gaining energy is exactly the same for both states, about 58%. The sizes of the gains and losses determine the mean.", 454, size=10.2)
text(47, 479, "State", 9.2, "Bold", note)
text(129, 479, "Above parent energy", 9.2, "Bold", note)
text(565, 479, "Mean shift per conversion, parts per billion", 9.2, "Bold", note, "right")
line(47, 488, 565, 488)
zero = 433
scale = 209
for i, (sign, shade, bounds) in enumerate([(1, teal, "+0.32 to +0.54"), (-1, rust, "−0.54 to −0.32")]):
    y = 508 + i*32
    text(47, y+3, ["A", "B"][i], 10.6, "Bold", shade)
    text(129, y+3, "57.9% to 58.1%", 10.2, color=ink)
    line(zero-.6*scale, y+5, zero+.6*scale, y+5)
    line(zero+sign*.32*scale, y+5, zero+sign*.54*scale, y+5, shade, 7)
    text(zero+sign*.408*scale, y-3, bounds, 9.5, "Bold", shade, "center")
line(zero, 493, zero, 551, ink)
text(zero, 562, "0", 8.8, color=note, align="center")
paragraph(581, "The bars bound the mean change relative to the parent energy in this example only. In the general proof the states can depend on the thresholds, and the effect can be arbitrarily small.", 615, size=9.75, lead=13.6)

text(47, 638, "What would determine the sign?", 13, "Bold")
paragraph(659, "Compare the calibrated population mean of the pair energies with the parent energy. A representative sample can estimate the mean, subject to statistical and calibration errors. The theorem concerns fixed sharp cuts. It does not cover every detector response.", 693, size=10.2, lead=14.7)
link(47, 719, "Threshold proof", STUDY+"bins_limit.md")
link(182, 719, "Continuation", STUDY+"continuation.md")
link(302, 719, "Example and bounds", STUDY+"basis.md")
link(464, 719, "Mean energy", STUDY+"inverse.md")
c.showPage()

base(2, "TWO KNOWN SOURCES     /     DETECTOR DESIGN",
     "When can a simple count work?")
paragraph(138, "The original timing study used a different pair of states from A and B on page 1. The sources have the same free arrival statistics and conversion probability. Their mean shifts are about +3.39 and −3.39 parts per billion of the parent energy. The task is to identify which known source produced the pairs.", 189, size=10.8, lead=15.7)

text(47, 218, "Count a conversion if it falls in any of three intervals", 12.6, "Bold")
paragraph(239, "Write the pair energy as Ω + d(S − 1), where Ω is the parent energy and d is about 200 parts per million of Ω. Count a pair once if its measured S falls in the following ranges.", 257, size=10.15, lead=14.5)
box(47, 269, 518, 34)
text(306, 291, "1.055 < S ≤ 1.188          or          1.366 < S ≤ 1.557          or          S > 1.728", 10.4, "Bold", teal, "center")
p, q = [100*float(ideal[k]) for k in ("plus", "minus")]
paragraph(324, f"With ideal resolution, Source + puts about {p:.2f}% of conversions in these intervals and Source − puts {q:.2f}% there. Use independent conversions and give the candidates equal prior probabilities. Interval bounds bracket the sample size needed for 5% average decision error.", 357, size=10.1, lead=14.5)

for x, color, shade, label, caption in [
    (47, warm, rust, "15,500 are insufficient", "Even the best decision from this count has average error above 5%."),
    (312, pale, teal, "15,800 suffice", "Choose Source − at 4,989 or more hits. Otherwise choose Source +.")]:
    box(x, 372, 253, 74, color)
    text(x+12, 393, label, 11.6, "Bold", shade)
    paragraph(414, caption, 433, x+12, 230, 9.6, 13.4, ink)

text(47, 473, "Detector noise can reverse the ranking", 13, "Bold")
paragraph(493, "Nominal minimum detected conversions for 5% average error. Columns give the Gaussian standard deviation in parts per million of Ω, rounded to the nearest whole number.", 510, size=9.85, lead=14.1)
widths = [0., .05, .1, .2]
tests = ["bands", "1.2", "1.374", "1.7935"]
positions = [257, 349, 451, 562]
text(47, 533, "Counting rule", 9.3, "Bold", note)
for x, w in zip(positions, widths):
    label = "Ideal" if not w else f"{float(data['bands',w]['ppm']):.0f} ppm"
    text(x, 533, label, 9.3, "Bold", note, "right")
for i, test in enumerate(tests):
    y = 555 + 22*i
    line(47, y-14, 565, y-14)
    text(47, y, "Three intervals" if i==0 else f"S > {test}", 9.8, "Bold")
    for x,w in zip(positions, widths):
        n = int(data[test,w]["n"])
        assert n > 0
        best = n == min(int(data[t,w]["n"]) for t in tests)
        text(x, y, f"{n:,}", 10, "Bold" if best else "Body", teal if best else ink, "right")
line(47, 628, 565, 628)
paragraph(646, "Bold numbers mark the lowest requirement in each column. At 40 ppm, a single lower threshold outperforms the three intervals. These numerical estimates assume a calibrated offset, known detector response and no background events.", 677, size=9.7, lead=13.4)
paragraph(697, "This AI-assisted study gives no observational evidence for cosmic heating or a higher-dimensional Big Bang.", 700, size=9.05, color=note)
link(47, 719, "Source states", STUDY.replace("HDBLAST_RESOLUTION_20261215/", "HDBLAST_TIMING_20261215/")+"README.md")
link(178, 719, "Energy bins", STUDY+"bins.md")
link(294, 719, "Sample bounds", STUDY+"sample_bounds.py")
link(442, 719, "Numerical table", STUDY+"design.csv")
c.showPage()
c.save()
