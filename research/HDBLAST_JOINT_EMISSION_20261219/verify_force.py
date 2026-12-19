"""Run python3 -IB verify_force.py with PyMuPDF, NumPy and SciPy installed."""
import csv
import hashlib
from fractions import Fraction
import math
from pathlib import Path
import runpy

import pymupdf
from scipy.optimize import brentq


def check_cooling(base, page, junction_page):
    fixed = runpy.run_path(str(base / "aggregate.py"))["budget"](40)[-1]
    cooling = runpy.run_path(str(base / "cooling.py"))
    cone = runpy.run_path(str(base / "cone.py"))
    result = cooling["solve"](96, 32, 32)
    w0, w1, B, _, dual, primal, sharp = result
    assert math.isclose(dual, primal, rel_tol=1e-10)
    assert 0 < w0 < w1 < 1 and 0 < B*cooling["delta"] < 1
    t = math.sqrt(1 - cooling["length"]/cooling["sigma"])
    labels = (f"{fixed:.2f}", f"{sharp:.2f}", f"{100*(sharp/fixed-1):.0f}%",
              f"{math.sqrt(sharp/0.01):.0f} or more",
              f"{cooling['time']:.5f}", f"{cooling['store']:.6f}",
              f"{cooling['q']:.6f}", f"{cooling['sigma']:.6f}",
              f"{t:.4f}", f"{t**5:.4f}", f"{100*(1-t):.0f}%")
    for label in labels:
        assert label in page, label

    # Evaluate the endpoint deficits with angular integration first.
    for w in (w0, w1):
        x0 = brentq(lambda x: w*cone["ratio"](x) - 1 + B*cone["DELTA"], .1, 5.)
        F, _, residual = cone["integrate"]((x0, w/B), 0., cone["rule"](40))
        d = residual/F+cone["DELTA"]
        assert f"{100*d:.3f}%" in page

    # Last iteration above uses the terminal spectrum.
    emitted = t**5 * F * cone["COEFF"] * sharp * (1-d)
    e = cooling["e"]
    b = math.hypot(1, e) - 2*e*(cooling["sigma"]-cooling["q"])
    sigma = cooling["sigma"]-cooling["q"]
    required = (sigma*(cooling["g"]-8*sigma) - 6*b*cooling["store"]/e)/cooling["f"]
    assert f"{emitted:.3f}" in junction_page and f"{required:.3f}" in junction_page


def check_junction(base, page):
    proof = runpy.run_path(str(base / "certificate.py"))
    proof["verify"]()
    with (base / "prices.csv").open() as f:
        prices = [Fraction(w) for w, _ in csv.reader(f)]
    lower = (proof["end"]*sum(prices)/len(prices)-proof["qmax"])/proof["H"]
    upper = proof["power"]*proof["clock"]
    assert lower > Fraction("678.28") > Fraction("650.59") > upper
    assert lower/upper-1 > Fraction("0.0425")
    assert math.sqrt(16000/0.01) > 1264.91
    for label in ("678.28", "650.59", "4.25%", "1264.91",
                  str(proof["power"]), str(len(prices))):
        assert label in page, label


def check():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    here = Path(__file__).resolve().parent
    study = "HDBLAST_JOINT_EMISSION_20261219"
    base = next(d for d in (here, here.parent, here / "research" / study,
                             here.parent / "research" / study)
                if (d / "radial.py").is_file())
    radial = runpy.run_path(str(base / "radial.py"))
    trial = runpy.run_path(str(base / "angular_check.py"))["trial"]

    tex = (here / "force.tex").read_text(encoding="utf-8")
    pdf = here / "force.pdf"
    repo = "https://github.com/maldonado-research/HDblast/"
    expected = {repo + "blob/main/research/" + study + "/" + name
                for name in ("README.md", "radial.md", "cone.md", "angular_check.md",
                             "aggregate.md", "cooling.md", "modes.md", "junction.md",
                             "junction_check.md", "certificate.py", "prices.csv")}
    expected.update({repo + "tree/main/research/" + study,
                     "https://maldonado-research.github.io/HDblast/arrival/#joint"})
    with pymupdf.open(pdf) as doc:
        assert len(doc) == 4 and doc.metadata["title"] == "How radial can the radiation be?"
        assert {link["uri"] for p in doc for link in p.get_links()} == expected
        for page in doc:
            assert "19 December 2026" in page.get_text()
            bounds = page.rect + (15, 15, -15, -15)
            assert all(bounds.contains(pymupdf.Rect(*b[:4])) for b in page.get_text("blocks"))
        first, second, third, fourth = (p.get_text() for p in doc)

    assert f"{radial['j']:.8f}" in first
    assert f"{radial['demand']:.5f}" in first
    assert f"{100*radial['test'](5,48,56)[1]:.2f}%" in second
    assert tex.count(r"\barrow{") == 4
    for i, X in enumerate((10, 30, 100, 300)):
        k0, total, sine, loss = radial["test"](X, 48, 56)
        direct = trial(X, 32, 75)
        for a, b in zip((total, sine, loss, 1-loss), direct, strict=True):
            assert math.isclose(a, b, rel_tol=1e-10, abs_tol=1e-13), (X, a, b)
        if X == 10:
            assert f"{100*k0:.5f}%" in first
        angle = math.degrees(math.asin(sine))
        assert rf"\barrow{{{4-i}}}{{{X}}}{{{100*loss:.2f}}}" in tex
        assert f"{100*loss:.2f}%" in second
        assert f"{X}\n{total:.3f}\n{angle:.2f}∘\n{100*(1-loss):.2f}%" in second
        print(f"X={X:3d}  capacity={total:.3f}  angle={angle:.2f}°  loss={100*loss:.2f}%")
    check_cooling(base, third, fourth)
    check_junction(base, fourth)
    print("Four pages, 13 link targets, radial, cooling and junction results verified")
    print(hashlib.sha256(pdf.read_bytes()).hexdigest(), pdf.name)


if __name__ == "__main__":
    check()
