"""Check both distance tests and two critical coupling brackets."""

from fractions import Fraction as F
from pathlib import Path
from importlib.util import spec_from_file_location, module_from_spec


def bounds(delta, coupling=F(1)):
    # Isolate the cached comparisons for each Hamiltonian.
    spec = spec_from_file_location("bounds", Path(__file__).with_name("checks.py"))
    c = module_from_spec(spec)
    spec.loader.exec_module(c)
    c.DELTA = delta
    c.COUPLING = coupling
    return c


def opens(c, energy):
    n, beta = 6, energy - F(49, 8)
    i, a = c.face(n, "A", beta, 1)
    j, b = c.face(n, "B", beta, 1)
    w = c.potential(n, range(4), "free", beta, 1)
    trial = c.rounded([[F(".005") * x for x in row] for row in w], 1)
    c.check((i, j, c.index(c.add(c.add(a, b), trial), 1)) == (0, 0, 1))


def closes(c, energy):
    n, beta = 6, energy - F(49, 8)
    count, x, y = c.assemble(n, "free", beta, F(1, 2), -1)
    # Neumann boundary half a unit beyond each inner face.
    extra, cap = c.eliminate(c.block(x, y, x), 4 * n, -1)
    c.check(count == extra == 0)
    for slab in ("A", "B"):
        neg, face = c.face(n, slab, beta, -1)
        c.check(neg == c.index(c.add(face, cap), -1) == 0)


def certify():
    opens(bounds(F(".08582")), F("4.999949"))
    closes(bounds(F(".08586")), F("5.000051"))
    print("Verified the short-gap and long-gap inequalities at both surplus endpoints.")

    energy = F("5.001")
    delta = F(1, 8)
    for gap, lo, hi in [(0, ".93900892", ".93900894"), (1, ".93920064", ".93920066")]:
        for lam, sign, count in [(lo, -1, 0), (hi, 1, 1)]:
            c = bounds(delta, F(lam))
            c.check(c.compare(7, energy, F(gap), sign) == count)
        print("Critical coupling at gap", gap, "lies between", lo, "and", hi)
    c = bounds(delta, F(".9391"))
    opens(c, energy)
    closes(c, energy)

    for edge, low, high in [
        ("5.001", ".9344", ".9397"),
        ("5.02", ".9153", ".9207"),
        ("4.98", ".9554", ".9608"),
    ]:
        b = F(49, 8) - F(edge) - 3 * delta / 2
        eps = (F(22, 7) / c.L) ** 2 / 20
        c.check(F(low) ** 2 + (delta / 2) ** 2 < b * b)
        c.check(F(high) ** 2 + (delta / 2) ** 2 > (b + eps) ** 2)
    print("Verified all-gap analytic brackets and the coupling 0.9391 test.")


if __name__ == "__main__":
    certify()
