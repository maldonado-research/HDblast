"""Passively record accepted shell steps after the initial neutral drive."""

from pathlib import Path

NAMES = (
    "t",
    "a",
    "H",
    "phi",
    "pi",
    "K",
    "V",
    "electric",
    "magnetic",
    "R",
    "Y",
    "D",
    "clock",
    "em_work",
    "hubble_work",
    "mass_work",
    "mass_barrier",
    "parent_active",
)


def instrument(source):
    hooks = {
        "int main(int argc, char **argv) {": Path(__file__)
        .with_suffix(".hpp")
        .read_text()
        + "\nint main(int argc, char **argv) {",
        "    double t = 0., dt0 = cfl * s.dx;": "    ScalarRecord scalar_record;\n    double t = 0., dt0 = cfl * s.dx;",
        "Values wnew = wall(y, y[s.index(0, I)]);": "Values wnew = wall(y, y[s.index(0, I)]);\n        scalar_record.sample(t+dt,y,wnew);",
    }
    for original, addition in hooks.items():
        if source.count(original) != 1:
            raise ValueError(
                "Missing or ambiguous mechanism recorder anchor: " + original
            )
        source = source.replace(original, addition)
    return source
