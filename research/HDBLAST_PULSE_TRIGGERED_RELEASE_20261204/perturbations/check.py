"""Regenerate the Euclidean saddle and real-time variation checks."""

import argparse
import json
import math
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    model = runpy.run_path(str(HERE.parent / "transition/model.py"))
    v, states = model["inputs"]()
    key = "oct_mesh_center"
    params = model["Parameters"](
        barrier=0.0003,
        frequency=4.0,
        damping=4.0,
        excursion=0.0,
        axion_strength=2e5,
        amplitude=2e-5,
        duration=0.5,
    )
    w = model["Wall"](states[key], v, params)
    # Stop after the crossings needed for the variation test.
    tr = w.solve(2.0)
    report = dict(
        parent_state=key,
        barrier_shape=w.b,
        field_width=w.F,
        potential=v,
        variations=runpy.run_path(str(HERE / "modes.py"))["analyze"](w, tr),
        isolated_false_well=runpy.run_path(str(HERE / "vacuum.py"))["analyze"](
            v, w.b, w.F
        ),
    )
    # Optional earlier false-vacuum preparation on an exact closed de Sitter shell.
    # An unknown determinant fixes the actual prefactor C in rate/L^-4.
    h = math.sqrt(v * (2 + v))
    s = math.sqrt((w.initial["a"] * h) ** 2 - 1)
    four_volume = 2 * math.pi**2 / h**4 * (s + s**3 / 3)
    isolated = report["isolated_false_well"]
    curved = isolated.get("fixed_S4_nonconstant_action_per_S0")
    isolated["elapsed_four_volume_bounce_to_radius_120_reference"] = four_volume
    if curved is not None:
        min_action = math.log(w.p.frequency**4 * four_volume / -math.log(0.95))
        isolated["minimum_S0_95pct_no_bubble_for_assumed_mass4_prefactor"] = (
            min_action / curved
        )
    # Local four-dimensional Maxwell-sheet dimensional diagnostic. In physical
    # units the vertex is g_phys = L * vertex_scale / sqrt(S0).
    vertex_scale = 2 * abs(w.axion) / w.k0
    m_false = math.sqrt(w.potential(0.0)[2])
    m_true = math.sqrt(w.potential(w.F)[2])
    if not math.isclose(m_true / m_false, math.sqrt((1 - w.b) / w.b), rel_tol=1e-13):
        raise ArithmeticError("The two potential curvatures are inconsistent")
    report["local_canonical_axion_diagnostic"] = dict(
        sheet_coefficient=w.k0,
        vertex_in_L_units_times_sqrt_S0=vertex_scale,
        false_well_frequency=m_false,
        true_well_frequency=m_true,
        S0_for_unit_vertex_at_false_frequency=(vertex_scale * m_false) ** 2,
        S0_for_unit_vertex_at_true_frequency=(vertex_scale * m_true) ** 2,
    )
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
        json.dumps(report, allow_nan=False, sort_keys=True, indent=2) + "\n"
    )
