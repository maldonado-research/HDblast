"""Verify finite-emitter energetics at the first saddle in an independent clock."""

from math import exp, sqrt
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent


def verify(solve, initial, potential, parameters):
    energy = 0.0006  # per mirror copy per unit solid angle
    b = parameters.barrier
    field_scale = sqrt(12 * potential * b / (1 - 2 * b)) / parameters.frequency
    k = 2 * initial["sheet"] / (initial["B"] ** 2 + initial["X"] ** 2)
    sol, fields = solve(
        initial,
        potential,
        b,
        field_scale,
        parameters.damping,
        parameters.axion_strength,
        None,
        lambda x: (k, 0.0),
        0.65,
        emitter_energy=energy,
    )
    if not len(sol.t_events[0]):
        raise ArithmeticError("Independent finite emitter failed to reach the saddle")
    n = sol.t_events[0][0]
    y = sol.y_events[0][0]
    t = y[0]
    source_energy = 2 * energy * (exp(-n) * y[8] ** 2 + exp(n) * y[9] ** 2)
    escaped, into_wall, expansion_work = y[10:]
    balance = source_energy + escaped + into_wall - expansion_work - 2 * energy
    if abs(balance) > 3e-12:
        raise ArithmeticError(
            "Emitter plus outgoing waves and expansion work do not balance"
        )
    reference = runpy.run_path(str(HERE.parent / "emitter/circuit.py"))["EmitterWall"]
    wall = reference(initial, potential, parameters, energy, 4.0, 2.0)
    proper = wall.solve(end=0.65)
    tp = proper.t_events[1][0]
    p = proper.y_events[1][0]
    correct = [2 * energy * (p[12] ** 2 + p[13] ** 2), *p[14:17]]
    actual = [source_energy, escaped, into_wall, expansion_work]
    if abs(tp - t) > 2e-7 or any(abs(a - b) > 1e-10 for a, b in zip(actual, correct)):
        raise ArithmeticError("Finite emitter crossing time or energy cost changed")
    return dict(
        initial_energy_two_mirrors=2 * energy,
        first_saddle_proper_time=t,
        first_saddle_efolds=n,
        stored_source_energy_at_saddle=source_energy,
        energy_escaping_system=escaped,
        signed_energy_into_shell=into_wall,
        signed_work_by_expansion_on_emitter=expansion_work,
    )
