"""Reconstruct the scalar excursion and work on accepted preparation histories."""

import argparse
import json
import re
import runpy
from pathlib import Path

import numpy as np

NAMES = runpy.run_path(str(Path(__file__).with_name("recorder.py")))["NAMES"]

T, A, H, PHI, PI, K, V, E, B, R, Y, D, CLOCK, EM, HUBBLE, MASS, BARRIER, _ = range(
    len(NAMES)
)
GATES = ((0.05, 0.36), (0.37, 0.5265))


def crossing(rows, col, value, upwards=True):
    left, right = rows[:-1, col], rows[1:, col]
    bracket = (
        (left < value) & (right >= value)
        if upwards
        else (left > value) & (right <= value)
    )
    idx = np.flatnonzero(bracket)
    if idx.size:
        i = idx[0]
        f = (value - left[i]) / (right[i] - left[i])
        return rows[i] + f * (rows[i + 1] - rows[i])
    return None


def segment(rows, start, end):
    interior = rows[(rows[:, T] > start[T]) & (rows[:, T] < end[T])]
    return np.vstack((start, interior, end))


def interval(rows, gates):
    low, high = gates
    start = crossing(rows, PHI, low)
    if start is None:
        return None
    remaining = rows[rows[:, T] >= start[T]]
    up = crossing(remaining, PHI, high)
    back = crossing(remaining, PHI, low, False)
    candidates = [(remaining[-1], "observed_end")]
    if up is not None:
        candidates.append((up, "upper_gate"))
    if back is not None:
        candidates.append((back, "lower_gate_return"))
    end, reason = min(candidates, key=lambda x: x[0][T])
    ids = segment(rows, start, end)
    P = ids[:, A] ** 3 * ids[:, PI]
    delta_phi = end[PHI] - start[PHI]
    from_clock = P[0] * (end[CLOCK] - start[CLOCK])
    status = dict(
        end=reason,
        entry_time=start[T],
        duration=end[T] - start[T],
        entry_pi=start[PI],
        entry_a=start[A],
        entry_H=start[H],
        excursion=delta_phi,
        reconstructed_excursion=from_clock,
        max_fractional_momentum_drift=float(np.max(np.abs(P / P[0] - 1))),
        excursion_error=from_clock - delta_phi,
    )
    return ids, status


def matched(case, base):
    age = min(case[-1, T] - case[0, T], base[-1, T] - base[0, T])

    def samples(rows):
        t = rows[0, T] + age
        scale = rows[0, A] ** 3
        elapsed_clock = scale * (
            np.interp(t, rows[:, T], rows[:, CLOCK]) - rows[0, CLOCK]
        )
        advance = np.interp(t, rows[:, T], rows[:, PHI]) - rows[0, PHI]
        return rows[0, PI], elapsed_clock, advance

    v, j, phi = samples(case)
    v0, j0, phi0 = samples(base)
    velocity = (v - v0) * (j + j0) / 2
    expansion = (v + v0) * (j - j0) / 2
    return dict(
        common_stage_age=age,
        excursion_difference=phi - phi0,
        entry_velocity_term=velocity,
        expansion_term=expansion,
        residual=phi - phi0 - velocity - expansion,
    )


def work_ledger(rows, low, high, complete):
    start = crossing(rows, PHI, low)
    if start is None:
        return None
    rem = rows[rows[:, T] >= start[T]]
    candidates = [(rows[-1], "observed_end")]
    for col, val, up, reason in (
        (PI, 0, False, "first_turn"),
        (PHI, high, True, complete),
    ):
        z = crossing(rem, col, val, up)
        if z is not None:
            candidates.append((z, reason))
    end, label = min(candidates, key=lambda x: x[0][T])
    em, h, m = (end[c] - start[c] for c in (EM, HUBBLE, MASS))
    kinetic = 0.5 * (end[PI] ** 2 - start[PI] ** 2)
    potential = start[V] - end[V]
    error = kinetic - (potential + em + h + m)
    return dict(
        first_excursion=label,
        entry_t=start[T],
        end_t=end[T],
        entry_pi=start[PI],
        end_phi=end[PHI],
        end_pi=end[PI],
        kinetic_change=kinetic,
        potential_energy_released=potential,
        electromagnetic_work=em,
        hubble_work=h,
        parent_mass_work=m,
        energy_residual=error,
        residual_fraction_gross=error
        / (abs(kinetic) + abs(potential) + abs(em) + abs(h) + abs(m)),
    )


def frozen_release(rows):
    """Forecast the first release excursion using its entry state alone."""
    start = crossing(rows, PHI, 0.5265)
    if start is None:
        return None
    k0, kf = start[K], 2.54
    dq = 1 / kf - 1 / k0
    kinetic = 0.5 * start[PI] ** 2
    magnetic = 0.5 * start[B] ** 2
    electric_cost = 0.5 * (k0 * start[E]) ** 2 * dq

    def margin(step):
        return (
            kinetic
            + (start[V] - electric_cost) * step
            + magnetic * (k0 - 1 / (1 / k0 + dq * step))
        )

    final = margin(1.0)
    predicted_phi = None
    if final < 0.0:
        lo, hi = 0.0, 1.0
        for _ in range(60):
            mid = (lo + hi) / 2
            if margin(mid) > 0:
                lo = mid
            else:
                hi = mid
        step = (lo + hi) / 2
        # Invert the inherited smooth step, logit(s)=(2x-1)/(x(1-x)).
        z = np.log(step / (1.0 - step))
        x = 0.5 * (1.0 + z / (2.0 + np.hypot(2.0, z)))
        predicted_phi = 0.5265 + 0.003 * x
    return dict(
        entry_kinetic=kinetic,
        electric_cost=electric_cost,
        magnetic_credit=magnetic * (k0 - kf),
        potential_credit=start[V],
        end_margin=final,
        predicted_first_turn_phi=predicted_phi,
    )


def threshold(rows):
    start = crossing(rows, PHI, 0.5295)
    if start is None:
        return None
    rem = rows[rows[:, T] >= start[T]]
    candidates = [(rows[-1], "observed_end")]
    stop = crossing(rem, PHI, 0.53)
    turn = crossing(rem, PI, 0, False)
    if stop is not None:
        candidates.append((stop, "mass_threshold"))
    if turn is not None:
        candidates.append((turn, "first_turn"))
    end, label = min(candidates, key=lambda x: x[0][T])
    seg = segment(rows, start, end)
    barrier = end[BARRIER] - start[BARRIER]
    initial = 0.5 * (start[A] ** 3 * start[PI]) ** 2
    final = 0.5 * (end[A] ** 3 * end[PI]) ** 2
    return dict(
        end=label,
        entry_R=start[R],
        end_R=end[R],
        end_phi=end[PHI],
        min_H=float(np.min(seg[:, H])),
        initial_momentum_squared_over_two=initial,
        integrated_barrier_fraction=barrier / initial,
        remaining_fraction=final / initial,
        constant_entry_radius_required_fraction=start[Y]
        * start[A] ** 3
        * (1 - start[R])
        / initial,
        momentum_balance_error_fraction=(final + barrier - initial) / initial,
    )


def continuation_bound(end):
    """Sufficient expansion floor to keep a source-free scalar inside its present plateau."""
    for low, high in GATES:
        if low < end[PHI] < high and end[H] > 0.0 and end[PI] != 0.0:
            edge = high if end[PI] > 0.0 else low
            gap = abs(edge - end[PHI])
            floor = abs(end[PI]) / (3 * gap)
            return dict(
                edge=edge,
                end_phi=end[PHI],
                end_pi=end[PI],
                end_H=end[H],
                gap=gap,
                required_clock=gap / abs(end[PI]),
                sufficient_H_floor=floor,
                terminal_H_over_floor=end[H] / floor,
            )
    return None


def earlier_radius_check(history):
    """Use only the outward radius-30 crossing to estimate the later excursion."""
    point = crossing(history, A, 30.0)
    if point is None:
        return None
    bound = continuation_bound(point)
    if bound is None:
        return None
    low, high = next(g for g in GATES if g[0] < point[PHI] < g[1])
    seg = segment(history, point, history[-1])
    flat = bool(np.all((seg[:, PHI] >= low) & (seg[:, PHI] <= high)))
    frozen_displacement = (
        point[PI] / (3 * point[H]) * (1.0 - (point[A] / history[-1, A]) ** 3)
    )
    return dict(
        start_phi=point[PHI],
        start_pi=point[PI],
        start_H=point[H],
        sufficient_H_floor=bound["sufficient_H_floor"],
        start_H_over_floor=bound["terminal_H_over_floor"],
        sampled_min_H_over_start=float(np.min(seg[:, H])) / point[H],
        remained_in_plateau=flat,
        fixed_H_end_phi=point[PHI] + frozen_displacement,
        end_phi=history[-1, PHI],
        end_radius=history[-1, A],
    )


def process(traces):
    rows, stages = {}, {}
    for path in sorted(traces.glob("*.mechanism.npz")):
        label = path.name.removesuffix(".mechanism.npz")
        parsed = re.fullmatch(
            r"(a\d+)_w([\dp]+)_(nominal|half_step|double_mesh|quad_mesh)(_centered)?",
            label,
        )
        if not parsed:
            raise ValueError(f"Unrecognized case {label}")
        with np.load(path) as file:
            history = file["data"]
        if (
            len(history) < 2
            or history.shape[1] != len(NAMES)
            or np.any(~np.isfinite(history))
            or np.any(np.diff(history[:, T]) <= 0)
        ):
            raise ValueError(f"Invalid scalar trace {label}")
        born = np.flatnonzero(history[:, D] > 0)
        if len(born):
            history = history[: born[0] + 1]
        if len(history) < 2 or history[0, PHI] >= 0.05 or np.any(history[:, A] <= 0):
            raise ValueError(f"Missing pre-formation history {label}")
        intervals = [interval(history, g) for g in GATES]
        suffix = parsed[4] if parsed[2] != "0p999" else ""
        baseline = parsed[1] + "_w1_" + parsed[3] + (suffix or "")
        stages[label] = (baseline, intervals)
        rows[label] = dict(
            label=label,
            width_one_reference=baseline,
            first_positive_daughter_recorded=bool(len(born)),
            preformation_end_t=history[-1, T],
            preformation_end_a=history[-1, A],
            preformation_peak_phi=float(np.max(history[:, PHI])),
            plateaus=[x[1] if x else None for x in intervals],
            preparation=work_ledger(history, 0.36, 0.37, "preparation_complete"),
            release=work_ledger(history, 0.5265, 0.5295, "release_complete"),
            frozen_release=frozen_release(history),
            mass_threshold=threshold(history),
            continuation_bound=(
                continuation_bound(history[-1]) if not len(born) else None
            ),
            radius_30_check=earlier_radius_check(history),
        )
    if not rows:
        raise ValueError("No scalar histories")
    for label, (baseline, intervals) in stages.items():
        rows[label]["width_one_comparison"] = [
            matched(x[0], ref[0]) if label != baseline and x and ref else None
            for x, ref in zip(intervals, stages.get(baseline, (None, [None, None]))[1])
        ]
    return list(rows.values())


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--traces", type=Path, required=True)
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()
    result = {"rows": process(args.traces)}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
        json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    main()
