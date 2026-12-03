"""Close the shell scalar energy budget on its first ascent of the potential step."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.special import expit

START, FINISH, HEIGHT = .004, .012, .111


def potential(phi):
    x = (phi - START) / (FINISH - START)
    if x <= 0:
        return 0.
    if x >= 1:
        return HEIGHT
    return HEIGHT * expit(1 / (1-x) - 1/x)


def crossing(t, values, level, start=0, direction=1):
    v = direction * (values[start:] - level)
    hits = np.flatnonzero((v[:-1] < 0) & (v[1:] >= 0))
    if not hits.size:
        return None
    i = int(start + hits[0])
    fraction = (level - values[i]) / (values[i+1] - values[i])
    return i, t[i] + fraction * (t[i+1] - t[i])


def budget(data):
    t, phi, pi, a = (data[k] for k in ('t', 'phi', 'pi', 'a'))
    entry = crossing(t, phi, START)
    if entry is None:
        if phi.max() >= START:
            raise ValueError("Cannot bracket first entry")
        return dict(status="below step throughout")
    top = crossing(t, phi, FINISH, entry[0])
    turn = crossing(t, pi, 0., entry[0], -1)
    events = [(p[1], label) for p, label in [(top, 'crossed'), (turn, 'turned')] if p]
    if not events:
        raise ValueError("Integration ended on the first ascent")
    end, status = min(events)
    begin = entry[1]
    interior = (t > begin) & (t < end)
    times = np.r_[begin, t[interior], end]
    speeds = np.interp(times, t, pi)
    scale = np.interp(times, t, a)
    energy_in = .5 * speeds[0]**2
    phi_end = np.interp(end, t, phi)
    energy_out = .5 * speeds[-1]**2 + potential(phi_end)
    work = -3 * np.trapezoid(speeds**2, np.log(scale))
    residual = energy_out - energy_in - work
    if abs(residual) > 2e-7:
        raise ValueError(f"Scalar energy failed to close on ascent: {residual}")
    return dict(status=status, t_entry=begin, t_end=end, phi_end=phi_end,
                entry_speed=speeds[0], entry_kinetic=energy_in, expansion_work=work,
                end_kinetic=.5*speeds[-1]**2, end_potential=potential(phi_end),
                energy_above_full_step=energy_in + work - HEIGHT,
                closure_residual=residual)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--traces", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    rows, curves = {}, {}
    tube_times = np.linspace(0, .011, 221)
    shell_times = np.linspace(0, .055, 221)
    for path in sorted(args.traces.glob('*.npz')):
        name = path.stem
        with np.load(path) as data:
            rows[name] = budget(data)
            if name.startswith('nominal_') and not name.endswith(('empty','w0p5','w2')):
                if data['sigma'][-1] < tube_times[-1] or data['t'][-1] < shell_times[-1]:
                    raise ValueError("A figure curve extends outside its source history")
                curves[name] = dict(
                    inward_field=np.interp(tube_times, data['sigma'], data['I']).tolist(),
                    shell_scalar=np.interp(shell_times, data['t'], data['phi']).tolist())
    if rows.get('nominal_prescribed', {}).get('status') != 'crossed':
        raise ValueError("Original positive control did not clear the scalar step")
    if rows.get('nominal_empty', {}).get('status') != 'below step throughout':
        raise ValueError("Empty control reached the scalar step")
    result = dict(phi_start=START, phi_top=FINISH, step_height=HEIGHT,
                  rows=rows, nominal_curves=curves,
                  tube_times=tube_times.tolist(), shell_times=shell_times.tolist())
    args.output.parent.mkdir(exist_ok=True, parents=True)
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
