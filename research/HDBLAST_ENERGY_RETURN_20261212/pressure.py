"""Distribution bounds for a common longitudinal impulse. No trajectory solve."""
import json
from pathlib import Path
import sys

import numpy as np
from mpmath import iv

ROOT = Path(__file__).resolve().parent
iv.dps = 35
I = iv.mpf


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def asinh(x):
    return iv.ln(x + iv.sqrt(1 + x*x))


def bound(path, pulse):
    ref = json.loads((path / f'zero{pulse}.json').read_text(), parse_float=str)
    rows = np.load(path / f'birth{pulse}.npy', allow_pickle=False)
    check(np.all(np.isfinite(rows)) and np.all(rows[:, 1:] > 0), 'data')
    check(np.all(np.diff(rows[:, 0]) > 0), 'ordering')
    A, y, w = [[I(float(v)) for v in col] for col in rows.T]
    total = sum(w)
    cumul = I(0)
    for j, weight in enumerate(w):
        if 2*(cumul+weight) > total:
            break
        cumul += weight
    check(2*cumul < total < 2*(cumul+weight), 'median')
    floor = sum(v*abs(k-A[j]) for k, v in zip(A, w))
    m = I(ref['mu'])*I(ref['alpha'])
    start = sum(v*iv.sqrt((I(ref['potential'])-k)**2 + m*m + u/iv.pi)
                for k, u, v in zip(A, y, w))
    cap = 1-floor/start
    check(cap < I(('0.883434', '0.885040')[pulse]), 'return fraction')
    check(max(y) < I('.032') and m*m < I('.082'), 'incoming parameters')
    check(iv.exp(-iv.pi*m*m/max(y)) < I('.00033'), 'positive source factor')

    # Select the largest edge density by a float estimate, then enclose all edges.
    edges = [(w[i]+w[i-1])/(2*(A[i]-A[i-1])) for i in range(1, len(w))]
    L = I(max(float(x.b) for x in edges))*I('1.000000000001')
    check(all(x < L for x in edges), 'spacing')
    Y = max(y)/iv.pi
    b = iv.sqrt(m*m+Y)
    old = (m*m+I('1.5')*Y)*(max(w)/b+2*L*asinh((total-max(w))/(2*L*b)))

    # A single negative passage, including finite midpoint cells.
    V = I('.029')
    rho = I('.303')**2*V/(2*iv.pi**3)*iv.exp(-iv.pi*(I('.999')*I(ref['mu']))**2/V)
    t = V/iv.pi
    b = iv.sqrt(m*m+t)
    new = rho*(m*m+I('1.5')*t)*(asinh(800/b)+I('.8')/b)
    old_gap = 1-old/floor
    gap = 1-(old+new)/floor
    check(old_gap > I('.999925') and gap > I('.99990'), 'directional stress')

    # Illustrative target |P_L-P_T| <= 0.10 D.
    fixed = 1-I('1.5')*I(ref['creation'])/I(ref['D'])-I('.10')
    measured = (I(ref['PL'])-I(ref['PT']))/I(ref['D'])
    check(measured > fixed + I('.10'), 'incoming pressure difference')
    check(fixed > I('.8993') and fixed*2/3 > I('.5995'), 'first zero')
    out = dict(median=A[j], energy_floor=floor, initial_energy_upper=start,
               net_return_upper=cap, spacing_upper=L, old_deficit_upper=old,
               new_deficit_upper=new, old_pressure_lower=old_gap,
               combined_pressure_lower=gap, at_zero_isotropic=fixed,
               at_zero_unrestricted=fixed*2/3)
    return {key: float(x.mid) for key, x in out.items()}


if __name__ == '__main__':
    path = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT
    print(json.dumps([bound(path, i) for i in range(2)], indent=2))
