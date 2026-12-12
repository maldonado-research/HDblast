"""Independent Dirac spinor check for a spatially homogeneous Sauter pulse."""
from math import atan2, cos, exp, expm1, hypot, isfinite, log1p, pi, sin, sqrt, tanh
from pathlib import Path
import json
import sys

import numpy as np
from scipy.integrate import solve_ivp

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE / 'dirac.json'
L = 50e-6 / 1.973269804e-16
E0 = sqrt(6) * 2.435e18 / L * sqrt(2e-25)
OMEGA = sqrt(.303 * E0)
MU = .000511 / OMEGA
MODES = ((.25, .2, .4), (1., 0., 0.), (1., -.6, .5), (1., .6, .5),
         (2., 2.25, .3), (4., 1.8, 1.2), (8., 6.4, 0.), (24., 12., .5))
# Keep the cutoff comparison separate from the solver tolerance comparison.
CONFIGS = {'short': (4., 8e-13), 'loose': (16., 2e-9), 'tight': (16., 8e-13)}


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def exact(T, k, u):
    """Spinor mean occupation per spin, evaluated without overflowing sinh."""
    v = hypot(MU, u)
    wp, wm = hypot(v, k+T), hypot(v, k-T)
    a, b = pi*T*(T+(wp-wm)/2), pi*T*(T-(wp-wm)/2)
    c, d = pi*T*wp, pi*T*wm
    require(min(a, b, c, d) > 0, 'invalid hyperbolic argument')
    return (exp(pi*T*(2*T-wp-wm)) * expm1(-2*a) * expm1(-2*b)
            / (expm1(-2*c) * expm1(-2*d)))


def integrate(T, k, u, cutoff, tol, driven=True):
    """Evolve a negative in eigenvector in the original two-component basis."""
    v = hypot(MU, u)
    kick = T if driven else 0.

    def rhs(s, spinor):
        z = k + kick*tanh(s/T)
        x, y = spinor
        return (-1j*(z*x + v*y), -1j*(v*x - z*y))

    angle_in = .5*atan2(v, k-kick)
    start = np.array([-sin(angle_in), cos(angle_in)], dtype=complex)
    end = cutoff*T
    times = np.array([-3., -1., 0., 1., 3., cutoff])*T
    sol = solve_ivp(rhs, (-end, end), start, method='DOP853', t_eval=times,
                    rtol=tol, atol=.003*tol)
    require(sol.success and sol.t[-1] == end and np.isfinite(sol.y).all(),
            'spinor integration failed')
    norm_error = float(max(abs(np.sum(abs(sol.y)**2, axis=0)-1)))
    # The first five projections use the instantaneous Hamiltonian. For the
    # last sample use the true asymptotic out basis. Do not renormalize.
    probs = []
    for j, s in enumerate(times):
        z = k + kick*(1. if j == len(times)-1 else tanh(s/T))
        angle = .5*atan2(v, z)
        amp = cos(angle)*sol.y[0, j] + sin(angle)*sol.y[1, j]
        probs.append(float(abs(amp)**2))
    return dict(out=probs[-1], instantaneous=probs[:-1], norm_error=norm_error)


def calculate():
    rows = []
    for mode in MODES:
        T, k, u = mode
        target = exact(*mode)
        runs = {name: integrate(*mode, *cfg) for name, cfg in CONFIGS.items()}
        tight = runs['tight']
        err = abs(tight['out']-target)
        cutoff_change = abs(tight['out']-runs['short']['out'])
        tolerance_change = abs(tight['out']-runs['loose']['out'])
        # Both omitted tails, using the operator norm of H(s)-H_asymptotic.
        bound = 2*T*T*log1p(exp(-2*CONFIGS['tight'][0]))
        require(0 < target < 1 and err < 2e-9 and err/target < 2e-8,
                f'out state {mode}')
        require(tight['norm_error'] < 2e-9 and bound < 1.5e-11,
                f'norm or tail bound {mode}')
        require(tolerance_change < 3e-6 and cutoff_change < 2e-3,
                f'tolerance or cutoff sensitivity {mode}')
        rows.append(dict(T=T, k=k, u=u, exact=target, runs=runs,
                         tight_error=err, cutoff_change=cutoff_change,
                         tolerance_change=tolerance_change, tail_bound=bound))
    control = integrate(2., .75, .3, *CONFIGS['tight'], driven=False)
    require(max([control['out'], *control['instantaneous']]) < 1e-22 and
            control['norm_error'] < 2e-10, 'constant Hamiltonian control')
    require(abs(rows[2]['runs']['tight']['out']-rows[3]['runs']['tight']['out']) < 2e-10,
            'opposite longitudinal momenta')
    summary = dict(max_tight_error=max(r['tight_error'] for r in rows),
                   max_relative_error=max(r['tight_error']/r['exact'] for r in rows),
                   max_norm_error=max(r['runs']['tight']['norm_error'] for r in rows),
                   max_cutoff_change=max(r['cutoff_change'] for r in rows),
                   max_tolerance_change=max(r['tolerance_change'] for r in rows))
    return dict(E0_GeV2=E0, omega_GeV=OMEGA, mu=MU,
                configurations={k: list(v) for k, v in CONFIGS.items()},
                instantaneous_s_over_T=[-3, -1, 0, 1, 3], modes=rows,
                no_drive=control, summary=summary)


def compare(now, saved, path='result'):
    if isinstance(now, dict):
        require(now.keys() == saved.keys(), path)
        for key in now:
            compare(now[key], saved[key], path+'/'+key)
    elif isinstance(now, list):
        require(len(now) == len(saved), path)
        for i, entry in enumerate(now):
            compare(entry, saved[i], path+'/'+str(i))
    else:
        # Cross-platform variation in adaptive steps affects the loose traces.
        if '/loose/' in path or path.endswith('tolerance_change'):
            limit = 2e-7
        elif path.startswith('result/configurations/') or path.endswith(('/T','/k','/u')):
            limit = 0.
        elif path.endswith(('/exact','/mu','/omega_GeV','/E0_GeV2','/tail_bound')):
            limit = 2e-12*abs(now)
        elif path.endswith('max_relative_error'):
            limit = 2e-8
        else:
            limit = 2e-9
        require(isfinite(saved) and abs(now-saved) <= limit, path)


if __name__ == '__main__':
    if len(sys.argv) != 1:
        raise SystemExit('Run python -I -B dirac.py without arguments')
    result = calculate()
    compare(result, json.loads(ARCHIVE.read_text()))
    print(json.dumps(result['summary'], indent=2, allow_nan=False))
