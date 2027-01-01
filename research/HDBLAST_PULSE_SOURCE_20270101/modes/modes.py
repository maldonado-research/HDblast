"""Linear scalar transfer on a prescribed expanding shell. No input files."""
import argparse
import csv
from math import exp, sqrt, tanh
from pathlib import Path

if __name__ == '__main__':
    # Short stage vectors need no BLAS thread pool.
    import os
    os.environ['OPENBLAS_NUM_THREADS'] = '1'

import numpy as np
from scipy.integrate import solve_ivp
from scipy.integrate import simpson
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parent
D, GAMMA, DELTA = .1, .05, .05
# Impulse, field width and conditional cold normalization (reduced M4 times L).
CASES = ((.552, .05, 1355729.6981), (.516336, .03, 2245527.3967))
COUNT = 256  # half-oscillations after first descending zero


def experiment(pars, transformed, panels, rtol):
    amplitude, f, ell = pars
    mass2 = 2*D/f**2
    mass = sqrt(mass2)

    def terms(y):
        n, m, phi, v, r = y[:5]
        k = .25*exp(-2*n)
        u = m*k*k
        z = tanh(phi/f)
        rho = D*z*z + .5*v*v + r
        h = sqrt(rho*(2+rho)+u-k)
        return k, u, z, rho, h

    def background(t, y):
        v, r = y[3:5]
        k, _, z, rho, h = terms(y)
        s = t/DELTA
        j = amplitude*30*s*s*(1-s)**2/DELTA if 0 < s < 1 else 0.
        dm = -2*(1+rho+h)*j*v/(k*k) if j else 0.
        return (h, dm, v, j-(3*h+GAMMA)*v-mass2*f*z*(1-z*z), GAMMA*v*v-4*h*r)

    def exit_event(t, y):
        _, u, _, rho, _ = terms(y)
        return rho*(2+rho)-u-(1+rho)*(3*y[3]**2+4*y[4])

    def zero(t, y):
        return y[2]

    zero.terminal = True
    opts = dict(method='DOP853', rtol=2e-13, atol=2e-18)
    pulse = solve_ivp(background, (0., DELTA), (0., 8., 0., 0., 0.),
                      max_step=DELTA/32, **opts)
    assert pulse.success and pulse.y[1, -1] > 0
    descent = solve_ivp(background, (DELTA, 250.), pulse.y[:, -1],
                        events=(exit_event, zero), max_step=.06, dense_output=True, **opts)
    assert descent.success and len(descent.t_events[0]) == 2
    t0, y0 = descent.t_events[1][0], descent.y_events[1][0]
    assert t0 > descent.t_events[0][1] and y0[3] < 0
    y0[2] = 0.  # Exact event condition to count the initial zero once.
    h0 = terms(y0)[4]
    grid = np.linspace(.125, 2., panels+1)
    p0 = mass*grid
    w0 = np.sqrt(mass2 + p0*p0)
    # The two columns carry unit coordinates in the initial energy ellipse.
    # Repeat the grid with U'' frozen at U''(0) as a control.
    p2 = np.tile(p0*p0, 2)
    root = np.tile(np.sqrt(w0), 2)
    a0 = (3*h0+GAMMA)/2 if transformed else 0.
    initial = np.r_[y0, 1/root, 0*root, a0/root, root]

    def modes(t, y):
        result = np.empty_like(y)
        result[:5] = background(t, y)
        drag = 3*result[0] + GAMMA
        k, u, z, rho, _ = terms(y)
        size = (len(y)-5)//4
        omega2 = mass2 + p2[:size]*exp(-2*(y[0]-y0[0]))
        omega2[:len(grid)] += mass2*z*z*(3*z*z-4)
        if transformed:
            dh = k-2*u-(1+rho)*(3*y[3]**2 + 4*y[4])
            omega2 -= .25*drag**2 + 1.5*dh
            drag = 0.
        x, b, v, d = y[5:].reshape(4, -1)
        out = result[5:].reshape(4, -1)
        out[0], out[1] = v, d
        out[2], out[3] = -omega2*x-drag*v, -omega2*b-drag*d
        return result

    def prepare(before):
        # Start earlier on the descent with a leading WKB wave pair. C maps
        # its quadratures to physical energy coordinates at the first zero.
        start = brentq(lambda t: descent.sol(t)[0]-y0[0]+before,
                       descent.t_events[0][0], t0)
        state = descent.sol(start)
        _, _, z, _, h = terms(state)
        momentum2 = p0*p0*exp(2*before)
        w2 = momentum2 + mass2*(1-z*z)*(1-3*z*z)
        assert np.min(w2) > 0
        rootp = w2**.25
        dw2 = -2*h*momentum2 + mass2*4*z*(3*z*z-2)*(1-z*z)*state[3]/f
        error = np.max(np.abs(dw2)/(2*w2**1.5))
        shift = dw2/(4*w2)
        if not transformed:
            shift += (3*h+GAMMA)/2
        data = np.r_[state, 1/rootp, 0*rootp, -shift/rootp, rootp]
        inflow = solve_ivp(modes, (start, t0), data, method='DOP853',
                           rtol=rtol, atol=rtol*1e-5, t_eval=[t0])
        assert inflow.success and abs(inflow.y[2, -1]) < 1e-8
        a, b, c, d = inflow.y[5:, -1].reshape(4, -1)
        # The measure in initial physical momentum contributes exp(3*before).
        factor = exp(-GAMMA*(t0-start)/2) if transformed else exp(1.5*before)
        amp = factor*np.sqrt(w0)
        vel = factor/np.sqrt(w0)
        mat = amp*a, amp*b, vel*(c-a0*a), vel*(d-a0*b)
        a, b, c, d = mat
        assert np.max(np.abs((a*d-b*c)*exp(GAMMA*(t0-start))-1)) < 1e-5
        return mat, error

    early, errors = zip(*(prepare(n) for n in (1, 2)))
    zero.terminal = COUNT+1
    sol = solve_ivp(modes, (t0, t0+125), initial, method='DOP853', rtol=rtol,
                    atol=rtol*1e-5, events=zero, t_eval=[t0])
    assert sol.success and len(sol.t_events[0]) == COUNT+1
    assert sol.t_events[0][0] == t0
    rows = []
    spectrum = []
    restart = None
    defect = 0.
    # Leading amplitude-derivative correction at the initial zero.
    tilt = ((3*h0+GAMMA)/2 - h0*p0*p0/(2*w0*w0))/w0
    for i, (t, y) in enumerate(zip(sol.t_events[0], sol.y_events[0], strict=True)):
        dN, dt = y[0]-y0[0], t-t0
        damp = exp(-3*dN-GAMMA*dt)
        h = terms(y)[4]
        scalar = .5*y[3]**2
        w = np.sqrt(mass2 + p0*p0*exp(-2*dN))
        scale = np.tile(np.sqrt(w), 2)
        a, b, c, d = y[5:].reshape(4, -1)
        if transformed:
            shift = (3*h+GAMMA)/2
            c, d = c-shift*a, d-shift*b
        # T has determinant 1 after undoing friction in the physical matrix.
        amp = 1 if transformed else 1/sqrt(damp)
        a, b = amp*a*scale, amp*b*scale
        c, d = amp*c/scale, amp*d/scale
        defect = max(defect, np.max(np.abs(a*d-b*c-1)))
        g, ctrl = np.split(.5*(a*a+b*b+c*c+d*d), 2)
        a, b, c, d = (r[:len(grid)] for r in (a, b, c, d))
        tilted = .5*((a-b*tilt)**2+b*b+(c-d*tilt)**2+d*d)
        physical = g*damp*w/w0
        relative = physical*(y0[3]/y[3])**2

        def fraction(gain):
            # Finite initial band, with phase covariance set at the first zero.
            integrand = grid**2 * (w/mass) * gain
            return mass2**2*damp*simpson(integrand, x=grid)/(24*np.pi**2*ell**2*scalar)

        def propagated(pair):
            u, v, w1, x = pair
            return fraction(.5*((a*u+b*w1)**2 + (a*v+b*x)**2 +
                                (c*u+d*w1)**2 + (c*v+d*x)**2))

        if restart is None and scalar < D/3:
            restart = i, a, b, c, d, damp, w, scalar
        later = 0.  # Sentinel before the restart crossing.
        physical_late = 0.
        later_x = 0.
        if restart is not None:
            j, aj, bj, cj, dj, dragj, wj, sj = restart
            # T_i times inv(T_j), with the measured determinant.
            det = aj*dj-bj*cj
            late = .5*((a*dj-b*cj)**2+(b*aj-a*bj)**2+
                       (c*dj-d*cj)**2+(d*aj-c*bj)**2)/det**2
            late_relative = late*(damp/dragj)*(w/wj)*(sj/scalar)
            later = np.max(late_relative)
            physical_late = later*scalar/sj
            if i != j:
                later_x = grid[late_relative.argmax()]
        best = int(relative.argmax()) if i else 0
        rows.append(dict(f=f, A=amplitude, half_cycles=i, t=t, N=y[0], H=h,
                         scalar=scalar, radiation=y[4], damping=damp,
                         peak_p_over_m=grid[best], peak_physical=physical[best],
                         peak_relative=relative[best], max_G=g.max(), max_control_G=ctrl.max(),
                         late_relative=later, late_physical=physical_late,
                         late_p_over_m=later_x, band_fraction=fraction(g),
                         control_fraction=fraction(ctrl), wkb_fraction=fraction(tilted),
                         earlier_1=propagated(early[0]), earlier_2=propagated(early[1])))
        if i == COUNT:
            for idx, x in enumerate(grid):
                spectrum.append(dict(f=f, A=amplitude, p_over_m=x,
                                     G=g[idx], G_control=ctrl[idx], physical=physical[idx],
                                     relative=relative[idx], late_relative=late_relative[idx]))
    assert restart is not None
    assert defect < 1e-5
    return rows, spectrum, defect, errors


def change(rows, refined, keys):
    return max(abs(1-a[k]/b[k]) for a, b in zip(rows, refined, strict=True) for k in keys)


def store(name, rows, write):
    file = ROOT/name
    if write:
        with file.open('w', newline='') as dest:
            writer = csv.DictWriter(dest, fieldnames=rows[0].keys(), lineterminator='\n')
            writer.writeheader()
            writer.writerows(rows)
    with file.open(newline='') as source:
        for saved, row in zip(csv.DictReader(source), rows, strict=True):
            assert saved.keys() == row.keys()
            for key in row:
                assert abs(float(saved[key])-row[key]) <= 2e-6*abs(row[key]), (name, key)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true', help='replace the two CSV files')
    args = parser.parse_args()
    tracks, bands = [], []
    for case in CASES:
        print('A, f, ell', *case, flush=True)
        coarse, modes, det1, _ = experiment(case, False, 120, 2e-10)
        fine, spectrum, det2, wkb = experiment(case, True, 240, 2e-12)
        tracks.extend(fine)
        bands.extend(spectrum)
        stats = ['band_fraction', 'control_fraction', 'wkb_fraction', 'earlier_1', 'earlier_2']
        quadrature = change(coarse, fine, stats)
        common = change(modes, spectrum[::2], ('G', 'G_control', 'relative', 'late_relative'))
        print('determinant defects', det1, det2, 'common mode change', common)
        print('max band integral change', quadrature, 'WKB start indicators', *wkb)
        print('restart', next(row['half_cycles'] for row in fine if row['late_relative']))
        for key in ['peak_physical', 'peak_relative', 'late_physical', 'late_relative',
                    'max_G', 'max_control_G']+stats:
            maximum = max(fine, key=lambda r: r[key])
            print(key, maximum[key], 'at crossing', maximum['half_cycles'])
        assert common < 1e-4 and quadrature < 2e-3
    store('crossings.csv', tracks, args.write)
    store('bands.csv', bands, args.write)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    main()
