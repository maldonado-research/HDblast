"""Stationary energy currents from a distant absorber. See cross.md."""
import os
from pathlib import Path
import runpy

for key in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[key] = '1'

import numpy as np
from scipy.integrate import romb
from scipy.linalg import eigh_tridiagonal, expm, norm, solve

CAP = runpy.run_path(str(Path(__file__).resolve().parent.parent /
                         'HDBLAST_OUTGOING_20261215' / 'absorb.py'))
velocity, fields = CAP['velocity'], CAP['fields']
E, K, LENGTH = CAP['E'], CAP['K'], CAP['LENGTH']
START = 24
BONDS = np.array([12, 18, 22])
PROFILES = ((224, 'quartic'), (240, 'smooth'))


def ramp(n, profile):
    x = np.maximum(0., np.arange(n)-START)/(n-1-START)
    if profile == 'quartic':
        return .32*x**4
    if profile == 'smooth':
        return 2*(x*(1-np.exp(-10*x))/(20-19*x))**2
    raise ValueError(profile)


def reflection(n, profile):
    """Scalar check on the slow B-off wave in the uniform chain."""
    beta = -1.1310597034
    c = (E-beta-65/8)/2
    outgoing = c-1j*np.sqrt(1-c*c)
    q = 0j
    for w in ramp(n, profile)[:START:-1]:
        q = 1/(2*c+1j*w-q)
    return abs((q-outgoing)/(q-outgoing.conjugate()))


def cross(n, profile, s, ell, nsteps=512, xmax=12.):
    """Return per-incident-particle fluxes and numerical defects at E=K=5."""
    counts = np.array([0, 1, 1, 2] if ell == 0 else [0, 1, 1, 2, 2])
    m = len(counts)
    keep = 2*np.arange(m) + counts % 2
    interaction = CAP['BAND']['interaction']
    c = interaction(s, 0)[np.ix_(keep, keep)]
    redir = interaction(s, ell)[np.ix_(keep, keep)] - c
    exterior = -.125*np.diag(counts)
    interior = exterior - c + redir

    # Free ground channel only in the spatial far field.
    vals, bath = eigh_tridiagonal(np.r_[0., np.full(n-1, 8.)], np.ones(n-1))
    vals -= vals[0]
    w = ramp(n, profile)
    h = np.diag(vals + 0j)
    h[1:, 1:] -= 1j*bath[:, 1:].T @ (w[:, None]*bath[:, 1:])
    v = np.array([velocity(h-.125*j*np.eye(n)) for j in range(3)])
    speeds = np.sqrt(1.+.125*np.arange(3)/E)
    assert max(abs(v[:, 0, 0]-speeds)) < 1e-12
    slab = (np.kron(np.eye(m), h) + np.kron(interior, np.eye(n)) +
            2*np.kron(c, np.outer(bath[0], bath[0])))
    u = velocity(slab)
    scale = 2*np.sqrt(K*E)
    step = expm(1j*scale*LENGTH/nsteps*u)
    phase = np.linalg.matrix_power(step, nsteps)

    def vdot(x):
        return (v[counts] @ x.reshape(m, n, -1)).reshape(x.shape)

    # Matrix face matching in the common free basis.
    a = u.copy()
    for j, count in enumerate(counts):
        sl = slice(n*j, n*(j+1))
        a[sl, sl] += v[count]
    b = vdot(phase) - u @ phase
    inc = np.eye(1, m*n)[0]
    plus = solve(a+b, 2*inc, assume_a='gen')
    minus = solve(a-b, 2*inc, assume_a='gen')
    f, g = (plus+minus)/2, (plus-minus)/2
    r, t = f + phase @ g - inc, phase @ f + g
    err = max(norm(vdot(inc-r) - u @ (f-phase @ g)),
              norm(vdot(t) - u @ (phase @ f-g)))
    weights = abs(np.array([r[::n], t[::n]]))**2 * speeds[counts]
    p_free = weights.sum()
    n_free = weights.sum(axis=0) @ counts
    t_free = weights.sum(axis=0) @ (E + .125*counts)

    def observe(amps, derivative, local, length):
        """Integrate three bond currents and two absorber forms."""
        data = amps.reshape(m, n, nsteps+1)
        states = bath @ data
        d = bath @ derivative.reshape(m, n, nsteps+1)
        # h on the right side of the bond uses only three chain sites.
        left, right = states[:, BONDS], states[:, BONDS+1]
        h_right = (65/8)*right + left + states[:, BONDS+2]
        local_right = (local @ right.reshape(m, -1)).reshape(right.shape)

        def link(x, y):
            return -2*(x.conj()*y).imag.sum(axis=0)

        jp = link(left, right)
        jh = link(left, h_right)
        jd = (link(d[:, BONDS], d[:, BONDS+1])/(4*K) +
              link(left, local_right))
        # Check the sink against the upstream flux. Use h in its free basis.
        excited = bath[:, 1:] @ data[:, 1:]
        gain = bath[:, 1:] @ (vals[None, 1:, None]*data[:, 1:])
        sink = 2*w @ (abs(excited)**2).sum(axis=0)
        sink_h = 2*w @ (excited.conj()*gain).real.sum(axis=0)
        return romb(np.vstack((jp, jh, jd, sink, sink_h)), dx=length/nsteps)

    fw = fields(step, f, nsteps)
    bw = fields(step, g, nsteps)[:, ::-1]
    out = observe(fw+bw, 1j*scale*(u @ (fw-bw)), interior, LENGTH)
    steps = [expm(1j*scale*xmax/nsteps*vk) for vk in v]
    for left, vec in ((True, r), (False, t)):
        amp = np.vstack([fields(steps[j], aa, nsteps)
                         for j, aa in zip(counts, vec.reshape(m, n))])
        # The exterior coordinate increases away from the respective face.
        deriv = 1j*scale*vdot(amp)
        if left:
            incident = np.exp(-1j*scale*np.linspace(0, xmax, nsteps+1))
            amp[0] += incident
            deriv[0] -= 1j*scale*incident
        out += observe(amp, deriv, exterior, xmax)

    jp, jh, jd = out[:-2].reshape(3, -1)
    psink, hsink = out[-2:]
    values = dict(P_tail=jp[-1], N_free=n_free, T_free=t_free,
                  h_tail=jh[-1], D_tail=jd[-1])
    defects = dict(matching=err, prob=max(abs(jp-psink).max(), abs(1-p_free-psink)),
                   gain=max(abs(jh-hsink)), local=max(abs(jh+jd-E*jp)),
                   total=max(abs(t_free-.125*n_free+jh+jd-E)))
    assert np.isfinite(out).all() and np.isfinite(weights).all()
    return values, defects


def main():
    """Return the longer-chain estimates indexed by (s, ell)."""
    estimates = {}
    peak, change = 0., 0.
    for n, profile in PROFILES:
        print(n, profile, 'scalar reflection amplitude %.6g' % reflection(n, profile))
    print('s ell n P_tail N_free T_free h_tail D_tail max_error')
    for s in (.75, .25):
        for ell in (0, 1):
            rows = []
            for n, profile in PROFILES:
                values, defects = cross(n, profile, s, ell)
                errors = list(defects.values())
                assert np.isfinite(errors).all() and max(errors) < 1e-10
                assert 49/8 < values['h_tail']/values['P_tail'] < 81/8
                rows.append(np.array(list(values.values())))
                print(s, ell, n, *('%.12f' % u for u in rows[-1]),
                      '%.3g' % max(errors), flush=True)
                peak = max(peak, max(errors))
                estimates[s, ell] = values
            change = max(change, max(abs(rows[1]-rows[0])))
    assert change < 5e-7
    print('Max defect %.3g, largest profile change %.3g' % (peak, change))
    return estimates


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    main()
