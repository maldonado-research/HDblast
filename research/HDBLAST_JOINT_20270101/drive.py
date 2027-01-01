"""Coherent pulse with radial output. See drive.md for the local assumptions.

Adapted from Ricardo Maldonado's HDBLAST_COUPLING_20270101/wall.py (MIT).
Run python3 -IB drive.py to check drive.csv, adding --write to regenerate.
"""
import argparse
import csv
from fractions import Fraction
from math import exp, isclose, pi, sin, sqrt, tanh
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp


TAU, GAMMA, DRAG = .00343, 10., .05
ROOT = sqrt(GAMMA)
DEPTH, WIDTH = .039, .03
E, EDGE, STOP = 1.8, .02, .8
CORE = sqrt(1 + E*E)
P2 = np.array([[7, -4, 4], [-4, 3, 7], [4, 7, 200]], dtype=object)


def certificate():
    """Exact principal minors for the post-pulse comparison in drive.md."""
    def positive(M):
        a, b, c = M[0]
        _, d, e = M[1]
        f = M[2, 2]
        assert np.array_equal(M, M.T)
        assert a > 0 and a*d > b*b
        assert (a*d-b*b)*f+2*b*c*e > a*e*e+d*c*c

    tau, gamma, drag, limit = (Fraction(str(k)) for k in (TAU, GAMMA, DRAG, .34))
    assert 2*Fraction(str(DEPTH))/Fraction(str(WIDTH))**2 < 87
    P = P2*Fraction(1, 2)
    positive(P)
    for H in (0, limit):
        for curvature in (-87, 87):
            A = np.array([[-tau*(3*H+drag), -tau*gamma, -1],
                          [1, -1, 0], [tau*tau*curvature, 0, 0]], dtype=object)
            positive(np.diag([-1, 2, 0])-A.T@P-P@A-4*tau*H*P)
    assert 4-8*limit*tau > 2
    assert 4*drag/gamma < Fraction('.018')*2*(1-limit)
    assert 2*Fraction('.00026')+2*drag*Fraction('.00001') < Fraction('.018')*Fraction('.029')


def comparison_storage(y, h):
    if h:
        return 2*TAU*(y[7]/GAMMA-y[8]/DRAG)**2
    b = tanh(y[4]/WIDTH)
    x = np.array([y[5], -y[7]/GAMMA, TAU*2*DEPTH*b*(1-b*b)/WIDTH])
    return TAU*(x@P2@x)/2


def source(w, mass, z, x, check):
    """Return m_src, its coordinate derivative in wall time, and amplitude.

    The check uses b instead of m_src as the dynamical variable.
    """
    ramp = max(0., min(1., w/EDGE, (STOP-w)/EDGE))
    window = .96*sin(.5*pi*ramp)**2
    if check:
        b = mass
        dbdw = window*b*(CORE-b)*(4*b-2*CORE+1/CORE)/E
        return E**2*(CORE**2-b*b), dbdw*z/x, E*(z/x)*sqrt(b*dbdw*z**3)
    if window == 0:
        return mass, 0., 0.
    b = sqrt(CORE**2-mass/E**2)
    power = window*2*E*b*b*(CORE-b)*(4*b-2*CORE+1/CORE)
    return mass, -power*z/x, sqrt(.5*power*z**5)/x


def run(h=TAU, *, check=False, routed=False, trace=None):
    """Integrate to H=.01. In the primary run the trace starts with
    N,H,w,m_src,phi,v,r,F_B,F_E,U. For h=0 replace the F_E slot by -DRAG*v.
    """
    if h not in (0., TAU) or (check and trace is not None):
        raise ValueError("Only benchmark lags and primary traces supported")

    def state(y):
        n, H, w, mass, phi, v, r, B, hot, bulk, A = y[:11]
        z = .5*exp(-n)
        b = tanh(phi/WIDTH)
        F = hot if h else -DRAG*v
        rho = .5*v*v + DEPTH*b*b + r + .5*(TAU*B*B/GAMMA + h*F*F/DRAG)
        S = 1+rho
        if check:
            # Evolve the outgoing contribution separately. H is algebraic.
            m = E**2*(CORE**2-mass*mass)
            bulk += m*z**4
            H = sqrt(bulk+rho*(2+rho)-z*z)
        x = S+H
        m, dm, light = source(w, mass, z, x, check)
        inc, out, heat = light**2, (B/ROOT-light)**2, F**2/DRAG
        if routed:
            # Control with the earlier directional dump heating the wall.
            heat, out = heat+out, 0.
        stress = inc+out
        dilution = 3*v*v+4*r
        dh = z*z-2*bulk-S*dilution-stress
        du = 2*S*(out-inc)-2*H*stress-4*H*bulk
        if check:
            dh, du = 0., 2*(S-H)*out-4*H*y[9]
        rhs = (H, dh, z/x, dm, v, B+F-3*H*v-2*DEPTH*b*(1-b*b)/WIDTH,
               heat-4*H*r, (2*ROOT*light-GAMMA*v-B)/TAU,
               (-DRAG*v-F)/h if h else 0., du, out-4*H*A,
               inc, out, heat, H*dilution)
        acc = (rho*(2+rho)-bulk-S*dilution-stress) if check else H*H+dh
        return rhs, acc, H*H+z*z, bulk, rho, m

    def acceleration(t, y):
        return state(y)[1]

    def cut(t, y):
        return state(y)[0][0]-.01

    def cap(t, y):
        return 95.-y[0]

    def radiation(t, y):
        return 2*y[6]-.99*state(y)[2]

    def reversal(t, y):
        return y[5]

    cut.terminal = cap.terminal = True
    cut.direction = reversal.direction = -1
    radiation.direction = 1
    crossings, peaks, threshold = [], [], []
    t = 0.
    y = [0., .5, 0., 8., 0., 0., 0., 0., 0., .5, 0., 0., 0., 0., 0.]
    if check:
        y[3], y[9] = sqrt(CORE**2-8/E**2), 0.
    assert acceleration(t, y) < 0
    constraint = continuity = 0.

    for edge in (EDGE, STOP-EDGE, STOP, None):
        def at_edge(t, y):
            return y[2]-edge

        at_edge.terminal = True
        events = [acceleration, cut, cap, radiation, reversal]
        if edge:
            events.append(at_edge)
        sol = solve_ivp(lambda t, y: state(y)[0], (t, 420.), y,
                        method='LSODA' if check else 'Radau', events=events,
                        max_step=(.01 if edge else .15)/(2 if check else 1),
                        rtol=2.e-12 if check else 1.e-11, atol=2.e-15,
                        dense_output=trace is not None)
        assert sol.success and sol.status == 1 and not len(sol.t_events[2]), sol.message
        if trace is not None:
            trace.append(sol.sol)
        for p in sol.y.T:
            rhs, _, energy, U, rho, m = state(p)
            assert m > 0 and 0 < rhs[0] < 1+rho and p[6] >= -1.e-14 and U >= -1.e-14
            if not routed:
                assert 2*p[6] < .01*energy
            constraint = max(constraint, abs(energy-U-rho*(2+rho))/energy)
            continuity = max(continuity, abs(p[11]-p[12]-p[14]-rho))
        crossings.extend((s, p[0]) for s, p in zip(sol.t_events[0], sol.y_events[0]))
        threshold.extend(sol.t_events[3])
        peaks.extend((s, p[4]) for s, p in zip(sol.t_events[4], sol.y_events[4])
                     if s > 1.e-8 and p[4] > .1)
        t, y = sol.t[-1], sol.y[:, -1]
        if edge:
            assert abs(y[2]-edge) < 1.e-11 and not len(sol.t_events[1])
            if edge == STOP:
                off, off_t = y.copy(), t
                rhs, _, off_energy, off_U, off_rho, off_m = state(y)
                off_H = rhs[0]
                off_L = comparison_storage(y, h)
        else:
            assert len(sol.t_events[1]) == 1

    _, acc, energy, U, rho, m = state(y)
    assert acc < 0 and len(crossings) == 2 and len(peaks) == 1
    assert bool(threshold) == routed
    assert abs(m-off_m) < 1.e-10 and abs(off_m-.933646495) < 1.e-9
    assert continuity < 1.e-10 and constraint < 2.e-8, (continuity, constraint)
    if routed:
        assert abs(off_U-off_m*(.5*exp(-off[0]))**4) < 1.e-10
    else:
        assert off_U > off_m*(.5*exp(-off[0]))**4
        assert .25*exp(-2*off[0]) > .095 and off[13] < .00044
        assert off_energy < .34**2 and off_U > .029
        assert off[6] < .00026 and off_L < .00001
    (start_t, start_N), (end_t, end_N) = crossings
    if h == TAU and not routed:
        # Independent bound on the residual from pre-shutoff and spring slip.
        k = DRAG/GAMMA
        D = off[7]/GAMMA-off[8]/DRAG
        factor = exp(-4*(y[0]-off[0]))
        K = D*D*factor/(2/TAU-4*(1+off_rho))
        bound = factor*abs(off[6]-k*off[10]) + DRAG*(K+2*sqrt(K*y[10]/GAMMA))
        assert bound < 1.e-70 and abs(y[6]-k*y[10]) < 1.e-14
    print('routed', routed, 'h', h, 'root check', check, 'gain', end_N-start_N,
          'share', 2*y[6]/energy, 'constraint', constraint, 'continuity', continuity)
    return dict(routed=int(routed), h=h, gain=end_N-start_N,
                start_t=start_t, start_N=start_N, end_t=end_t, end_N=end_N,
                off_t=off_t, off_N=off[0], off_H=off_H, off_m=off_m, off_U=off_U,
                off_r=off[6], off_out=off[12], off_heat=off[13], off_L=off_L,
                peak_t=peaks[0][0], peak_phi=peaks[0][1],
                cut_t=t, cut_N=y[0], cut_r=y[6], cut_share=2*y[6]/energy,
                cut_bulk=U/energy, cut_A=y[10], incident=y[11], outgoing=y[12],
                heating=y[13], dilution=y[14], reaches_99=int(bool(threshold)))


def compare(row, other):
    assert row.keys() == other.keys()
    for key, value in row.items():
        assert isclose(value, float(other[key]), rel_tol=3.e-8, abs_tol=2.e-12), (
            key, value, other[key])


def main(write):
    certificate()
    rows = []
    for routed, h in [(True, 0.), (False, 0.), (False, TAU)]:
        row = run(h, routed=routed)
        compare(row, run(h, check=True, routed=routed))
        rows.append(row)
    assert abs(rows[0]['gain']-62.6629752363) < 1.e-6
    assert abs(rows[0]['cut_t']-274.10503346) < 1.e-5
    target = Path(__file__).with_suffix('.csv')
    if write:
        with target.open('w', newline='') as f:
            writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator='\n')
            writer.writeheader()
            writer.writerows(rows)
    with target.open(newline='') as f:
        for row, saved in zip(rows, csv.DictReader(f), strict=True):
            compare(row, saved)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    main(parser.parse_args().write)
