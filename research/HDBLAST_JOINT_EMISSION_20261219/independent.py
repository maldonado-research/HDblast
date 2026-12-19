"""Receiver-time integration of trials with both pressure and entropy limits.

Requires the adjacent source-pressure study, Python 3.12, NumPy and SciPy.
"""
from pathlib import Path
from runpy import run_path

from scipy.integrate import solve_ivp
from scipy.optimize import brentq

prior = Path(__file__).resolve().parents[1]/"HDBLAST_SOURCE_PRESSURE_20261219"
old = run_path(str(prior/"independent.py"))
e, A, B, EPS = (old[k] for k in ("E", "A", "B", "EPS"))
limits, launch, track = (old[k] for k in ("limits", "launch", "track"))
START, END = old["START"], old["END"]
TARGET = 1.0568242627433


def current(row):
    lo, _ = limits(row[2])
    return 3*row[2]*(row[4]-lo)/e


def fraction(row):
    lo, hi = limits(row[2])
    return (row[4]-lo)/(hi-lo)


def descending(seed, P, C, step):
    # J decreases during descent. The lower derivative is first controlled
    # by P (if it binds), then by entropy transport, with at most one crossing.
    s, row = seed
    beta = 2*C-1
    assert C > 1 and P > current(row)
    arcs = []

    def residual(_, v):
        return beta*current(v)-P

    residual.terminal = True
    residual.direction = -1
    for capped in (True, False):
        if capped and residual(s, row) <= 0:
            continue

        def rhs(_, v):
            z, x, b, _, _, Y, *_ = v
            H = (x*x-1-z*z+e*e*(A*A-b*b)*z**4)/(2*x)
            du = b*z/x
            J = current(v)
            db = 2*e*J*du
            dp = -du*(P if capped else beta*J)
            dY = e*e*b*db/x
            return -H*z, 2*(B*B-1)-2*(x-B)**2-z*z, db, du, dp, dY, z*dY, H*z*Y, 0.

        sol = solve_ivp(rhs, (s, START), row, method="DOP853",
                        events=residual if capped else None, dense_output=True,
                        rtol=5e-14, atol=1e-16, max_step=step)
        assert sol.success
        prev = current(row)
        for v in sol.y.T:
            z, x, b, u, p, Y, heat, work, _ = v
            J = current(v)
            assert 0 < J <= prev+2e-13
            assert 0 < fraction(v) <= 1+1e-12
            assert abs(z*Y-heat+work) < 2e-12
            assert abs((x-B-Y*z**4)**2-((B+Y*z**4)**2-1-z*z
                       +e*e*(A*A-b*b)*z**4)) < 3e-12
            if capped:
                assert beta*J >= P-2e-12
                assert abs(p-row[4]+P*(u-row[3])) < 5e-13
            else:
                assert beta*J <= P+2e-12
                assert abs(p-row[4]+beta*(b-row[2])/(2*e)) < 5e-13
            prev = J
        s, row = sol.t[-1], sol.y[:, -1]
        arcs.append((s, sol.sol))
        if s >= START:
            break
        assert sol.status == 1 and abs(residual(s, row)) < 5e-13
    return arcs


def experiment(seed, P, C, step):
    arcs = descending(seed, P, C, step)

    def trial(turn):
        assert seed[0] < turn <= START
        v = next(spline(turn) for end, spline in arcs if turn <= end)
        turn_u, turn_fraction = v[3], fraction(v)
        # Perturb the rise's initial pressure. Its time shift changes only
        # that component, by the switch's difference in pressure velocities.
        scale = (P+min(P,(2*C-1)*current(v)))*v[2]*v[0]/v[1]
        row = v.astype(complex)
        row[4] += 1j*EPS
        mode, t, hit_age = 'up', turn, None
        for end in (START, END):
            while t < end:
                t, row, hit = track(t, end, row, mode, P, step)
                if hit:
                    assert mode == 'up'
                    mode, hit_age = 'full', t
            if end == START:
                opening = fraction(row).real
                row[8] = 0.
        assert hit_age is not None
        flux = 1e-6*row[8]/(END-START)
        slope = -scale*flux.imag/EPS
        return (flux.real, (row[0]**4*row[5]).real, row[5].real, turn,
                turn_u, turn_fraction, opening, hit_age, slope)

    return trial


def optimal(seed, ref, P, C, step, validate=False):
    measure = experiment(seed,P,C,step)
    r = brentq(lambda t: measure(t)[-1], seed[0]+.001, START, xtol=5e-14)
    result = measure(r)
    assert abs(result[-1]) < 2e-16 and START < result[-2] < END
    assert 0 < result[5] < result[6] < 1
    if validate:
        for t in (r-.0005, r+.0005):
            h = 1e-6
            slope = measure(t)[-1]
            left, right = measure(t-h)[0], measure(t+h)[0]
            assert max(left,right) < result[0] and slope*(r-t) > 0
            assert abs((right-left)/(2*h)-slope) < 3e-13
    ratios = [v/w for v,w in zip(result[:3], ref, strict=True)]
    return *ratios, *result[3:-1]


def survey(step):
    seed = launch(step)
    ref = old["experiment"](1.,step,seed)(seed[0])[0]
    assert abs(ref[0]-8.39788543331e-7) < 2e-18
    print("P, C, flux, density, yield, turn t, turn u, turn fraction, opening fraction, cap age")
    out = []

    def report(P,C,match=False):
        row = optimal(seed,ref,P,C,step,True)
        assert row[0]>1>max(row[1:3])
        if match:
            assert abs(row[0]-TARGET) < 1e-12
        values = P,C,*row
        out.extend(values)
        print(*(f'{v:.13g}' for v in values))

    def excess(P,C):
        return optimal(seed,ref,P,C,step)[0]-TARGET

    for P in (1.5,2.,4.):
        report(P,2.)
    for C in (4.2,4.5,5.,6.,8.,10.):
        P = brentq(lambda p: excess(p,C),1.2,128.,xtol=2e-12)
        report(P,C,True)
    for P in (1.5,2.,4.):
        C = brentq(lambda c: excess(P,c),4.,16.,xtol=2e-12)
        report(P,C,True)
    return out


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    coarse, fine = survey(.125), survey(.0625)
    drift = max(abs(x-y) for x,y in zip(coarse,fine,strict=True))
    print("largest absolute step change",drift)
    assert drift < 1e-8
