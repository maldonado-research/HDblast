"""Local tilt for four different rules that initialize the same pivot state."""
from math import exp, log, isclose
from scipy.optimize import brentq
import history, inventory, match, newton, power, retime


def launch():
    controls, expanded = [], []
    for g, stretches in [(.01, (9, 10, 12)), (.03, (6, 7, 8))]:
        for s in stretches:
            model = retime.scaled(s)
            for case in match.CASES:
                a, low = match.track(case, .02, g, False, model, monitor=True)
                b, high = match.track(case, .02, g, True, model, monitor=True)
                for key in b:
                    assert isclose(a[key], b[key], rel_tol=2e-6), (a,b)
                for x, y in zip(low, high, strict=True):
                    for k in ['p','u','H','channel','fluid','d','a']:
                        assert isclose(x[k], y[k], rel_tol=2e-6), (x,y)
                controls.append(dict(case=case, g=g, stretch=s) | b)
                if high:
                    expanded.append(high[-1] | dict(stretch=s))
                print("Launch test", controls[-1], flush=True)
    assert len(expanded) == 3
    return controls, expanded


def calculate(row, length, thermal):
    B = history.History(row)
    mode = B.logk(length)
    ti = B.clock(mode, 5.)
    z, u, w, A = B.state(ti)
    H = history.hubble(z, u, w)
    eps = 3*(u*u+4*w/3)/H**2
    alpha = B.g*u*u/(4*w*H)-1
    assert 0 < H*5 < 1 and alpha > -1

    def initial(v, rule):
        if rule == 'x':
            return 5.
        if rule == 'time':
            return 5.*exp(v)
        def distance(t):
            _, _, wi, Ai = B.state(t)
            return v-(Ai-A)-(.25*log(wi/w) if rule == 'temperature' else 0.)
        t = brentq(distance, ti-1/H, ti+1/H)
        state = B.state(t)
        return exp(mode+v-state[3])/history.hubble(*state[:3])

    def logpower(v, x):
        parts = power.kernel(B, length, history.PIVOT*exp(v), x, strict=True)
        return log(power.total(parts, thermal))

    def independent(v, x):
        parts = newton.check(B, length, start=x, k_mpc=history.PIVOT*exp(v))
        return log(power.total(parts, thermal))

    def slope(f, h=.001):
        return (f(h)-f(-h))/(2*h)

    S = slope(lambda v: logpower(0, 5.*exp(v)))
    nx = 1+slope(lambda v: logpower(v, 5.))
    assert abs(S-slope(lambda v: independent(0, 5.*exp(v)))) < 1e-7
    assert abs(nx-1-slope(lambda v: independent(v, 5.))) < 1e-7
    data = power.kernel(B, length, strict=True)
    amplitude = power.total(data, thermal)
    assert abs(amplitude/history.TARGET-1)<1e-6
    s = row.get('stretch', 1)
    W = (history.MPL*length/history.HC)**(2/3)
    pulse = inventory.pulse(match.line, row['case'])
    retained = inventory.fraction(pulse, W*s, 128)
    assert abs(retained-inventory.fraction(pulse, W*s, 192)) < 1e-9
    # Alternate minimal start when the mode first reaches kappa=1.
    entry = brentq(lambda t: B.state(t)[3]-mode, 0., ti)
    x_entry = 1/history.hubble(*B.state(entry)[:3])
    early = power.kernel(B, length, start=x_entry, strict=True)
    result = dict(case=row['case'], g=B.g, thermal=int(thermal), stretch=s, L_m=length,
                  K=B.K(length), retained=retained, As=amplitude, r=data['tensor']/amplitude,
                  kappa_i=5*H, eps=eps, alpha=alpha, S=S, ns_x=nx,
                  drag_depth=B.g*(ti-entry), entry_minimal_ratio=power.total(early)/amplitude)
    for rule, coeff in [('physical', eps), ('temperature', (eps+alpha)/(1+alpha)), ('time', 1.)]:
        def curve(v):
            return logpower(v, initial(v, rule))
        local = 1+slope(curve)
        assert abs(local-1-slope(lambda v: independent(v, initial(v, rule)))) < 1e-7
        assert abs(local-(nx+coeff*S)) < 3e-7
        result['ns_'+rule] = local
        result['wide_'+rule] = 1+slope(curve, .1)
    return result


def compare(matches, calibrations, expanded):
    out = []
    for row in matches:
        if row['case'] != '0-16384' or row['n'] != 7 or row['m'] != .02:
            continue
        for c in calibrations:
            if c['start'] != 5 or any(c[k] != row[k] for k in ['case','m','g','n']):
                continue
            test = calculate(row, c['L_m'], c['thermal'])
            assert abs(test['ns_x']-c['ns']) < 1e-6
            out.append(test)
    assert len(out) == 8
    for row in expanded:
        L = power.calibrate(history.History(row), start=5., thermal=True)
        out.append(calculate(row, L, True))
    return out
