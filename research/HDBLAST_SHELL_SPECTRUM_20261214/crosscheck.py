"""Second integration for the two modified backgrounds. Called by replay.py.
Use RK45, cubic splines, X=alpha^3 r and d=M/a^4 from the end of the common input.
The extra component f carries the new fluid and H0 tracks the rate via its evolution law.
"""
from math import exp, sqrt, log, pi
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
import csv

def verify(s, case):

    def value(filename, key, pos=0):
        with (s.HERE / (filename + '.csv')).open() as file:
            return float([r for r in csv.DictReader(file) if r['case'] == case and r['m'] == '0.03' and (r['g'] == '0.01')][pos][key])
    L = s.line
    a0 = L.a0
    m = 0.03
    g = 0.01
    R = -0.3
    pre, _ = L.pulse(case, True)
    cut = pre[7, -1]
    n, H, p, u, r, M, E, x, G = pre[:, -1]
    t = L.inputs[case]['incident'][-1][0]
    y = [n, H, p, u, r * exp(3 * n), M / (a0 * exp(n)) ** 4, 0, t, G]

    def start(x, y):
        return y[1]

    def switch(x, y):
        return y[0] - 2
    switch.terminal = True
    flag = False
    for k in range(15):
        current = []
        for j, (a, b, hmax) in enumerate([(0.0, cut, 4e-05), (cut, 0.05, 0.00015), (0.05, 2.0, 0.005)]):
            if k == 0 and j == 0:
                current.append(CubicSpline(pre[7], np.exp(pre[0]) * pre[3]))
                continue

            def fun(x, y):
                n, H, p, u, X, d, f, t, G = y
                alpha = exp(n)
                b = L.port(p)
                V, dV = L.potential(p, m)
                e = V + u * u / 2 + X / alpha ** 3 + f
                w = max(0, min(1, (p - L.D) / L.W))
                eta = g * w * w * (3 - 2 * w)
                back = R * old[j](x) if k else 0.0
                push = u - 2 * back / alpha
                o = (b * u) ** 2
                Hd = (a0 * alpha) ** (-2) - 2 * d - o - (1 + e) * (3 * u * u + 4 * (X / alpha ** 3 + f))
                return [alpha * H, alpha * Hd, alpha * u, -alpha * (dV + (3 * H + eta + b * b) * u) - push / alpha ** 2, alpha * (u * push - H * X), alpha * (-4 * H * d + 2 * (1 + e - H) * o), alpha * (-4 * H * f + eta * u * u), alpha, (alpha * u - back) ** 2]
            sol = solve_ivp(fun, (a, b), y, method='RK45', dense_output=True, events=(start, switch), max_step=hmax, rtol=1e-12, atol=1e-16)
            assert sol.success
            y = sol.y[:, -1]
            if len(sol.t_events[0]):
                bounce = sol.y_events[0][0]
            if sol.status:
                flag = True
                break
            grid = np.linspace(a, b, [1401, 4201, 14001][j])
            n, H, p, u, X, d, f, t, G = sol.sol(grid)
            current.append(CubicSpline(grid, np.exp(n) * u - (R * old[j](grid) if k else 0)))
        if flag:
            break
        old = current
    z = [y[0], y[2] - L.D - L.W / 2 - sqrt(2 * L.P) / m, y[3], y[4], y[5], y[6], sol.t[-1], y[1]]
    p0 = L.D + L.W / 2 + sqrt(2 * L.P) / m
    t = y[7]
    assert k == 9 and j in (1, 2)

    def law(t, z, raw=False):
        n, q, u, X, d, f, x, H0 = z
        w = exp(-n)
        p = q + p0
        assert p > L.D + L.W
        e = ((m * q) ** 2 + u * u) / 2 + X * w ** 3 + f
        H = sqrt(e * (2 + e) + d - (w / a0) ** 2)
        o = (L.port(p) * u) ** 2
        Hd = (w / a0) ** 2 - 2 * d - o - (1 + e) * (3 * u * u + 4 * (X * w ** 3 + f))
        if raw:
            return (H, e, Hd + H ** 2)
        assert 0 < x < 2
        J = 2 * R * old[int(x > cut) + int(x > 0.05)](x) * w
        return [H, u, -m * m * q - (3 * H + g + L.port(p) ** 2) * u - w ** 3 * (u - J), u * (u - J) - H * X, -4 * H * d + 2 * (1 + e - H) * o, -4 * H * f + g * u * u, w, Hd]

    def acc(t, z):
        return law(t, z, True)[2]
    acc.direction = -1
    acc.terminal = True
    kw = dict(method='RK45', atol=[1e-14, 1e-17, 1e-19, 1e-19, 1e-39, 1e-22, 1e-14, 1e-15], rtol=3e-12, max_step=0.25, dense_output=True)
    v = solve_ivp(law, (t, 1000), z, events=acc, **kw)
    assert v.status == 1
    end = v.t[-1]
    growth = float(v.y[0, -1] - bounce[0])
    zstep = solve_ivp(law, (end, end + 30 / g), v.y[:, -1], **kw)
    assert zstep.success
    n, q, u, X, d, f, x, H = zstep.y[:, -1]
    ell = 1e-08
    T = (6 * s.c.MPL ** 2 * (s.c.HC / ell) ** 2 * f * 30 / (pi * pi * 106.75)) ** 0.25
    K = (s.c.C / s.c.H0 / (ell * a0 * exp(n)) * (s.c.T0 / T) * (s.c.G0 / 106.75) ** (1 / 3)) ** 2
    assert abs(growth - value('growth', 'N')) < 1e-07
    assert abs(end - value('growth', 'end')) < 1e-06
    assert abs(K / value('heating', 'implied_K') - 1) < 1e-07
    assert abs(T / value('heating', 'T_GeV') - 1) < 1e-07
    for solution in [v, zstep]:
        defect = max((abs(law(clock, state, True)[0] - state[-1]) for clock, state in zip(solution.t, solution.y.T)))
        assert defect < 1e-10
    print(case, 'RK45', growth, T, K, flush=True)
    for pos, l in enumerate((ell, ell * K / 0.01)):
        wave = 0.05 * s.c.C / s.c.H0 / sqrt(K * ell / l) / s.c.MPC

        def crit(t):
            z = v.sol(t)
            return law(t, z, True)[0] * a0 * exp(z[0]) - wave
        tc = brentq(crit, v.t[0], v.t[-1])
        yc = v.sol(tc)
        hc = law(tc, yc, True)[0]
        A = hc ** 4 / (24 * pi * pi * yc[2] ** 2) * (s.c.HC / l / s.c.MPL) ** 2
        T = (6 * s.c.MPL ** 2 * (s.c.HC / l) ** 2 * yc[5] * 30 / (pi * pi * 106.75)) ** 0.25
        assert abs(A / value('pivot', 'vacuum_proxy', pos) - 1) < 1e-07
        print('Pivot proxy', A, 'equilibrium T/H', T / (hc * s.c.HC / l), flush=True)
