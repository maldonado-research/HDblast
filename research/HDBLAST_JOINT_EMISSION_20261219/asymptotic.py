"""First-order penalty of a finite pressure limit. Requires NumPy and SciPy."""
from pathlib import Path
from runpy import run_path

from scipy.integrate import solve_ivp
from scipy.optimize import brentq

calc = run_path(str(Path(__file__).with_name("independent.py")))
old = calc["old"]
START, END, TARGET = (calc[key] for key in ("START", "END", "TARGET"))
e, EPS, fraction, limits, optimal = (calc[key] for key in
                                     ("e", "EPS", "fraction", "limits", "optimal"))


def coefficients(step):
    seed = old["launch"](step)
    ref = old["experiment"](1.,step,seed)(seed[0])[0]
    assert END-START == 1

    def open_state(C):
        def rhs(_, row):
            r = list(old["equations"](row, "down", 0.))
            r[4] = -(2*C-1)*r[2]/(2*e)
            return r

        sol = solve_ivp(rhs, (seed[0],START), seed[1].astype(complex),
                        method="DOP853", max_step=step, rtol=5e-14, atol=1e-16)
        assert sol.success
        row = sol.y[:, -1].copy()
        row[4] = limits(row[2])[1]
        row[8] = 0.
        return row, fraction(sol.y[:, -1])

    def value(row):
        _, end, hit = old["track"](START, END, row, "full", 0., step)
        assert not hit
        return 1e-6*end[8]

    def ratio(C):
        return value(open_state(C)[0])/ref[0]

    C0 = brentq(lambda c: ratio(c).real-TARGET, 4., 4.2, xtol=1e-13)
    assert abs(C0-4.13796790411) < 1e-10
    slope = ratio(C0+1j*EPS).imag/EPS
    d = 1e-4
    assert abs((ratio(C0+d)-ratio(C0-d)).real/(2*d)-slope) < 2e-10

    rows = [C0, slope]
    for C in (2.,C0):
        row, a = open_state(C)
        a = a.real
        z, x, b = row[:3].real
        low, high = limits(b)
        h = high-low
        k = z/x
        L = 12*e**2*b**3*h
        E = L*z**5/(2*x*x)
        # At fixed z,x initial shifts obey db/dxi=6 b^2 h, dY/dxi=L/(2x).
        shifted = row.copy()
        shifted[2] += 1j*EPS*6*b*b*h
        shifted[4] = limits(shifted[2])[1]
        shifted[5] += 1j*EPS*L/(2*x)
        m = -k*value(shifted).imag/EPS
        assert 0 < m < E
        c = 1-m/E*(1-a)
        penalty = h/(2*b*k)*m*(1-m/E)*(1-a)**2/ref[0]
        print("C, initial fraction on opening ray before release, m/E, limiting",
              "opening fraction, penalty relative to reference")
        print(*(f"{v:.13g}" for v in (C,a,m/E,c,penalty)))
        rows.extend((a,m/E,c,penalty))
    coef = penalty/slope
    print("C0, relaxed slope, coefficient", C0, slope, coef)
    return (*rows,coef), seed, ref


def verify(data, seed, ref, step):
    C0, coef = data[0], data[-1]
    errors = None
    print("P, fixed-C penalty times P, C(P), allowance excess times P, opening fraction")
    for P in (50.,100.,200.,400.):
        def trial(c):
            return optimal(seed,ref,P,c,step)
        point = trial(C0)
        C = brentq(lambda c: trial(c)[0]-TARGET,C0,C0+2*coef/P,xtol=1e-12)
        assert abs(trial(C)[0]-TARGET) < 2e-12
        loss = P*(TARGET-point[0])
        shift = P*(C-C0)
        print(*(f"{v:.13g}" for v in (P,loss,C,shift,point[6])))
        diff = abs(loss-data[-2]),abs(shift-coef),abs(point[6]-data[-3])
        if errors:
            assert all(.45 < d/b < .55 for d,b in zip(diff,errors,strict=True))
        errors = diff


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    coarse,_,_ = coefficients(.125)
    fine,seed,ref = coefficients(.0625)
    change = max(abs(a-b) for a,b in zip(coarse,fine,strict=True))
    print("largest absolute change", change)
    assert change < 1e-9
    verify(fine,seed,ref,.0625)
