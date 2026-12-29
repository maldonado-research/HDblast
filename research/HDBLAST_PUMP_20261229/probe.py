"""Comoving detector on prescribed and self-consistent post-drive trajectories."""
import argparse
import csv
import math
import os
from pathlib import Path

if __name__ == "__main__":
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["OMP_NUM_THREADS"] = "1"

import numpy as np
from scipy.integrate import simpson, solve_ivp
from scipy.optimize import brentq
from scipy.special import gammainc, gammaincc, roots_legendre


ROOT = Path(__file__).resolve().parent
GAPS = np.array([1., 3., 5., 7., 9., 11.])   # phase advance over the interval


def read(name):
    with (ROOT/name).open(newline="") as f:
        return list(csv.DictReader(f))


def initial(n, z, x, g):
    """Bogoliubov coefficients at release in the instantaneous basis."""
    assert np.max(abs(z)) < 1
    V = (g*x)**2
    w = np.sqrt(n*n+V)
    shift = V/(w+n)
    norm = 2*np.sqrt(w*n*(1-abs(z)**2))
    a = (w+n+shift*z)/norm
    b = (shift+(w+n)*z)/norm
    assert np.max(abs(abs(a)**2-abs(b)**2-1)) < 1e-11
    return w, a, b


def occupations(w, beta):
    return np.exp(-w*beta)/(-np.expm1(-w*beta))


def gibbs(n, w, energy):
    weight = n*n*w

    def excess(beta):
        return weight@occupations(w, beta)-energy

    beta = brentq(excess, 1e-10, 750./w[0], xtol=1e-15)
    assert abs(excess(beta)) < 1e-10*energy
    return beta, occupations(w, beta)


def evolve(n, a, b, x0, p0, g, L, tol, diagonal=None):
    """Drive with the squeezed input, or a specified number-diagonal control."""
    M = len(n)
    weights = n*n
    offset = 0. if diagonal is None else diagonal
    gain = 1+2*offset

    def unpack(t, y):
        x, p = y[:2].real
        A, B, shift = (part.T for part in y[2:].reshape(3, M, *y.shape[1:]))
        V = (g*x[..., None])**2
        w = np.sqrt(weights+V)
        phase = np.exp(-1j*(n*t+shift.real))
        left, right = A*phase, B*phase.conj()
        if diagonal is None:
            alpha = a*left+b*right.conj()
            beta = a*right+b*left.conj()
        else:
            alpha, beta = left, right
        return x, p, w, A, B, phase, left+right, alpha, beta

    def rhs(t, y):
        x, p, w, A, B, phase, _, alpha, beta = unpack(t, y)
        shift = offset+gain*(abs(beta)**2+(alpha*beta.conj()).real)
        delta = weights@(shift/w)
        mix = (g*g*x*p/(2*w*w))*phase**2
        out = np.empty_like(y)
        out[:2] = p, -x*(1+g*g*delta)
        out[2:2+M] = mix.conj()*B
        out[2+M:2+2*M] = mix*A
        out[2+2*M:] = (g*x)**2/(n+w)
        return out

    seed = np.r_[x0, p0, np.ones(M), np.zeros(2*M)].astype(complex)
    ode = solve_ivp(rhs, (0., L), seed, method="DOP853", dense_output=True,
                    rtol=tol, atol=tol*0.01, max_step=min(L/8, 1/n[-1]))
    assert ode.success and ode.t[-1] == L

    def sample(t):
        y = ode.sol(t)
        x, p, w, A, B, _, v, _, beta = unpack(t[:, None], y)
        E = (w*(offset+gain*abs(beta)**2))@weights
        assert np.max(abs(abs(A)**2-abs(B)**2-1)) < 1e-8
        H = E+(x*x+p*p)/2
        return v/np.sqrt(2*w), x, p, E, H

    return sample


def fourier(y):
    """Integral over s in [0,1] of sin^4(pi s) exp(i y s)."""
    return np.exp(0.5j*y)*sum(c*np.sinc(y/(2*np.pi)+k)
                              for k, c in enumerate([1, 4, 6, 4, 1], -2))/16


def free_check():
    # A long enough finite sum checks the uncut commutator identity.
    L = 0.1
    f = np.arange(1., 8193.)
    a = L*fourier(GAPS[:, None]-f*L)
    b = L*fourier(GAPS[:, None]+f*L)
    diff = (abs(a)**2-abs(b)**2)@f/2
    np.testing.assert_allclose(diff, 35*np.pi*GAPS/128, rtol=2e-12, atol=1e-15)


def direct_check(n, z, x, p, g, L, target):
    """Direct squeezed modes and Simpson integration, bypassing basis transfer."""
    norm = np.sqrt(2*n*(1-abs(z)**2))
    seed = np.r_[x, p, (1+z)/norm, -1j*n*(1-z)/norm]

    def rhs(t, y):
        x, p = y[:2].real
        f, velocity = y[2:].reshape(2, -1)
        w2 = n*n+(g*x)**2
        delta = (n*n)@(abs(f)**2-0.5/np.sqrt(w2))
        return np.r_[p, -x*(1+g*g*delta), velocity, -w2*f]

    t = np.linspace(0., L, 4097)
    ode = solve_ivp(rhs, (0., L), seed, t_eval=t, method="DOP853",
                    rtol=1e-13, atol=1e-15)
    assert ode.success
    weighted = ode.y[2:2+len(n)]*np.sin(np.pi*t/L)**4
    for h, rate in zip(np.r_[L, GAPS], target):
        amp = simpson(weighted*np.exp(-1j*h*t/L), x=t, axis=-1)
        assert abs((n*n)@abs(amp)**2/rate-1) < 1e-9


def responses(n, left, right, a, b, thermal):
    """left and right multiply initial annihilation and creation operators."""
    weight = n*n  # harmonics normalized with angular average
    vacuum = abs(right)**2@weight
    spread = (abs(left)**2+abs(right)**2)*weight
    dephased = vacuum + spread@abs(b)**2
    gibbs = vacuum + spread@thermal
    actual = abs(a.conj()*right+b.conj()*left)**2@weight
    phase = 2*(a*b.conj()*left*right.conj()).real@weight
    np.testing.assert_allclose(actual, dephased+phase, rtol=1e-11, atol=1e-15)
    return np.stack((actual, dephased, gibbs, vacuum), axis=1)


def measurement(sample, n, a, b, thermal, L, order):
    r, q = roots_legendre(order)
    h = np.r_[L, GAPS]
    s = (r+1)/2
    t = np.r_[0., s*L, L]
    u, x, p, E, H = sample(t)
    drift = np.max(abs(H/H[0]-1))
    assert drift < 1e-8
    row = np.exp(1j*h[:, None]*s)*np.sin(np.pi*s)**4*(q*L/2)
    left = row@u[1:-1]
    right = row@u[1:-1].conj()
    # Same quadrature at zero pump mass against the exact Fourier transform.
    free = np.exp(-1j*(L*s[:, None])*n)/np.sqrt(2*n)
    for y, modes in ((-n*L, free), (n*L, free.conj())):
        exact = L*fourier(h[:, None]+y)/np.sqrt(2*n)
        np.testing.assert_allclose(row@modes, exact, rtol=1e-11, atol=L*1e-13)
    up = responses(n, left, right, a, b, thermal)
    down = responses(n, right.conj(), left.conj(), a, b, thermal)
    np.testing.assert_allclose((down-up).T, np.tile((down-up)[:, -1], (4, 1)),
                               rtol=1e-11, atol=1e-14)
    kernel = (abs(left)**2+abs(right)**2)*n**2
    return up, down, kernel, np.array([x[-1], p[-1], E[-1]]), drift


def discrimination(a, b):
    """Exposure for a 5% equal-prior error in the rare-click limit."""
    a, b = sorted((a, b))
    assert 0 < a < b
    threshold = (b-a)/math.log1p((b-a)/a)

    def error(exposure):
        k = math.floor(exposure*threshold)
        return 0.5*(gammainc(k+1, exposure*a)+gammaincc(k+1, exposure*b))

    delta2 = ((b-a)/(math.sqrt(b)+math.sqrt(a)))**2
    lo = -math.log(4*0.05*0.95)/delta2
    hi = -2*math.log(0.1)/delta2
    solution = brentq(lambda e: error(e)-0.05, lo, hi, rtol=1e-11)
    assert abs(error(solution)-0.05) < 1e-8
    return solution


def fit(w, kernel, excess):
    """Exact finite-window calibration, for an initial Gibbs state on this pump."""
    if excess < 0:
        return ""
    if excess == 0:
        return 0.
    beta = brentq(lambda b: kernel@occupations(w, b)-excess, 1e-10, 750./w[0])
    return 1/beta


def run(record, z, forks):
    M = int(record["M"])
    n = np.arange(1., M+1)
    x, p, L, g, E, H = [float(record[key]) for key in ("x", "p", "eta", "g", "E", "H")]
    assert E > 0 and 0 < L < 1 and len(z) == M
    w, a, b = initial(n, z, x, g)
    np.testing.assert_allclose((n*n*w)@abs(b)**2, E, rtol=1e-9, atol=1e-13)
    np.testing.assert_allclose((x*x+p*p)/2+E, H, rtol=1e-9, atol=1e-13)
    beta, thermal = gibbs(n, w, E)
    expected = np.array([float(record[col]) for col in ("end_x", "end_p", "end_E")])
    reference = np.array([forks[record["run"], state]
                          for state in ("original", "dephased", "Gibbs")])
    order = 56+math.ceil(L*(M+abs(g)*math.sqrt(2*H)))

    def integrate(tol, size):
        up, down, drift, ends = [], [], [], []
        for i, diagonal in enumerate((None, abs(b)**2, thermal)):
            sample = evolve(n, a, b, x, p, g, L, tol, diagonal)
            U, D, K, endpoint, defect = measurement(sample, n, a, b, thermal, L, size)
            if i == 0:
                up.extend(U.T)
                down.extend(D.T)
                kernel = K
            else:
                up.append(U[:, i])
                down.append(D[:, i])
            drift.append(defect)
            ends.append(endpoint)
        return np.stack(up, axis=1), np.stack(down, axis=1), kernel, np.array(ends), max(drift)

    up, down, kernel, end, drift = integrate(2e-13, order+21)
    check_up, check_down, _, _, _ = integrate(1e-11, order)
    discrepancy = max(np.max(abs(up/check_up-1)), np.max(abs(down/check_down-1)))
    assert discrepancy < 1e-8
    distance = max(np.max(abs(end[0]-expected)/(1+abs(expected))),
                   np.max(abs(end-reference)/(1+abs(reference))))
    assert distance < 1e-8, (record["run"], distance, end, expected)
    if record["run"] in ("B6_base", "B10_base"):
        direct_check(n, z, x, p, g, L, up[:, 0])
    print(record["run"], f"end {distance:.3g}, drift {drift:.3g}, repeat {discrepancy:.3g}")
    for h, U, D, K in zip(np.r_[L, GAPS], up, down, kernel):
        gap = h/L
        actual, dephased, gibbs_up, vacuum, own_d, own_t = U
        fitted = fit(w, K, actual-vacuum)
        fitted_E = (n*n*w)@occupations(w, 1/fitted) if fitted else fitted
        yield dict(run=record["run"], eta=L, h=h, gap=gap, beta=beta,
                   actual=actual, dephased=dephased, gibbs=gibbs_up, vacuum=vacuum,
                   actual_down=D[0], gibbs_down=D[2], beta_db=math.log(D[0]/actual)/gap,
                   beta_db_gibbs=math.log(D[2]/gibbs_up)/gap,
                   fitted_T=fitted, fitted_E=fitted_E,
                   exposure_05=discrimination(actual, gibbs_up),
                   own_dephased=own_d, own_gibbs=own_t,
                   own_exposure_05=discrimination(actual, own_t))


def report(starts, out):
    """Check the comparisons in probe.md on each of the four saved grids."""
    grouped = {r["run"]: [d for d in out if d["run"] == r["run"]] for r in starts}
    assert len(grouped) == 32 and len(out) == 224
    for r in starts:
        rows = grouped[r["run"]]
        assert len(rows) == 7 and min(rows, key=lambda d: d["exposure_05"])["h"] == 5
        if float(r["g"]) == 6:
            assert float(r["H"]) < 3.126
            assert all(4.505 < d["fitted_E"] < 4.516 for d in rows)
            assert min(rows, key=lambda d: d["own_exposure_05"])["h"] == 3
        if float(r["g"]) == 10:
            assert all(d["own_gibbs"] < d["actual"] < d["gibbs"] for d in rows)
    for grid in ("low", "high", "fine"):
        for key in ("actual", "fitted_E", "exposure_05", "own_exposure_05"):
            change = max(abs(row[key]/base[key]-1)
                         for name, rows in grouped.items() if name.endswith("_"+grid)
                         for row, base in zip(rows, grouped[name.split("_")[0]+"_base"]))
            print(grid, key, f"maximum relative change {change:.6g}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    free_check()
    starts = read("start.csv")
    forks = {(r["run"], r["state"]): [float(r[key]) for key in ("x4", "p4", "E4")]
             for r in read("forks.csv")}
    modes = {r["run"]: [] for r in starts}
    assert starts and len(modes) == len(starts)
    for row in read("modes.csv"):
        level = modes[row["run"]]
        assert int(row["n"]) == len(level)+1
        level.append(complex(float(row["re"]), float(row["im"])))
    out = [row for r in starts for row in run(r, np.asarray(modes[r["run"]]), forks)]
    report(starts, out)
    if args.write:
        with (ROOT/"probe.csv").open("w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(out[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(out)
    old = read("probe.csv")
    assert len(out) == len(old) > 0
    for current, saved in zip(out, old):
        assert list(current) == list(saved)
        for name, value in current.items():
            if isinstance(value, str):
                assert saved[name] == value
            else:
                rel = 1e-7 if "fitted" in name or "exposure" in name else 1e-10
                assert math.isclose(value, float(saved[name]), rel_tol=rel, abs_tol=1e-14)
    print("Detector responses verified", len(out))


if __name__ == "__main__":
    main()
