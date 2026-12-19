"""Stationary turns for a shell emitting through an ideal low-pass selector.

Uses the sibling source-pressure study for launch, rise and full power.
Requires Python 3.12, SciPy and NumPy. Times and powers are in model units.
"""
from fractions import Fraction as Q
from math import exp, expm1, inf, log, log1p, pi
from pathlib import Path
from runpy import run_path

from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
from scipy.special import spence

prior = Path(__file__).resolve().parents[1]/"HDBLAST_SOURCE_PRESSURE_20261219"
old = run_path(str(prior/"independent.py"))
A, e, opening, closing = (old[key] for key in ("A", "E", "START", "END"))
g = 3*A/e-e/A
target, planck = 1.0568242627433, pi*pi/6
limits, track = old["limits"], old["track"]


def capacity(sigma):
    return sigma*(g-8*sigma)


def energy(y):
    # Li_2(1-exp(-y)). Avoid cancellation near zero using a Bernoulli expansion.
    if y < .1:
        q = y*y
        series = 1/211680+q*(-1/10886400+q/526901760)
        return y*(1-y/4+q*(1/36+q*(-1/3600+q*series)))
    return spence(exp(-y))


def selector(rho):
    assert 0 < rho < .75
    aim = rho*planck
    y = aim
    for _ in range(12):
        delta = (aim-energy(y))*expm1(y)/y
        y += delta
        if abs(delta) < 4e-15*y:
            break
    assert abs(energy(y)-aim) < 2e-14*aim
    c = 2-y*log(-expm1(-y))/aim
    return y, c


def margins():
    # Ranges from the joint comparison and the spherical background.
    e0, b0, b1 = Q("1.8"), Q("1.689"), Q("1.865")
    a0, a1 = Q("2.059126"), Q("2.059127")
    assert a0*a0 < 1+e0**2 < a1*a1
    ac = 1+2*e0**2
    c0, c1 = ac/a1, ac/a0
    assert 0 < 4*b0-c1
    assert (4*b1-c0)/(2*(4*b0-c1)) < Q(".62")
    # exp(2)>7 by retaining the first five terms, pi^2<10.
    assert 1+2+2+Q(8,6)+Q(16,24) == 7
    assert Q(6,7)+Q(9,49) > Q(".62")*10/6
    assert 1/(1+Q(3,7)) == Q(".7")
    assert 4*b0/(4*b0-c1)+c1/(2*b0+c1) < Q("2.7")
    assert 2-Q(".7")*Q("2.7") > 0
    assert (4*b1**2-ac)/(6*b1**2) < Q(3,7)
    assert 8*b0**2*Q(".643")/(4*b0**2-ac) < Q("3.734")
    assert Q(".064")/(Q("1.2")-Q(".179"))+Q(".064")/Q("1.2") < Q(".117")
    print("Low-pass comparison margins passed")


def spectrum_check():
    # Integrate the energy and Bose entropy directly. Map x=y*t^2 at zero.
    for rho in (.000001, .00038, .002, .08, .15, .5, .62):
        y, c = selector(rho)
        power = quad(lambda t: y*t/expm1(y*t), 0., 1.)[0]*y

        def entropy(t):
            n = 1/expm1(y*t*t)
            return 2*t*(log1p(n)+n*log1p(1/n))

        flux = y*quad(entropy, 0., 1., epsabs=1e-13, epsrel=1e-13)[0]
        assert abs(power/(rho*planck)-1) < 2e-13
        assert abs(flux/power-c) < 2e-12
    print("Direct spectral checks passed")


class Window:
    def __init__(self, step):
        self.step = step
        self.start, self.seed = old["launch"](step)
        self.sigma0 = limits(self.seed[2])[1]
        self.J0 = capacity(self.sigma0)
        self.ref = old["experiment"](1., step, (self.start, self.seed))(self.start)[0]

    def profile(self, P, K):
        """Return interpolation of the descending pressure up to opening."""
        assert K >= 2 and P > self.J0
        h = K*self.J0/self.sigma0

        def ratio(b, alpha):
            sigma = limits(b)[1]
            f = capacity(sigma)
            vacuum = (1-alpha)*f*e/(6*b)
            return alpha*f/(h*(sigma-vacuum))

        def rate(b, alpha):
            c = selector(ratio(b, alpha))[1]
            return (2*c-1)*alpha*capacity(limits(b)[1])

        def switch(_, row):
            b, p = row[2], row[4]
            lo, high = limits(b)
            if p <= lo:  # permit a trial step beyond the pressure event
                return -P
            return rate(b, (p-lo)/(high-lo))-P

        switch.terminal = True
        switch.direction = -1
        t, state = self.start, self.seed.copy()
        if switch(t, state) > 0:
            solution = solve_ivp(lambda _, v: old["equations"](v, "down", P),
                                 (t, opening), state, method="DOP853",
                                 rtol=5e-14, atol=1e-16, max_step=self.step,
                                 dense_output=True, events=switch)
            assert solution.success
            first = solution.sol
            t, state = solution.t[-1], solution.y[:, -1].copy()
            for v in solution.y.T:
                assert switch(None, v) >= -2e-12
            assert t == opening or abs(switch(t, state)) < 2e-12
        boundary = t
        lo, high = limits(state[2])
        state[4] = log((state[4]-lo)/(high-lo))

        def rhs(_, row):
            b, alpha = row[2], exp(row[4])
            lo, sigma = limits(b)
            v = row.copy()
            v[4] = lo + alpha*(sigma-lo)
            slopes = list(old["equations"](v, "down", 0.))
            c = selector(ratio(b, alpha))[1]
            vacuum = (sigma-v[4])/2
            # d log(alpha)/dt = d log(J/f)/du * du/dt
            slopes[4] = -slopes[3]*((g-16*sigma)*(1-alpha)+12*vacuum+6*b/e*(c-1))
            return slopes

        if t < opening:
            solution = solve_ivp(rhs, (t, opening), state, method="DOP853",
                                 rtol=5e-14, atol=1e-16, max_step=self.step,
                                 dense_output=True)
            assert solution.success
            second = solution.sol
            for v in solution.y.T:
                assert rate(v[2], exp(v[4])) < P+2e-12
                assert abs(v[0]*v[5]-v[6]+v[7]) < 2e-12

        def at(age):
            assert self.start <= age <= opening
            if age <= boundary and boundary > self.start:
                v = first(age)
                lo, high = limits(v[2])
                alpha = (v[4]-lo)/(high-lo)
            else:
                v = second(age)
                alpha = exp(v[4])
                lo, high = limits(v[2])
                v[4] = lo + alpha*(high-lo)
            assert 0 < alpha <= 1+1e-13
            rho = ratio(v[2], alpha)
            return v, alpha, rho, *selector(rho)

        return at, boundary

    def trial(self, P, K, details=False):
        at, boundary = self.profile(P, K)

        def evolve(r):
            row, alpha, rho, y, c = at(r)
            row = row.astype(complex)
            eps = 1e-15
            age, contact = r, None
            if P == inf:
                # Free restart in the limit of arbitrarily fast pressure rise.
                row[4] = limits(row[2])[1]
                contact = opening
            else:
                # Complex-step derivative with respect to initial rising pressure.
                row[4] += 1j*eps
            for stop in (opening, closing):
                while age < stop:
                    mode = "full" if contact is not None else "up"
                    slope = P if mode == "up" else 0.
                    age, row, hit = track(age, stop, row, mode, slope, self.step)
                    if hit:
                        contact = age
                if stop == opening:
                    row[8] = 0.
                    lo, hi = limits(row[2].real)
                    start = (row[4].real-lo)/(hi-lo)
            signal = 1e-6*row[8]/((closing-opening)*self.ref[0])
            return (signal.real, signal.imag/eps, alpha, rho, y, c, start, contact,
                    row[0].real**4*row[5].real/self.ref[1])

        if P == inf:
            r = opening
        else:
            r = brentq(lambda age: evolve(age)[1], self.start+.005, opening, xtol=3e-13)
        out = evolve(r)
        if not details:
            return out[0]
        if P != inf:
            assert opening < out[7] < closing and abs(out[1]) < 1e-7
            for v in (r-.0002, r+.0002):
                assert evolve(v)[0] < out[0]
                row, alpha, _, _, c = at(v)
                J = alpha*capacity(limits(row[2])[1])
                weight = (P+min(P, (2*c-1)*J))*row[2]*row[0]/row[1]
                tangent = -weight*evolve(v)[1]
                d = 1e-6
                fd = (evolve(v+d)[0]-evolve(v-d)[0])/(2*d)
                assert abs(fd-tangent) < 3e-7
        return (K, r, boundary, *out[:1], *out[2:])

    def threshold(self, P):
        def residual(k):
            return self.trial(P, k)-target
        k = 2.
        assert residual(k) < 0
        while residual(2*k) < 0:
            k *= 2
        root = brentq(residual, k, 2*k, xtol=1e-10)
        line = self.trial(P, root, True)
        assert abs(line[3]-target) < 2e-12
        return line


def survey(step):
    w = Window(step)
    results = []
    print("P  K  turn_age  switch_age  mean_ratio  alpha_turn  rho_turn  "
          "cutoff_turn  C_turn  opening_fraction  cap_age  density_ratio")
    for p in (inf, 10., 4., 2., 1.5):
        line = w.threshold(p)
        print(*(f"{x:.13g}" for x in (p, *line)), flush=True)
        results.extend(line)
    print("K, mean ratio for P=1.5, 2, 4, infinity")
    for k in (2., 4., 8., 16., 32., 64., 128.):
        row = [w.trial(p, k) for p in (1.5, 2., 4., inf)]
        assert 1 < row[0] < row[1] < row[2] < row[3]
        print(k, *(f"{x:.12g}" for x in row))
        results.extend(row)
    return results


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    margins()
    spectrum_check()
    a = survey(.125)
    b = survey(.0625)
    delta = max(abs(i-j) for i, j in zip(a, b, strict=True))
    print("Largest change", delta)
    assert delta < 1e-7
