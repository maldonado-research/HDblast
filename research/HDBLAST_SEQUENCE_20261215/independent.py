"""Independent proper-time evolution through 64 mass zeros.

Run with python3 -I -B independent.py from the study directory.
"""
import csv
from math import pi, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parent / "HDBLAST_CROSSING_20261215"
NU = (4/7)*10.75*(10.75/106.75)**(1/3)
CHECK = (1, 2, 4, 8, 16, 32, 64)
RATES = (0., 1e-4, 1e-2)


def rows(path):
    with path.open() as f:
        for row in csv.DictReader(f):
            yield {name: val if name == "case" else float(val)
                   for name, val in row.items()}


def key(row):
    return row["case"], row["stretch"], row["drag"], round(row["q0"], 10)


def momentum(panels, cutoff):
    # Composite Simpson in t = sqrt(k_comoving/m_phi), weight x^2 dx = 2 t^5 dt.
    # The t=0 endpoint has zero weight and is omitted.
    if panels % 2:
        raise ValueError("Even panel count required")
    dt = sqrt(cutoff)/panels
    t = dt*np.arange(1, panels+1)
    coeff = np.full(panels, 2.)
    coeff[::2], coeff[-1] = 4., 1.
    return t*t, (2*dt/3)*t**5*coeff


def evolve(row, lam, panels, cutoff):
    x, weights = momentum(panels, cutoff)
    xsq = x*x
    ns, g, m = 160, 5.1e-7, row["mass_GeV"]
    # All comoving momenta and masses in units of m_phi, a=1 at the first zero.
    ratio = m/2.435e18
    mu = sqrt(48*pi*g/ns)/ratio
    C = 2*ns*ratio**2/(3*pi**2)
    w, u0 = row["hidden"], row["U_star"]
    # Variables are signed scalar, signed velocity, scale, H/m, V/C, (V+gas)/C, occupations.
    state = np.zeros(6+panels)
    state[1:4] = (u0, 1., sqrt(w+u0*u0))

    def rhs(_, z):
        s, u, a, y = z[:4]
        mass2 = (mu*s)**2
        omega = np.sqrt(xsq+a*a*mass2)
        pop = weights*z[6:]
        inv = pop/omega
        rho = C*(pop @ omega)/a**4
        p = C*(inv @ xsq)/(3*a**4)
        force = C*mu**2*s*inv.sum()/(2*a*a)
        # Raychaudhuri evolves y independently of the Friedmann constraint.
        dy = -3*u*u-1.5*(rho+p)-2*(w+C*z[4])/a**4
        loss = lam*a*mass2
        out = np.empty_like(z)
        out[:5] = (u, -s-3*y*u-force, a*y, dy, loss*pop.sum())
        out[5] = (mu*a)**2*s*(u+y*s)*inv.sum()
        out[6:] = -loss*z[6:]/omega
        return out

    def zero(_, z):
        return z[0]

    zero.terminal = True
    end, error, work, results = 0., 0., 0., {}
    for j in range(1, CHECK[-1]+1):
        u, a = state[1:3]
        f = state[6:]
        P = np.exp(-pi*xsq/(a*a*mu*abs(u)))
        updated = P*(1-f)+(1-P)*f
        seed = C*((weights*x) @ (updated-f))/(a**4*u*u)
        vacuum = C*((weights*x) @ P)/(a**4*u*u)
        if abs(vacuum/(16*g/pi**3)-1) > 1e-9 or abs(seed) > vacuum*(1+1e-13):
            raise ValueError("Single-crossing normalization or Pauli limit")
        if seed >= 1 or np.min(updated) < 0 or np.max(updated) > 1:
            raise ValueError("Impossible jump")
        state[5] += a**4*u*u*seed/C
        f[:] = updated
        state[1] *= sqrt(1-seed)
        zero.direction = -np.sign(u)
        sol = solve_ivp(rhs, (0., 4.), state, method="DOP853", events=zero,
                        rtol=5e-13, atol=2e-16)
        if sol.status != 1:
            raise ValueError((j, sol.message))
        end += sol.t[-1]
        state = sol.y[:, -1].copy()
        s, speed, a, y, heat = state[:5]
        if speed*u >= 0 or abs(s) > 1e-12 or y <= 0:
            raise ValueError("Crossing location or direction")
        state[0] = 0.
        f = state[6:]
        if np.min(f) < -1e-13 or np.max(f) > 1+1e-13:
            raise ValueError("Unphysical occupation")
        gas, V = C*((weights*x) @ f), C*heat
        E = a**4*speed**2 + gas + V
        error = max(error, abs((w+E)/(a**4*y*y)-1))
        work = max(work, abs(C*state[5]/(gas+V)-1))
        if j in CHECK:
            results[j] = dict(time=end, a=a, speed=abs(speed), V=V,
                              gas_fraction=gas/E, visible_fraction=V/E,
                              delta_flash=NU*w/E, K_next=sqrt(mu*abs(speed)),
                              seed=seed, remaining=a**3*(speed/u0)**2)
    return results, (error, work)


def differences(values, expected):
    return {name: (abs(val/expected[name]-1) if expected[name] else abs(val))
            for name, val in values.items()}


def main():
    strong = [r for r in rows(PREVIOUS/"crossings.csv") if r["drag"] == .30]
    strong.sort(key=lambda r: r["U_star"])
    if len(strong) != 40:
        raise ValueError("Unexpected set of initial states")
    saved = {(key(q), q["lam"], q["cycle"]): q for q in rows(HERE/"cycles.csv")}
    grid = discrepancy = residual = work = 0.
    count = 0
    for row in (strong[0], strong[-1]):
        for rate in RATES:
            fine, (cf, wf) = evolve(row, rate, 320, 200.)
            coarse, (cc, wc) = evolve(row, rate, 160, 170.)
            residual = max(residual, cf, cc)
            work = max(work, wf, wc)
            for j in CHECK:
                expected = saved[key(row), rate, j]
                grid = max(grid, max(differences(coarse[j], fine[j]).values()))
                discrepancy = max(discrepancy, max(differences(fine[j], expected).values()))
                count += 1
    print(f"Independent replay of {count} checkpoints. Largest relative differences "
          f"grid {grid:.3g}, Friedmann {residual:.3g}, work {work:.3g}, "
          f"saved values {discrepancy:.3g}")
    if not (grid < 1e-8 and residual < 1e-8 and work < 1e-7 and discrepancy < 1e-5):
        raise ValueError("Independent replay differs")


if __name__ == "__main__":
    main()
