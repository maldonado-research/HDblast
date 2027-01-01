"""Finite-time uncertainty check by backward propagation of two response rows."""
import csv
from math import exp
from pathlib import Path

from scipy.integrate import solve_ivp


def check_state(H, tau, X, temperature, horizon=.05, fine=False):
    """Return det Cov(y,z)/x^6 at horizon. Temperature is in units of H."""
    if not (H > 0 and tau >= 0 and X > 0 and temperature >= 0 and horizon > 0):
        raise ValueError("Invalid background, preparation or endpoint")
    q, g, d = .05/H, 10./H, H*tau

    def backward(s, state):
        # Earlier time u = horizon - s. The rows (a,b,d*c), (p,r,d*h)
        # map (y,z,f) at u to the two observables at the final time.
        a, b, c, p, r, h = state[:6]
        x = X * exp(s - horizon)
        if d == 0:
            c, h = b, r
        source = 4*q*temperature*x**3
        return (-x*x*b, a-(3+q)*b-g*c, (b-c)/d if d else 0.,
                -x*x*r, p-(3+q)*r-g*h, (r-h)/d if d else 0.,
                source*b*b, source*b*r, source*r*r)

    final_rows = (1., 0., 0., 0., 1., 0., 0., 0., 0.)
    sol = solve_ivp(backward, (0., horizon), final_rows, method="DOP853",
                    rtol=3e-13 if fine else 3e-11,
                    atol=2e-15 if fine else 2e-13,
                    max_step=horizon/(80 if fine else 40))
    if not sol.success:
        raise RuntimeError(sol.message)
    a, b, _, p, r, _, noise_yy, noise_yz, noise_zz = sol.y[:, -1]
    # The prepared complex displacement and velocity are 1-iX and -X^2.
    # For nonzero memory the initial force is zero.
    y = a*complex(1, -X) - b*X*X
    z = p*complex(1, -X) - r*X*X
    yy = abs(y)**2 + noise_yy
    yz = (y*z.conjugate()).real + noise_yz
    zz = abs(z)**2 + noise_zz
    return (yy*zz - yz*yz)/(X*exp(-horizon))**6


def check():
    root = Path(__file__).resolve().parent.parent
    path = root / "HDBLAST_COUPLING_20270101" / "scales.csv"
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    results = {}
    error = 0.
    print("tau X det_over_x6 change")
    for row in rows:
        X = float(row["X"])
        if X == 0:  # The cold reference has no finite-X preparation.
            continue
        tau = float(row["tau"])
        H = float(row["initial_pL"])/X
        temperature = float(row["T_over_H"])
        coarse = check_state(H, tau, X, temperature)
        fine = check_state(H, tau, X, temperature, fine=True)
        change = abs(coarse-fine)
        if not (0 < fine < 1 and change < 1e-9):
            raise ArithmeticError(f"Unexpected result at tau={tau}, X={X}")
        error = max(error, change)
        results[tau, X] = fine
        print(f"{tau:g} {X:g} {fine:.12f} {change:.2g}")
    for X in (2., 5.):
        data = [v for (_, x), v in results.items() if x == X]
        if len(data) != 16:
            raise ArithmeticError("Expected 16 distinct response times")
        print(f"X={X:g} range {min(data):.12f} to {max(data):.12f}")
    print(f"Maximum absolute change {error:.3g}")
    return results


if __name__ == "__main__":
    check()
