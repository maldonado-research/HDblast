"""Forward covariance test of a diffusive extension in the original y, z, f units."""
import csv
from math import exp, isfinite
from pathlib import Path

from scipy.integrate import solve_ivp


def forward(H, tau, X, temperature, B=1., *, horizon=19., rtol=3e-11):
    """Return the field variance at horizon, with temperature measured in H units."""
    if not (H > 0 and tau >= 0 and X > 0 and temperature > 0 and B > 0):
        raise ValueError("Invalid background, preparation or diffusion coefficient")
    q, g, d = .05/H, 10./H, H*tau
    alpha = 3 + q
    yy_noise = B + q/(4*temperature)
    zz_noise = 4*q*temperature
    initial = [1+X*X, -X*X, X**4]
    if tau > 0:
        # Independent unit variance in f/x**(3/2) at preparation.
        initial.extend([0., 0., X**3])
        inv_d = 1/d
        coupling = g/d
        ff_noise = coupling**2/B
    else:
        alpha += g
        zz_noise += g**2/B

    def derivative(u, cov):
        yy, yz, zz = cov[:3]
        x = X*exp(-u)
        x2, volume = x*x, x**3
        rates = [2*yz + volume*yy_noise,
                 zz - x2*yy - alpha*yz,
                 -2*x2*yz - 2*alpha*zz + volume*zz_noise]
        if tau > 0:
            yf, zf, ff = cov[3:]
            rates[1] += yf
            rates[2] += 2*zf
            rates.extend([zf - coupling*yz - inv_d*yf,
                          ff - x2*yf - coupling*zz - (alpha+inv_d)*zf,
                          volume*ff_noise - 2*(coupling*zf+inv_d*ff)])
        return rates

    sol = solve_ivp(derivative, (0., horizon), initial, method="Radau",
                    rtol=rtol, atol=rtol*1e-3)
    if not sol.success:
        raise RuntimeError(sol.message)
    return float(sol.y[0, -1])


def check(B=1.):
    root = Path(__file__).resolve().parent.parent
    path = root / "HDBLAST_COUPLING_20270101" / "scales.csv"
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    results = {}
    print("tau X B field_variance absolute_change", flush=True)
    for row in rows:
        tau, X = float(row["tau"]), float(row["X"])
        if tau not in (0., .00343, .01) or X not in (2., 5.):
            continue
        H = float(row["initial_pL"])/X
        temperature = float(row["T_over_H"])
        coarse = forward(H, tau, X, temperature, B, horizon=15., rtol=3e-9)
        value = forward(H, tau, X, temperature, B)
        change = abs(value-coarse)
        if not (isfinite(value) and 0 < value and change < 1e-8*value):
            raise ArithmeticError(f"Refinement failed at tau={tau} and X={X}")
        results[tau, X] = value
        print(f"{tau:g} {X:g} {B:g} {value:.13g} {change:.3g}", flush=True)
    if len(results) != 6:
        raise ArithmeticError("Expected six prepared modes")
    return results


if __name__ == "__main__":
    results = check()
    with Path(__file__).with_name("state.csv").open(newline="") as stream:
        expected = {(float(r["tau"]),float(r["X"])):float(r["corrected_fixed_S"])
                    for r in csv.DictReader(stream)}
    for key,value in results.items():
        if abs(value-expected[key]) > 1e-8:
            raise ArithmeticError((key,value,expected[key]))
    print("Six forward checks agree with the late projection")
