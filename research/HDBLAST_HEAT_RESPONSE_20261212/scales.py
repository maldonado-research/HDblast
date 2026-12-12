"""Conditional curvature and entropy checks for an expanding closed shell.

Pass the dimensionless radius and radiation density at the same time.
See scales.md for assumptions and the distinction between radiation and heat.
"""

from math import isfinite, pi, sqrt

M4_GEV = 2.435e18                           # reduced Planck mass
HBAR_GEV_S = 6.582119569e-25
HBARC_GEV_M = 1.973269804e-16
KB_GEV_K = 8.617333262145e-14
MPC_M = 3.085677581491367e22
H0_GEV = 67.4e3 / MPC_M * HBAR_GEV_S
T0_GEV = 2.7255 * KB_GEV_K
G_RHO = G_S = 106.75
G_S0 = 3.91
K_MAX = 0.005
L_MAX_UM = 50.0
L_MAX = L_MAX_UM * 1e-6 / HBARC_GEV_M       # GeV^-1
C_T = (180 / (pi**2 * G_RHO))**0.25
C_K = H0_GEV / T0_GEV * C_T * (G_S / G_S0)**(1 / 3)
Q_MIN = 1 / (C_K * sqrt(K_MAX * M4_GEV * L_MAX))


def screen(a, r):
    """Use r for the share assumed to be instantaneously equilibrated.

    Zero radiation has no adiabatic continuation to a nonzero photon
    temperature. None represents an undefined scale or multiplier.
    """
    if not (isfinite(a) and a > 0 and isfinite(r) and r >= 0):
        raise ValueError("Need finite a > 0 and finite r >= 0")
    q = a * r**0.25
    factor = Q_MIN / q if q else None
    return {
        "a_r_quarter": q,
        "min_a_r_quarter_50um": Q_MIN,
        "temperature_GeV_50um": C_T * r**0.25 * sqrt(M4_GEV / L_MAX),
        "abs_Omega_K0_50um": K_MAX * factor**2 if q else None,
        "min_L_um": L_MAX_UM * factor**2 if q else None,
        "min_entropy_multiplier_50um": max(1.0, factor**3) if q else None,
        "passes_adiabatic_50um": q >= Q_MIN,
    }


def verify():
    """Rebuild temperatures, radii and entropy directly in physical units."""
    from math import isclose

    def check(condition):
        if not condition:
            raise ArithmeticError("Curvature or entropy identity failed")

    def close(x, y):
        check(isclose(x, y, rel_tol=5e-13))

    # Exercise both sides of the threshold, independent of the simulation.
    for a, r in [(1e16, 1e-8), (1e17, 1e-7), (1e34, 1e-8)]:
        s = screen(a, r)
        rho = 6 * M4_GEV**2 * r / L_MAX**2
        temp = (rho / (pi**2 * G_RHO / 30))**0.25
        close(temp, s["temperature_GeV_50um"])
        # The volume of the closed spatial slice is 2 pi^2 times radius cubed.
        entropy = 2 * pi**2 * (a * L_MAX)**3 * (2 * pi**2 / 45 * G_S * temp**3)
        today = 2 * pi**2 / 45 * G_S0 * T0_GEV**3
        radius = (entropy / (2 * pi**2 * today))**(1/3)
        close(1 / (H0_GEV * radius)**2, s["abs_Omega_K0_50um"])
        need = 1 / (H0_GEV * sqrt(K_MAX))
        close(max(1., 2 * pi**2 * need**3 * today / entropy),
              s["min_entropy_multiplier_50um"])
        # Change L at fixed a, r and degree counts. Test the equality case.
        length = s["min_L_um"] * 1e-6 / HBARC_GEV_M
        physical_rho = 6 * M4_GEV**2 * r / length**2
        t = (30 * physical_rho / (pi**2 * G_RHO))**0.25
        close(a * length * (G_S / G_S0)**(1/3) * (t / T0_GEV), need)
        check(s["passes_adiabatic_50um"] == (radius >= need))
    check(not screen(1., 0.)["passes_adiabatic_50um"])


if __name__ == "__main__":
    verify()
    print(f"Verified curvature and entropy identities. Q_min = {Q_MIN:.10g}")
